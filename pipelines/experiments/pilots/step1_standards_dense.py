#!/usr/bin/env python
"""Step-1 pilot: the standards' MS1 isotope cells in every run, with mass-shifted decoy channels.

The step-0 search kept only (query, scan) rows with ≥ 2 of M0..M+2 matched, in a sample of 240
runs. This sweep keeps every matched cell in every run, so the zero-default tensor
``[query, MS1 scan, channel]`` (nearest point's intensity and ppm error within ``--tol-ppm``) can be
rebuilt exactly for the whole corpus. Joint fits across runs (a latent reference RT with a
warp per run; α(z) and the m/z variance; the isotope dispersion) then work on these tensors
without re-running a search.

**Queries:** the 96 standards at z = 1..6 whose monoisotopic m/z lies in the run's MS1 range,
channels M−1..M+3, rule ``nearest``, whole gradient, precursor-major.

**Decoys:** each query again at each of ``--decoy-shifts``: its neutral mass moved by n × 1.000495
Da (the mean peptide mass per nominal Dalton, so a decoy stays inside the band of masses peptides
occupy and meets other ions as often as a real query would), with the same isotope shares and
spacing. The shifts avoid the query's own envelope (M−1..M+3), the heavy-label offsets of the
Pierce peptides (+8, +10 Da), and common adducts and modifications (+1, ±16, −17, −18, +22, +28,
+38, +42, +57 Da). A decoy's ``target_id`` is its query's plus ``d × DECOY_STRIDE`` (d = 1, 2, …
in the order the shifts are given). The decoys measure the null directly: how often, at what
ppm, and with what isotope shape chance matches occur at this tolerance.

Outputs under ``--out`` (one file per run in each):

- ``cells/<stem>.parquet``: every (query, MS1 scan) with any channel matched; ``i_*`` (0 when
  unmatched) and ``e_*`` (ppm, NaN when unmatched) for M−1..M+3;
- ``channels/<stem>.parquet``: each query's channel m/z and theoretical isotope shares;
- ``targets/<stem>.parquet``: each query's sequence, charge, decoy number and shift;
- ``scans/<stem>.parquet``: every MS1 scan: rt, the acquired m/z window, iit, TIC and floor;
- ``psms/<stem>.parquet``: the run's unmodified MaxQuant PSMs of the standards (PEP ≤
  ``--psm-max-pep``), saved as truth only;
- ``standards.parquet`` and ``step1_sweep.<shard>.json``.

``load_dense(out, stem)`` rebuilds a run's tensors. Shard the corpus with ``--shard`` /
``--n-shards`` (a SLURM array). Pilot driver (edge code); no scoring happens here.
"""

from __future__ import annotations

import argparse
import dataclasses
import json
import os
import shutil
import sys
import tempfile
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import _common  # noqa: E402,F401  (pins libstdc++ before constellation imports)

import numpy as np  # noqa: E402
import pyarrow as pa  # noqa: E402
import pyarrow.compute as pc  # noqa: E402
import pyarrow.parquet as pq  # noqa: E402

from protostar import bundles, pools  # noqa: E402
from protostar import search_space as ss  # noqa: E402
from protostar.experiments.scans import gate_psms, load_psms, unmodified_only  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _pilot_reducers import ISOTOPES, DenseIsotopeCells  # noqa: E402
from step0_standards_sweep import PSM_COLUMNS, standards_table  # noqa: E402

#: A decoy's target_id is its query's plus d × DECOY_STRIDE (real ids stay below 2^25).
DECOY_STRIDE = 2**40
#: Mean peptide mass per nominal Dalton: a shift of n of these keeps a decoy in the peptide band.
PEPTIDE_DALTON = 1.000495
DEFAULT_SHIFTS = (-11, -7, 7, 11)
ISO_NAMES = ("m1", "0", "1", "2", "3")


def with_decoys(targets: pa.Table, shifts: tuple[int, ...]) -> tuple[pa.Table, pa.Table]:
    """The targets followed by one copy per shift, the copies with their own ids and flagged as
    decoys; and a table of every query's decoy number and shift (Da, neutral)."""
    n = targets.num_rows
    tid = targets.column("target_id").to_numpy()

    def flagged(t: pa.Table, ids: np.ndarray, decoy: bool) -> pa.Table:
        sch = t.schema
        t = t.set_column(sch.get_field_index("target_id"), sch.field("target_id"),
                         pa.array(ids, pa.int64()))  # fmt: skip
        return t.set_column(sch.get_field_index("is_decoy"), sch.field("is_decoy"),
                            pa.array(np.full(n, decoy)))  # fmt: skip

    parts, info = [flagged(targets, tid, False)], [(tid, 0, 0.0)]
    for d, s in enumerate(shifts, 1):
        parts.append(flagged(targets, tid + d * DECOY_STRIDE, True))
        info.append((tid + d * DECOY_STRIDE, d, s * PEPTIDE_DALTON))
    query_info = pa.table(
        {
            "target_id": pa.array(np.concatenate([i[0] for i in info]), pa.int64()),
            "decoy": pa.array(np.concatenate([np.full(n, i[1], np.int8) for i in info])),
            "shift_da": pa.array(np.concatenate([np.full(n, i[2]) for i in info])),
        }
    )
    return pa.concat_tables(parts), query_info


def shift_plan(plan, shift_da: np.ndarray):
    """The plan with each query's MS1 channels and precursor m/z moved by its shift / charge.

    Prototype surgery on a compiled plan (ledger: mass-shifted decoy channels, a candidate for
    ``compile_queries``): the isotope channels are built from each sequence's envelope, so a decoy
    shares its query's shares and spacing exactly and only its position moves."""
    ch = plan.isotopes
    z = plan.precursor_charge.astype(np.float64)
    if np.any(z[shift_da != 0] <= 0):
        raise ValueError("a decoy query has no charge")
    dmz = np.where(shift_da != 0, shift_da / np.where(z > 0, z, 1.0), 0.0)
    per_channel = np.repeat(dmz, ch.counts())
    return dataclasses.replace(
        plan,
        isotopes=dataclasses.replace(ch, mz=ch.mz + per_channel),
        precursor_mz=plan.precursor_mz + dmz,
    )


def check_decoys(plan, n_real: int, shifts: tuple[int, ...]) -> None:
    """Each decoy's channels are its query's, moved by shift / z (fails loudly otherwise)."""
    ch = plan.isotopes
    base = slice(ch.offsets[0], ch.offsets[n_real])
    for d, s in enumerate(shifts, 1):
        lo, hi = ch.offsets[d * n_real], ch.offsets[(d + 1) * n_real]
        if hi - lo != base.stop - base.start:
            raise AssertionError(
                f"decoy set {d} has {hi - lo} channels, its queries {base.stop - base.start}"
            )
        z = np.repeat(plan.precursor_charge[:n_real].astype(float), ch.counts()[:n_real])
        moved = ch.mz[lo:hi] - ch.mz[base] - s * PEPTIDE_DALTON / z
        same = np.array_equal(ch.isotope[lo:hi], ch.isotope[base]) and np.allclose(
            ch.abundance[lo:hi], ch.abundance[base], equal_nan=True
        )
        if not same or np.max(np.abs(moved)) > 1e-9:
            raise AssertionError(f"decoy set {d} channels are not its queries' shifted by {s}")


def load_dense(out: Path, stem: str) -> dict:
    """A run's zero-default tensors ``[query, MS1 scan, channel]``, channels M−1..M+3.

    ``intensity`` (0 where nothing matched) and ``err_ppm`` (NaN where nothing matched);
    ``acquired`` is True where the channel's m/z lies in the scan's window, so a 0 there is a
    measured absence and elsewhere no measurement. Also ``targets`` and ``scans`` (pyarrow
    tables in tensor order), ``channel_mz`` and ``abundance`` ``[query, channel]``."""
    out = Path(out)
    targets = pq.read_table(out / "targets" / f"{stem}.parquet")
    scans = pq.read_table(out / "scans" / f"{stem}.parquet").sort_by("scan")
    chans = pq.read_table(out / "channels" / f"{stem}.parquet")
    cells = pq.read_table(out / "cells" / f"{stem}.parquet")
    tid = targets.column("target_id").to_numpy()
    tix = {int(t): i for i, t in enumerate(tid)}
    scan = scans.column("scan").to_numpy()
    n_t, n_s, n_c = tid.size, scan.size, len(ISOTOPES)
    channel_mz = np.full((n_t, n_c), np.nan)
    abundance = np.full((n_t, n_c), np.nan, np.float32)
    ct = np.array([tix[int(t)] for t in chans.column("target_id").to_numpy()])
    ci = np.searchsorted(np.array(ISOTOPES), chans.column("isotope").to_numpy())
    channel_mz[ct, ci] = chans.column("mz").to_numpy()
    abundance[ct, ci] = chans.column("abundance").to_numpy(zero_copy_only=False)
    intensity = np.zeros((n_t, n_s, n_c), np.float32)
    err = np.full((n_t, n_s, n_c), np.nan, np.float32)
    rt_i = np.array([tix[int(t)] for t in cells.column("target_id").to_numpy()], dtype=np.int64)
    rs_i = np.searchsorted(scan, cells.column("scan").to_numpy())
    for c, nm in enumerate(ISO_NAMES):
        intensity[rt_i, rs_i, c] = cells.column(f"i_{nm}").to_numpy()
        err[rt_i, rs_i, c] = cells.column(f"e_{nm}").to_numpy()
    lo = scans.column("scan_window_lower").to_numpy()[None, :, None]
    hi = scans.column("scan_window_upper").to_numpy()[None, :, None]
    acquired = (channel_mz[:, None, :] >= lo) & (channel_mz[:, None, :] <= hi)
    return {"targets": targets, "scans": scans, "intensity": intensity, "err_ppm": err,
            "acquired": acquired, "channel_mz": channel_mz, "abundance": abundance}  # fmt: skip


def first_by(table: pa.Table, keys: list[str], values: list[str]) -> pa.Table:
    """One row per key: each value's first (batches repeat scans and channels; the values agree).
    Named, not positional: pyarrow puts the aggregates before the keys."""
    g = table.group_by(keys, use_threads=False).aggregate([(v, "first") for v in values])
    return pa.table(
        {**{k: g.column(k) for k in keys}, **{v: g.column(f"{v}_first") for v in values}}
    )


def write_atomic(table: pa.Table, path: Path, **kw) -> None:
    tmp = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    pq.write_table(table, tmp, **kw)
    os.replace(tmp, path)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--data-root", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--space-cache", type=Path, default=None)
    ap.add_argument("--datasets", nargs="*", default=None)
    ap.add_argument("--stems", nargs="*", default=None, help="these runs only")
    ap.add_argument("--limit", type=int, default=None, help="first N runs of the shard (smoke)")
    ap.add_argument("--shard", type=int, default=0)
    ap.add_argument("--n-shards", type=int, default=1)
    ap.add_argument("--layout", default="precursor_major")
    ap.add_argument("--workers", type=int, default=16)
    ap.add_argument("--tol-ppm", type=float, default=20.0)
    ap.add_argument("--decoy-shifts", type=int, nargs="*", default=list(DEFAULT_SHIFTS),
                    help="decoy shifts, in units of 1.000495 Da (neutral mass)")  # fmt: skip
    ap.add_argument("--psm-max-pep", type=float, default=0.05)
    ap.add_argument("--skip-existing", action="store_true")
    args = ap.parse_args()
    shifts = tuple(args.decoy_shifts)
    if any(abs(s) < 5 or abs(s) in (8, 10, 16, 17, 18, 22, 28, 38, 42, 57) for s in shifts):
        raise SystemExit(f"a decoy shift in {shifts} meets the envelope, a label or an adduct")

    from constellation.massspec.sweep import ChannelSettings, compile_queries
    from constellation.massspec.sweep.engine import SweepSettings, sweep
    from constellation.massspec.sweep.rules import rule_named

    for sub in ("cells", "channels", "targets", "scans", "psms"):
        (args.out / sub).mkdir(parents=True, exist_ok=True)
    report_path = args.out / f"step1_sweep.{args.shard}.json"
    report: dict = {"provenance": bundles.constellation_provenance(),
                    "args": {k: str(v) for k, v in vars(args).items()}, "runs": {}}  # fmt: skip
    if args.skip_existing and report_path.exists():
        report["runs"] = json.loads(report_path.read_text()).get("runs", {})

    def save():
        report_path.write_text(json.dumps(report, indent=1, default=str))

    space = (
        pq.read_table(args.space_cache)
        if args.space_cache and args.space_cache.exists()
        else ss.build_search_space()
    )
    index = pools.PoolIndex.from_references(space)
    std = standards_table(space, index)
    write_atomic(std, args.out / "standards.parquet")
    std_ids = std.column("sequence_id").to_numpy()
    std_residues = pa.array(sorted(set(std.column("residues").to_pylist())))

    runs = sorted(
        pools.run_table(args.data_root).to_pylist(), key=lambda r: (r["dataset"], r["stem"])
    )
    if args.stems:
        runs = [r for r in runs if r["stem"] in set(args.stems)]
    if args.datasets:
        runs = [r for r in runs if r["dataset"] in set(args.datasets)]
    runs = runs[args.shard :: args.n_shards][: args.limit]
    report["shard"] = {"index": args.shard, "of": args.n_shards, "runs": len(runs)}
    save()

    channels = ChannelSettings(isotope_offsets=ISOTOPES)
    settings = SweepSettings(tolerances={1: (args.tol_ppm, "ppm")}, rule=rule_named("nearest"))
    scratch = Path(os.environ.get("TMPDIR", tempfile.gettempdir()))
    for k, r in enumerate(runs, 1):
        stem = r["stem"]
        if args.skip_existing and (args.out / "scans" / f"{stem}.parquet").exists():
            continue
        t0 = time.monotonic()
        try:
            bundle = bundles.require_run_bundle(args.data_root, r["dataset"], stem)
        except Exception as exc:  # a run with no current bundle (the known corrupt source)
            bundle, err = None, repr(exc)
        else:
            err = "no current bundle"
        if bundle is None:
            report["runs"][stem] = {"error": err}
            save()
            continue
        sm = bundles.read_scan_metadata(
            bundle, columns=["scan", "level", "rt", "scan_window_lower", "scan_window_upper"]
        )
        ms1 = sm.filter(pc.equal(sm.column("level"), 1)).drop_columns(["level"])
        targets = ss.targets_for_run(space, mz_range=ss.ms1_mz_range(sm), subset=std_ids)
        n_real = targets.num_rows
        queries, qinfo = with_decoys(targets, shifts)
        plan = compile_queries(queries, levels=[1], channels=channels, acquired_ranges=None)
        plan = shift_plan(plan, qinfo.column("shift_da").to_numpy())
        check_decoys(plan, n_real, shifts)
        spill = Path(tempfile.mkdtemp(prefix="s1spill-", dir=scratch))
        try:
            res = sweep(bundle, plan, settings, reducers=[DenseIsotopeCells()], workers=args.workers,
                        layout=args.layout, spill_dir=spill, work_dir=spill)  # fmt: skip
            cells = res.table("isotope_cells").sort_by(
                [("target_id", "ascending"), ("scan", "ascending")]
            )
            stats = first_by(res.table("scan_stats"), ["scan"], ["iit_ms", "tic", "floor"])
            chans = first_by(
                res.table("query_channels"), ["target_id", "isotope"], ["mz", "abundance"]
            )
        finally:
            shutil.rmtree(spill, ignore_errors=True)
        stats = stats.set_column(
            0, "scan", stats.column("scan").cast(ms1.schema.field("scan").type)
        )
        scans = ms1.join(stats, "scan", join_type="left outer").sort_by("scan")
        tinfo = queries.select(["target_id", "peptide_id", "precursor_charge", "modified_sequence"])
        tinfo = tinfo.join(qinfo, "target_id").sort_by("target_id")
        n_ms1 = ms1.num_rows
        write_atomic(cells, args.out / "cells" / f"{stem}.parquet", compression="zstd")
        write_atomic(chans.sort_by([("target_id", "ascending"), ("isotope", "ascending")]),
                     args.out / "channels" / f"{stem}.parquet")  # fmt: skip
        write_atomic(tinfo, args.out / "targets" / f"{stem}.parquet")
        t_sweep = time.monotonic() - t0
        # truth, saved for the analysis only
        n_psm = None
        zpath = pools.search_zip_for_stem(args.data_root, r["dataset"], stem)
        if zpath is not None:
            with tempfile.TemporaryDirectory(prefix="s1psm-", dir=scratch) as tmp:
                psms = unmodified_only(
                    gate_psms(load_psms(zpath, extract_dir=tmp), max_pep=args.psm_max_pep)
                )
            psms = psms.filter(pc.and_(pc.equal(pc.utf8_lower(psms.column("raw_file")), stem.lower()),
                                       pc.is_in(psms.column("sequence"), value_set=std_residues)))  # fmt: skip
            psms = psms.select(PSM_COLUMNS)
            n_psm = psms.num_rows
            write_atomic(psms, args.out / "psms" / f"{stem}.parquet")
        # the scan table last: its presence marks the run complete (--skip-existing)
        write_atomic(scans, args.out / "scans" / f"{stem}.parquet")
        dec = pc.greater_equal(cells.column("target_id"), DECOY_STRIDE)
        report["runs"][stem] = {
            "dataset": r["dataset"],
            "injection": r["injection"],
            "queries": queries.num_rows,
            "real_queries": n_real,
            "ms1_scans": n_ms1,
            "scans_without_stats": int(pc.sum(pc.is_null(scans.column("iit_ms"))).as_py() or 0),
            "rows": cells.num_rows,
            "decoy_rows": int(pc.sum(dec).as_py() or 0),
            "cells_mb": round((args.out / "cells" / f"{stem}.parquet").stat().st_size / 1e6, 2),
            "standard_psms": n_psm,
            "sweep_s": round(t_sweep, 1),
            "wall_s": round(time.monotonic() - t0, 1),
        }
        print(f"[{k}/{len(runs)}] {stem}", json.dumps(report["runs"][stem]), flush=True)
        save()
    save()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
