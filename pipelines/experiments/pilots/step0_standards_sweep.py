#!/usr/bin/env python
"""Step-0 pilot, sweep half: an MS1-only search for the standards in a stratified sample of runs.

Question: can the spiked standards (PROCAL, the other JPT-RT and JPT-QC peptides, and the heavy
Pierce RT peptides) be found from MS1 alone, well enough to calibrate each run's m/z and RT before
anything else is searched? The analysis half (``step0_standards_analyze.py``) asks how often the
screen's rank-1 region holds the MaxQuant PSM, whether a mode across runs or the standards' known
elution order would pick better, and how often each standard is seen at all.

Runs: per (dataset, instrument, injection type), ``--per-group`` runs spread evenly over the
instrument's acquisition order, or ``--stems``. Queries: the 96 standard sequences at z = 1..6
inside each run's MS1 range, every isotope M−1..M+3 at ``--tol-ppm``, rule ``nearest``, whole
gradient, precursor-major. MaxQuant PSMs are read only to be saved as truth; the search itself
does not use them.

Outputs under ``--out``:

- ``rows/<stem>.parquet``: per (query, MS1 scan) with ≥ 2 of M0..M+2 matched, raw isotope
  intensities and ppm errors (the P2 pilot reducer, ``_pilot_reducers.IsotopeScanRows``);
- ``channels/<stem>.parquet``: each query's channel m/z and theoretical isotope shares;
- ``scans/<stem>.parquet``: every MS1 scan (scan, rt), so region gaps count acquired scans;
- ``psms/<stem>.parquet``: the run's unmodified MaxQuant PSMs of the standards (PEP ≤ 0.05);
- ``standards.parquet``, ``targets.parquet``, ``sample.parquet`` and ``step0_sweep.json``.

Pilot driver (edge code). The reducer is the P2 prototype; no scoring happens here.
"""

from __future__ import annotations

import argparse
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
from protostar.peptides.procal import load_procal  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _pilot_reducers import ISOTOPES, IsotopeScanRows  # noqa: E402

PSM_COLUMNS = [
    "sequence",
    "modified_sequence",
    "charge",
    "retention_time_s",
    "pep",
    "score",
    "mode",
]


def standards_table(space: pa.Table, index: pools.PoolIndex) -> pa.Table:
    """The standards with their set (PROCAL first; a JPT-RT peptide that is PROCAL counts as
    PROCAL) and, for PROCAL, the published 60-minute-gradient RT (min)."""
    proforma = space.column("proforma").to_pylist()
    residues = space.column("residues").to_pylist()
    is_procal = space.column("is_procal").to_numpy(zero_copy_only=False)
    sets: dict[int, str] = {int(i): "PROCAL" for i in np.flatnonzero(is_procal)}
    for qc_type, ids in sorted(index.qc.items()):
        name = "JPT-RT (other)" if qc_type == "JPT-RT" else qc_type
        for i in ids:
            sets.setdefault(int(i), name)
    procal = load_procal().to_pandas()
    rt60 = {
        ss.normalize_sequence(s): float(str(v).split("+")[0])
        for s, v in zip(procal["sequence"], procal["rt_60min_gradient"], strict=True)
    }
    ids = sorted(sets)
    return pa.table(
        {
            "sequence_id": pa.array(ids, pa.int64()),
            "proforma": pa.array([proforma[i] for i in ids]),
            "residues": pa.array([residues[i] for i in ids]),
            "set": pa.array([sets[i] for i in ids]),
            "ref_rt_min": pa.array([rt60.get(proforma[i]) for i in ids], pa.float64()),
        }
    )


def sample_runs(runs: pa.Table, per_group: int, datasets: list[str] | None) -> list[dict]:
    """``per_group`` runs per (dataset, instrument, injection), evenly spaced in acquisition order."""
    rows = [r for r in runs.to_pylist() if datasets is None or r["dataset"] in datasets]
    groups: dict[tuple, list[dict]] = {}
    for r in rows:
        groups.setdefault((r["dataset"], r["instrument_serial"], r["injection"]), []).append(r)
    out = []
    for key in sorted(groups, key=str):
        g = sorted(groups[key], key=lambda r: (r["instrument_rank"] or 0, r["stem"]))
        take = np.unique(np.linspace(0, len(g) - 1, min(per_group, len(g))).round().astype(int))
        out.extend(g[i] for i in take)
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--data-root", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--space-cache", type=Path, default=None)
    ap.add_argument("--per-group", type=int, default=8)
    ap.add_argument("--datasets", nargs="*", default=None)
    ap.add_argument("--stems", nargs="*", default=None, help="these runs instead of a sample")
    ap.add_argument("--layout", default="precursor_major")
    ap.add_argument("--workers", type=int, default=16)
    ap.add_argument("--tol-ppm", type=float, default=20.0)
    ap.add_argument("--psm-max-pep", type=float, default=0.05)
    ap.add_argument("--skip-existing", action="store_true")
    args = ap.parse_args()

    from constellation.massspec.sweep import ChannelSettings, compile_queries
    from constellation.massspec.sweep.engine import SweepSettings, sweep
    from constellation.massspec.sweep.rules import rule_named

    for sub in ("rows", "channels", "scans", "psms"):
        (args.out / sub).mkdir(parents=True, exist_ok=True)
    report: dict = {"provenance": bundles.constellation_provenance(),
                    "args": {k: str(v) for k, v in vars(args).items()}, "runs": {}}  # fmt: skip

    def save():
        (args.out / "step0_sweep.json").write_text(json.dumps(report, indent=1, default=str))

    space = (
        pq.read_table(args.space_cache)
        if args.space_cache and args.space_cache.exists()
        else ss.build_search_space()
    )
    index = pools.PoolIndex.from_references(space)
    std = standards_table(space, index)
    pq.write_table(std, args.out / "standards.parquet")
    std_ids = std.column("sequence_id").to_numpy()
    std_residues = pa.array(sorted(set(std.column("residues").to_pylist())))
    report["standards"] = {s: int(n) for s, n in zip(*np.unique(std.column("set").to_numpy(zero_copy_only=False),
                                                                  return_counts=True), strict=True)}  # fmt: skip

    runs = pools.run_table(args.data_root)
    if args.stems:
        wanted = set(args.stems)
        sample = [r for r in runs.to_pylist() if r["stem"] in wanted]
    else:
        sample = sample_runs(runs, args.per_group, args.datasets)
    keep_cols = ["stem", "dataset", "pool", "injection", "instrument_serial", "instrument_rank"]
    pq.write_table(pa.Table.from_pylist([{k: r[k] for k in keep_cols} for r in sample]),
                   args.out / "sample.parquet")  # fmt: skip
    report["sample"] = {"runs": len(sample)}
    save()

    channels = ChannelSettings(isotope_offsets=ISOTOPES)
    settings = SweepSettings(tolerances={1: (args.tol_ppm, "ppm")}, rule=rule_named("nearest"))
    scratch = Path(os.environ.get("TMPDIR", tempfile.gettempdir()))
    all_targets = []
    for k, r in enumerate(sample, 1):
        stem = r["stem"]
        if args.skip_existing and (args.out / "psms" / f"{stem}.parquet").exists():
            continue
        t0 = time.monotonic()
        bundle = bundles.require_run_bundle(args.data_root, r["dataset"], stem)
        if bundle is None:
            report["runs"][stem] = {"error": "no current bundle"}
            save()
            continue
        sm = bundles.read_scan_metadata(
            bundle, columns=["scan", "level", "rt", "scan_window_lower", "scan_window_upper"]
        )
        ms1 = sm.filter(pc.equal(sm.column("level"), 1)).select(["scan", "rt"])
        pq.write_table(ms1, args.out / "scans" / f"{stem}.parquet")
        targets = ss.targets_for_run(space, mz_range=ss.ms1_mz_range(sm), subset=std_ids)
        all_targets.append(targets.select(["target_id", "peptide_id", "precursor_charge"]))
        plan = compile_queries(targets, levels=[1], channels=channels, acquired_ranges=None)
        spill = Path(tempfile.mkdtemp(prefix="s0spill-", dir=scratch))
        try:
            res = sweep(bundle, plan, settings, reducers=[IsotopeScanRows()], workers=args.workers,
                        layout=args.layout, spill_dir=spill, work_dir=spill)  # fmt: skip
            pq.write_table(res.table("isotope_scans"), args.out / "rows" / f"{stem}.parquet",
                           compression="zstd")  # fmt: skip
            pq.write_table(res.table("query_channels"), args.out / "channels" / f"{stem}.parquet")
        finally:
            shutil.rmtree(spill, ignore_errors=True)
        t_sweep = time.monotonic() - t0
        # truth, saved for the analysis only
        n_psm = None
        zpath = pools.search_zip_for_stem(args.data_root, r["dataset"], stem)
        if zpath is not None:
            with tempfile.TemporaryDirectory(prefix="s0psm-", dir=scratch) as tmp:
                psms = unmodified_only(
                    gate_psms(load_psms(zpath, extract_dir=tmp), max_pep=args.psm_max_pep)
                )
            psms = psms.filter(pc.and_(pc.equal(pc.utf8_lower(psms.column("raw_file")), stem.lower()),
                                       pc.is_in(psms.column("sequence"), value_set=std_residues)))  # fmt: skip
            psms = psms.select(PSM_COLUMNS)
            n_psm = psms.num_rows
            pq.write_table(psms, args.out / "psms" / f"{stem}.parquet")
        report["runs"][stem] = {
            "dataset": r["dataset"],
            "injection": r["injection"],
            "targets": targets.num_rows,
            "rows": pq.read_metadata(args.out / "rows" / f"{stem}.parquet").num_rows,
            "standard_psms": n_psm,
            "sweep_s": round(t_sweep, 1),
            "wall_s": round(time.monotonic() - t0, 1),
        }
        print(f"[{k}/{len(sample)}] {stem}", json.dumps(report["runs"][stem]), flush=True)
        save()
    if all_targets:
        tg = (
            pa.concat_tables(all_targets)
            .group_by(["target_id", "peptide_id", "precursor_charge"])
            .aggregate([])
        )
        old = args.out / "targets.parquet"
        if old.exists():
            tg = pa.concat_tables([pq.read_table(old), tg]).group_by(tg.column_names).aggregate([])
        pq.write_table(tg, old)
    save()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
