#!/usr/bin/env python
"""Step-0 pilot, analysis half: does the MS1 screen's rank-1 region find each standard?

Reads ``step0_standards_sweep.py``'s output. Per run, the P2 features and regions
(``p2_analyze.row_features`` / ``regions``) are computed for three rule sets, the regions of each
(standard, charge) are ranked by the screen score, and the result is compared with the run's best
unmodified MaxQuant PSM (PEP ≤ ``--max-pep``). A region "holds the PSM" when the PSM RT is inside
it ±``--hit-s``.

==============  ==================================================================================
rule set        per-scan gates (gap 2 MS1 scans, ≥ 3 qualifying scans)
==============  ==================================================================================
r1              KL ≤ 0.1, |ppm| ≤ 10 (round 1)
r2              KL ≤ 0.1, |ppm| ≤ 5, M−1 ratio ≤ 0.3, valley split (round 2, recommended)
inclusive       |ppm| ≤ 20 only, no isotope-shape or M−1 gate
==============  ==================================================================================

ppm errors are corrected by the run's PROCAL median offset, computed from the MS1 rows alone.
Per standard (all its charges pooled, ranked by score):

- **rank 1**: does the top region hold the PSM; and does any of the top 5, or any region at all;
- **mode across runs** (a statistic, not a filter): per (dataset, instrument), the mode of the
  other runs' rank-1 apexes; the pick is the run's top-5 region nearest that mode;
- **elution order** (a statistic, not a filter), per standard set (PROCAL, other JPT-RT, JPT-QC,
  Pierce): the reference is PROCAL's published 60-min RT, or for the other sets the median PSM RT
  of the same dataset's other runs. Anchors are the largest set of the run's other rank-1 apexes that
  rise with the reference (outliers drop out); interpolating them predicts each standard's RT. Reported: Spearman ρ of rank-1 apex vs reference, how
  often a large residual flags a wrong rank 1, and the hit rate of the top-5 region nearest the
  prediction.

Also reported: rank 1 by total flux instead of the screen score (a standard should be the brightest
thing on its channels). ``mode_pick`` and ``order_pick`` are blank where they could not be computed;
``n_mode`` and ``n_order`` count where they were.

Pilot analysis (edge code; pandas allowed). Writes ``regions.parquet`` (every region), ``per_ion.parquet``, ``per_standard.parquet``,
``detection.parquet`` and ``step0_analysis.json`` and prints the summary tables.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import _common  # noqa: E402,F401

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import pyarrow.parquet as pq  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from p2_analyze import regions, row_features  # noqa: E402

INF = float("inf")
RULES = {
    "r1": dict(kl_max=0.1, e_max=10.0, m1_max=INF, split=False, gap=2, m_min=3),
    "r2": dict(kl_max=0.1, e_max=5.0, m1_max=0.3, split=True, gap=2, m_min=3),
    "inclusive": dict(kl_max=INF, e_max=20.0, m1_max=INF, split=False, gap=2, m_min=3),
}
TOP_K = 5


def contains(left, right, t, pad):
    return (left - pad <= t) & (t <= right + pad)


def run_regions(
    out: Path, stem: str, targets: pd.DataFrame, procal_ids: set
) -> dict[str, pd.DataFrame]:
    rows = pq.read_table(out / "rows" / f"{stem}.parquet").to_pandas()
    chans = pq.read_table(out / "channels" / f"{stem}.parquet").to_pandas()
    scans = pq.read_table(out / "scans" / f"{stem}.parquet").to_pandas().sort_values("scan")
    ordinal = {int(s): k for k, s in enumerate(scans["scan"])}
    charge = targets.set_index("target_id")["precursor_charge"]
    sid_of = targets.set_index("target_id")["peptide_id"]
    rows["sid"] = rows["target_id"].map(sid_of)
    pro = rows[rows["sid"].isin(procal_ids) & (rows["n_iso"] == 3)]
    offset = float(np.nanmedian(pro["e_0"])) if len(pro) else 0.0
    feat = row_features(rows, chans, charge, offset)
    out_regions = {"_offset": offset}
    for key, s in RULES.items():
        reg = regions(feat, ordinal, s["kl_max"], s["e_max"], s["gap"], s["m1_max"], s["split"])
        if len(reg):
            reg = reg[reg["n_qual"] >= s["m_min"]].copy()
            reg["sid"] = reg["target_id"].map(sid_of).astype(int)
            reg["z"] = reg["target_id"].map(charge).astype(int)
        out_regions[key] = reg
    return out_regions


def best_psm_rt(psms: pd.DataFrame, max_pep: float) -> pd.DataFrame:
    if psms.empty:
        return pd.DataFrame(columns=["psm_rt", "n_psm", "psm_rt_median"], dtype=float)
    p = psms[psms["pep"] <= max_pep].sort_values(["pep", "score"], ascending=[True, False])
    g = p.groupby("sequence")
    return pd.DataFrame({"psm_rt": g["retention_time_s"].first(), "n_psm": g.size(),
                         "psm_rt_median": g["retention_time_s"].median()})  # fmt: skip


def kde_mode(x: np.ndarray, bw: float) -> float:
    grid = np.arange(x.min() - 3 * bw, x.max() + 3 * bw + 1, 2.0)
    dens = np.exp(-0.5 * ((grid[:, None] - x[None, :]) / bw) ** 2).sum(1)
    return float(grid[int(np.argmax(dens))])


def order_anchors(x: np.ndarray, y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """The largest subset whose y rises with x (longest non-decreasing subsequence of y in x
    order), as (x, y) anchors. Points out of order with most others, such as a wrong rank 1, are
    left out instead of bending the fit (plain isotonic regression pools them in)."""
    o = np.argsort(x, kind="stable")
    xs, ys = x[o], y[o]
    n = xs.size
    best, prev = np.ones(n, int), np.full(n, -1)
    for i in range(n):
        for j in range(i):
            if ys[j] <= ys[i] and best[j] + 1 > best[i]:
                best[i], prev[i] = best[j] + 1, j
    keep, i = [], int(np.argmax(best))
    while i >= 0:
        keep.append(i)
        i = prev[i]
    keep = keep[::-1]
    return xs[keep], ys[keep]


def pick_nearest(cands: pd.DataFrame, t: float, max_s: float) -> pd.Series | None:
    """The candidate holding ``t``, else the one with the nearest apex within ``max_s``."""
    if cands.empty or not np.isfinite(t):
        return None
    inside = cands[contains(cands["rt_left"], cands["rt_right"], t, 0.0)]
    if len(inside):
        return inside.iloc[0]
    d = (cands["apex_rt"] - t).abs()
    return cands.loc[d.idxmin()] if d.min() <= max_s else None


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--out", required=True, type=Path, help="step0_standards_sweep.py --out")
    ap.add_argument("--max-pep", type=float, default=0.01)
    ap.add_argument(
        "--hit-s", type=float, default=30.0, help="a region holds the PSM within ± this"
    )
    ap.add_argument("--mode-bw-s", type=float, default=20.0)
    ap.add_argument("--mode-min-runs", type=int, default=5)
    ap.add_argument("--pick-max-s", type=float, default=90.0)
    ap.add_argument(
        "--flag-s", type=float, default=90.0, help="order-fit residual that flags a rank 1"
    )
    args = ap.parse_args()
    out = args.out

    std = pq.read_table(out / "standards.parquet").to_pandas().set_index("sequence_id")
    targets = pq.read_table(out / "targets.parquet").to_pandas()
    sample = pq.read_table(out / "sample.parquet").to_pandas().set_index("stem")
    procal_ids = set(std.index[std["set"] == "PROCAL"])
    stems = [s for s in sample.index if (out / "rows" / f"{s}.parquet").exists()]
    print(f"{len(stems)} runs with rows", flush=True)

    ion_rows, cand_rows, det_rows, flux_rows, all_regions, offsets = [], [], [], [], [], {}
    truth: dict[str, pd.DataFrame] = {}
    for n, stem in enumerate(stems, 1):
        meta = sample.loc[stem]
        regs = run_regions(out, stem, targets, procal_ids)
        offsets[stem] = regs.pop("_offset")
        pp = out / "psms" / f"{stem}.parquet"
        bt = best_psm_rt(
            pq.read_table(pp).to_pandas() if pp.exists() else pd.DataFrame(), args.max_pep
        )
        truth[stem] = bt
        for sid, s in std.iterrows():
            t = bt.loc[s["residues"]] if s["residues"] in bt.index else None
            det_rows.append({"stem": stem, "dataset": meta["dataset"], "injection": meta["injection"],
                             "sid": sid, "set": s["set"], "proforma": s["proforma"], "has_psm": t is not None,
                             "has_search": pp.exists()})  # fmt: skip
        for key, reg in regs.items():
            if reg is None or len(reg) == 0:
                continue
            reg = reg.sort_values(["sid", "score"], ascending=[True, False]).copy()
            reg["rank_std"] = reg.groupby("sid").cumcount() + 1
            reg["rank_ion"] = (
                reg.groupby("target_id")["score"].rank(ascending=False, method="first").astype(int)
            )
            reg["psm_rt"] = reg["sid"].map(
                lambda i: bt["psm_rt"].get(std.at[i, "residues"], np.nan)
            )
            reg["holds"] = contains(reg["rt_left"], reg["rt_right"], reg["psm_rt"], args.hit_s)
            for c in ("stem", "dataset", "injection", "instrument_serial"):
                reg[c] = stem if c == "stem" else meta[c]
            reg["rule"] = key
            all_regions.append(reg)
            top_flux = reg.loc[reg.groupby("sid")["flux_sum"].idxmax()]
            flux_rows.append(pd.DataFrame({"stem": stem, "rule": key, "sid": top_flux["sid"].to_numpy(),
                                           "flux1_holds": top_flux["holds"].to_numpy(),
                                           "flux1_apex": top_flux["apex_rt"].to_numpy()}))  # fmt: skip
            cand_rows.append(
                reg[reg["rank_std"] <= TOP_K][
                    [
                        "stem",
                        "dataset",
                        "injection",
                        "instrument_serial",
                        "rule",
                        "sid",
                        "z",
                        "rank_std",
                        "rt_left",
                        "rt_right",
                        "apex_rt",
                        "score",
                        "n_qual",
                        "median_e",
                        "median_kl",
                        "psm_rt",
                        "holds",
                    ]
                ]
            )
            for tid, g in reg.groupby("target_id"):
                r1 = g.iloc[0]
                held = g[g["holds"]]
                ion_rows.append({"stem": stem, "dataset": meta["dataset"], "injection": meta["injection"],
                                 "rule": key, "sid": int(r1["sid"]), "z": int(r1["z"]), "n_regions": len(g),
                                 "psm_rt": r1["psm_rt"], "r1_apex": r1["apex_rt"], "r1_holds": bool(r1["holds"]),
                                 "true_rank": int(held["rank_ion"].min()) if len(held) else np.nan})  # fmt: skip
        if n % 10 == 0:
            print(f"  {n}/{len(stems)} runs", flush=True)

    det = pd.DataFrame(det_rows)
    ion = pd.DataFrame(ion_rows)
    cand = pd.concat(cand_rows, ignore_index=True)
    cand["set"] = cand["sid"].map(std["set"])
    cand["proforma"] = cand["sid"].map(std["proforma"])
    flux1 = pd.concat(flux_rows, ignore_index=True)
    pd.concat(all_regions, ignore_index=True).to_parquet(out / "regions.parquet")

    # per (run, standard, rule): the rank-1 region over all charges, and whether any region holds the PSM
    rules = list(RULES)
    cand_of = {k: g.sort_values("rank_std") for k, g in cand.groupby(["rule", "stem", "sid"])}
    no_cand = cand.iloc[0:0]
    full = []
    for key in rules:
        d = det.copy()
        d["rule"] = key
        r1 = cand[(cand["rule"] == key) & (cand["rank_std"] == 1)]
        d = d.merge(
            r1[["stem", "sid", "z", "apex_rt", "rt_left", "rt_right", "holds"]],
            on=["stem", "sid"],
            how="left",
        )
        top = (
            cand[(cand["rule"] == key)].groupby(["stem", "sid"])["holds"].any().rename("top5_holds")
        )
        d = d.merge(top, left_on=["stem", "sid"], right_index=True, how="left")
        anyr = (
            ion[ion["rule"] == key]
            .groupby(["stem", "sid"])["true_rank"]
            .min()
            .rename("best_true_rank_ion")
        )
        d = d.merge(anyr, left_on=["stem", "sid"], right_index=True, how="left")
        d = d.merge(
            flux1[flux1["rule"] == key].drop(columns="rule"), on=["stem", "sid"], how="left"
        )
        d = d.rename(columns={"holds": "r1_holds"})
        d["detected"] = d["apex_rt"].notna()
        d["psm_rt"] = [truth[s]["psm_rt"].get(std.at[i, "residues"], np.nan) if len(truth[s]) else np.nan
                       for s, i in zip(d["stem"], d["sid"], strict=True)]  # fmt: skip
        d["instrument_serial"] = d["stem"].map(sample["instrument_serial"])
        full.append(d)
    per = pd.concat(full, ignore_index=True)
    for c in ("r1_holds", "top5_holds", "flux1_holds"):
        per[c] = per[c].fillna(False).astype(bool)

    # mode across runs (leave the run out), per (rule, standard, dataset, instrument)
    per["mode_rt"] = np.nan
    per["mode_holds"] = np.nan  # NaN: not computed (too few runs in the group)
    per["mode_agree"] = np.nan
    for (key, sid, ds, inst), g in per[per["detected"]].groupby(
        ["rule", "sid", "dataset", "instrument_serial"]
    ):
        if len(g) < args.mode_min_runs:
            continue
        apex = g["apex_rt"].to_numpy()
        allmode = kde_mode(apex, args.mode_bw_s)
        for i, idx in enumerate(g.index):
            m = kde_mode(np.delete(apex, i), args.mode_bw_s)
            per.at[idx, "mode_rt"] = m
            per.at[idx, "mode_agree"] = float(abs(apex[i] - allmode) <= 60)
            c = cand_of.get((key, per.at[idx, "stem"], sid), no_cand)
            pick = pick_nearest(c, m, args.pick_max_s)
            per.at[idx, "mode_holds"] = float(bool(pick["holds"])) if pick is not None else 0.0

    # elution order per (rule, run, standard set)
    per["ref_rt"] = np.nan
    per["ref_source"] = None
    per["order_resid"] = np.nan
    per["order_holds"] = np.nan  # NaN: not computed (too few anchors)
    psm_by_ds = per[per["rule"] == rules[0]][["stem", "dataset", "sid", "psm_rt"]]
    for (key, stem), g in per.groupby(["rule", "stem"]):
        ds = sample.at[stem, "dataset"]
        others = psm_by_ds[(psm_by_ds["dataset"] == ds) & (psm_by_ds["stem"] != stem)]
        med_psm = others.groupby("sid")["psm_rt"].agg(["median", "count"])
        scr = (
            per[(per["rule"] == key) & (per["dataset"] == ds) & (per["stem"] != stem)]
            .groupby("sid")["apex_rt"]
            .median()
        )
        for sid_, idx in zip(g["sid"], g.index, strict=True):
            ref = std.at[sid_, "ref_rt_min"]
            if pd.notna(ref):
                per.at[idx, "ref_rt"], per.at[idx, "ref_source"] = ref * 60, "published"
            elif sid_ in med_psm.index and med_psm.at[sid_, "count"] >= 3:
                per.at[idx, "ref_rt"], per.at[idx, "ref_source"] = (
                    med_psm.at[sid_, "median"],
                    "psm, other runs",
                )
            elif sid_ in scr.index and pd.notna(scr.get(sid_)):
                per.at[idx, "ref_rt"], per.at[idx, "ref_source"] = scr[sid_], "screen, other runs"
        g = per.loc[g.index]
        for _set, gs in g[g["detected"] & g["ref_rt"].notna()].groupby("set"):
            if len(gs) < 5:
                continue
            x, y = gs["ref_rt"].to_numpy(float), gs["apex_rt"].to_numpy(float)
            for i, idx in enumerate(gs.index):
                xs, fy = order_anchors(np.delete(x, i), np.delete(y, i))
                pred = float(np.interp(x[i], xs, fy))
                per.at[idx, "order_resid"] = y[i] - pred
                c = cand_of.get((key, stem, gs.at[idx, "sid"]), no_cand)
                pick = pick_nearest(c, pred, args.pick_max_s)
                per.at[idx, "order_holds"] = float(bool(pick["holds"])) if pick is not None else 0.0

    per.to_parquet(out / "per_standard.parquet")
    ion.to_parquet(out / "per_ion.parquet")
    det.to_parquet(out / "detection.parquet")

    # ---- summaries ----
    report: dict = {"runs": len(stems), "offset_ppm": {"median": float(np.median(list(offsets.values()))),
                    "min": float(min(offsets.values())), "max": float(max(offsets.values()))}}  # fmt: skip
    ev = per[per["psm_rt"].notna()]

    def summarise(df, by):
        g = df.groupby(by)
        return pd.DataFrame({
            "n": g.size(),
            "detected": g["detected"].mean().round(3),
            "rank1": g["r1_holds"].mean().round(3),
            "top5": g["top5_holds"].mean().round(3),
            "any_region": g["best_true_rank_ion"].apply(lambda s: s.notna().mean()).round(3),
            "flux_rank1": g["flux1_holds"].mean().round(3),
            "mode_pick": g["mode_holds"].mean().round(3),
            "n_mode": g["mode_holds"].count(),
            "order_pick": g["order_holds"].mean().round(3),
            "n_order": g["order_holds"].count(),
            "med_abs_apex_err_s": g.apply(lambda x: (x["apex_rt"] - x["psm_rt"])[x["r1_holds"]].abs().median()).round(1),
        })  # fmt: skip

    tables = {
        "by_rule_set": summarise(ev, ["rule", "set"]),
        "by_rule_dataset": summarise(ev, ["rule", "dataset"]),
        "by_rule_injection": summarise(ev, ["rule", "injection"]),
    }
    # how often the standards are seen at all (no truth needed), and how often MaxQuant saw them
    seen = per.groupby(["rule", "set", "dataset"]).agg(n=("detected", "size"), detected=("detected", "mean"),
                                                       has_psm=("has_psm", "mean")).round(3)  # fmt: skip
    tables["seen_by_set_dataset"] = seen
    per_std_seen = (per[per["rule"] == "inclusive"].groupby(["set", "proforma", "dataset"])
                    .agg(detected=("detected", "mean"), has_psm=("has_psm", "mean")).round(2)
                    .unstack("dataset"))  # fmt: skip
    tables["inclusive_seen_per_standard"] = per_std_seen
    # order: Spearman of rank-1 apex (and of the PSM RT, as a ceiling) against the reference
    sp = []
    for (key, stem, st), g in per[per["ref_rt"].notna()].groupby(["rule", "stem", "set"]):
        a = g[g["detected"]]
        b = g[g["psm_rt"].notna()]
        sp.append({"rule": key, "set": st, "dataset": sample.at[stem, "dataset"],
                   "rho_rank1": a["apex_rt"].corr(a["ref_rt"], method="spearman") if len(a) >= 5 else np.nan,
                   "rho_psm": b["psm_rt"].corr(b["ref_rt"], method="spearman") if len(b) >= 5 else np.nan})  # fmt: skip
    sp = pd.DataFrame(sp)
    tables["spearman_median"] = (
        sp.groupby(["rule", "set", "dataset"])[["rho_rank1", "rho_psm"]].median().round(3)
    )
    # does a large order-fit residual flag a wrong rank 1?
    fl = ev[ev["order_resid"].notna()].copy()
    fl["flag"] = fl["order_resid"].abs() > args.flag_s
    tables["order_flag"] = fl.groupby(["rule", "set"]).apply(lambda g: pd.Series({
        "n": len(g), "rank1_wrong": int((~g["r1_holds"]).sum()),
        "flag_if_wrong": g.loc[~g["r1_holds"], "flag"].mean(), "flag_if_right": g.loc[g["r1_holds"], "flag"].mean()})).round(3)  # fmt: skip
    tables["mode_agreement"] = (
        per[per["mode_agree"].notna()]
        .groupby(["rule", "set", "dataset"])["mode_agree"]
        .mean()
        .round(3)
    )

    pd.set_option("display.width", 200)
    pd.set_option("display.max_rows", 500)
    for name, t in tables.items():
        print(f"\n== {name} ==\n{t.to_string()}", flush=True)
        report[name] = json.loads(t.reset_index().to_json(orient="records"))
    report["args"] = {k: str(v) for k, v in vars(args).items()}
    (out / "step0_analysis.json").write_text(json.dumps(report, indent=1, default=str))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
