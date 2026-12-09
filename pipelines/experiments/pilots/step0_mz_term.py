#!/usr/bin/env python
"""Step-0 pilot: the m/z term of a likelihood score for the standards' candidate regions.

The screen score (qualifying scans × exp(−KL) × log flux) leaves m/z out and uses it only as a
bandpass. This prototype scores each candidate region by an m/z log-likelihood ratio instead and
asks how often the top region of each standard holds its MaxQuant PSM (truth only; not used to fit).

**Regions** are proposed inclusively from ``step0_standards_sweep.py``'s per-scan rows: every MS1
scan where ≥ 2 of M0..M+2 matched within the sweep's 20 ppm, merged along the scan order with gaps
of at most ``--gap`` scans, kept with ≥ ``--min-scans`` scans. No isotope-shape, ppm or M−1 gate.

**Calibration**, per run, from PROCAL anchor points: for each PROCAL peptide, its highest-flux
region (charges pooled; no PSM is used), and in it only the core scans (flux ≥ ``--core-frac`` of
the region's maximum). Fitting on all PROCAL rows (``--calib all_procal``) fails: most are chance
matches, π collapses and σ inflates (median A ≈ 20 ppm² in Zolg2017). Each matched isotope of
each anchor scan is one point:

    e ~ π(x) · N(δ_k, σ²(x)) + (1 − π(x)) · U(−W, W),   σ²(x) = A + B · 10^(−x)

where e is the ppm error, k the isotope (M0, M+1, M+2; each its own offset δ_k), x = log10(I · iit)
of that isotope peak (iit in s), W the sweep tolerance, and π(x) a per-decile weight. Fitted by EM
over decile bins of x; (A, B) by non-negative least squares on the binned variances, so σ falls as
counts rise. τ, the spread of true regions' own offsets around δ, comes from PROCAL regions whose
points are confidently true.

**Region score**, for points i with residual r_i = e_i − δ_k(i) and σ_i = σ(x_i):

    true:   μ ~ N(0, τ²);  r_i | μ ~ (1 − ε) N(μ, σ_i²) + ε U(−W, W)   (integrated over μ on a grid)
    chance: r_i ~ U(−W, W)
    llr = log p(r | true) − log p(r | chance)

The latent region offset μ carries the correlation between a peak's points; the ε outlier part
makes one interfered channel cost about log ε instead of vetoing the region. Chance matches are
treated as uniform over the window here; a measured null (mass-shifted decoy channels) would
replace that and needs a new sweep.

Reported, per scorer, the share of (run, standard) pairs with a PSM whose top region (all charges
pooled) holds the PSM RT ±``--hit-s``: the screen score and flux (baselines, on the same regions),
|median ppm| (a heuristic m/z), and the m/z llr. Pilot analysis (edge code; pandas allowed); the
likelihood is prototype scoring code, to be built in Constellation if adopted.
"""

from __future__ import annotations

import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import _common  # noqa: E402,F401

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import pyarrow.parquet as pq  # noqa: E402
from scipy.optimize import nnls  # noqa: E402
from scipy.special import logsumexp  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from p2_analyze import row_features  # noqa: E402

LOG_SQRT_2PI = 0.5 * np.log(2 * np.pi)
N_BINS = 10
SIGMA_FLOOR = 0.2  # ppm


def norm_logpdf(x, mu, sd):
    return -0.5 * ((x - mu) / sd) ** 2 - np.log(sd) - LOG_SQRT_2PI


def segment(rows: pd.DataFrame, ordinal: dict, gap: int, min_scans: int) -> pd.DataFrame:
    """Assign each row a region id (−1: in a region with fewer than ``min_scans`` scans)."""
    rows = rows.copy()
    rows["ord"] = rows["scan"].map(ordinal)
    rows = rows.dropna(subset=["ord"]).sort_values(["target_id", "ord"])
    rows["ord"] = rows["ord"].astype(int)
    new = (rows["target_id"] != rows["target_id"].shift()) | (
        rows["ord"] - rows["ord"].shift() > gap + 1
    )
    rows["region"] = np.cumsum(new.to_numpy()) - 1
    size = rows.groupby("region")["scan"].transform("size")
    rows.loc[size < min_scans, "region"] = -1
    return rows


def points(rows: pd.DataFrame) -> pd.DataFrame:
    """One row per matched isotope peak (M0..M+2) of each scan."""
    parts = []
    for k in (0, 1, 2):
        i = rows[f"i_{k}"].to_numpy(float)
        e = rows[f"e_{k}"].to_numpy(float)
        m = (i > 0) & np.isfinite(e)
        parts.append(
            pd.DataFrame(
                {
                    "region": rows["region"].to_numpy()[m],
                    "target_id": rows["target_id"].to_numpy()[m],
                    "scan": rows["scan"].to_numpy()[m],
                    "k": k,
                    "e": e[m],
                    "x": np.log10(i[m] * rows["iit_ms"].to_numpy(float)[m] / 1000.0),
                }
            )
        )
    return pd.concat(parts, ignore_index=True)


def fit_calibration(
    e: np.ndarray, k: np.ndarray, x: np.ndarray, W: float, iters: int = 200
) -> dict:
    """EM for e ~ π(x) N(δ_k, σ²(x)) + (1 − π(x)) U(−W, W), σ² binned in deciles of x, then
    σ²(x) = A + B·10^(−x) by NNLS on the bins."""
    edges = np.quantile(x, np.linspace(0, 1, N_BINS + 1))
    b = np.clip(np.searchsorted(edges, x, side="right") - 1, 0, N_BINS - 1)
    delta = np.array([np.median(e[k == j]) if (k == j).any() else np.median(e) for j in range(3)])
    sig2 = np.full(N_BINS, 4.0)
    pi = np.full(N_BINS, 0.5)
    for _ in range(iters):
        lt = np.log(pi[b]) + norm_logpdf(e, delta[k], np.sqrt(sig2[b]))
        ln = np.log1p(-pi[b]) - np.log(2 * W)
        r = np.exp(lt - np.logaddexp(lt, ln))
        new_delta = np.array(
            [np.sum(r[k == j] * e[k == j]) / max(np.sum(r[k == j]), 1e-9) for j in range(3)]
        )
        res2 = (e - new_delta[k]) ** 2
        rs = np.bincount(b, r, N_BINS)
        new_sig2 = np.maximum(
            np.bincount(b, r * res2, N_BINS) / np.maximum(rs, 1e-9), SIGMA_FLOOR**2
        )
        new_pi = np.clip(rs / np.bincount(b, minlength=N_BINS), 1e-3, 1 - 1e-3)
        done = np.max(np.abs(new_delta - delta)) < 1e-4 and np.max(np.abs(new_sig2 - sig2)) < 1e-4
        delta, sig2, pi = new_delta, new_sig2, new_pi
        if done:
            break
    xmid = np.array([np.median(x[b == j]) for j in range(N_BINS)])
    w = np.sqrt(np.maximum(rs, 1.0))
    (A, B), _ = nnls(np.column_stack([np.ones(N_BINS), 10.0 ** (-xmid)]) * w[:, None], sig2 * w)
    return {"delta": delta, "A": float(A), "B": float(B), "bin_x": xmid, "bin_sigma": np.sqrt(sig2),
            "bin_pi": pi, "resp": r}  # fmt: skip


def sigma_of(x: np.ndarray, cal: dict) -> np.ndarray:
    return np.sqrt(np.maximum(cal["A"] + cal["B"] * 10.0 ** (-x), SIGMA_FLOOR**2))


def estimate_tau(
    pts: pd.DataFrame,
    resp: np.ndarray,
    sig: np.ndarray,
    resp_min: float = 0.9,
    min_points: int = 10,
) -> float:
    """Spread of true regions' offsets: robust variance of confident PROCAL regions' weighted mean
    residuals, minus their sampling variance."""
    d = pd.DataFrame(
        {
            "region": pts["region"].to_numpy(),
            "r": pts["r"].to_numpy(),
            "w": 1 / sig**2,
            "ok": resp > resp_min,
        }
    )
    d = d[d["ok"] & (d["region"] >= 0)]
    g = d.groupby("region")
    stats = pd.DataFrame(
        {"n": g.size(), "sw": g["w"].sum(), "swr": (d["w"] * d["r"]).groupby(d["region"]).sum()}
    )
    stats = stats[stats["n"] >= min_points]
    if len(stats) < 5:
        return 0.5
    means = stats["swr"] / stats["sw"]
    mad = 1.4826 * np.median(np.abs(means - np.median(means)))
    return float(np.sqrt(max(mad**2 - np.median(1 / stats["sw"]), 0.1**2)))


def region_llr(region: np.ndarray, r: np.ndarray, sig: np.ndarray, tau: float, eps: float, W: float,
               chunk: int = 200_000) -> pd.Series:  # fmt: skip
    """log p(r | true) − log p(r | chance) per region (see the module docstring)."""
    o = np.argsort(region, kind="stable")
    region, r, sig = region[o], r[o], sig[o]
    grid = np.arange(-max(4 * tau, 1.0), max(4 * tau, 1.0) + 1e-9, 0.05)
    logprior = norm_logpdf(grid, 0.0, tau)
    logprior -= logsumexp(logprior)
    log_out = np.log(eps) - np.log(2 * W)
    log_null = -np.log(2 * W)
    ids, starts = np.unique(region, return_index=True)
    ends = np.append(starts[1:], region.size)
    out = np.empty(ids.size)
    a = 0
    while a < ids.size:
        bnd = np.searchsorted(starts, starts[a] + chunk, side="right")
        bnd = max(bnd, a + 1)
        lo, hi = starts[a], ends[bnd - 1]
        ll = np.logaddexp(
            np.log1p(-eps) + norm_logpdf(r[lo:hi, None], grid[None, :], sig[lo:hi, None]), log_out
        )
        S = np.add.reduceat(ll, starts[a:bnd] - lo, axis=0)
        n = ends[a:bnd] - starts[a:bnd]
        out[a:bnd] = logsumexp(S + logprior[None, :], axis=1) - n * log_null
        a = bnd
    return pd.Series(out, index=ids)


def score_run(job: tuple) -> tuple[pd.DataFrame, dict]:
    out, stem, args = job
    targets = pq.read_table(out / "targets.parquet").to_pandas()
    std = pq.read_table(out / "standards.parquet").to_pandas().set_index("sequence_id")
    charge = targets.set_index("target_id")["precursor_charge"]
    sid_of = targets.set_index("target_id")["peptide_id"]
    procal = set(std.index[std["set"] == "PROCAL"])
    rows = pq.read_table(out / "rows" / f"{stem}.parquet").to_pandas()
    chans = pq.read_table(out / "channels" / f"{stem}.parquet").to_pandas()
    scans = pq.read_table(out / "scans" / f"{stem}.parquet").to_pandas().sort_values("scan")
    ordinal = {int(s): j for j, s in enumerate(scans["scan"])}
    rows = segment(rows, ordinal, args.gap, args.min_scans)
    rows = rows[rows["region"] >= 0]
    W = args.tol_ppm

    # per-row flux first: it picks the calibration anchors (no PSM is used)
    pts = points(rows)
    pts["sid"] = pts["target_id"].map(sid_of)
    feat0 = row_features(rows, chans, charge, 0.0)
    rows = rows.assign(flux=feat0["flux"].to_numpy())
    rflux = rows.groupby("region")["flux"].transform("max")
    rows["core"] = rows["flux"] >= args.core_frac * rflux
    rsum = rows.groupby("region").agg(target_id=("target_id", "first"), flux_sum=("flux", "sum"))
    rsum["sid"] = rsum["target_id"].map(sid_of)
    anchor_regions = rsum[rsum["sid"].isin(procal)].groupby("sid")["flux_sum"].idxmax().to_numpy()
    core = rows.loc[rows["core"], ["region", "scan"]]
    pts = pts.merge(core.assign(core=True), on=["region", "scan"], how="left")
    pts["core"] = pts["core"].fillna(False).astype(bool)
    is_anchor = (pts["region"].isin(anchor_regions) & pts["core"]).to_numpy()
    if args.calib == "all_procal":
        is_anchor = pts["sid"].isin(procal).to_numpy()
    pp = pts[is_anchor]
    cal = fit_calibration(pp["e"].to_numpy(), pp["k"].to_numpy(), pp["x"].to_numpy(), W)
    pts["r"] = pts["e"].to_numpy() - cal["delta"][pts["k"].to_numpy()]
    pts["sig"] = sigma_of(pts["x"].to_numpy(), cal)
    tau = (
        args.tau_ppm
        if args.tau_ppm
        else estimate_tau(
            pts[is_anchor], cal["resp"], pts["sig"].to_numpy()[is_anchor], args.resp_min
        )
    )
    llr = region_llr(
        pts["region"].to_numpy(), pts["r"].to_numpy(), pts["sig"].to_numpy(), tau, args.eps, W
    )
    pc = pts[pts["core"]]
    llr_core = region_llr(
        pc["region"].to_numpy(), pc["r"].to_numpy(), pc["sig"].to_numpy(), tau, args.eps, W
    )

    # region summaries and baselines on the same regions
    feat = row_features(rows, chans, charge, float(cal["delta"][0]))
    rows = rows.assign(kl=feat["kl"].to_numpy(), e_mean=feat["e_mean"].to_numpy())
    g = rows.groupby("region")
    reg = pd.DataFrame({
        "target_id": g["target_id"].first(), "n_scans": g.size(), "rt_left": g["rt"].min(), "rt_right": g["rt"].max(),
        "flux_sum": g["flux"].sum(), "median_kl": g["kl"].median(), "median_e": g["e_mean"].median(),
    })  # fmt: skip
    reg["apex_rt"] = rows.loc[g["flux"].idxmax(), ["region", "rt"]].set_index("region")["rt"]
    reg["n_points"] = pts.groupby("region").size()
    reg["mz_llr"] = llr
    reg["mz_llr_core"] = llr_core
    reg["n_core_scans"] = rows[rows["core"]].groupby("region").size()
    reg["screen_score"] = (
        reg["n_scans"]
        * np.exp(-reg["median_kl"])
        * np.log10(reg["flux_sum"].clip(lower=1e-12)).clip(lower=0)
    )
    reg["sid"] = reg["target_id"].map(sid_of).astype(int)
    reg["z"] = reg["target_id"].map(charge).astype(int)
    reg["stem"] = stem
    psm_path = out / "psms" / f"{stem}.parquet"
    psm_rt = {}
    if psm_path.exists():
        ps = pq.read_table(psm_path).to_pandas()
        ps = ps[ps["pep"] <= args.max_pep].sort_values(["pep", "score"], ascending=[True, False])
        psm_rt = ps.drop_duplicates("sequence").set_index("sequence")["retention_time_s"].to_dict()
    reg["psm_rt"] = reg["sid"].map(lambda i: psm_rt.get(std.at[i, "residues"], np.nan))
    reg["holds"] = (reg["rt_left"] - args.hit_s <= reg["psm_rt"]) & (
        reg["psm_rt"] <= reg["rt_right"] + args.hit_s
    )
    calrec = {"stem": stem, "delta_m0": cal["delta"][0], "delta_m1": cal["delta"][1], "delta_m2": cal["delta"][2],
              "A": cal["A"], "B": cal["B"], "tau": tau, "n_calib_points": int(is_anchor.sum()),
              **{f"sigma_bin{j}": cal["bin_sigma"][j] for j in range(N_BINS)},
              **{f"x_bin{j}": cal["bin_x"][j] for j in range(N_BINS)},
              **{f"pi_bin{j}": cal["bin_pi"][j] for j in range(N_BINS)}}  # fmt: skip
    return reg.reset_index(drop=True), calrec


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--out", required=True, type=Path, help="step0_standards_sweep.py --out")
    ap.add_argument(
        "--tol-ppm", type=float, default=20.0, help="the sweep's tolerance: the null's width"
    )
    ap.add_argument("--gap", type=int, default=2)
    ap.add_argument("--min-scans", type=int, default=3)
    ap.add_argument(
        "--eps", type=float, default=0.05, help="outlier share of a true region's points"
    )
    ap.add_argument("--tau-ppm", type=float, default=None, help="fix τ instead of estimating it")
    ap.add_argument(
        "--calib",
        choices=["anchors", "all_procal"],
        default="anchors",
        help="calibrate on each PROCAL ion's top-flux region core, or on all its rows",
    )
    ap.add_argument(
        "--core-frac",
        type=float,
        default=0.1,
        help="a region's core: scans with flux ≥ this share of the region's maximum",
    )
    ap.add_argument("--resp-min", type=float, default=0.9)
    ap.add_argument("--max-pep", type=float, default=0.01)
    ap.add_argument("--hit-s", type=float, default=30.0)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--limit", type=int, default=None, help="first N runs only (smoke)")
    ap.add_argument("--tag", default="mz_term")
    args = ap.parse_args()
    out = args.out
    dest = out / args.tag
    dest.mkdir(exist_ok=True)
    sample = pq.read_table(out / "sample.parquet").to_pandas().set_index("stem")
    std = pq.read_table(out / "standards.parquet").to_pandas().set_index("sequence_id")
    stems = [s for s in sample.index if (out / "rows" / f"{s}.parquet").exists()][: args.limit]
    regs, cals = [], []
    with ProcessPoolExecutor(args.workers) as ex:
        for n, (reg, cal) in enumerate(ex.map(score_run, [(out, s, args) for s in stems]), 1):
            regs.append(reg)
            cals.append(cal)
            if n % 20 == 0:
                print(f"  {n}/{len(stems)} runs", flush=True)
    reg = pd.concat(regs, ignore_index=True)
    reg["set"] = reg["sid"].map(std["set"])
    for c in ("dataset", "injection"):
        reg[c] = reg["stem"].map(sample[c])
    cal = pd.DataFrame(cals)
    reg.to_parquet(dest / "regions_scored.parquet")
    cal.to_parquet(dest / "calibration.parquet")

    scorers = {
        "screen score": "screen_score",
        "flux": "flux_sum",
        "-|median ppm|": "neg_abs_e",
        "m/z llr": "mz_llr",
        "m/z llr (core)": "mz_llr_core",
    }
    reg["neg_abs_e"] = -reg["median_e"].abs()
    ev_keys = reg[reg["psm_rt"].notna()][["stem", "sid"]].drop_duplicates()
    rows = []
    for label, col in scorers.items():
        top = reg.loc[reg.groupby(["stem", "sid"])[col].idxmax()]
        top = top.merge(ev_keys, on=["stem", "sid"])
        top["scorer"] = label
        rows.append(
            top[["stem", "sid", "set", "dataset", "injection", "scorer", "holds", "z", "mz_llr"]]
        )
    top = pd.concat(rows, ignore_index=True)
    ceiling = reg[reg["psm_rt"].notna()].groupby(["stem", "sid"])["holds"].any().mean()
    tables = {
        "top_region_holds_psm_by_set": top.pivot_table(
            index="set", columns="scorer", values="holds", aggfunc="mean"
        ),
        "by_dataset": top.pivot_table(
            index="dataset", columns="scorer", values="holds", aggfunc="mean"
        ),
        "by_injection": top.pivot_table(
            index="injection", columns="scorer", values="holds", aggfunc="mean"
        ),
        "n_pairs_by_set": top[top["scorer"] == "m/z llr"].groupby("set").size(),
    }
    q = [0.05, 0.5, 0.95]
    calsum = pd.DataFrame(
        {c: cal[c].quantile(q) for c in ("delta_m0", "delta_m1", "delta_m2", "A", "B", "tau")}
    ).T
    calsum.columns = ["p5", "median", "p95"]
    sig_cols = [f"sigma_bin{j}" for j in range(N_BINS)]
    x_cols = [f"x_bin{j}" for j in range(N_BINS)]
    pi_cols = [f"pi_bin{j}" for j in range(N_BINS)]
    tables["calibration_across_runs"] = calsum
    tables["sigma_by_intensity_decile_median_over_runs"] = pd.DataFrame({
        "log10(I·iit)": cal[x_cols].median().to_numpy(), "sigma_ppm": cal[sig_cols].median().to_numpy(),
        "pi_true": cal[pi_cols].median().to_numpy()})  # fmt: skip
    pd.set_option("display.width", 200)
    print(
        f"\nruns {len(stems)}; regions {len(reg)}; ceiling (any region holds the PSM) {ceiling:.3f}"
    )
    report = {
        "runs": len(stems),
        "regions": len(reg),
        "ceiling": ceiling,
        "args": {k: str(v) for k, v in vars(args).items()},
    }
    for name, t in tables.items():
        print(f"\n== {name} ==\n{t.round(3).to_string()}", flush=True)
        report[name] = json.loads(t.reset_index().to_json(orient="records"))
    (dest / "summary.json").write_text(json.dumps(report, indent=1, default=str))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
