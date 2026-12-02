#!/usr/bin/env python
"""
intero2023_loc_n.py -- EXPLORATORY LOC-N (Preregistration/localizer_deviations.md, 2026-12-01): breath-by-breath
interval tracking in Intero blocks (behaviour only), and its cross-task convergence with E22.

  python Scripts/intero2023_loc_n.py pairs    # press cycles paired to belt breaths; participant index; group tables
  Rscript Scripts/intero2023_explore_e22.R    # E22 free-epoch sensitivity index -> $OUT/e22/participants.csv
  python Scripts/intero2023_loc_n.py cross    # LOC-N x E22 convergence

Per-breath and per-participant tables stay outside the repo ($OUT/loc_c3/locn/); group tables in Analysis/results/.
"""
import os, sys, pickle, warnings
import numpy as np, pandas as pd
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import intero2023_loc_common as L
g = L.g
warnings.simplefilter("ignore")

OD = os.path.join(g.OUT, "loc_c3", "locn")
RD = os.path.join(g.REPO, "Analysis", "results")
PFX = "EXPLORATORY_LOC_N_"
SEED, N_PERM, N_BOOT, MIN_PAIRS = 20261201, 2000, 10000, 10
MEAS = ("period", "inhale", "exhale")


def cycles(P):
    """Collapse repeated keys to the first press; return press cycles 1 -> 2 -> next 1."""
    t, k = P.t.values, P.key.values
    kt, kk = [], []
    for ti, ki in zip(t, k):
        if not kk or ki != kk[-1]:
            kt.append(ti); kk.append(ki)
    out = []
    for i in range(len(kk) - 2):
        if kk[i] == 1 and kk[i + 1] == 2 and kk[i + 2] == 1:
            out.append((kt[i], kt[i + 1], kt[i + 2]))
    return out


def pair_block(cyc, bt, lead):
    """Assign each cycle to the nearest belt breath (inhale onset vs press-1 - lead), within half a period,
    one-to-one; keep a pair only if the next cycle (contiguous) is paired to the next consecutive breath."""
    if not cyc or bt.empty:
        return []
    tin = bt.t_in.values
    asg = {}
    for ci, (t1, t2, t1n) in enumerate(cyc):
        j = int(np.argmin(np.abs(tin - (t1 - lead))))
        d = abs(tin[j] - (t1 - lead))
        if d < 0.5 * bt.period.values[j] and (j not in asg or d < asg[j][1]):
            asg[j] = (ci, d)
    c2b = {ci: j for j, (ci, d) in asg.items()}
    rows = []
    for ci, (t1, t2, t1n) in enumerate(cyc):
        if ci not in c2b or ci + 1 >= len(cyc) or (ci + 1) not in c2b:
            continue
        j, jn = c2b[ci], c2b[ci + 1]
        if cyc[ci + 1][0] != t1n or jn != j + 1 or not np.isclose(bt.t_in.values[jn], bt.t_end.values[j]):
            continue
        b = bt.iloc[j]
        rows.append(dict(t1=t1, belt_t_in=b.t_in, press_period=t1n - t1, belt_period=b.period,
                         press_inhale=t2 - t1, belt_inhale=b.t_ex - b.t_in,
                         press_exhale=t1n - t2, belt_exhale=b.t_end - b.t_ex, belt_index=j))
    return rows


def pairs():
    import intero2023_localizer_qc as qc
    os.makedirs(OD, exist_ok=True)
    x, blocks, presses, U, seg, POL, polarity = qc.physio_segments()
    Ui = U.set_index(["subject", "run"])
    bts, blk = {}, []
    for (sub, run), sg in seg.items():
        if Ui.loc[(sub, run), "belt_grade"] not in ("good", "degraded") or polarity.get(sub, 0) == 0:
            continue
        bts[(sub, run)] = qc.breath_table(qc.bandpass(sg["belt"], sg["fs"]), sg["fs"], polarity[sub])
        B = blocks[(blocks.subject == sub) & (blocks.run == run) & (blocks.trial_type == "intero") &
                   (blocks.n_presses >= qc.MIN_PRESSES)]
        blk += [(sub, run, b) for b in B.itertuples()]
    # participant press lead: median press-1 minus nearest belt inhale onset, over all their Intero blocks
    lead_rows = []
    for sub, run, b in blk:
        bt = bts[(sub, run)]
        P = presses[(presses.subject == sub) & (presses.run == run) & (presses.block_index == b.block_index)]
        for t1 in P.t[P.key == 1].values:
            if len(bt):
                lead_rows.append(dict(subject=sub, d=t1 - bt.t_in.values[np.argmin(np.abs(bt.t_in.values - t1))]))
    lead = pd.DataFrame(lead_rows).groupby("subject").d.median()
    rows = []
    for sub, run, b in blk:
        bt = bts[(sub, run)]
        bb = bt[(bt.t_in >= b.onset - 10) & (bt.t_in <= b.onset + b.duration + 10)].reset_index(drop=True)
        P = presses[(presses.subject == sub) & (presses.run == run) & (presses.block_index == b.block_index)]
        P = P[(P.t >= b.onset) & (P.t <= b.onset + b.duration)].sort_values("t")
        for r in pair_block(cycles(P), bb, lead[sub]):
            rows.append(dict(subject=sub, run=int(run), block_index=int(b.block_index), **r))
    T = pd.DataFrame(rows).sort_values(["subject", "run", "block_index", "t1"]).reset_index(drop=True)
    for m in MEAS:
        for s in ("press", "belt"):
            T[f"c_{s}_{m}"] = T[f"{s}_{m}"] - T.groupby(["subject", "run", "block_index"])[f"{s}_{m}"].transform("mean")
    # previous consecutive pair in the same block (direction check)
    grp = T.groupby(["subject", "run", "block_index"])
    T["prev_ok"] = (grp.belt_index.shift(1) == T.belt_index - 1)
    T["prev_c_press_period"] = grp.c_press_period.shift(1); T["prev_c_belt_period"] = grp.c_belt_period.shift(1)
    T.to_csv(os.path.join(OD, "pairs.csv"), index=False)
    print("pairs", len(T), "participants", T.subject.nunique(), "blocks", T.groupby(["subject", "run", "block_index"]).ngroups,
          "of", len(blk), "Intero blocks", flush=True)

    rng = np.random.default_rng(SEED)
    slope = lambda yy, xx: np.dot(xx, yy) / np.dot(xx, xx)
    prow = []
    for sub, d in T.groupby("subject"):
        if len(d) < MIN_PAIRS:
            continue
        r = dict(subject=sub, n_pairs=len(d), n_blocks=d.groupby(["run", "block_index"]).ngroups, lead_s=lead[sub])
        for m in MEAS:
            yy, xx = d[f"c_press_{m}"].values, d[f"c_belt_{m}"].values
            r[f"slope_{m}"] = slope(yy, xx); r[f"r_{m}"] = np.corrcoef(xx, yy)[0, 1]
        # permutation: shuffle belt durations within block
        keys = d.groupby(["run", "block_index"]).indices
        xx, yy = d.c_belt_period.values, d.c_press_period.values
        null = np.empty(N_PERM)
        for i in range(N_PERM):
            xp = xx.copy()
            for ix in keys.values():
                xp[ix] = rng.permutation(xp[ix])
            null[i] = slope(yy, xp)
        r["p_perm_period"] = (1 + (null >= r["slope_period"]).sum()) / (N_PERM + 1)
        # split-half odd/even pairs
        o = np.arange(len(d)) % 2 == 0
        r["slope_period_odd"] = slope(yy[o], xx[o]); r["slope_period_even"] = slope(yy[~o], xx[~o])
        for run in (1, 2):
            dr = d[d.run == run]
            r[f"slope_period_run{run}"] = slope(dr.c_press_period.values, dr.c_belt_period.values) if len(dr) >= 5 else np.nan
        dd = d[d.prev_ok & d.prev_c_press_period.notna()]
        if len(dd) >= MIN_PAIRS:
            X = np.column_stack([dd.c_belt_period, dd.prev_c_press_period, dd.prev_c_belt_period])
            r["slope_period_lagadj"] = np.linalg.lstsq(X, dd.c_press_period.values, rcond=None)[0][0]
        prow.append(r)
    Pp = pd.DataFrame(prow)
    # breathing period CV in Intero blocks (step-1 block table)
    import intero2023_loc_depth_c1 as D
    _, _, BR, _, _ = pickle.load(open(os.path.join(D.CACHE, "physio_stage.pkl"), "rb"))
    pcv = BR[BR.condition == "intero"].groupby("subject").period_cv.mean().rename("intero_breath_period_cv")
    S = pd.read_csv(os.path.join(RD, "EXPLORATORY_LOC_response_summary_participants.csv"))
    Pp = Pp.merge(pcv.reset_index(), on="subject", how="left").merge(
        S[["subject", "intero_tracking_plv", "intero_pair_score_cv", "intero_ipi_cv", "intero_press_lead_s",
           "match_breath_plv_to_circle", "virtual_pacer_null_plv", "breathingrun_adhere_r"]], on="subject", how="left")
    Pp.to_csv(os.path.join(OD, "participants.csv"), index=False)

    # group tables
    out = []
    for m in MEAS:
        v = Pp[f"slope_{m}"]
        t = stats.ttest_1samp(v, 0); w = stats.wilcoxon(v)
        out.append(dict(test=f"group slope_{m} vs 0", n=len(v), mean=v.mean(), median=v.median(), sd=v.std(),
                        ci_lo=v.mean() - stats.t.ppf(.975, len(v) - 1) * v.std() / np.sqrt(len(v)),
                        ci_hi=v.mean() + stats.t.ppf(.975, len(v) - 1) * v.std() / np.sqrt(len(v)),
                        t=t.statistic, p=t.pvalue, p_wilcoxon=w.pvalue, mean_r=Pp[f"r_{m}"].mean()))
    out.append(dict(test="participants with permutation p < .05 (period)", n=len(Pp),
                    count=int((Pp.p_perm_period < .05).sum())))
    v = Pp.slope_period_lagadj.dropna(); t = stats.ttest_1samp(v, 0)
    out.append(dict(test="group slope_period, lag-adjusted (direction check)", n=len(v), mean=v.mean(), median=v.median(),
                    sd=v.std(), t=t.statistic, p=t.pvalue))
    rh = np.corrcoef(Pp.slope_period_odd, Pp.slope_period_even)[0, 1]
    out.append(dict(test="split-half odd/even (Spearman-Brown), slope_period", n=len(Pp), r_half=rh, reliability=2 * rh / (1 + rh)))
    import intero2023_localizer_qc as qc
    w2 = Pp[["slope_period_run1", "slope_period_run2"]].dropna()
    out.append(dict(test="run 1 vs run 2 ICC(3,1), slope_period", n=len(w2),
                    reliability=qc.icc31(w2.slope_period_run1.values, w2.slope_period_run2.values)))
    out.append(dict(test="descriptive: pairs per participant", n=len(Pp), mean=Pp.n_pairs.mean(), median=Pp.n_pairs.median(),
                    min=Pp.n_pairs.min(), max=Pp.n_pairs.max()))
    G = pd.DataFrame(out)
    G.to_csv(os.path.join(RD, PFX + "tracking.csv"), index=False)
    print(G.round(4).to_string())
    rel = []
    for c in ["intero_tracking_plv", "intero_pair_score_cv", "intero_ipi_cv", "intero_breath_period_cv",
              "intero_press_lead_s", "match_breath_plv_to_circle", "virtual_pacer_null_plv", "breathingrun_adhere_r"]:
        d = Pp[["slope_period", c]].dropna()
        rho = stats.spearmanr(d.slope_period, d[c])
        lo, hi = boot_rho(d.slope_period.values, d[c].values, rng)
        rel.append(dict(x="slope_period", y=c, n=len(d), rho=rho.statistic, ci_lo=lo, ci_hi=hi, p=rho.pvalue))
    R = pd.DataFrame(rel)
    R.to_csv(os.path.join(RD, PFX + "relations.csv"), index=False)
    print(R.round(3).to_string())


def boot_rho(x, y, rng):
    n = len(x); idx = rng.integers(0, n, (N_BOOT, n))
    rs = np.array([stats.spearmanr(x[i], y[i]).statistic for i in idx])
    return np.nanpercentile(rs, 2.5), np.nanpercentile(rs, 97.5)


def partial_spearman(d, x, y, cov):
    R = d[[x, y] + cov].rank()
    Z = np.column_stack([R[cov].values, np.ones(len(R))])
    rx = R[x].values - Z @ np.linalg.lstsq(Z, R[x].values, rcond=None)[0]
    ry = R[y].values - Z @ np.linalg.lstsq(Z, R[y].values, rcond=None)[0]
    r = np.corrcoef(rx, ry)[0, 1]
    df = len(d) - 2 - len(cov)
    t = r * np.sqrt(df / (1 - r ** 2))
    return r, df, stats.t.sf(t, df)          # one-sided, positive


def cross():
    rng = np.random.default_rng(SEED + 1)
    Pp = pd.read_csv(os.path.join(OD, "participants.csv"))
    E = pd.read_csv(os.path.join(g.OUT, "e22", "participants.csv"))
    d = Pp.merge(E, on="subject")
    rows = []
    rho = stats.spearmanr(d.slope_period, d.e22_index).statistic
    null = np.array([stats.spearmanr(d.slope_period, rng.permutation(d.e22_index.values)).statistic for _ in range(10000)])
    lo, hi = boot_rho(d.slope_period.values, d.e22_index.values, rng)
    rows.append(dict(test="rho(LOC-N slope_period, E22 index)", n=len(d), rho=rho, ci_lo=lo, ci_hi=hi,
                     p_perm_one_sided=(1 + (null >= rho).sum()) / 10001))
    cov = ["breathingrun_adhere_r", "match_breath_plv_to_circle", "intero_breath_period_cv"]
    dc = d[["slope_period", "e22_index"] + cov].dropna()
    r, df, p = partial_spearman(dc, "slope_period", "e22_index", cov)
    rows.append(dict(test="partial rho | adhere_r, Match PLV, Intero breathing period CV", n=len(dc), rho=r, df=df,
                     p_one_sided=p))
    for c in ["intero_tracking_plv", "breathingrun_adhere_r", "match_breath_plv_to_circle", "virtual_pacer_null_plv",
              "intero_breath_period_cv"]:
        dd = d[["e22_index", c]].dropna(); s = stats.spearmanr(dd.e22_index, dd[c])
        rows.append(dict(test=f"rho(E22 index, {c})", n=len(dd), rho=s.statistic, p=s.pvalue))
    C = pd.DataFrame(rows)
    C.to_csv(os.path.join(RD, PFX + "crosstask.csv"), index=False)
    print(C.round(4).to_string())


if __name__ == "__main__":
    {"pairs": pairs, "cross": cross}[sys.argv[1]]()
