#!/usr/bin/env python
"""
intero2023_loc_ah.py -- EXPLORATORY LOC-AH / E33 (Preregistration/localizer_deviations.md and deviations.md,
2026-12-21), logged and committed (eb1cfa1) before any value was computed.

  python Scripts/intero2023_loc_ah.py            # (a) two-stage bootstrap, (b), (c), (d) common slopes, (e)
  Rscript Scripts/intero2023_loc_ah.R            # (a) mixed models with shared IDs, (d) person-specific slopes

Tables (group level): Analysis/results/EXPLORATORY_LOC_AH_{pooledmeta,equivalence,maia,twostage_common,bf}.csv
"""
import os, sys, re, warnings
import numpy as np, pandas as pd, nibabel as nib
from scipy import stats, integrate, special
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import intero2023_loc_common as L
import intero2023_loc_t as T
import intero2023_loc_x as X
import intero2023_explore_maia_conf as E9
g = L.g
warnings.simplefilter("ignore")
RD = os.path.join(g.REPO, "Analysis", "results")
PFX = os.path.join(RD, "EXPLORATORY_LOC_AH_")
SEED = 20261221
ROIS = X.ROIS


def person(ds, pid):
    """Shared person ID: our localizer (o_sub-xxx) and breathing runs (sub-xxx) match; 2023 is separate."""
    return pid if ds == "2023" else pid.replace("o_", "")


def show(d):
    with pd.option_context("display.width", 230, "display.max_columns", 40, "display.max_rows", 400):
        print(d.round(4).to_string(index=False), flush=True)


# ------------------------------------------------------------------ (a) two-stage meta, person bootstrap
def pooled_meta():
    slopes = {}
    for ds in X.DSNAME:
        d = X.load(ds); lv = T.LEVELS[ds]
        for roi in ROIS:
            for s, x in d.groupby("pid"):
                D = np.column_stack([pd.get_dummies(x.run_id).values.astype(float)] +
                                    [(x.condition == c).values.astype(float) for c in lv[1:]] + [x.z_depth.values, x.z_rate.values])
                D = D[:, D.any(0)]; r = np.linalg.matrix_rank(D)
                if r < D.shape[1] or len(x) - r < 3:
                    continue
                co = np.linalg.lstsq(D, x[roi].values, rcond=None)[0]; e = x[roi].values - D @ co
                cov = (e @ e / (len(x) - r)) * np.linalg.inv(D.T @ D)
                slopes.setdefault(roi, {}).setdefault(ds, {})[person(ds, s)] = (co[-2], np.sqrt(cov[-2, -2]))

    def est(S, w):
        b, se = [], []
        for ds in X.DSNAME:
            v = [S[ds][p] for p in w["2023" if ds == "2023" else "own"] if p in S[ds]]
            a = np.array(v); m = X.dl_meta(a[:, 0], a[:, 1]); b.append(m["estimate"]); se.append(m["se"])
        return X.dl_meta(np.array(b), np.array(se))
    rows = []; ref = pd.read_csv(os.path.join(RD, "EXPLORATORY_LOC_X_meta.csv")); ref = ref[ref.level == "across data sets"].set_index("roi")
    for roi in ROIS:
        S = slopes[roi]; P3 = sorted(S["2023"]); PO = sorted(set(S["ours"]) | set(S["e21"]))
        m = est(S, {"2023": P3, "own": PO}); assert abs(m["estimate"] - ref.estimate[roi]) < 1e-8
        rng = np.random.default_rng(SEED)
        bt = [est(S, {"2023": rng.choice(P3, len(P3)), "own": rng.choice(PO, len(PO))})["estimate"] for _ in range(2000)]
        lo, hi = np.percentile(bt, [2.5, 97.5])
        rows.append(dict(roi=roi, n_persons=len(P3) + len(PO), n_repeated=len(set(S["ours"]) & set(S["e21"])), estimate=m["estimate"],
                         logged_ci_lo=m["ci_lo"], logged_ci_hi=m["ci_hi"], boot_ci_lo=lo, boot_ci_hi=hi, retained=bool(lo * hi > 0)))
    R = pd.DataFrame(rows); R.to_csv(PFX + "pooledmeta.csv", index=False); show(R)


# ------------------------------------------------------------------ (b) equivalence of unique shares
def equivalence(nb=10000):
    rng = np.random.default_rng(SEED); rows, keep = [], {}
    for ds in T.LEVELS:
        d = pd.read_csv(os.path.join(T.OD, f"input_{ds}.csv")); XX, S = T.design(d, ds)
        u = np.unique(d.pid); ix = [np.flatnonzero(d.pid.values == p) for p in u]
        W = np.array([np.bincount(rng.integers(0, len(u), len(u)), minlength=len(u)) for _ in range(nb)], float)
        A = np.stack([XX[i].T @ XX[i] for i in ix]); AW = np.tensordot(W, A, 1); A0 = A.sum(0)
        for roi in (T.E21_ROIS if ds == "e21" else T.LOC_ROIS):
            y = T.demean(d[roi].values[:, None], d.run_id.values)[:, 0]
            b = np.stack([XX[i].T @ y[i] for i in ix]); yy = np.array([y[i] @ y[i] for i in ix])

            def r2(AA, bb, y2, c):
                M = AA[..., c, :][..., :, c]; v = bb[..., c]
                return (v * np.linalg.solve(M, v[..., None])[..., 0]).sum(-1) / y2

            def shares(AA, bb, y2):
                f = r2(AA, bb, y2, S["CB"]); return f - r2(AA, bb, y2, S["C"]), f - r2(AA, bb, y2, S["B"])
            e = shares(A0, b.sum(0), yy.sum()); bt = shares(AW, W @ b, W @ yy); keep[ds, roi] = (e, bt)
            rows.append(dict(dataset=ds, roi=roi, n_participants=len(u), e=e, bt=bt))
    for roi in T.LOC_ROIS:
        (e1, b1), (e2, b2) = keep["ours", roi], keep["2023", roi]
        rows.append(dict(dataset="mean of ours and 2023", roi=roi, n_participants=57, e=[(e1[k] + e2[k]) / 2 for k in (0, 1)],
                         bt=[(b1[k] + b2[k]) / 2 for k in (0, 1)]))
    out = []
    for r in rows:
        (uB, uC), (B, C) = r.pop("e"), r.pop("bt"); q = np.percentile(B - C, [2.5, 5, 95, 97.5])
        t1, t2 = np.percentile(B - .5 * C, 5), np.percentile(2 * C - B, 5)
        out.append(dict(r, unique_breathing=uB, unique_task=uC, difference=uB - uC, ci95_lo=q[0], ci95_hi=q[3], ci90_lo=q[1], ci90_hi=q[2],
                        breathing_gt_half_task_q05=t1, twice_task_gt_breathing_q05=t2, equivalent_factor2=bool(t1 > 0 and t2 > 0),
                        equivalent_abs05=bool(q[1] > -.05 and q[2] < .05)))
    R = pd.DataFrame(out); R.to_csv(PFX + "equivalence.csv", index=False); show(R)


# ------------------------------------------------------------------ (c) MAIA: Paced - Free vs localizer contrasts
def williams(r12, r13, r23, n):
    d = 1 - r12 ** 2 - r13 ** 2 - r23 ** 2 + 2 * r12 * r13 * r23; rb = (r12 + r13) / 2
    t = (r12 - r13) * np.sqrt((n - 1) * (1 + r23) / (2 * (n - 1) / (n - 3) * d + rb ** 2 * (1 - r23) ** 3))
    return t, 2 * stats.t.sf(abs(t), n - 3)


def maia():
    s, M, _ = L.participant_sets()
    gm = nib.load(g.GROUP_MASK); mask = gm.get_fdata() > 0
    peak = tuple(np.round(nib.affines.apply_affine(np.linalg.inv(gm.affine), E9.PEAK)).astype(int))
    bs = [x for x in M.index if os.path.exists(E9.fl(x, "C1")) and pd.notna(M.loc[x, "maia_ieat_total"])]
    Y = E9.load_masked(bs, "C1", mask); mx = M.loc[bs, "maia_ieat_total"].astype(float).values
    sph = nib.load(os.path.join(g.REPO, "ROIs", "ieat_ACCsphere.nii"))
    from nilearn import image
    sph = image.resample_to_img(sph, gm, interpolation="nearest", force_resample=True, copy_header=True).get_fdata() > 0
    sph &= mask; rows = []
    lf = lambda x, c: L.fl_name(x, "joint", 6, "base", c, "effect")
    keep = [i for i, x in enumerate(bs) if os.path.exists(lf(x, "C1")) and os.path.exists(lf(x, "C4"))]
    V = {k: [] for k in ("loo", "sphere")}; empty = 0
    for i in keep:
        o = [j for j in range(len(bs)) if j != i]
        c, _, _ = E9.fold_cluster(E9.ols_t_vec(Y[o], mx[o]), mask, len(o) - 2, gm.affine, peak, E9.PEAK)
        pf = np.zeros(mask.shape, np.float32); pf[mask] = Y[i]
        l1, l4 = (nib.load(lf(bs[i], k)).get_fdata(dtype=np.float32) for k in ("C1", "C4"))
        empty += c is None
        V["loo"].append([v[c].mean() if c is not None else np.nan for v in (pf, l1, l4)])
        V["sphere"].append([v[sph].mean() for v in (pf, l1, l4)])
    m = mx[keep]
    for reg, v in V.items():
        v = np.array(v, float); ok = np.isfinite(v).all(1); v, mm = v[ok], m[ok]; n = len(mm)
        for k, nm in ((1, "Intero - Extero"), (2, "Match - Extero")):
            f = lambda ix: (stats.spearmanr(mm[ix], v[ix, 0])[0], stats.spearmanr(mm[ix], v[ix, k])[0])
            a, b = f(np.arange(n)); rng = np.random.default_rng(SEED)
            bt = np.array([np.subtract(*f(rng.integers(0, n, n))) for _ in range(10000)]); lo, hi = np.percentile(bt, [2.5, 97.5])
            R = np.corrcoef(np.column_stack([mm, v[:, 0], v[:, k]]).T); t, p = williams(R[0, 1], R[0, 2], R[1, 2], n)
            rows.append(dict(region=reg, localizer_contrast=nm, role="primary" if (reg, k) == ("loo", 1) else "secondary", n=n, n_empty_folds=empty,
                             rho_paced_free=a, rho_localizer=b, delta_rho=a - b, ci_lo=lo, ci_hi=hi, r_paced_free=R[0, 1], r_localizer=R[0, 2],
                             r_between_contrasts=R[1, 2], williams_t=t, williams_p=p, specific=bool(lo > 0)))
    D = pd.DataFrame(rows); D.to_csv(PFX + "maia.csv", index=False); show(D)
    pfa = np.array([Y[i][sph[mask]].mean() for i in range(len(bs))])          # H6 sphere mean, full H6 sample, for (e)
    return stats.pearsonr(mx, pfa)[0], len(bs)


# ------------------------------------------------------------------ (d) common slopes, person-specific condition effects
def resid(F, A):
    Q, s, _ = np.linalg.svd(F, full_matrices=False); Q = Q[:, s > 1e-8 * s[0]]; return A - Q @ (Q.T @ A)


def common(d, rois, cov, lev, contr, nb=2000):
    """Per person: residual cross-products on run + condition dummies (gives the pooled slope with participant x condition
    effects) and the condition contrasts of y and of each covariate, estimated with run intercepts."""
    P = []
    for p, x in d.groupby("pid"):
        F = np.column_stack([pd.get_dummies(x.run_id).values, pd.get_dummies(x.condition).values]).astype(float)
        Z = x[cov].values.astype(float); Y = x[rois].values.astype(float); Zr, Yr = resid(F, Z), resid(F, Y)
        have = [c for c in lev if (x.condition == c).any()]
        D = np.column_stack([pd.get_dummies(x.run_id).values] + [(x.condition == c).values for c in have[1:]]).astype(float)
        c = {}
        if len(have) > 1 and np.linalg.matrix_rank(D) == D.shape[1]:
            B = np.linalg.lstsq(D, np.column_stack([Y, Z]), rcond=None)[0][-(len(have) - 1):]
            E = {have[0]: np.zeros(B.shape[1]), **{h: B[i] for i, h in enumerate(have[1:])}}
            c = {k: sum(w * E[h] for h, w in v.items()) for k, v in contr.items() if all(h in E for h in v)}
        P.append((Zr.T @ Zr, Zr.T @ Yr, c))
    A = np.stack([p[0] for p in P]); B = np.stack([p[1] for p in P]); q = len(rois); out = []
    W = np.array([np.bincount(np.random.default_rng([SEED, k]).integers(0, len(P), len(P)), minlength=len(P)) for k in range(nb)], float)
    sl = np.linalg.solve(A.sum(0), B.sum(0)); SB = np.linalg.solve(np.tensordot(W, A, 1), np.tensordot(W, B, 1))
    for k in contr:
        h = np.array([k in p[2] for p in P]); C = np.stack([p[2][k] for p in P if k in p[2]]); cy, cz = C[:, :q], C[:, q:]
        w = W[:, h]; n = len(C); sw = w.sum(1, keepdims=True)
        adj = cy - cz @ sl; my, mz = w @ cy / sw, w @ cz / sw; ba = my - np.einsum("bk,bkr->br", mz, SB)
        for i, roi in enumerate(rois):
            for nm, v, bt in (("unadjusted", cy[:, i], my[:, i]), ("common slopes", adj[:, i], ba[:, i])):
                t = stats.ttest_1samp(v, 0); lo, hi = np.percentile(bt, [2.5, 97.5])
                out.append(dict(roi=roi, contrast=k, adjustment=nm, n=n, estimate=v.mean(), sd=v.std(ddof=1), p_t=t.pvalue,
                                boot_ci_lo=lo, boot_ci_hi=hi, holds=bool(lo * hi > 0)))
    return pd.DataFrame(out)


def twostage():
    C3 = {"intero - extero": {"intero": 1, "extero": -1}, "match - intero": {"match": 1, "intero": -1}, "match - extero": {"match": 1, "extero": -1}}
    H = {"c: breath - extero": {"intero": .5, "match": .5, "extero": -1}, "d: intero - match": {"intero": 1, "match": -1}}
    lev = ["extero", "intero", "match"]; base = ["c_logdepth", "c_lograte"]; R = []
    for ds in ("ours", "2023"):
        d = pd.read_csv(os.path.join(T.OD, f"input_{ds}.csv"))
        R.append(common(d, T.LOC_ROIS, base, lev, {**C3, **H}).assign(set=ds, covariates="depth + rate"))
    d = pd.read_csv(os.path.join(T.OD, "input_e21.csv"))
    R.append(common(d, T.E21_ROIS, base, ["free", "paced"], {"paced - free": {"paced": 1, "free": -1}}).assign(set="breathing runs", covariates="depth + rate"))
    d = pd.read_csv(os.path.join(g.OUT, "loc_c3", "matchj", "matchj_block_table.csv")); d["pid"] = d.subject; d["run_id"] = d.subject + "_" + d.run.astype(str)
    rois = ["caren_AInsL", "caren_AInsR", "caren_dACC", "cortex_gm"]
    for cov, nm in ((base, "depth + rate"), (base + ["c_loghr", "c_logpcv", "c_logacv"], "depth + rate + heart rate + variability")):
        R.append(common(d, rois, cov, lev, C3).assign(set="ours, LOC-J blocks", covariates=nm))
    R = pd.concat(R); R = R[["set", "covariates"] + [c for c in R if c not in ("set", "covariates")]]
    R.to_csv(PFX + "twostage_common.csv", index=False); show(R[R.adjustment != "unadjusted"])


# ------------------------------------------------------------------ (e) Bayes factors at half the prior scale
def jzs_t(t, n, r):
    v = n - 1
    f = lambda G: (1 + n * G * r ** 2) ** -.5 * (1 + t ** 2 / ((1 + n * G * r ** 2) * v)) ** (-(v + 1) / 2) * (2 * np.pi) ** -.5 * G ** -1.5 * np.exp(-1 / (2 * G))
    return integrate.quad(f, 0, np.inf, limit=300)[0] / (1 + t ** 2 / v) ** (-(v + 1) / 2)


def bf_table(h6):
    rows = []
    add = lambda q, kind, a, b, c0, ch: rows.append(dict(quantity=q, bayes_factor=kind, prior=a, prior_half=b, bf=c0, bf_half=ch))
    for t in ("L1", "L2"):
        d = pd.read_csv(os.path.join(RD, f"LOC_{t}_roi.csv")); d = d[d.engine.str.startswith("FLAME") & d.bf10.notna()]
        for r in d.itertuples():
            v = [jzs_t(r.roi_t, r.N, s) for s in (.707, .3535)]
            assert abs(v[0] / r.bf10 - 1) < .02, (v, r.bf10); add(f"{t} mask mean, {r.roi}", "BF10 (JZS t)", .707, .354, *v)
    d = pd.read_csv(os.path.join(RD, "EXPLORATORY_E5_bayes_factors.csv")); d = d[(d.prior_r == .707) & (d.analysis.str.contains("E5"))]
    for r in d.itertuples():
        add(f"{r.target} mask mean, {r.roi}", "BF01 (JZS t)", .707, .354, *[1 / jzs_t(r.t, r.N, s) for s in (.707, .3535)])

    def bf0p(e, s, tau):
        return stats.norm.pdf(e, 0, s) / integrate.quad(lambda x: stats.norm.pdf(e, x, s) * 2 * stats.norm.pdf(x, 0, tau), 0, 1)[0]
    d = pd.read_csv(os.path.join(RD, "EXPLORATORY_LOC_L_interocortex.csv"))
    for r in d[(d.dataset == "pooled") & (d.model == "P1") & (d.contrast == "intero - extero")].itertuples():
        v = [bf0p(r.estimate, r.se, s) for s in (.1, .05)]; assert abs(v[0] / r.bf0plus - 1) < .02
        add(f"no-gain bound (mixed), {r.roi}", "BF0+ (half-normal)", .1, .05, *v)
    d = pd.read_csv(os.path.join(RD, "EXPLORATORY_LOC_AE_twostage.csv"))
    for r in d[(d.dataset == "pooled") & d.model.str.startswith("A") & (d.contrast == "intero - extero")].itertuples():
        add(f"no-gain bound (two-stage), {r.outcome}", "BF0+ (half-normal)", .1, .05, *[bf0p(r.estimate, r.se, s) for s in (.1, .05)])
    d = pd.read_csv(os.path.join(RD, "EXPLORATORY_E25_bounds.csv"))
    for r in d[d.model.isin(["A1", "C1"]) & (d.term == "depth_wr")].itertuples():
        add(f"arousal x depth ({r.model})", "BF01 (normal)", .3, .15, r[d.columns.get_loc("BF01_prior0.3") + 1], r[d.columns.get_loc("BF01_prior0.15") + 1])
    for f, lab in (("E28_maia", "bf10_jzs"), ("E30_between", "bf10_jzs"), ("LOC_O_maia_pgacc", "bf10_s1")):
        d = pd.read_csv(os.path.join(RD, f"EXPLORATORY_{f}.csv")); d = d[d.role.isin(["primary", "secondary"])]
        for _, r in d.iterrows():
            nm = f"{r.x} x {r.y}" if "x" in d else f"MAIA x {r.contrast} (H6 cluster)"
            v = [E9.jzs_corr_bf10(r.pearson_r, int(r.n), s) for s in (1., .5)]; assert abs(v[0] / r[lab] - 1) < .02, (nm, v, r[lab])
            add(nm, "BF10 (JZS correlation)", 1, .5, *v)
    r, n = h6; v = [E9.jzs_corr_bf10(r, n, s) for s in (1., .5)]; t = r * np.sqrt((n - 2) / (1 - r ** 2)); pp = stats.t.cdf(t, n - 2)
    add(f"H6: MAIA x Paced - Free, sphere mean (r {r:.3f}, n {n})", "BF10 (JZS correlation)", 1, .5, *v)
    add("H6: same, one-sided", "BF+0 (posterior mass)", 1, .5, *[2 * pp * x for x in v])
    R = pd.DataFrame(rows)
    side = lambda b: 0 if 1 / 3 < b < 3 else (1 if b >= 3 else -1)
    R["conclusion_changes"] = [side(a) != side(b) for a, b in zip(R.bf, R.bf_half)]
    R.to_csv(PFX + "bf.csv", index=False); show(R)


if __name__ == "__main__":
    pooled_meta(); equivalence(); twostage(); bf_table(maia())
