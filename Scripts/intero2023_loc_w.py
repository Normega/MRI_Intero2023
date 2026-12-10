#!/usr/bin/env python
"""
intero2023_loc_w.py -- EXPLORATORY LOC-W (Preregistration/localizer_deviations.md, 2026-12-10): is the block depth
slope specific to grey matter? Logged and committed (df0c185) before any value was computed.

  python Scripts/intero2023_loc_w.py

LOC-S block betas (338 blocks, group mask, 6 mm). Tissue classes: FSL avg152 priors resampled to the group-mask
grid; class = largest prior if >= .5 (primary) or >= .8 ("pure", sensitivity). Per block, the tissue-mean beta.
 (i)  pooled within-person regression (LOC-S: run FE + participant x condition FE + c_logdepth + c_lograte)
 (ii) LOC-G M1 as a mixed model (condition + depth + rate; random participant and run intercepts; statsmodels)
 (iii) per participant OLS (run + condition dummies + depth + rate; >= 3 residual df); paired tests across tissues
Primary: pooled depth-slope differences GM - WM, GM - CSF, WM - CSF and partial-r differences, participant-cluster
bootstrap (2,000, seed 20261210). Descriptive: the LOC-S voxelwise slope / t maps by tissue class.
Tables: Analysis/results/EXPLORATORY_LOC_W_{tissue,voxel_summary}.csv
"""
import os, sys, warnings
import numpy as np, pandas as pd
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import intero2023_glm_common as g
import intero2023_loc_s_maps as S_
import intero2023_loc_t as T
warnings.simplefilter("ignore")
RD = os.path.join(g.REPO, "Analysis", "results")
OD = os.path.join(g.OUT, "loc_c3", "locw")
SEED, NB = 20261210, 2000
TISSUES = ["GM", "WM", "CSF"]


def fwl_parts(X):
    """Per participant: residualise depth, rate and each tissue beta on run FE + condition FE (both nested in
    the participant), so cross-products are additive over participants."""
    parts = {}
    for s, ix in X.groupby("subject").indices.items():
        d = X.iloc[ix]
        F = np.column_stack([pd.get_dummies(d.run).values, pd.get_dummies(d.condition).values]).astype(float)
        Q, sv, _ = np.linalg.svd(F, full_matrices=False); Q = Q[:, sv > 1e-8 * sv[0]]
        res = lambda A: A - Q @ (Q.T @ A)
        C = res(d[["c_logdepth", "c_lograte"]].values)
        Y = res(d[TISSUES].values)
        parts[s] = dict(CC=C.T @ C, CY=C.T @ Y, YY=(Y ** 2).sum(0), n=len(d), k=Q.shape[1])
    return parts


def pooled(parts, w):
    CC = sum(wi * p["CC"] for wi, p in zip(w, parts.values())); CY = sum(wi * p["CY"] for wi, p in zip(w, parts.values()))
    YY = sum(wi * p["YY"] for wi, p in zip(w, parts.values()))
    dfree = sum(wi * (p["n"] - p["k"]) for wi, p in zip(w, parts.values())) - 2
    B = np.linalg.solve(CC, CY)                     # 2 x tissues
    sse = YY - np.einsum("it,it->t", B, CY)
    se = np.sqrt(np.outer(np.diag(np.linalg.inv(CC)), sse / dfree))
    t = B / se
    return B[0], t[0], t[0] / np.sqrt(t[0] ** 2 + dfree), dfree


def main():
    os.makedirs(OD, exist_ok=True)
    X0, Y = S_.load_blocks()
    mk = S_.masker()
    rows, vrows = [], []
    for thr, label in ((0.5, "prior >= .5"), (0.8, "prior >= .8")):
        cls, _ = T.tissue_classes(mk, thr)
        X = X0.copy()
        for c, nm in enumerate(TISSUES, start=1):
            X[nm] = Y[:, cls == c].mean(1)
        X[["subject", "run", "block_index", "condition"] + TISSUES].to_csv(os.path.join(OD, f"tissue_blocks_thr{thr}.csv"), index=False)
        parts = fwl_parts(X)
        b, t, pr, dfree = pooled(parts, np.ones(len(parts)))
        rng = np.random.default_rng(SEED)
        bb, pp = [], []
        for _ in range(NB):
            w = np.bincount(rng.integers(0, len(parts), len(parts)), minlength=len(parts)).astype(float)
            bk, _, pk, _ = pooled(parts, w); bb.append(bk); pp.append(pk)
        bb, pp = np.array(bb), np.array(pp)
        for i, nm in enumerate(TISSUES):
            rows.append(dict(classes=label, analysis="pooled (LOC-S regression)", tissue=nm, term="depth slope",
                             estimate=b[i], ci_lo=np.percentile(bb[:, i], 2.5), ci_hi=np.percentile(bb[:, i], 97.5),
                             t=t[i], df=dfree, p=2 * stats.t.sf(abs(t[i]), dfree), partial_r=pr[i],
                             partial_r_ci_lo=np.percentile(pp[:, i], 2.5), partial_r_ci_hi=np.percentile(pp[:, i], 97.5),
                             n_voxels=int((cls == i + 1).sum()), n_participants=len(parts)))
        for a, c in (("GM", "WM"), ("GM", "CSF"), ("WM", "CSF")):
            ia, ic = TISSUES.index(a), TISSUES.index(c)
            dd, dp = bb[:, ia] - bb[:, ic], pp[:, ia] - pp[:, ic]
            rows.append(dict(classes=label, analysis="pooled (LOC-S regression)", tissue=f"{a} - {c}", term="depth slope difference",
                             estimate=b[ia] - b[ic], ci_lo=np.percentile(dd, 2.5), ci_hi=np.percentile(dd, 97.5),
                             p=2 * min((dd <= 0).mean(), (dd >= 0).mean()), partial_r=pr[ia] - pr[ic],
                             partial_r_ci_lo=np.percentile(dp, 2.5), partial_r_ci_hi=np.percentile(dp, 97.5),
                             n_participants=len(parts)))
        # (ii) mixed model per tissue
        import statsmodels.formula.api as smf
        X["run_id"] = X.subject + "_" + X.run.astype(str)
        for nm in TISSUES:
            m = smf.mixedlm(f"{nm} ~ C(condition, Treatment('extero')) + c_logdepth + c_lograte", X, groups="subject",
                            vc_formula={"run": "0 + C(run_id)"}).fit(reml=True)
            rows.append(dict(classes=label, analysis="mixed M1 (participant + run intercepts)", tissue=nm, term="depth slope",
                             estimate=m.params["c_logdepth"], ci_lo=m.conf_int().loc["c_logdepth", 0],
                             ci_hi=m.conf_int().loc["c_logdepth", 1], t=m.tvalues["c_logdepth"],
                             p=m.pvalues["c_logdepth"], n_participants=X.subject.nunique()))
        # (iii) per-participant slopes
        P = []
        for s, d in X.groupby("subject"):
            D = np.column_stack([pd.get_dummies(d.run).values, pd.get_dummies(d.condition).values[:, 1:],
                                 d[["c_logdepth", "c_lograte"]].values]).astype(float)
            r = np.linalg.matrix_rank(D)
            if len(d) - r < 3 or r < D.shape[1]:
                continue
            coef = np.linalg.lstsq(D, d[TISSUES].values, rcond=None)[0]
            P.append(dict(subject=s, **{nm: coef[-2, i] for i, nm in enumerate(TISSUES)}))
        P = pd.DataFrame(P)
        for nm in TISSUES:
            tt = stats.ttest_1samp(P[nm], 0)
            rows.append(dict(classes=label, analysis="per-participant OLS", tissue=nm, term="mean depth slope",
                             estimate=P[nm].mean(), t=tt.statistic, df=len(P) - 1, p=tt.pvalue, n_participants=len(P)))
        for a, c in (("GM", "WM"), ("GM", "CSF"), ("WM", "CSF")):
            dd = P[a] - P[c]; tt = stats.ttest_1samp(dd, 0)
            rows.append(dict(classes=label, analysis="per-participant OLS", tissue=f"{a} - {c}", term="paired slope difference",
                             estimate=dd.mean(), ci_lo=dd.mean() - stats.t.isf(.025, len(dd) - 1) * dd.std(ddof=1) / np.sqrt(len(dd)),
                             ci_hi=dd.mean() + stats.t.isf(.025, len(dd) - 1) * dd.std(ddof=1) / np.sqrt(len(dd)),
                             t=tt.statistic, df=len(dd) - 1, p=tt.pvalue, p_wilcoxon=stats.wilcoxon(dd).pvalue,
                             n_participants=len(dd)))
        # voxelwise LOC-S maps by tissue
        sl = mk.transform(os.path.join(g.OUT, "loc_c3", "locs", "slopes", "slope_depth.nii.gz")).ravel()
        tv = mk.transform(os.path.join(g.OUT, "loc_c3", "locs", "slopes", "slope_depth_t_df208.nii.gz")).ravel()
        for c, nm in enumerate(["unclassified"] + TISSUES):
            m = cls == c
            vrows.append(dict(classes=label, tissue=nm, n_voxels=int(m.sum()), median_slope=np.median(sl[m]),
                              q25=np.percentile(sl[m], 25), q75=np.percentile(sl[m], 75), mean_t=tv[m].mean(),
                              pct_negative=100 * (sl[m] < 0).mean(), pct_t_below_m3p3=100 * (tv[m] < -3.34).mean(),
                              pct_t_above_3p3=100 * (tv[m] > 3.34).mean()))
    R = pd.DataFrame(rows); R.to_csv(os.path.join(RD, "EXPLORATORY_LOC_W_tissue.csv"), index=False)
    V = pd.DataFrame(vrows); V.to_csv(os.path.join(RD, "EXPLORATORY_LOC_W_voxel_summary.csv"), index=False)
    pd.set_option("display.width", 250)
    print(R.round(4).to_string()); print(V.round(4).to_string())


if __name__ == "__main__":
    main()
