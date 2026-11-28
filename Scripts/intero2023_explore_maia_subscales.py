#!/usr/bin/env python
"""
intero2023_explore_maia_subscales.py -- EXPLORATORY E18 (deviations.md, "After the update", 2026-11-28):
MAIA subscales and the paced - free (C1) response. Plan §10: "MAIA subscale dissociations (Attention
Regulation vs Noticing, per the IEAT) are exploratory".

  python Scripts/intero2023_explore_maia_subscales.py qc    # label-free: N, subscale distributions, collinearity
  python Scripts/intero2023_explore_maia_subscales.py run   # the logged tests and the descriptive table

Inputs (no new first-level fitting): <sub>_var-base_con-C1_effect (Model A, paced - free, FFX over runs), the
H6 participants (complete MAIA; 46 of 47; sub-065 has none), Data/maia_scores.csv (0-5 metric).
PRIMARY   Attention Regulation and Noticing, each as the single demeaned group covariate on C1 (design:
          intercept + covariate), fitted as H6 (Scripts/intero2023_group.py): nilearn non_parametric_inference,
          sign-flip/permutation voxel max-t, two-sided, 10,000 permutations, seed 20261126, within the IEAT
          ACC sphere (ieat_ACCsphere, the H6 small-volume region). Holm x2 over the two subscales.
SECONDARY The same two tests in the CAREN dACC (Holm x2 within the dACC family), as H6 reports the dACC.
          AR - Noticing: both in one model; the slope difference is tested by reparametrising
          [1, A, N] as [1, (A - N), (A + N)] (the coefficient of A - N is (b_A - b_N)/2, with the same t as the
          contrast b_A - b_N), in the sphere and the dACC, same permutation scheme.
Mask level (alongside every test): OLS of the participant's mask-mean C1 on the centred covariate(s): slope,
95% CI, t, p, Pearson r with Fisher CI.
DESCRIPTIVE all MAIA subscales (the 8 MAIA-2 scales) and the IEAT total x (sphere, dACC, AInsL, AInsR):
          mask-mean Pearson r [Fisher 95% CI] and Spearman rho. No p values.
"""
import os, sys, json, warnings
import numpy as np, pandas as pd, nibabel as nib
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import intero2023_glm_common as g
warnings.simplefilter("ignore")
RD = os.path.join(g.REPO, "Analysis", "results")
TAG = "E18"
SEED, N_PERM = 20261126, 10000
SUBS = ["noticing", "not_distracting", "not_worrying", "attention_regulation", "emotional_awareness",
        "self_regulation", "body_listening", "trusting"]
PRIMARY = ["attention_regulation", "noticing"]
MASKS_TEST = ["ieat_ACCsphere", "caren_dACC"]
MASKS_DESC = ["ieat_ACCsphere", "caren_dACC", "caren_AInsL", "caren_AInsR"]


def sample():
    import intero2023_group as G
    sets, maia, _ = G.subject_sets()
    subs = [s for s in sets["H6"] if os.path.exists(G.fl(s, "base", "C1", "effect"))]
    M = maia.loc[subs, SUBS + ["maia_ieat_total"]].astype(float)
    assert M.notna().all().all()
    return subs, M


def holm(p):
    p = np.asarray(p, float); o = np.argsort(p); adj = np.empty(len(p)); mx = 0
    for i, k in enumerate(o):
        mx = max(mx, (len(p) - i) * p[k]); adj[k] = min(1.0, mx)
    return adj


def qc():
    subs, M = sample()
    print("N", len(subs))
    print(M.describe().round(3).to_string())
    print("r(attention_regulation, noticing) = %.3f" % M.attention_regulation.corr(M.noticing))
    print(M.corr().round(2).to_string())


def fisher_ci(r, n):
    z = np.arctanh(r); se = 1 / np.sqrt(n - 3)
    return float(np.tanh(z - 1.96 * se)), float(np.tanh(z + 1.96 * se))


def run():
    from nilearn.maskers import NiftiMasker
    from nilearn.glm.second_level import non_parametric_inference
    from nilearn.image import math_img
    import intero2023_group as G
    subs, M = sample(); n = len(subs)
    imgs = [nib.load(G.fl(s, "base", "C1", "effect")) for s in subs]
    mm = {roi: G.roi_mean(imgs, G.ROI(roi)) for roi in MASKS_DESC}
    cen = lambda v: v - v.mean()
    A, Nn = cen(M.attention_regulation.values), cen(M.noticing.values)
    models = {"attention_regulation": pd.DataFrame({"intercept": 1.0, "cov": A}),
              "noticing": pd.DataFrame({"intercept": 1.0, "cov": Nn}),
              "AR_minus_noticing": pd.DataFrame({"intercept": 1.0, "cov": A - Nn, "sum": A + Nn})}
    rows = []
    for name, dm in models.items():
        for roi in MASKS_TEST:
            rmask = nib.load(G.ROI(roi)).get_fdata() > 0
            lp = non_parametric_inference(imgs, design_matrix=dm, second_level_contrast="cov", mask=G.ROI(roi),
                                          n_perm=N_PERM, two_sided_test=True, random_state=SEED, n_jobs=G.N_JOBS)
            tmap = G.ols_t(imgs, dm, "cov", G.ROI(roi))
            lpv = lp.get_fdata()[rmask]; tv = tmap.get_fdata()[rmask]
            k = int(np.nanargmax(np.abs(tv))); ijk = np.argwhere(rmask)[k]
            pmin = float(10 ** -np.nanmax(lpv))
            # mask-mean OLS
            y = mm[roi]; X = dm.values.astype(float)
            B, *_ = np.linalg.lstsq(X, y, rcond=None); R = y - X @ B; df = n - X.shape[1]
            s2 = (R ** 2).sum() / df; V = s2 * np.linalg.inv(X.T @ X)
            scale = 2.0 if name == "AR_minus_noticing" else 1.0       # report b_A - b_N, not (b_A - b_N)/2
            b, se = scale * B[1], scale * np.sqrt(V[1, 1]); tcrit = stats.t.ppf(.975, df)
            r = float(np.corrcoef(y, X[:, 1])[0, 1]) if X.shape[1] == 2 else np.nan
            rl, rh = fisher_ci(r, n) if np.isfinite(r) else (np.nan, np.nan)
            rows.append(dict(analysis=f"EXPLORATORY {TAG}", model=name,
                             role=("primary" if roi == "ieat_ACCsphere" and name in PRIMARY else "secondary"),
                             roi=roi, N=n, peak_abs_t_signed=round(float(tv[k]), 3),
                             peak_mni=[round(float(c), 1) for c in nib.affines.apply_affine(tmap.affine, ijk)],
                             p_fwe=pmin, n_vox_p_lt_05=int((lpv > -np.log10(0.05)).sum()),
                             maskmean_slope=float(b), maskmean_slope_lo=float(b - tcrit * se),
                             maskmean_slope_hi=float(b + tcrit * se), maskmean_t=float(b / se),
                             maskmean_p=float(2 * stats.t.sf(abs(b / se), df)),
                             maskmean_r=r, maskmean_r_lo=rl, maskmean_r_hi=rh, n_perm=N_PERM, seed=SEED))
            print({k_: rows[-1][k_] for k_ in ("model", "roi", "peak_abs_t_signed", "p_fwe", "maskmean_slope", "maskmean_r")}, flush=True)
    R = pd.DataFrame(rows); R["p_holm"] = np.nan
    for roi in MASKS_TEST:
        ix = R.index[(R.roi == roi) & R.model.isin(PRIMARY)]
        R.loc[ix, "p_holm"] = holm(R.loc[ix, "p_fwe"].values)
    R.to_csv(os.path.join(RD, f"EXPLORATORY_{TAG}_tests.csv"), index=False)
    # descriptive table
    drows = []
    for sc in SUBS + ["maia_ieat_total"]:
        x = M[sc].values
        for roi in MASKS_DESC:
            r = float(np.corrcoef(mm[roi], x)[0, 1]); lo, hi = fisher_ci(r, n)
            drows.append(dict(subscale=sc, roi=roi, N=n, pearson_r=r, r_ci95_lo=lo, r_ci95_hi=hi,
                              spearman_rho=float(stats.spearmanr(mm[roi], x).statistic),
                              subscale_mean=float(x.mean()), subscale_sd=float(x.std(ddof=1))))
    D = pd.DataFrame(drows)
    D.to_csv(os.path.join(RD, f"EXPLORATORY_{TAG}_descriptive.csv"), index=False)
    json.dump(dict(N=n, subjects=subs, r_AR_noticing=float(np.corrcoef(A, Nn)[0, 1])),
              open(os.path.join(RD, f"EXPLORATORY_{TAG}_subjects.json"), "w"), indent=1)
    print(R[["model", "roi", "role", "peak_abs_t_signed", "p_fwe", "p_holm", "maskmean_slope", "maskmean_slope_lo",
             "maskmean_slope_hi", "maskmean_r"]].to_string())
    print(D.pivot(index="subscale", columns="roi", values="pearson_r").round(2).to_string())


if __name__ == "__main__":
    {"qc": qc, "run": run}[sys.argv[1]]()
