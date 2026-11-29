#!/usr/bin/env python
"""
intero2023_explore_h2_samesample.py -- POST-HOC E16c (deviations.md, 2026-11-28): is the E16 sensitivity
result (confidence adjusted for arousal, AInsR p x3 .003, N 43 / 75 runs) due to the arousal adjustment or
to its run subset? Registered H2 (confidence alone, Model B, N 44 / 83 runs) gave AInsR p x3 .17.

  python Scripts/intero2023_explore_h2_samesample.py ffx      # participant FFX of the stored per-run H2 maps
  python Scripts/intero2023_explore_h2_samesample.py group    # tests in the H2 masks + paired comparison

Maps compared (all var-base, 6 mm, CAREN AInsL / AInsR / dACC):
  E16c3same  registered Model B confidence (per-run C3 maps written by intero2023_firstlevel.py, unchanged),
             FFX over exactly the 75 runs eligible for the E16 sensitivity model (43 participants).
  C3 (43)    the registered H2 participant maps (all their H2 runs) for the same 43 participants.
  E16confadj the E16 sensitivity map (confidence + arousal in one Model B design), for reference.
Tests: (a) E16's sensitivity form, two-sided, seed 20261128; (b) registered H2 form, one-sided positive,
seed 20261126. 10,000 sign-flip permutations, voxel max-t, Bonferroni x3. Paired mask-mean difference
E16confadj - E16c3same (descriptive).
"""
import os, sys, json, warnings
import numpy as np, pandas as pd
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import intero2023_glm_common as g
warnings.simplefilter("ignore")
RD = os.path.join(g.REPO, "Analysis", "results")
H3 = ["caren_AInsL", "caren_AInsR", "caren_dACC"]
FL = os.path.join(g.OUT, "firstlevel")


def runs():
    d = pd.read_csv(os.path.join(RD, "EXPLORATORY_E16_design_qc_runs.csv"))
    return d[d.J_eligible][["subject", "entity"]].reset_index(drop=True)


def ffx():
    from nilearn.maskers import NiftiMasker
    from intero2023_firstlevel import ffx as ffx_
    R = runs(); print("runs", len(R), "participants", R.subject.nunique())
    mk = NiftiMasker(mask_img=g.GROUP_MASK, standardize=False).fit()
    for sub, d in R.groupby("subject"):
        pairs = []
        for e in d.entity:
            k = e.split("_")[-1]
            ef = os.path.join(FL, sub, f"{sub}_{k}_var-base_con-C3_effect.nii.gz")
            vf = os.path.join(FL, sub, f"{sub}_{k}_var-base_con-C3_variance.nii.gz")
            pairs.append((mk.transform(ef).ravel(), mk.transform(vf).ravel()))
        e, v = ffx_(pairs)
        assert (v > 0).all(), sub
        for arr, kind in ((e, "effect"), (v, "variance")):
            g.save_float32(mk.inverse_transform(arr), os.path.join(FL, sub, f"{sub}_var-base_con-E16c3same_{kind}.nii.gz"))
        print(sub, len(pairs), flush=True)


def group():
    import nibabel as nib
    from nilearn.maskers import NiftiMasker
    from nilearn.image import math_img
    from nilearn.glm.second_level import non_parametric_inference
    import intero2023_group as G
    from intero2023_explore_awareness import jzs_bf10
    subs = sorted(runs().subject.unique())
    h2 = json.load(open(os.path.join(RD, "H2_var-base_set-all_subjects.json")))["subjects"]
    sets = {"E16c3same": subs, "C3": subs, "E16confadj": subs, "C3_H2all": h2}
    forms = [("E16 sensitivity form (two-sided)", True, 20261128), ("registered H2 form (one-sided +)", False, 20261126)]
    rows, mm = [], {}
    for con, ss in sets.items():
        conname = "C3" if con == "C3_H2all" else con
        files = [G.fl(s, "base", conname, "effect") for s in ss]
        assert all(os.path.exists(f) for f in files), con
        imgs = [nib.load(f) for f in files]
        dm = pd.DataFrame({"intercept": np.ones(len(files))})
        for roi in H3:
            mk = NiftiMasker(mask_img=G.ROI(roi)).fit()
            y = np.array([mk.transform(f).mean() for f in files]); mm[(con, roi)] = pd.Series(y, index=ss)
            rmask = nib.load(G.ROI(roi)).get_fdata() > 0
            for form, two, seed in forms:
                if con == "C3_H2all" and two:
                    continue
                lp = non_parametric_inference(imgs, design_matrix=dm, second_level_contrast="intercept",
                                              mask=G.ROI(roi), n_perm=G.N_PERM, two_sided_test=two,
                                              random_state=seed, n_jobs=G.N_JOBS)
                tv = G.ols_t(imgs, dm, "intercept", G.ROI(roi)).get_fdata()[rmask]
                lpv = lp.get_fdata()[rmask]; pmin = float(10 ** -np.nanmax(lpv))
                tt = stats.ttest_1samp(y, 0)
                row = dict(analysis="POST-HOC E16c", map=con, form=form, roi=roi, N=len(ss),
                           peak_t=round(float(tv[np.nanargmax(np.abs(tv) if two else tv)]), 3),
                           p_fwe=pmin, p_fwe_bonf3=min(1.0, 3 * pmin),
                           n_vox_p_lt_05=int((lpv > -np.log10(0.05)).sum()),
                           mask_mean=float(y.mean()), mask_mean_dz=float(y.mean() / y.std(ddof=1)),
                           mask_mean_t=float(tt.statistic), BF01_r0707=1 / jzs_bf10(tt.statistic, len(y), 0.707),
                           seed=seed, n_perm=G.N_PERM)
                rows.append(row)
                print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in row.items()
                       if k in ("map", "form", "roi", "N", "peak_t", "p_fwe_bonf3", "n_vox_p_lt_05", "mask_mean_dz")}, flush=True)
    pd.DataFrame(rows).to_csv(os.path.join(RD, "EXPLORATORY_E16c_h2_samesample.csv"), index=False)
    pr = []
    for roi in H3:
        for a, b in (("E16confadj", "E16c3same"), ("E16c3same", "C3"), ("C3", "C3_H2all")):
            ya, yb = mm[(a, roi)], mm[(b, roi)]
            ix = ya.index.intersection(yb.index); dd = ya[ix] - yb[ix]
            se = dd.std(ddof=1) / np.sqrt(len(dd)); tc = stats.t.ppf(.975, len(dd) - 1)
            pr.append(dict(roi=roi, a=a, b=b, N=len(ix), mean_a=ya[ix].mean(), mean_b=yb[ix].mean(),
                           diff=dd.mean(), ci_lo=dd.mean() - tc * se, ci_hi=dd.mean() + tc * se,
                           dz=dd.mean() / dd.std(ddof=1) if dd.std() > 0 else np.nan,
                           r_ab=float(np.corrcoef(ya[ix], yb[ix])[0, 1])))
    P = pd.DataFrame(pr); P.to_csv(os.path.join(RD, "EXPLORATORY_E16c_paired.csv"), index=False)
    print(P.round(4).to_string())


if __name__ == "__main__":
    {"ffx": ffx, "group": group}[sys.argv[1]]()
