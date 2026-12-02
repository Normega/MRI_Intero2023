#!/usr/bin/env python
"""
intero2023_loc_o.py -- EXPLORATORY LOC-O (Preregistration/localizer_deviations.md, 2026-12-01): MAIA x localizer
contrasts in the leave-one-out H6 pregenual ACC cluster (defined from breathing-run data only, E9a-LOO's rule).

  python Scripts/intero2023_loc_o.py    -> Analysis/results/EXPLORATORY_LOC_O_maia_pgacc.csv
"""
import os, sys, warnings
import numpy as np, pandas as pd, nibabel as nib
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import intero2023_loc_common as L
import intero2023_explore_maia_conf as E9
g = L.g
warnings.simplefilter("ignore")
RD = os.path.join(g.REPO, "Analysis", "results")
SEED = 20261201


def main():
    s, maia, _ = L.participant_sets()
    gm_img = nib.load(g.GROUP_MASK); gmask = gm_img.get_fdata() > 0
    peak_ijk = tuple(np.round(nib.affines.apply_affine(np.linalg.inv(gm_img.affine), E9.PEAK)).astype(int))
    # breathing-run H6 sample (as E9: C1 maps present and MAIA present)
    bsubs = [x for x in maia.index if os.path.exists(E9.fl(x, "C1")) and pd.notna(maia.loc[x, "maia_ieat_total"])]
    Y = E9.load_masked(bsubs, "C1", gmask)
    mx = maia.loc[bsubs, "maia_ieat_total"].astype(float).values
    full, _, _ = E9.fold_cluster(E9.ols_t_vec(Y, mx), gmask, len(bsubs) - 2, gm_img.affine, peak_ijk, E9.PEAK)
    print("H6 sample", len(bsubs), "full-sample cluster", int(full.sum()), "voxels (H6 reported 687)", flush=True)
    sets = {"C1": s["L3"], "C4": [x for x in s["all"] if x in maia.index and pd.notna(maia.loc[x, "maia_ieat_total"])],
            "C5": [x for x in s["intero"] if x in maia.index and pd.notna(maia.loc[x, "maia_ieat_total"])]}
    everyone = sorted(set().union(*sets.values()))
    cl = {}
    for x in everyone:
        if x not in bsubs:
            cl[x] = (full, "full (not in H6 sample)"); continue
        keep = [i for i, b in enumerate(bsubs) if b != x]
        c, dist, _ = E9.fold_cluster(E9.ols_t_vec(Y[keep], mx[keep]), gmask, len(keep) - 2, gm_img.affine, peak_ijk, E9.PEAK)
        cl[x] = (c, "loo") if c is not None else (None, "empty")
    sizes = [int(c.sum()) for c, k in cl.values() if c is not None]
    n_empty = sum(k == "empty" for _, k in cl.values())
    rows = []
    for con, subs in sets.items():
        loo = np.array([nib.load(L.fl_name(x, "joint", 6, "base", con, "effect")).get_fdata(dtype=np.float32)[cl[x][0]].mean()
                        if cl[x][0] is not None else np.nan for x in subs])
        fv = np.array([nib.load(L.fl_name(x, "joint", 6, "base", con, "effect")).get_fdata(dtype=np.float32)[full].mean()
                       for x in subs])
        m = maia.loc[subs, "maia_ieat_total"].astype(float).values
        for kind, v in (("loo cluster", loo), ("full-sample cluster", fv)):
            ok = np.isfinite(v)
            rng = np.random.default_rng(SEED)
            rho, p = E9.perm_corr(E9.rank(v[ok]), E9.rank(m[ok]), rng)
            r = stats.pearsonr(v[ok], m[ok]).statistic
            t1 = stats.ttest_1samp(v[ok], 0)
            rows.append(dict(contrast=con, cluster=kind, n=int(ok.sum()), spearman_rho=rho, p_perm=p, pearson_r=r,
                             bf10_s1=E9.jzs_corr_bf10(r, int(ok.sum()), 1.0),
                             slope_per_maia_point=np.polyfit(m[ok], v[ok], 1)[0], mean_effect=v[ok].mean(),
                             t_mean=t1.statistic, p_mean=t1.pvalue, n_empty_folds=n_empty,
                             fold_size_min=min(sizes), fold_size_median=float(np.median(sizes)), fold_size_max=max(sizes)))
    R = pd.DataFrame(rows)
    R["role"] = np.where((R.contrast == "C1") & (R.cluster == "loo cluster"), "primary",
                         np.where(R.cluster == "loo cluster", "secondary", "reported"))
    R["p_holm2"] = np.nan
    ix = R.index[R.role == "secondary"]
    o = R.loc[ix, "p_perm"].sort_values()
    adj = np.minimum(1, np.maximum.accumulate(o.values * np.array([2, 1])))
    R.loc[o.index, "p_holm2"] = adj
    R.to_csv(os.path.join(RD, "EXPLORATORY_LOC_O_maia_pgacc.csv"), index=False)
    print(R.round(4).to_string())


if __name__ == "__main__":
    main()
