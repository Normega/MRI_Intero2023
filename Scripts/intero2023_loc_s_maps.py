#!/usr/bin/env python
"""
intero2023_loc_s_maps.py -- EXPLORATORY LOC-S (Preregistration/localizer_deviations.md, 2026-12-09,
"whole-brain contrast maps at equal breathing depth and rate"). Logged and committed (988a8f9)
before any whole-brain block beta was computed.

  python Scripts/intero2023_loc_s_maps.py betas    # LOC-G LSA block betas in the whole group mask
  python Scripts/intero2023_loc_s_maps.py adjust   # pooled within-person depth / rate slopes; per-participant contrasts
  python Scripts/intero2023_loc_s_maps.py group    # one-sample permutation maps (as H1)
  python Scripts/intero2023_loc_s_maps.py tables   # clusters, mask shares, checks

Blocks: the LOC-G set (block_model_table.csv). Adjustment per voxel:
  beta ~ run FE + participant x condition FE + c_logdepth + c_lograte   (FWL; common slopes)
  adjusted beta = beta - b_depth * c_logdepth - b_rate * c_lograte.
Intermediates and maps: $OUT/loc_c3/locs/ (outside the repo).
Tables: Analysis/results/EXPLORATORY_LOC_S_{checks,clusters,masks}.csv.
"""
import os, sys, json, warnings
import numpy as np, pandas as pd
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import intero2023_loc_common as L
import intero2023_loc_depth_c1 as D
import intero2023_loc_block_physio as BP
g = L.g
warnings.simplefilter("ignore")

RD = os.path.join(g.REPO, "Analysis", "results")
OD = os.path.join(g.OUT, "loc_c3", "locs")
PFX = "EXPLORATORY_LOC_S_"
CONTRASTS = {"intero_minus_extero": ("intero", "extero"),
             "match_minus_extero": ("match", "extero"),
             "match_minus_intero": ("match", "intero")}
N_PERM, SEED = 10000, 20261126
L1_PEAKS = {"L1+ midline (posterior thalamus / cistern)": (4, -32, 10),
            "L1+ left posterior WM": (-22, -44, 18),
            "L1+ right posterior WM": (34, -66, 10),
            "L1+ left occipital fusiform": (-26, -74, -18)}


def masker():
    from nilearn.maskers import NiftiMasker
    return NiftiMasker(mask_img=g.GROUP_MASK, standardize=False).fit()


def betas_one(sub, run, n_vol):
    from nilearn.maskers import NiftiMasker
    from nilearn.glm.first_level.first_level import mean_scaling
    from intero2023_firstlevel import fit
    f = os.path.join(OD, "betas", f"{sub}_run-{int(run)}.npz")
    if os.path.exists(f):
        return f
    mk = NiftiMasker(mask_img=g.GROUP_MASK, smoothing_fwhm=6, standardize=False).fit()
    y = mk.transform(g.bold_path(sub, L.entity(run)))
    assert y.shape[0] == n_vol
    y, _ = mean_scaling(y, axis=0)
    ev, key = BP.lsa_events(sub, run, n_vol)
    cf = L.read_confounds(sub, run, n_vol, ())
    dm = L.design(ev, cf, n_vol, L.HP_PRIMARY)
    specs = {c: {c: 1.0} for c in dm.columns if c.startswith("blk")}
    out, dof = fit(y, dm, specs)
    E = np.stack([out["blk%02d" % int(k.block_index)][0] for k in key.itertuples()]).astype(np.float32)
    np.savez(f, effect=E, block_index=key.block_index.values.astype(int), condition=key.condition.values.astype(str))
    return f


def betas():
    from joblib import Parallel, delayed
    os.makedirs(os.path.join(OD, "betas"), exist_ok=True)
    X = pd.read_csv(os.path.join(BP.OD, "block_model_table.csv"))
    runs = X[["subject", "run"]].drop_duplicates().merge(L.run_list(), on=["subject", "run"])
    print("participants", runs.subject.nunique(), "runs", len(runs), "blocks", len(X))
    Parallel(n_jobs=8, verbose=5)(delayed(betas_one)(r.subject, int(r.run), int(r.n_vol)) for r in runs.itertuples())


def load_blocks():
    X = pd.read_csv(os.path.join(BP.OD, "block_model_table.csv"))
    Y = []
    for (s, r), d in X.groupby(["subject", "run"], sort=False):
        z = np.load(os.path.join(OD, "betas", f"{s}_run-{int(r)}.npz"), allow_pickle=True)
        pos = {int(b): i for i, b in enumerate(z["block_index"])}
        for b in d.itertuples():
            assert z["condition"][pos[int(b.block_index)]] == b.condition
        Y.append((d.index.values, z["effect"][[pos[int(b)] for b in d.block_index]]))
    order = np.concatenate([i for i, _ in Y])
    Yall = np.empty((len(X), Y[0][1].shape[1]), np.float32)
    Yall[order] = np.concatenate([y for _, y in Y])
    return X, Yall


def adjust():
    X, Y = load_blocks()
    run_id = X.subject + "_" + X.run.astype(str)
    cell = X.subject + "_" + X.condition
    F = np.column_stack([pd.get_dummies(run_id).values, pd.get_dummies(cell).values]).astype(float)
    Q, s, _ = np.linalg.svd(F, full_matrices=False); Q = Q[:, s > 1e-8 * s[0]]
    res = lambda A: A - Q @ (Q.T @ A)
    C = X[["c_logdepth", "c_lograte"]].values
    Cr = res(C); Yr = res(Y.astype(np.float64))
    Bslope = np.linalg.solve(Cr.T @ Cr, Cr.T @ Yr)          # 2 x V: depth, rate slopes per voxel
    dfree = len(X) - Q.shape[1] - 2
    sig2 = ((Yr - Cr @ Bslope) ** 2).sum(0) / dfree
    se = np.sqrt(np.outer(np.diag(np.linalg.inv(Cr.T @ Cr)), sig2))
    Yadj = (Y - C @ Bslope).astype(np.float32)
    mk = masker()
    os.makedirs(os.path.join(OD, "slopes"), exist_ok=True)
    for i, nm in enumerate(["depth", "rate"]):
        g.save_float32(mk.inverse_transform(Bslope[i]), os.path.join(OD, "slopes", f"slope_{nm}.nii.gz"))
        g.save_float32(mk.inverse_transform(Bslope[i] / se[i]), os.path.join(OD, "slopes", f"slope_{nm}_t_df{dfree}.nii.gz"))
    meta = dict(n_blocks=len(X), n_fe=int(Q.shape[1]), df_slopes=int(dfree), contrasts={})
    for name, (a, b) in CONTRASTS.items():
        for kind, M in (("unadj", Y), ("equal", Yadj)):
            od = os.path.join(OD, "contrasts", f"{name}_{kind}"); os.makedirs(od, exist_ok=True)
            subs = []
            for s, d in X.groupby("subject"):
                ia, ib = d.index[d.condition == a], d.index[d.condition == b]
                if len(ia) and len(ib):
                    g.save_float32(mk.inverse_transform(M[ia].mean(0) - M[ib].mean(0)), os.path.join(od, f"{s}.nii.gz"))
                    subs.append(s)
            meta["contrasts"][f"{name}_{kind}"] = subs
    json.dump(meta, open(os.path.join(OD, "adjust_meta.json"), "w"), indent=1)
    print({k: len(v) for k, v in meta["contrasts"].items()}, "df", dfree)


def group():
    from nilearn.glm.second_level import non_parametric_inference
    meta = json.load(open(os.path.join(OD, "adjust_meta.json")))
    for name, subs in meta["contrasts"].items():
        gd = os.path.join(OD, "group", name); os.makedirs(gd, exist_ok=True)
        if os.path.exists(os.path.join(gd, "wholebrain_logp_max_size.nii.gz")):
            continue
        imgs = [os.path.join(OD, "contrasts", name, f"{s}.nii.gz") for s in subs]
        dm = pd.DataFrame({"intercept": np.ones(len(imgs))})
        wb = non_parametric_inference(imgs, design_matrix=dm, second_level_contrast="intercept",
                                      mask=g.GROUP_MASK, n_perm=N_PERM, two_sided_test=True,
                                      threshold=0.002, random_state=SEED, n_jobs=int(os.environ.get("GROUP_NJOBS", "12")))
        for k in ("t", "logp_max_size"):
            g.save_float32(wb[k], os.path.join(gd, f"wholebrain_{k}.nii.gz"))
        print("done", name, len(subs))


def tables():
    import nibabel as nib
    from scipy import ndimage
    from nilearn import image, datasets
    meta = json.load(open(os.path.join(OD, "adjust_meta.json")))
    X, Y = load_blocks()
    # check: new betas reproduce the LOC-G mask means
    M, ref = BP.masks(); mk = masker()
    lin = np.flatnonzero(nib.load(g.GROUP_MASK).get_fdata().ravel() > 0)
    idx = {r: np.flatnonzero(np.isin(lin, np.flatnonzero(m.ravel()))) for r, m in M.items()}
    T = pd.read_csv(os.path.join(BP.OD, "block_betas.csv"))
    chk = []
    for r, ix in idx.items():
        new = Y[:, ix].mean(1)
        rr = np.corrcoef(new, X[r].values)[0, 1]
        chk.append(dict(check="whole-mask LSA beta mask mean vs LOC-G block beta", roi=r, n=len(X), value=rr,
                        max_abs_diff=float(np.abs(new - X[r].values).max())))
    chk.append(dict(check="df of pooled slopes", roi="", n=meta["n_blocks"], value=meta["df_slopes"], max_abs_diff=np.nan))
    for k, v in meta["contrasts"].items():
        chk.append(dict(check="participants: " + k, roi="", n=len(v), value=np.nan, max_abs_diff=np.nan))
    pd.DataFrame(chk).to_csv(os.path.join(RD, PFX + "checks.csv"), index=False)
    print(pd.DataFrame(chk).round(4).to_string())
    # mask means: unadjusted vs equal breathing
    rows = []
    for name in CONTRASTS:
        for kind in ("unadj", "equal"):
            subs = meta["contrasts"][f"{name}_{kind}"]
            v = np.stack([mk.transform(os.path.join(OD, "contrasts", f"{name}_{kind}", f"{s}.nii.gz")).ravel() for s in subs])
            for r, ix in idx.items():
                y = v[:, ix].mean(1); n = len(y); se = y.std(ddof=1) / np.sqrt(n)
                rows.append(dict(contrast=name, map=kind, roi=r, n=n, mean=y.mean(), se=se, t=y.mean() / se,
                                 p=2 * stats.t.sf(abs(y.mean() / se), n - 1)))
    Mt = pd.DataFrame(rows)
    w = Mt.pivot_table(index=["contrast", "roi"], columns="map", values="mean")
    Mt = Mt.merge((1 - w.equal / w.unadj).rename("share_removed").reset_index(), on=["contrast", "roi"])
    Mt.to_csv(os.path.join(RD, PFX + "masks.csv"), index=False)
    print(Mt.round(4).to_string())
    # clusters
    ho = datasets.fetch_atlas_harvard_oxford("sub-maxprob-thr25-2mm"); hc = datasets.fetch_atlas_harvard_oxford("cort-maxprob-thr25-2mm")
    TP = os.path.join(os.environ.get("FSLDIR", "/home/normega/fsl"), "data", "standard", "tissuepriors", "avg152T1_%s.img")
    out = []
    for name, subs in meta["contrasts"].items():
        gd = os.path.join(OD, "group", name)
        timg = nib.load(os.path.join(gd, "wholebrain_t.nii.gz")); t = timg.get_fdata()
        lp = nib.load(os.path.join(gd, "wholebrain_logp_max_size.nii.gz")).get_fdata()
        P = {k: image.resample_to_img(TP % k, timg, interpolation="linear", force_resample=True, copy_header=True).get_fdata() for k in ("gray", "white", "csf")}
        H = {a: image.resample_to_img(at.maps, timg, interpolation="nearest", force_resample=True, copy_header=True).get_fdata().astype(int) for a, at in (("sub", ho), ("cort", hc))}
        thr = stats.t.isf(0.001, len(subs) - 1)
        for sgn in (1, -1):
            lab, k = ndimage.label(sgn * t > thr, structure=ndimage.generate_binary_structure(3, 1))
            for c in range(1, k + 1):
                v = lab == c
                ijk = np.unravel_index(np.argmax(np.where(v, sgn * t, -np.inf)), t.shape)
                pf = float(10 ** -lp[ijk])
                if pf >= 0.05:
                    continue
                xyz = nib.affines.apply_affine(timg.affine, ijk)
                out.append(dict(map=name, sign="+" if sgn > 0 else "-", n=len(subs), size_vox=int(v.sum()),
                                peak_t=float(t[ijk]), peak_x=xyz[0], peak_y=xyz[1], peak_z=xyz[2], p_fwe=pf,
                                sub_label=ho.labels[H["sub"][ijk]], cort_label=hc.labels[H["cort"][ijk]],
                                frac_gm=float(P["gray"][v].mean()), frac_wm=float(P["white"][v].mean()),
                                frac_csf=float(P["csf"][v].mean())))
        for lbl, xyz in L1_PEAKS.items():
            ijk = tuple(np.round(np.linalg.inv(timg.affine) @ np.r_[xyz, 1])[:3].astype(int))
            out.append(dict(map=name, sign="L1 peak", n=len(subs), size_vox=np.nan, peak_t=float(t[ijk]),
                            peak_x=xyz[0], peak_y=xyz[1], peak_z=xyz[2], p_fwe=float(10 ** -lp[ijk]),
                            sub_label=lbl, cort_label="", frac_gm=np.nan, frac_wm=np.nan, frac_csf=np.nan))
    C = pd.DataFrame(out); C.to_csv(os.path.join(RD, PFX + "clusters.csv"), index=False)
    print(C.round(3).to_string())


if __name__ == "__main__":
    {"betas": betas, "adjust": adjust, "group": group, "tables": tables}[sys.argv[1]]()
