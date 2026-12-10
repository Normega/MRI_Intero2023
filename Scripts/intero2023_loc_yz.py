#!/usr/bin/env python
"""
intero2023_loc_yz.py -- EXPLORATORY LOC-Y (does delayed breathing account for the block depth slope?) and LOC-Z
(is the ventricular depth slope smoothing spillover or a compartment signal?), Preregistration/localizer_deviations.md,
2026-12-10. Logged and committed before any LOC-Y / LOC-Z value was computed.

  python Scripts/intero2023_loc_yz.py counts    # label-free: masks, segment / FD / RVT coverage
  python Scripts/intero2023_loc_yz.py overlap   # step 1 (i): within-run R2 of depth on block means of lagged RVT
  python Scripts/intero2023_loc_yz.py b0        # step 1 (ii): LSA design fitted to fMRIPrep csf / WM / global
  python Scripts/intero2023_loc_yz.py refit     # step 2: one BOLD load per localizer run, every variant
  python Scripts/intero2023_loc_yz.py epochs    # LOC-Y epoch arm (E21 epoch set) + E27 rating-window betas
  python Scripts/intero2023_loc_yz.py tables    # per-block tables, kernels, commonality, whole-brain summary
  Rscript Scripts/intero2023_loc_yz_mixed.R     # M0 / M1, bootstrap ratio CIs, timing, carry-over, LOC-Z

Localizer: the LOC-G block set (35 participants, 62 runs, 338 blocks), LSA as intero2023_loc_block_physio.betas_one
(PSC per run, SPM HRF, 200 s DCT, swc7p base nuisance, AR(1)). Variants:
  base   6 mm (check against LOC-G)            A1   base + rvt_rrf_z
  A2     base + rvt_z at causal lags 0, 4, 8, 12, 16, 20 s (BOLD at t sees RVT at t - lag); also whole brain
  A2pl   base + rvt_z at acausal shifts -4 ... -20 s (BOLD at t sees RVT at t + 4 ... t + 20 s)
  split  each block split into 3-15 s and 15 s-end regressors (0-3 s of every block: one shared regressor)
  B      ROI-mean time series (individual ventricle core, periventricular ring, cortical GM probseg >= .9, plus
         CAREN and Harvard-Oxford cortex), 2 x 2: smoothing 0 / 6 mm x csf + white_matter regressors in / out
rvt_z is sampled at volume start (design frame times are mid-volume, 1 s later); its NaN volumes are 0 in the sheets.
Per-run outputs stay outside the repo: $OUT/loc_c3/locyz/. Group tables: Analysis/results/EXPLORATORY_LOC_{Y,Z}_*.csv.
"""
import os, sys, json, warnings
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import intero2023_loc_common as L
import intero2023_loc_depth_c1 as D
import intero2023_loc_block_physio as BP
g = L.g
warnings.simplefilter("ignore")

RD = os.path.join(g.REPO, "Analysis", "results")
OD = os.path.join(g.OUT, "loc_c3", "locyz")
SEED, NB = 20261210, 2000
TR = g.TR
LAGS = (0, 4, 8, 12, 16, 20)
PLACEBO = (-4, -8, -12, -16, -20)
EARLY, LATE = (3.0, 15.0), 15.0
CAREN = ["caren_AInsL", "caren_AInsR", "caren_dACC"]
GM = D.GM
TISSUE = ["vent_core", "vent_ring", "gm_prob"]
HO_VENT = [3, 14]
E_ROIS = ["caren_PIns", "caren_COper", "caren_SM", "cortex_gm", "caren_AInsL", "caren_AInsR", "caren_dACC",
          "ieat_ACCsphere"]


def lagname(l):
    return "rvt_lag%02d" % l if l >= 0 else "rvt_lead%02d" % -l


def shifted(x, lag):
    """BOLD at volume t sees x at t - lag (lag > 0 causal, < 0 acausal); out-of-run volumes are 0."""
    k = int(round(lag / TR)); x = np.asarray(x, float)
    if k == 0:
        return x.copy()
    if k > 0:
        return np.r_[np.zeros(k), x[:-k]]
    return np.r_[x[-k:], np.zeros(-k)]


def lag_frame(x, lags):
    return pd.DataFrame({lagname(l): shifted(x, l) for l in lags})


# --------------------------------------------------------------------------- masks
def ho_img():
    import nibabel as nib
    from nilearn import image
    ref = nib.load(g.GROUP_MASK)
    return image.resample_to_img(D.HO, ref, interpolation="nearest", force_resample=True,
                                 copy_header=True).get_fdata(), ref


def group_masks():
    """LOC-G masks (CAREN AInsL / AInsR / dACC and Harvard-Oxford cortex, in the group mask)."""
    M, ref = BP.masks()
    return M, ref


def individual_masks(sub, ho=None):
    """Ventricle core: CSF probseg >= .9, eroded one voxel, in the Harvard-Oxford lateral ventricles.
    Ring: voxels within 2 voxels of the core (6-connected dilation x 2), core excluded.
    gm_prob: GM probseg >= .9 in the Harvard-Oxford cerebral cortex. All within the group mask."""
    import nibabel as nib
    from scipy import ndimage
    if ho is None:
        ho, _ = ho_img()
    bm = nib.load(g.GROUP_MASK).get_fdata() > 0
    pth = lambda k: os.path.join(g.FMRIPREP, sub, "anat", f"{sub}_{g.SPACE}_label-{k}_probseg.nii.gz")
    csf = nib.load(pth("CSF")).get_fdata() >= 0.9
    gmp = nib.load(pth("GM")).get_fdata() >= 0.9
    core = ndimage.binary_erosion(csf) & np.isin(ho, HO_VENT) & bm
    ring = ndimage.binary_dilation(core, iterations=2) & ~core & bm
    gm = gmp & np.isin(ho, D.HO_CORTEX) & bm
    return {"vent_core": core, "vent_ring": ring, "gm_prob": gm}


def block_frame():
    """LOC-G blocks with onset / duration and the run-centred covariates (block_model_table.csv)."""
    B = BP.block_set().reset_index(drop=True)
    X = pd.read_csv(os.path.join(BP.OD, "block_model_table.csv")).merge(
        B[["subject", "run", "block_index", "onset", "duration"]], on=["subject", "run", "block_index"], validate="1:1")
    assert len(X) == 338 and X.subject.nunique() == 35
    return X


def runs_of(X):
    return X[["subject", "run"]].drop_duplicates().merge(L.run_list(), on=["subject", "run"])


def block_fd(sub, run, n_vol, blocks):
    """Block mean framewise displacement over the volumes whose mid-time falls in [onset, onset + duration)."""
    cf = pd.read_csv(L.sheet_path(sub, run), sep="\t")
    fd = cf.framewise_displacement.values.astype(float)
    vt = TR * (np.arange(n_vol) + 0.5)
    return [np.nanmean(fd[(vt >= b.onset) & (vt < b.onset + b.duration)]) for b in blocks.itertuples()]


def counts():
    """Label-free checks: individual mask sizes, early / late segment coverage, rvt_z coverage, FD, previous block."""
    X = block_frame(); runs = runs_of(X)
    ho, _ = ho_img()
    rows = []
    for s in sorted(X.subject.unique()):
        M = individual_masks(s, ho)
        rows.append(dict(subject=s, **{k: int(v.sum()) for k, v in M.items()}))
    Mn = pd.DataFrame(rows)
    print("individual mask voxels (min / median / max):")
    print(Mn[TISSUE].describe().loc[["min", "50%", "max"]].round(0).to_string())
    end = X.onset + X.duration
    print("blocks", len(X), "duration min/max", X.duration.min(), X.duration.max(),
          "late segment >= 4 s:", int((end - (X.onset + LATE) >= 4).sum()))
    nan = []
    for r in runs.itertuples():
        rs = pd.read_csv(os.path.join(L.REGDIR, f"{r.subject}_{L.entity(r.run)}_resp.tsv"), sep="\t", na_values="n/a")
        nan.append(rs.rvt_z.isna().mean())
    print("rvt_z NaN fraction per run: mean %.3f max %.3f" % (np.mean(nan), np.max(nan)))
    Xs = X.sort_values(["subject", "run", "onset"])
    prev = Xs.groupby(["subject", "run"]).c_logdepth.shift(1)
    print("blocks with a previous analysed block in the run:", int(prev.notna().sum()))
    fdv = []
    for (s, r), d in X.groupby(["subject", "run"]):
        fdv += block_fd(s, r, int(runs.set_index(["subject", "run"]).loc[(s, r), "n_vol"]), d)
    print("block FD finite:", int(np.isfinite(fdv).sum()), "mean %.3f" % np.nanmean(fdv))


# --------------------------------------------------------------------------- step 1 (i): overlap
def overlap():
    """Within run: R2 of c_logdepth (and c_lograte) on the block means of the lagged rvt_z set (A2), the placebo
    set and rvt_rrf_z (A1). Block window: volumes with mid-time in [onset + 3 s, block end), as the depth window."""
    X = block_frame(); runs = runs_of(X).set_index(["subject", "run"])
    sets = {"A2 (lags 0-20 s)": [lagname(l) for l in LAGS], "A2 placebo (leads 4-20 s)": [lagname(l) for l in PLACEBO],
            "A1 (rvt_rrf_z)": ["rvt_rrf_z"]}
    cols = sum(sets.values(), [])
    M = []
    for (s, r), d in X.groupby(["subject", "run"]):
        n = int(runs.loc[(s, r), "n_vol"])
        cf = L.read_confounds(s, r, n, ("rvt_z", "rvt_rrf_z"))
        F = pd.concat([lag_frame(cf.rvt_z.values, LAGS + PLACEBO), cf[["rvt_rrf_z"]].reset_index(drop=True)], axis=1)
        vt = TR * (np.arange(n) + 0.5)
        for b in d.itertuples():
            m = (vt >= b.onset + D.SKIP) & (vt < b.onset + b.duration)
            M.append(dict(Index=b.Index, **F.loc[m, cols].mean().to_dict()))
    M = pd.DataFrame(M).set_index("Index")
    X = X.join(M)
    run_id = X.subject + "_" + X.run.astype(str)
    dm = lambda A: A - A.groupby(run_id.values).transform("mean")
    rows = []
    for y in ("c_logdepth", "c_lograte"):
        yy = dm(X[[y]])[y].values
        for nm, cs in sets.items():
            Z = dm(X[cs]).values
            b, *_ = np.linalg.lstsq(Z, yy, rcond=None)
            r2 = 1 - ((yy - Z @ b) ** 2).sum() / (yy ** 2).sum()
            # participant-cluster bootstrap
            rng = np.random.default_rng(SEED); subs = X.subject.values; u = np.unique(subs)
            idx = {p: np.flatnonzero(subs == p) for p in u}
            bt = []
            for _ in range(NB):
                ii = np.concatenate([idx[p] for p in rng.choice(u, len(u))])
                bb, *_ = np.linalg.lstsq(Z[ii], yy[ii], rcond=None)
                bt.append(1 - ((yy[ii] - Z[ii] @ bb) ** 2).sum() / (yy[ii] ** 2).sum())
            rows.append(dict(outcome=y, regressor_set=nm, n_regressors=len(cs), r2_within_run=r2,
                             ci_lo=np.percentile(bt, 2.5), ci_hi=np.percentile(bt, 97.5),
                             chance_r2=len(cs) / (len(X) - X.groupby(["subject", "run"]).ngroups),
                             n_blocks=len(X), n_runs=run_id.nunique(), n_participants=len(u)))
    R = pd.DataFrame(rows)
    R.to_csv(os.path.join(RD, "EXPLORATORY_LOC_Y_overlap.csv"), index=False)
    print(R.round(4).to_string())


# --------------------------------------------------------------------------- step 1 (ii): B0
def b0():
    """The LSA design (base nuisance without csf / white_matter) fitted to fMRIPrep's csf, white_matter and
    global_signal series (PSC per run: they are mean intensities in the native-space masks)."""
    from nilearn.glm.first_level.first_level import mean_scaling
    from intero2023_firstlevel import fit
    X = block_frame(); runs = runs_of(X)
    out = []
    for r in runs.itertuples():
        n = int(r.n_vol)
        C = pd.read_csv(g.fmriprep_confounds_path(r.subject, L.entity(r.run)), sep="\t")
        assert len(C) == n, (r.subject, r.run, len(C), n)
        y = C[["csf", "white_matter", "global_signal"]].values.astype(float)
        assert (y > 0).all()
        y, _ = mean_scaling(y, axis=0)
        ev, key = BP.lsa_events(r.subject, r.run, n)
        cf = L.read_confounds(r.subject, r.run, n, ()).drop(columns=["csf", "white_matter"])
        dm = L.design(ev, cf, n, L.HP_PRIMARY)
        res, dof = fit(y, dm, {c: {c: 1.0} for c in dm.columns if c.startswith("blk")})
        for k in key.itertuples():
            e, _ = res["blk%02d" % int(k.block_index)]
            out.append(dict(subject=r.subject, run=int(r.run), block_index=int(k.block_index),
                            fp_csf=e[0], fp_white_matter=e[1], fp_global_signal=e[2]))
    T = pd.DataFrame(out)
    os.makedirs(OD, exist_ok=True)
    T.to_csv(os.path.join(OD, "b0_betas.csv"), index=False)
    print(T.shape)


# --------------------------------------------------------------------------- step 2: localizer refit
def split_events(ev, key, n_vol):
    """Each LSA block blkNN -> blkNN_e [onset + 3, onset + 15) and blkNN_l [onset + 15, end); the first 3 s of every
    block form one shared regressor 'blk_onset'."""
    end_scan = n_vol * TR
    rows = []
    for e in ev.itertuples():
        if not e.trial_type.startswith("blk"):
            rows.append(dict(onset=e.onset, duration=e.duration, trial_type=e.trial_type)); continue
        end = min(e.onset + e.duration, end_scan)
        rows.append(dict(onset=e.onset, duration=min(EARLY[0], end - e.onset), trial_type="blk_onset"))
        a, b = e.onset + EARLY[0], min(e.onset + EARLY[1], end)
        if b > a:
            rows.append(dict(onset=a, duration=b - a, trial_type=e.trial_type + "_e"))
        if end - (e.onset + LATE) > 0:
            rows.append(dict(onset=e.onset + LATE, duration=end - (e.onset + LATE), trial_type=e.trial_type + "_l"))
    return pd.DataFrame(rows)


def refit_one(sub, run, n_vol, U_idx, roi_idx, tis_masks, ho_masks):
    """One localizer run: load BOLD once; fit every variant. Returns the path of the per-run npz."""
    import nibabel as nib
    from nilearn.glm.first_level.first_level import mean_scaling
    from nilearn.image.image import smooth_array
    from intero2023_firstlevel import fit
    f = os.path.join(OD, "runs", f"{sub}_run-{int(run)}.npz")
    if os.path.exists(f):
        return f
    img = nib.load(g.bold_path(sub, L.entity(run)))
    raw = np.asarray(img.dataobj, dtype=np.float32)
    assert raw.shape[-1] == n_vol
    bm = nib.load(g.GROUP_MASK).get_fdata() > 0
    # 0 mm ROI-mean series (individual tissue masks; CAREN and HO cortex as group masks)
    R0 = {k: raw[m].mean(0) for k, m in {**tis_masks, **ho_masks}.items()}
    sm = smooth_array(raw, img.affine, fwhm=6, ensure_finite=True, copy=False)
    Y6 = sm[bm].T.astype(np.float32)                              # n_vol x group-mask voxels (6 mm)
    R6 = {k: sm[m].mean(0) for k, m in {**tis_masks, **ho_masks}.items()}
    del raw, sm
    Y6, _ = mean_scaling(Y6, axis=0)
    ev, key = BP.lsa_events(sub, run, n_vol)
    blk = ["blk%02d" % int(b) for b in key.block_index]
    base_cf = L.read_confounds(sub, run, n_vol, ())
    phys = L.read_confounds(sub, run, n_vol, ("rvt_z", "rvt_rrf_z"))
    out = dict(block_index=key.block_index.values.astype(int), condition=key.condition.values.astype(str))

    def roi_means(res, names, idx_map):
        return np.array([[res[c][0][ix].mean() for ix in idx_map.values()] for c in names])

    def run_variant(name, cf, events=None, Y=None, idx=None, extra=()):
        events = ev if events is None else events
        dm = L.design(events, cf.reset_index(drop=True), n_vol, L.HP_PRIMARY)
        names = [c for c in dm.columns if c.startswith("blk") and c != "blk_onset"]
        specs = {c: {c: 1.0} for c in list(names) + list(extra)}
        res, dof = fit(Y6[:, U_idx] if Y is None else Y, dm, specs)
        return res, names, dof

    # base, A1, A2 (whole brain), placebo: ROI means of voxel betas in the union
    res, names, dof = run_variant("base", base_cf)
    assert names == blk
    out["base"] = roi_means(res, blk, roi_idx); out["dof_base"] = dof
    cf = pd.concat([base_cf.reset_index(drop=True), phys[["rvt_rrf_z"]].reset_index(drop=True)], axis=1)
    res, _, dof = run_variant("A1", cf)
    out["A1"] = roi_means(res, blk, roi_idx)
    lagc = lag_frame(phys.rvt_z.values, LAGS)
    cf = pd.concat([base_cf.reset_index(drop=True), lagc], axis=1)
    res, _, dof = run_variant("A2", cf, Y=Y6, extra=list(lagc.columns))
    full_idx = {k: U_idx[v] for k, v in roi_idx.items()}
    out["A2"] = roi_means(res, blk, full_idx); out["dof_A2"] = dof
    out["A2_kernel"] = roi_means(res, list(lagc.columns), full_idx)          # lags x ROIs (PSC per SD of rvt_z)
    out["A2_wb_betas"] = np.stack([res[c][0] for c in blk]).astype(np.float32)
    out["A2_wb_kernel"] = np.stack([res[c][0] for c in lagc.columns]).astype(np.float32)
    plc = lag_frame(phys.rvt_z.values, PLACEBO)
    cf = pd.concat([base_cf.reset_index(drop=True), plc], axis=1)
    res, _, _ = run_variant("A2pl", cf, extra=list(plc.columns))
    out["A2pl"] = roi_means(res, blk, roi_idx)
    out["A2pl_kernel"] = roi_means(res, list(plc.columns), roi_idx)
    # early / late split
    es = split_events(ev, key, n_vol)
    dm = L.design(es, base_cf.reset_index(drop=True), n_vol, L.HP_PRIMARY)
    specs = {c: {c: 1.0} for c in dm.columns if c.startswith("blk") and c != "blk_onset"}
    res, _ = fit(Y6[:, U_idx], dm, specs)
    for part, sfx in (("early", "_e"), ("late", "_l")):
        out[part] = np.array([[res[b + sfx][0][ix].mean() for ix in roi_idx.values()] if b + sfx in res
                              else [np.nan] * len(roi_idx) for b in blk])
    # B: ROI-mean series, 2 x 2 (smoothing x tissue regressors)
    notis = base_cf.drop(columns=["csf", "white_matter"]).reset_index(drop=True)
    rnames = list(tis_masks) + list(ho_masks)
    for sm_lab, RR in (("0", R0), ("6", R6)):
        Yr, _ = mean_scaling(np.column_stack([RR[k] for k in rnames]).astype(float), axis=0)
        for tis_lab, cf in (("in", base_cf.reset_index(drop=True)), ("out", notis)):
            dm = L.design(ev, cf, n_vol, L.HP_PRIMARY)
            res, _ = fit(Yr, dm, {c: {c: 1.0} for c in blk})
            out[f"B{sm_lab}{tis_lab}"] = np.array([res[c][0] for c in blk])
    out["roi_names"] = np.array(list(roi_idx)); out["B_roi_names"] = np.array(rnames)
    np.savez(f, **out)
    return f


def refit():
    import nibabel as nib
    from joblib import Parallel, delayed
    os.makedirs(os.path.join(OD, "runs"), exist_ok=True)
    X = block_frame(); runs = runs_of(X)
    M, ref = group_masks()
    bm = ref.get_fdata() > 0
    lin = np.flatnonzero(bm.ravel())
    U = np.zeros(ref.shape, bool)
    for m in M.values():
        U |= m
    U_idx = np.flatnonzero(U.ravel()[lin])                       # union voxels as columns of the group-mask matrix
    roi_idx = {r: np.flatnonzero(m.ravel()[lin][U_idx]) for r, m in M.items()}
    ho, _ = ho_img()
    print("participants", runs.subject.nunique(), "runs", len(runs), {r: len(i) for r, i in roi_idx.items()}, flush=True)
    jobs = []
    for r in runs.itertuples():
        tis = individual_masks(r.subject, ho)
        jobs.append(delayed(refit_one)(r.subject, int(r.run), int(r.n_vol), U_idx, roi_idx, tis,
                                       {k: v for k, v in M.items()}))
    Parallel(n_jobs=int(os.environ.get("LOCYZ_JOBS", "6")), verbose=5)(jobs)


# --------------------------------------------------------------------------- epoch arm (breathing runs)
def epoch_masks():
    import nibabel as nib
    from nilearn import image
    ref = nib.load(g.GROUP_MASK); bm = ref.get_fdata() > 0
    M = {}
    for r in E_ROIS:
        if r == GM:
            ho, _ = ho_img(); M[r] = bm & np.isin(ho, D.HO_CORTEX)
        else:
            M[r] = bm & (image.resample_to_img(os.path.join(g.REPO, "ROIs", f"{r}.nii"), ref, interpolation="nearest",
                                               force_resample=True, copy_header=True).get_fdata() > 0)
    return M, ref


def epochs_one(sub, ent, n_vol, mask_img, roi_idx):
    """E21 epoch LSA (registered base confounds, 'spm + derivative', AR(1), PSC, 6 mm) with A1, A2, A2pl; and a
    rating-LSA variant (base, each rating window its own regressor, keyed to the epoch it follows)."""
    from nilearn.maskers import NiftiMasker
    from nilearn.glm.first_level.first_level import mean_scaling
    from intero2023_firstlevel import fit
    q = g.q
    mk = NiftiMasker(mask_img=mask_img, smoothing_fwhm=6, standardize=False).fit()
    y = mk.transform(g.bold_path(sub, ent))
    assert y.shape[0] == n_vol
    y, _ = mean_scaling(y, axis=0)
    ev, cf, _ = g.read_run_physio(sub, ent, n_vol, ["rvt_z", "rvt_rrf_z"])
    base_cf = cf.drop(columns=["rvt_z", "rvt_rrf_z"]).reset_index(drop=True)
    e = ev[["onset", "duration", "condition", "epoch_index"]].sort_values("onset").reset_index(drop=True)
    lab = e.condition.isin(q.PACED_MOD + ["free"])
    e["trial_type"] = e.condition
    e.loc[lab, "trial_type"] = [("ep_free_%02d" if c == "free" else "ep_paced_%02d") % int(k)
                                for c, k in zip(e.condition[lab], e.epoch_index[lab])]
    # rating LSA: the rating window that directly follows each epoch (gap < 0.1 s)
    er = e.copy()
    for i in np.flatnonzero(lab.values):
        if i + 1 < len(e) and e.condition[i + 1] == "rating" and abs(e.onset[i + 1] - e.onset[i] - e.duration[i]) < 0.1:
            er.loc[i + 1, "trial_type"] = "rt_" + e.trial_type[i][3:]
    ep = [c for c in e.trial_type[lab]]

    def go(events, cfx, extra=(), prefix="ep_"):
        dm = q.design(events[["onset", "duration", "trial_type"]].assign(modulation=1.0), cfx.reset_index(drop=True), n_vol)
        names = [c for c in dm.columns if c.startswith(prefix) and not c.endswith("_derivative")]
        res, dof = fit(y, dm, {c: {c: 1.0} for c in names + list(extra)})
        return res, names

    rows = []
    lagc, plc = lag_frame(cf.rvt_z.values, LAGS), lag_frame(cf.rvt_z.values, PLACEBO)
    variants = {"base": (base_cf, ()), "A1": (pd.concat([base_cf, cf[["rvt_rrf_z"]].reset_index(drop=True)], axis=1), ()),
                "A2": (pd.concat([base_cf, lagc], axis=1), tuple(lagc.columns)),
                "A2pl": (pd.concat([base_cf, plc], axis=1), tuple(plc.columns))}
    kern = []
    for v, (cfx, extra) in variants.items():
        res, names = go(e, cfx, extra)
        for c in names:
            rows.append(dict(subject=sub, bids_entity=ent, variant=v, type=c.split("_")[1], epoch_index=int(c.split("_")[2]),
                             **{r: float(res[c][0][ix].mean()) for r, ix in roi_idx.items()}))
        for c in extra:
            kern.append(dict(subject=sub, bids_entity=ent, variant=v, regressor=c,
                             **{r: float(res[c][0][ix].mean()) for r, ix in roi_idx.items()}))
    res, names = go(er, base_cf, prefix="rt_")
    for c in names:
        rows.append(dict(subject=sub, bids_entity=ent, variant="rating", type=c.split("_")[1], epoch_index=int(c.split("_")[2]),
                         **{r: float(res[c][0][ix].mean()) for r, ix in roi_idx.items()}))
    return rows, kern


def epochs():
    import nibabel as nib
    from joblib import Parallel, delayed
    os.makedirs(OD, exist_ok=True)
    S = pd.read_csv(os.path.join(g.OUT, "e23", "epoch_model_table.csv"))
    runs = S[["subject", "bids_entity", "n_vol"]].drop_duplicates()
    M, ref = epoch_masks()
    U = np.zeros(ref.shape, bool)
    for m in M.values():
        U |= m
    mask_img = nib.Nifti1Image(U.astype(np.uint8), ref.affine, ref.header)
    lin = np.flatnonzero(U.ravel())
    roi_idx = {r: np.flatnonzero(np.isin(lin, np.flatnonzero(m.ravel()))) for r, m in M.items()}
    print("epoch runs", len(runs), S.subject.nunique(), flush=True)
    res = Parallel(n_jobs=8, verbose=5)(delayed(epochs_one)(r.subject, r.bids_entity, int(r.n_vol), mask_img, roi_idx)
                                        for r in runs.itertuples())
    pd.DataFrame([x for rr, _ in res for x in rr]).to_csv(os.path.join(OD, "epoch_betas_long.csv"), index=False)
    pd.DataFrame([x for _, kk in res for x in kk]).to_csv(os.path.join(OD, "epoch_kernels.csv"), index=False)


# --------------------------------------------------------------------------- tables
VARIANTS = ["base", "A1", "A2", "A2pl", "early", "late"]
BCELLS = ["B0out", "B0in", "B6out", "B6in"]


def ci_t(x):
    from scipy import stats
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    m, se = x.mean(), x.std(ddof=1) / np.sqrt(len(x)); h = stats.t.ppf(.975, len(x) - 1) * se
    return dict(mean=m, ci_lo=m - h, ci_hi=m + h, t=m / se, p=2 * stats.t.sf(abs(m / se), len(x) - 1), n=len(x))


def block_table():
    """Per-block table of every variant (ROI means), B0, LOC-S betas re-aggregated in the individual masks, block FD
    and the previous block's depth."""
    X = block_frame(); runs = runs_of(X).set_index(["subject", "run"])
    import intero2023_loc_s_maps as S_
    import nibabel as nib
    bm = nib.load(g.GROUP_MASK).get_fdata() > 0
    ho, _ = ho_img()
    rows, kern = [], []
    for (s, r), d in X.groupby(["subject", "run"]):
        z = np.load(os.path.join(OD, "runs", f"{s}_run-{int(r)}.npz"), allow_pickle=True)
        pos = {int(b): i for i, b in enumerate(z["block_index"])}
        rn, bn = list(z["roi_names"]), list(z["B_roi_names"])
        zs = np.load(os.path.join(S_.OD, "betas", f"{s}_run-{int(r)}.npz"), allow_pickle=True)
        spos = {int(b): i for i, b in enumerate(zs["block_index"])}
        tis = individual_masks(s, ho)
        tix = {k: np.flatnonzero(m[bm]) for k, m in tis.items()}
        fd = block_fd(s, r, int(runs.loc[(s, r), "n_vol"]), d)
        for (i, b), f in zip(d.iterrows(), fd):
            k = pos[int(b.block_index)]
            assert z["condition"][k] == b.condition
            row = dict(subject=s, run=int(r), block_index=int(b.block_index), fd=f)
            for v in VARIANTS:
                row.update({f"{v}__{roi}": float(z[v][k, j]) for j, roi in enumerate(rn)})
            for c in BCELLS:
                row.update({f"{c}__{roi}": float(z[c][k, j]) for j, roi in enumerate(bn)})
            e = zs["effect"][spos[int(b.block_index)]]
            row.update({f"S6in__{t}": float(e[ix].mean()) for t, ix in tix.items()})
            rows.append(row)
        for kind, nm, lags in (("A2", "A2_kernel", LAGS), ("A2pl", "A2pl_kernel", PLACEBO)):
            for li, l in enumerate(lags):
                kern.append(dict(subject=s, run=int(r), variant=kind, lag_s=l, **{roi: float(z[nm][li, j]) for j, roi in enumerate(rn)}))
    T = X.merge(pd.DataFrame(rows), on=["subject", "run", "block_index"], validate="1:1")
    T = T.sort_values(["subject", "run", "onset"])
    T["prev_logdepth"] = T.groupby(["subject", "run"]).c_logdepth.shift(1)
    B0 = pd.read_csv(os.path.join(OD, "b0_betas.csv"))
    T = T.merge(B0, on=["subject", "run", "block_index"], how="left", validate="1:1")
    assert T[["fp_csf", "fd"]].notna().all().all()
    T.to_csv(os.path.join(OD, "block_table.csv"), index=False)
    pd.DataFrame(kern).to_csv(os.path.join(OD, "kernels_runs.csv"), index=False)
    return T, pd.DataFrame(kern)


def epoch_table():
    S = pd.read_csv(os.path.join(g.OUT, "e23", "epoch_model_table.csv"))
    E = pd.read_csv(os.path.join(OD, "epoch_betas_long.csv"))
    key = ["subject", "bids_entity", "type", "epoch_index"]
    W = S[key + ["c_logdepth", "c_lograte", "log_amp", "log_rate", "trial_type", "onset", "duration", "co2"]].copy()
    chk = []
    for v in ("base", "A1", "A2", "A2pl", "rating"):
        Ev = E[E.variant == v][key + E_ROIS].rename(columns={r: f"{v}__{r}" for r in E_ROIS})
        W = W.merge(Ev, on=key, how="left", validate="1:1")
    for r in E_ROIS:
        x, y = W[f"base__{r}"], S.set_index(key).loc[pd.MultiIndex.from_frame(W[key]), r].values
        chk.append(dict(check="epoch base vs E21 / E23 epoch betas", roi=r, n=len(W), r=np.corrcoef(x, y)[0, 1],
                        max_abs_diff=float(np.abs(x - y).max())))
    assert W[[f"A2__{r}" for r in E_ROIS]].notna().all().all()
    W.to_csv(os.path.join(OD, "epoch_table.csv"), index=False)
    return W, chk


def kernels(K):
    """Per participant mean over runs (GM and CAREN), then mean and t CI across participants."""
    import intero2023_loc_t as T_
    rows = []
    KE = pd.read_csv(os.path.join(OD, "epoch_kernels.csv"))
    KE = KE[KE.variant.isin(["A2", "A2pl"])].copy()
    KE["lag_s"] = [int(c[7:]) if c.startswith("rvt_lag") else -int(c[8:]) for c in KE.regressor]
    for ds, KK, rois in (("localizer (LOC-G blocks)", K, CAREN + [GM]), ("breathing runs (E21 epochs)", KE, E_ROIS)):
        for v in ("A2", "A2pl"):
            P = KK[KK.variant == v].groupby(["subject", "lag_s"])[rois].mean().reset_index()
            for roi in rois:
                for l, d in P.groupby("lag_s"):
                    rows.append(dict(dataset=ds, variant=v, roi=roi, lag_s=l, **ci_t(d[roi])))
                win = [8, 12, 16] if v == "A2" else [-8, -12, -16]
                m = P[P.lag_s.isin(win)].groupby("subject")[roi].mean()
                rows.append(dict(dataset=ds, variant=v, roi=roi, lag_s="mean of %s s" % "/".join(map(str, win)), **ci_t(m)))
    return pd.DataFrame(rows).rename(columns={"n": "n_participants"})


def commonality(T, W):
    """LOC-T (a) within-run commonality per variant (unique depth + rate etc.), participant-cluster bootstrap."""
    import intero2023_loc_t as T_
    out = []
    jobs = [("localizer", T.assign(pid=T.subject, run_id=T.subject + "_" + T.run.astype(str)), "ours",
             [(v, r) for v in VARIANTS for r in CAREN + [GM]] +
             [(c, r) for c in BCELLS for r in TISSUE + CAREN + [GM]] + [("S6in", r) for r in TISSUE] +
             [("B0", r) for r in ("fp_csf", "fp_white_matter", "fp_global_signal")]),
            ("breathing runs", W.assign(pid=W.subject, run_id=W.subject + "_" + W.bids_entity, condition=W.type), "e21",
             [(v, r) for v in ("base", "A1", "A2", "A2pl") for r in E_ROIS])]
    for ds, D, lv, cells in jobs:
        rng = np.random.default_rng(SEED)
        Xd, Sx = T_.design(D, lv)
        u, Wt = T_.boot_weights(D.pid.values, rng)
        idx = {p: np.flatnonzero(D.pid.values == p) for p in u}
        for v, roi in cells:
            col = roi if v == "B0" else f"{v}__{roi}"
            ok = D[col].notna().values
            assert ok.all(), col
            y = T_.demean(D[col].values[:, None], D.run_id.values)[:, 0]
            parts = [(Xd[ix].T @ Xd[ix], Xd[ix].T @ y[ix], float(y[ix] @ y[ix])) for ix in idx.values()]
            XtX = np.stack([p[0] for p in parts]); Xty = np.stack([p[1] for p in parts]); yty = np.array([p[2] for p in parts])
            est = T_.terms(XtX.sum(0), Xty.sum(0), yty.sum(), Sx)
            bt = pd.DataFrame([T_.terms(np.tensordot(w, XtX, 1), w @ Xty, w @ yty, Sx) for w in Wt])
            for k in ("unique_B", "unique_depth", "unique_C", "shared", "r2_full"):
                lo, hi = np.percentile(bt[k], [2.5, 97.5])
                out.append(dict(dataset=ds, variant=v, roi=roi, term=k, estimate=est[k], ci_lo=lo, ci_hi=hi,
                                n_participants=len(u), n_units=len(D)))
    return pd.DataFrame(out)


def wholebrain(T):
    """A2 whole-brain block betas: the LOC-S pooled within-person depth slope per voxel, against the LOC-S base map,
    by LOC-W tissue class; the participant-mean A2 kernel by class."""
    import nibabel as nib
    import intero2023_loc_s_maps as S_
    import intero2023_loc_t as T_
    X = T[["subject", "run", "block_index", "condition", "c_logdepth", "c_lograte"]].reset_index(drop=True)
    Y, Kp = [], {}
    for (s, r), d in X.groupby(["subject", "run"], sort=False):
        z = np.load(os.path.join(OD, "runs", f"{s}_run-{int(r)}.npz"), allow_pickle=True)
        pos = {int(b): i for i, b in enumerate(z["block_index"])}
        Y.append((d.index.values, z["A2_wb_betas"][[pos[int(b)] for b in d.block_index]]))
        Kp.setdefault(s, []).append(z["A2_wb_kernel"])
    Yall = np.empty((len(X), Y[0][1].shape[1]), np.float32)
    for ix, y in Y:
        Yall[ix] = y
    run_id = X.subject + "_" + X.run.astype(str); cell = X.subject + "_" + X.condition
    F = np.column_stack([pd.get_dummies(run_id).values, pd.get_dummies(cell).values]).astype(float)
    Q, sv, _ = np.linalg.svd(F, full_matrices=False); Q = Q[:, sv > 1e-8 * sv[0]]
    res = lambda A: A - Q @ (Q.T @ A)
    Cr = res(X[["c_logdepth", "c_lograte"]].values); Yr = res(Yall.astype(np.float64))
    Bs = np.linalg.solve(Cr.T @ Cr, Cr.T @ Yr)
    mk = S_.masker()
    os.makedirs(os.path.join(OD, "maps"), exist_ok=True)
    g.save_float32(mk.inverse_transform(Bs[0].astype(np.float32)), os.path.join(OD, "maps", "A2_slope_depth.nii.gz"))
    base = mk.transform(os.path.join(S_.OD, "slopes", "slope_depth.nii.gz")).ravel()
    Kmean = np.mean([np.mean(v, 0) for v in Kp.values()], 0)                     # lags x voxels, participant mean
    for li, l in enumerate(LAGS):
        g.save_float32(mk.inverse_transform(Kmean[li].astype(np.float32)), os.path.join(OD, "maps", f"A2_kernel_lag{l:02d}.nii.gz"))
    cls, _ = T_.tissue_classes(mk, 0.5)
    rows = []
    for c, nm in enumerate(["unclassified", "GM", "WM", "CSF"]):
        m = cls == c
        rows.append(dict(tissue=nm, n_voxels=int(m.sum()), median_slope_base=np.median(base[m]),
                         median_slope_A2=np.median(Bs[0][m]), pct_negative_base=100 * (base[m] < 0).mean(),
                         pct_negative_A2=100 * (Bs[0][m] < 0).mean(), mean_slope_base=base[m].mean(),
                         mean_slope_A2=Bs[0][m].mean(), ratio_of_means=Bs[0][m].mean() / base[m].mean(),
                         voxel_r_base_A2=np.corrcoef(base[m], Bs[0][m])[0, 1],
                         **{f"mean_kernel_lag{l:02d}": Kmean[li][m].mean() for li, l in enumerate(LAGS)}))
    return pd.DataFrame(rows)


def tables():
    pd.set_option("display.width", 250)
    T, K = block_table()
    W, chk = epoch_table()
    # checks
    G = pd.read_csv(os.path.join(BP.OD, "block_betas.csv")).merge(T[["subject", "run", "block_index"]])
    G = T.merge(G, on=["subject", "run", "block_index"], suffixes=("", "_g"))
    for r in CAREN + [GM]:
        chk.append(dict(check="localizer base vs LOC-G block_betas", roi=r, n=len(G),
                        r=np.corrcoef(G[f"base__{r}"], G[r])[0, 1], max_abs_diff=float(np.abs(G[f"base__{r}"] - G[r]).max())))
    for t in TISSUE:
        chk.append(dict(check="B6in (ROI-mean series) vs LOC-S betas re-aggregated (mean voxel beta)", roi=t, n=len(T),
                        r=np.corrcoef(T[f"B6in__{t}"], T[f"S6in__{t}"])[0, 1],
                        max_abs_diff=float(np.abs(T[f"B6in__{t}"] - T[f"S6in__{t}"]).max())))
    chk.append(dict(check="blocks / participants / runs", roi="", n=len(T), r=T.subject.nunique(),
                    max_abs_diff=T.groupby(["subject", "run"]).ngroups))
    chk.append(dict(check="blocks with a previous analysed block", roi="", n=int(T.prev_logdepth.notna().sum())))
    chk.append(dict(check="epochs / participants (epoch arm)", roi="", n=len(W), r=W.subject.nunique()))
    chk.append(dict(check="paced epochs with a rating-window beta", roi="",
                    n=int(W[(W.type == "paced")]["rating__cortex_gm"].notna().sum())))
    C = pd.DataFrame(chk); C.to_csv(os.path.join(RD, "EXPLORATORY_LOC_Y_checks.csv"), index=False)
    print(C.round(5).to_string())
    # mask sizes (LOC-Z)
    ho, _ = ho_img()
    Mn = pd.DataFrame([{k: int(v.sum()) for k, v in individual_masks(s, ho).items()} for s in sorted(T.subject.unique())])
    MZ = pd.DataFrame([dict(mask=k, n_participants=len(Mn), min=Mn[k].min(), median=Mn[k].median(), max=Mn[k].max())
                       for k in TISSUE])
    MZ.to_csv(os.path.join(RD, "EXPLORATORY_LOC_Z_masks.csv"), index=False)
    KT = kernels(K); KT.to_csv(os.path.join(RD, "EXPLORATORY_LOC_Y_kernel.csv"), index=False)
    print(KT[KT.roi == GM].round(4).to_string())
    CM = commonality(T, W)
    isZ = CM.variant.isin(BCELLS + ["S6in", "B0"])
    CM[~isZ].to_csv(os.path.join(RD, "EXPLORATORY_LOC_Y_commonality.csv"), index=False)
    CM[isZ].to_csv(os.path.join(RD, "EXPLORATORY_LOC_Z_commonality.csv"), index=False)
    s = CM[CM.term == "unique_B"]
    print(s.assign(**{c: (100 * s[c]).round(2) for c in ("estimate", "ci_lo", "ci_hi")}).to_string())
    WB = wholebrain(T); WB.to_csv(os.path.join(RD, "EXPLORATORY_LOC_Y_wholebrain.csv"), index=False)
    print(WB.round(4).to_string())


if __name__ == "__main__":
    {"counts": counts, "overlap": overlap, "b0": b0, "refit": refit, "epochs": epochs, "tables": tables}[sys.argv[1]]()
