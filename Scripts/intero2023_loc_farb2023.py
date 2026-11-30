#!/usr/bin/env python
"""
intero2023_loc_farb2023.py -- EXPLORATORY LOC-H (Preregistration/localizer_deviations.md, 2026-11-29;
logged and committed cc53c1a before any refit): quantitative comparison with Farb et al. (2023, eNeuro).

  python Scripts/intero2023_loc_farb2023.py firstlevel <ID>   # one 2023 participant (e.g. 02), 8 and 6 mm
  python Scripts/intero2023_loc_farb2023.py group             # one-sample OLS t maps
  python Scripts/intero2023_loc_farb2023.py check             # reconstruction vs the published TFCE mask
  python Scripts/intero2023_loc_farb2023.py compare           # replication metrics vs our L1

2023 model as scripted in B_FirstLevel_2cov.m (LOC_Aug2022_B): 5 conditions x 2 blocks x 30 s, SPM HRF
(no derivatives), 180 s cosine high-pass, AR(1), nuisance freqcov rvtcov dvars framewise_displacement
trans/rot (n/a -> 0); here PSC per run, nilearn. Data: fMRIPrep 20.0.6 (MNI152NLin2009cAsym 2 mm).
Everything from the 2023 study stays outside the repo ($MABT, $OUT/farb2023). Group tables only in the repo.
"""
import os, sys, glob, json, warnings
import numpy as np, pandas as pd, nibabel as nib
from scipy import stats, integrate
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import intero2023_glm_common as g
warnings.simplefilter("ignore")

MABT = os.environ.get("MABT2020_LOC", "/media/normega/BigStore/MABT2020_loc")
FP = os.path.join(MABT, "fmriprep")
OD = os.path.join(g.OUT, "farb2023")
RD = os.path.join(g.REPO, "Analysis", "results")
PUB = os.path.join(MABT, "published_maps", "J Neurosci", "Figures", "ConImages", "H1", "000_AEvAI.nii")
TR, HP = 2.0, 180.0
CONDS = ["BreathWatch", "CircleWatch", "BreathReport", "CircleReport", "CircleMatch"]
NUIS = ["dvars", "framewise_displacement", "trans_x", "trans_y", "trans_z", "rot_x", "rot_y", "rot_z"]
CONTRASTS = {
    "AImAE": {"BreathReport": 1.0, "CircleReport": -1.0},            # our C1 analogue (Intero - Extero)
    "PImPE": {"BreathWatch": 1.0, "CircleWatch": -1.0},
    "ImE": {"BreathReport": 1.0, "BreathWatch": 1.0, "CircleReport": -1.0, "CircleWatch": -1.0},
    "MmAI": {"CircleMatch": 1.0, "BreathReport": -1.0},
    "MmAE": {"CircleMatch": 1.0, "CircleReport": -1.0},
}
SMOOTH = (8, 6)
SEED_TFCE, N_TFCE = 20261129, 5000


def pid_list():
    o = pd.read_csv(os.path.join(MABT, "ReferenceFiles", "localizer_onsets_addresprates.csv"))
    return sorted(o.Pnum.unique())


def bold(pid, ses, run):
    s = f"sub-ID{pid:02d}"
    return os.path.join(FP, s, f"ses-wave{ses}", "func",
                        f"{s}_ses-wave{ses}_task-Loc_run-{run}_space-MNI152NLin2009cAsym_desc-preproc_bold.nii.gz")


def conf(pid, ses, run):
    s = f"sub-ID{pid:02d}"
    return os.path.join(FP, s, f"ses-wave{ses}", "func", f"{s}_ses-wave{ses}_task-Loc_run-{run}_desc-confounds_regressors.tsv")


def mask_img():
    """2023 tightmask (1 mm) resampled to the 2 mm grid, intersected with the union of fMRIPrep run masks."""
    from nilearn import image
    f = os.path.join(OD, "mask_tight_x_runs.nii.gz")
    if os.path.exists(f):
        return nib.load(f)
    ref = nib.load(g.GROUP_MASK)
    tm = image.resample_to_img(os.path.join(MABT, "AnalysisFiles", "tightmask.nii"), ref, interpolation="nearest",
                               force_resample=True, copy_header=True).get_fdata() > 0
    U = np.zeros(ref.shape, bool)
    for p in sorted(glob.glob(os.path.join(FP, "sub-ID*", "ses-wave*", "func", "*task-Loc_run-*brain_mask.nii.gz"))):
        U |= nib.load(p).get_fdata() > 0
    m = nib.Nifti1Image((tm & U).astype(np.uint8), ref.affine, ref.header)
    os.makedirs(OD, exist_ok=True); m.to_filename(f)
    return m


def design(pid, ses, run, n_vol):
    from nilearn.glm.first_level import make_first_level_design_matrix
    o = pd.read_csv(os.path.join(MABT, "ReferenceFiles", "localizer_onsets_addresprates.csv"))
    row = o[(o.Pnum == pid) & (o.Session == ses) & (o.Run == run)]
    assert len(row) == 1, (pid, ses, run)
    row = row.iloc[0]
    ev = pd.DataFrame([dict(onset=float(row[f"{c}_{k}"]), duration=30.0, trial_type=c) for c in CONDS for k in (1, 2)])
    key = f"{pid}_{ses}_{run}"
    fr = pd.read_csv(os.path.join(MABT, "AnalysisFiles", "FREQcovs.csv"))[key].values
    rv = pd.read_csv(os.path.join(MABT, "AnalysisFiles", "RVTcovs.csv"))[key].values
    cf = pd.read_csv(conf(pid, ses, run), sep="\t", na_values="n/a")[NUIS].fillna(0.0)
    assert len(fr) == len(rv) == len(cf) == n_vol, (key, len(fr), len(rv), len(cf), n_vol)
    add = pd.concat([pd.DataFrame(dict(freqcov=fr, rvtcov=rv)), cf.reset_index(drop=True)], axis=1)
    ft = TR * (np.arange(n_vol) + 0.5)          # SPM fmri_t0 = 8 of 16: middle slice
    return make_first_level_design_matrix(ft, events=ev, hrf_model="spm", drift_model="cosine",
                                          high_pass=1.0 / HP, add_regs=add.values, add_reg_names=list(add.columns))


def firstlevel(pid):
    from nilearn.maskers import NiftiMasker
    from nilearn.glm.first_level.first_level import mean_scaling
    from intero2023_firstlevel import fit, ffx
    pid = int(pid); m = mask_img(); od = os.path.join(OD, "firstlevel"); os.makedirs(od, exist_ok=True)
    runs = [(s, r) for s in (1, 2) for r in (1, 2) if os.path.exists(bold(pid, s, r))]
    log = dict(pid=pid, runs=runs)
    for sm in SMOOTH:
        mk = NiftiMasker(mask_img=m, smoothing_fwhm=sm, standardize=False).fit()
        pairs = {c: [] for c in CONTRASTS}
        for s, r in runs:
            Y = mk.transform(bold(pid, s, r)); Y, _ = mean_scaling(Y, axis=0)
            dm = design(pid, s, r, Y.shape[0])
            out, dof = fit(Y, dm, CONTRASTS)
            for c, ev in out.items():
                pairs[c].append(ev)
        for c, pr in pairs.items():
            e, v = ffx(pr)
            for arr, kind in ((e, "effect"), (v, "variance")):
                g.save_float32(mk.inverse_transform(arr), os.path.join(od, f"ID{pid:02d}_sm-{sm}_con-{c}_{kind}.nii.gz"))
    json.dump(log, open(os.path.join(od, f"ID{pid:02d}_log.json"), "w"))
    print(pid, "done", len(runs), "runs", flush=True)


def stack(sm, con):
    fs = [os.path.join(OD, "firstlevel", f"ID{p:02d}_sm-{sm}_con-{con}_effect.nii.gz") for p in pid_list()]
    assert all(os.path.exists(f) for f in fs), (sm, con)
    return np.stack([nib.load(f).get_fdata(dtype=np.float32) for f in fs], -1)


def tmap(X, m):
    n = X.shape[-1]; mu = X.mean(-1); sd = X.std(-1, ddof=1)
    t = np.zeros(X.shape[:3], np.float32); ok = m & (sd > 0)
    t[ok] = mu[ok] / (sd[ok] / np.sqrt(n))
    return t


def group():
    m = mask_img(); mb = m.get_fdata() > 0; gd = os.path.join(OD, "group"); os.makedirs(gd, exist_ok=True)
    for sm in SMOOTH:
        for c in CONTRASTS:
            t = tmap(stack(sm, c), mb)
            nib.Nifti1Image(t, m.affine).to_filename(os.path.join(gd, f"sm-{sm}_con-{c}_t.nii.gz"))
    print("group t maps written", flush=True)


def check():
    from nilearn.glm.second_level import non_parametric_inference
    m = mask_img(); mb = m.get_fdata() > 0
    pub = nib.load(PUB).get_fdata() > 0
    fs = [os.path.join(OD, "firstlevel", f"ID{p:02d}_sm-8_con-AImAE_effect.nii.gz") for p in pid_list()]
    imgs = [nib.Nifti1Image(-nib.load(f).get_fdata(dtype=np.float32), m.affine) for f in fs]   # AE - AI
    fl = os.path.join(OD, "group", "sm-8_con-AEmAI_logp_max_tfce.nii.gz")
    if not os.path.exists(fl):                       # the permutation map is cached; rerun only if absent
        dm = pd.DataFrame({"intercept": np.ones(len(imgs))})
        res = non_parametric_inference(imgs, design_matrix=dm, second_level_contrast="intercept", mask=m,
                                       n_perm=N_TFCE, two_sided_test=False, tfce=True, random_state=SEED_TFCE,
                                       n_jobs=g.N_JOBS if hasattr(g, "N_JOBS") else 8)
        nib.save(res["logp_max_tfce"], fl)
    lp = nib.load(fl).get_fdata()
    rec = lp > -np.log10(0.05)
    t8 = -nib.load(os.path.join(OD, "group", "sm-8_con-AImAE_t.nii.gz")).get_fdata()
    inm = pub & mb
    rows = [dict(measure="published AEvAI mask voxels (in reconstruction mask)", value=int(inm.sum())),
            dict(measure="reconstructed AE>AI TFCE FWE<.05 voxels", value=int(rec.sum())),
            dict(measure="Dice(reconstructed, published)", value=2 * (rec & pub).sum() / (rec.sum() + pub.sum())),
            dict(measure="share of published mask with reconstructed t(AE-AI) > 0", value=float((t8[inm] > 0).mean())),
            dict(measure="share of reconstructed TFCE voxels inside published mask", value=float((rec & pub).sum() / max(rec.sum(), 1))),
            dict(measure="share of published mask with reconstructed TFCE FWE<.05 (post hoc)", value=float(rec[inm].mean())),
            dict(measure="mean reconstructed t inside / outside published mask",
                 value=f"{t8[inm].mean():.3f} / {t8[mb & ~pub].mean():.3f}")]
    R = pd.DataFrame(rows); R.to_csv(os.path.join(RD, "EXPLORATORY_LOC_farb2023_check.csv"), index=False)
    print(R.to_string())


# ------------------------------------------------------------------------------------- compare
def rep_bf(t_orig, n_orig, t_rep, n_rep):
    """Verhagen & Wagenmakers (2014) replication BF for one-sample t tests (posterior from a flat prior)."""
    d = np.linspace(-4, 4, 8001)
    post = stats.nct.pdf(t_orig, n_orig - 1, d * np.sqrt(n_orig)); post /= integrate.trapezoid(post, d)
    num = integrate.trapezoid(stats.nct.pdf(t_rep, n_rep - 1, d * np.sqrt(n_rep)) * post, d)
    return float(num / stats.t.pdf(t_rep, n_rep - 1))


def d33(n):
    """Effect size with 33% power, two-sided alpha .05, one-sample t, n participants."""
    from scipy.optimize import brentq
    tc = stats.t.ppf(.975, n - 1)
    pw = lambda d: stats.nct.sf(tc, n - 1, d * np.sqrt(n)) + stats.nct.cdf(-tc, n - 1, d * np.sqrt(n))
    return brentq(lambda d: pw(d) - 1 / 3, 1e-4, 3)


def compare():
    import intero2023_loc_cortgrad as Q
    gm = nib.load(g.GROUP_MASK).get_fdata() > 0
    m23 = mask_img().get_fdata() > 0
    pub = nib.load(PUB).get_fdata() > 0
    ours = nib.load(os.path.join(g.OUT, "group", "LOC_L1", "cope.nii.gz")).get_fdata(dtype=np.float32)
    n1 = ours.shape[-1]
    t_ours = tmap(ours, gm)
    X23 = stack(6, "AImAE"); n0 = X23.shape[-1]
    t23 = tmap(X23, m23)
    both = gm & m23
    rows = []
    # (a) Schaefer-400 parcels, Q1's coverage rule and cached spins
    lab, _, _, _, names, keep = Q.vol_parcels()
    kid = np.flatnonzero(keep) + 1
    pa = np.array([t_ours[(lab == k) & both].mean() for k in kid])
    pb = np.array([t23[(lab == k) & both].mean() for k in kid])
    ok = np.isfinite(pa) & np.isfinite(pb)
    spins = np.load(os.path.join(Q.QD, f"spins_vasa_{Q.N_PERM}_seed{Q.SEED}.npy"))
    assert spins.shape[0] == keep.sum() and ok.all(), (spins.shape, keep.sum(), ok.sum())
    for kind, f in (("pearson", lambda a, b: np.corrcoef(a, b)[0, 1]),
                    ("spearman", lambda a, b: stats.spearmanr(a, b)[0])):
        r = f(pa, pb)
        null = np.array([f(pa[spins[:, i]], pb) for i in range(spins.shape[1])])
        rows.append(dict(metric=f"(a) parcel {kind} r, our L1 t vs 2023 AI-AE t (6 mm)", estimate=r,
                         p=float((np.abs(null) >= abs(r)).mean()), n=int(len(pa)), note="Vasa spins, two-sided"))
    rows.append(dict(metric="(a) voxel Pearson r (descriptive, no null)", estimate=float(np.corrcoef(t_ours[both], t23[both])[0, 1]),
                     n=int(both.sum())))
    # (b) effect sizes
    regions = {"published AEvAI mask": pub & both}
    for r_ in ("caren_AInsL", "caren_AInsR", "caren_dACC"):
        from nilearn import image
        rm = image.resample_to_img(os.path.join(g.REPO, "ROIs", f"{r_}.nii"), nib.load(g.GROUP_MASK), interpolation="nearest",
                                   force_resample=True, copy_header=True).get_fdata() > 0
        regions[r_] = rm & both
    es = {}
    for nm, msk in regions.items():
        for study, X in (("2023", X23), ("ours", ours)):
            y = X[msk].mean(0); n = len(y); t = y.mean() / (y.std(ddof=1) / np.sqrt(n))
            se = y.std(ddof=1) / np.sqrt(n); tc = stats.t.ppf(.975, n - 1)
            es[(nm, study)] = (t, n, y.mean() / y.std(ddof=1))
            rows.append(dict(metric=f"(b) mask-mean, {study}", region=nm, n=n, estimate=float(y.mean()),
                             ci_lo=float(y.mean() - tc * se), ci_hi=float(y.mean() + tc * se), dz=float(y.mean() / y.std(ddof=1)),
                             t=float(t), p=float(2 * stats.t.sf(abs(t), n - 1)), n_vox=int(msk.sum())))
    # (c) replication BF, (d) small telescopes -- in each region
    dd33 = d33(n0)
    for nm in regions:
        t0, n0_, dz0 = es[(nm, "2023")]; t1, n1_, dz1 = es[(nm, "ours")]
        rows.append(dict(metric="(c) replication BF_r0", region=nm, estimate=rep_bf(t0, n0_, t1, n1_), n=n1_))
        sgn = np.sign(dz0)                                   # orient to the 2023 direction
        p_st = float(stats.nct.cdf(sgn * t1, n1_ - 1, dd33 * np.sqrt(n1_)))   # H0: delta = d33; H1: delta < d33
        rows.append(dict(metric="(d) small telescopes: our effect smaller than d33?", region=nm, estimate=float(sgn * dz1),
                         d33=dd33, p=p_st, n=n1_, note="p < .05 = our effect detectably smaller than d33 (failed replication)"))
    # (e) sign agreement
    rows.append(dict(metric="(e) share of published mask with our L1 t < 0", region="published AEvAI mask",
                     estimate=float((t_ours[pub & both] < 0).mean()), n_vox=int((pub & both).sum())))
    R = pd.DataFrame(rows); R.to_csv(os.path.join(RD, "EXPLORATORY_LOC_farb2023_compare.csv"), index=False)
    print(R.round(4).to_string())


if __name__ == "__main__":
    {"firstlevel": lambda: firstlevel(sys.argv[2]), "group": group, "check": check, "compare": compare}[sys.argv[1]]()
