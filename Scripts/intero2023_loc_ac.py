#!/usr/bin/env python
"""
intero2023_loc_ac.py -- EXPLORATORY LOC-AC (Preregistration/localizer_deviations.md, 2026-12-10): do the remaining
localizer results survive delayed breathing? LOC-Y's lagged RVT (A2) and acausal placebo applied to (a) the condition
contrasts (adding CAREN PIns to the read-out) and (b) LOC-L's per-block network coupling. Logged before any value.

  python Scripts/intero2023_loc_ac.py refit    # (a) one BOLD load per run: base / A2 / placebo block betas, 5 masks
  python Scripts/intero2023_loc_ac.py fc       # (b) LOC-L coupling with A2 / placebo regressors in the nuisance set
  python Scripts/intero2023_loc_ac.py checks   # base reproduces LOC-Y / LOC-L (written to the repo checks table)
  Rscript Scripts/intero2023_loc_ac_mixed.R    # models, bootstrap ratios, decision rules

Variants as intero2023_loc_yz.py (A2: rvt_z at causal lags 0-20 s; placebo: leads -4 ... -20 s; 0-filled rvt_z).
Per-run outputs stay outside the repo: $OUT/loc_c3/locac/.
"""
import os, sys, warnings
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import intero2023_loc_common as L
import intero2023_loc_block_physio as BP
import intero2023_loc_yz as YZ
g = L.g
warnings.simplefilter("ignore")

RD = os.path.join(g.REPO, "Analysis", "results")
OD = os.path.join(g.OUT, "loc_c3", "locac")
ROIS = ["caren_AInsL", "caren_AInsR", "caren_dACC", "cortex_gm", "caren_PIns"]


def masks():
    import nibabel as nib
    from nilearn import image
    M, ref = BP.masks()
    bm = ref.get_fdata() > 0
    M = {k: v for k, v in M.items()}
    M["caren_PIns"] = bm & (image.resample_to_img(os.path.join(g.REPO, "ROIs", "caren_PIns.nii"), ref,
                                                  interpolation="nearest", force_resample=True,
                                                  copy_header=True).get_fdata() > 0)
    return {r: M[r] for r in ROIS}, ref


def refit_one(sub, run, n_vol, U_idx, roi_idx):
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
    sm = smooth_array(raw, img.affine, fwhm=6, ensure_finite=True, copy=False)
    Y6 = sm[bm].T.astype(np.float32)
    del raw, sm
    Y6, _ = mean_scaling(Y6, axis=0)
    Y = Y6[:, U_idx]
    del Y6
    ev, key = BP.lsa_events(sub, run, n_vol)
    blk = ["blk%02d" % int(b) for b in key.block_index]
    base_cf = L.read_confounds(sub, run, n_vol, ())
    phys = L.read_confounds(sub, run, n_vol, ("rvt_z",))
    out = dict(block_index=key.block_index.values.astype(int), condition=key.condition.values.astype(str),
               roi_names=np.array(ROIS))
    for name, extra in (("base", None), ("A2", YZ.lag_frame(phys.rvt_z.values, YZ.LAGS)),
                        ("A2pl", YZ.lag_frame(phys.rvt_z.values, YZ.PLACEBO))):
        cf = base_cf.reset_index(drop=True) if extra is None else pd.concat([base_cf.reset_index(drop=True), extra], axis=1)
        dm = L.design(ev, cf, n_vol, L.HP_PRIMARY)
        names = [c for c in dm.columns if c.startswith("blk")]
        assert names == blk
        res, dof = fit(Y, dm, {c: {c: 1.0} for c in blk})
        out[name] = np.array([[res[c][0][ix].mean() for ix in roi_idx.values()] for c in blk])
    np.savez(f, **out)
    return f


def refit():
    from joblib import Parallel, delayed
    os.makedirs(os.path.join(OD, "runs"), exist_ok=True)
    X = YZ.block_frame(); runs = YZ.runs_of(X)
    M, ref = masks()
    bm = ref.get_fdata() > 0
    lin = np.flatnonzero(bm.ravel())
    U = np.zeros(ref.shape, bool)
    for m in M.values():
        U |= m
    U_idx = np.flatnonzero(U.ravel()[lin])
    roi_idx = {r: np.flatnonzero(m.ravel()[lin][U_idx]) for r, m in M.items()}
    print("participants", runs.subject.nunique(), "runs", len(runs), {r: len(i) for r, i in roi_idx.items()}, flush=True)
    Parallel(n_jobs=int(os.environ.get("LOCAC_JOBS", "6")), verbose=5)(
        delayed(refit_one)(r.subject, int(r.run), int(r.n_vol), U_idx, roi_idx) for r in runs.itertuples())
    rows = []
    for r in runs.itertuples():
        z = np.load(os.path.join(OD, "runs", f"{r.subject}_run-{int(r.run)}.npz"), allow_pickle=True)
        for i, b in enumerate(z["block_index"]):
            d = dict(subject=r.subject, run=int(r.run), block_index=int(b), condition=str(z["condition"][i]))
            for v in ("base", "A2", "A2pl"):
                for j, roi in enumerate(z["roi_names"]):
                    d[f"{v}__{roi}"] = float(z[v][i, j])
            rows.append(d)
    T = pd.DataFrame(rows).merge(X[["subject", "run", "block_index", "c_logdepth", "c_lograte"]],
                                 on=["subject", "run", "block_index"], validate="1:1")
    assert len(T) == 338
    T.to_csv(os.path.join(OD, "block_betas.csv"), index=False)
    print("blocks", len(T))


# --------------------------------------------------------------------------- (b) coupling
def _fc_variant(args):
    """LOC-L _fc_ours with extra regressors appended to the H7 nuisance set (both analyses)."""
    import intero2023_loc_l as LL
    import intero2023_loc_connectivity as C
    import intero2023_h7_connectivity as H7
    from nilearn.glm.first_level import make_first_level_design_matrix
    sub, run, n_vol, block_idx = args
    LL._init()
    masker, _ = LL.FCMASK
    Y = masker.transform(g.bold_path(sub, L.entity(run))).astype(np.float64)
    assert Y.shape[0] == n_vol
    gs = pd.read_csv(g.fmriprep_confounds_path(sub, L.entity(run)), sep="\t")["global_signal"].values[:, None]
    ev, model = C.loc_events(sub, run, n_vol)
    raw = pd.read_csv(L.events_path(sub, run), sep="\t")
    cf = L.read_confounds(sub, run, n_vol, [])
    rvt = L.read_confounds(sub, run, n_vol, ("rvt_z",)).rvt_z.values
    fd = cf["framewise_displacement"].values
    wins = []
    for b in block_idx:
        e = raw[(raw.block_index == b) & raw.trial_type.isin(["intero", "extero", "match"])]
        assert len(e) == 1, (sub, run, b)
        e = e.iloc[0]
        dur = min(float(e.duration), n_vol * g.TR - float(e.onset))
        wins.append((dict(subject=sub, run=int(run), block_index=int(b)), float(e.onset), dur))
    ft = g.TR * (np.arange(n_vol) + 0.5)
    out = []
    for vname, extra in (("base", None), ("A2", YZ.lag_frame(rvt, YZ.LAGS)), ("A2pl", YZ.lag_frame(rvt, YZ.PLACEBO))):
        Cn = cf[H7.NUIS].values.astype(float)
        names = list(H7.NUIS)
        if extra is not None:
            Cn = np.column_stack([Cn, extra.values]); names += list(extra.columns)
        dm = make_first_level_design_matrix(ft, events=model, hrf_model="spm + derivative", drift_model=None,
                                            add_regs=Cn, add_reg_names=names)
        for an, X in (("total", Cn), ("background", dm.drop(columns=["constant"]).values.astype(float))):
            out += [dict(r, analysis=an, variant=vname) for r in LL._blocks_fc(Y, gs, X, wins, fd, n_vol)]
    return out


def fc():
    from joblib import Parallel, delayed
    os.makedirs(OD, exist_ok=True)
    G = pd.read_csv(os.path.join(g.OUT, "loc_c3", "block_physio", "block_model_table.csv"))
    runs = G.groupby(["subject", "run"]).block_index.apply(list).reset_index().merge(L.run_list(), on=["subject", "run"])
    jobs = [(r.subject, int(r.run), int(r.n_vol), r.block_index) for r in runs.itertuples()]
    res = Parallel(n_jobs=8, verbose=2)(delayed(_fc_variant)(j) for j in jobs)
    T = pd.DataFrame([x for rr in res for x in rr])
    T.to_csv(os.path.join(OD, "fc_variants.csv"), index=False)
    print("fc", T.shape, T.groupby(["variant", "analysis"]).size().to_dict(), flush=True)


def checks():
    rows = []
    T = pd.read_csv(os.path.join(OD, "block_betas.csv"))
    Y = pd.read_csv(os.path.join(g.OUT, "loc_c3", "locyz", "block_table.csv"))
    M = T.merge(Y, on=["subject", "run", "block_index"], suffixes=("", "_y"))
    for v in ("base", "A2", "A2pl"):
        for roi in ROIS[:4]:
            a, b = M[f"{v}__{roi}"], M[f"{v}__{roi}_y"] if f"{v}__{roi}_y" in M else M[f"{v}__{roi}"]
            rows.append(dict(check=f"LOC-Y {v} {roi}", n=len(M), r=np.corrcoef(a, b)[0, 1], max_abs_diff=np.abs(a - b).max()))
    Lb = pd.read_csv(os.path.join(g.OUT, "loc_c3", "locl", "betas_ours.csv"))
    M = T.merge(Lb, on=["subject", "run", "block_index"])
    rows.append(dict(check="LOC-L base caren_PIns", n=len(M), r=np.corrcoef(M["base__caren_PIns"], M["caren_PIns"])[0, 1],
                     max_abs_diff=np.abs(M["base__caren_PIns"] - M["caren_PIns"]).max()))
    F = pd.read_csv(os.path.join(OD, "fc_variants.csv"))
    O = pd.read_csv(os.path.join(g.OUT, "loc_c3", "locl", "fc_ours.csv"))
    M = F[F.variant == "base"].merge(O, on=["subject", "run", "block_index", "analysis"], suffixes=("", "_o"))
    cols = [c for c in O.columns if c.startswith(("z_", "zgs_", "logsd_"))]
    d = max(np.nanmax(np.abs(M[c] - M[c + "_o"])) for c in cols)
    rows.append(dict(check="LOC-L fc_ours base (all z / zgs / logsd)", n=len(M), r=np.nan, max_abs_diff=d))
    rows.append(dict(check="fc blocks per variant x analysis", n=int(F.groupby(["variant", "analysis"]).size().min()),
                     r=np.nan, max_abs_diff=np.nan))
    C = pd.DataFrame(rows)
    C.to_csv(os.path.join(RD, "EXPLORATORY_LOC_AC_checks.csv"), index=False)
    print(C.to_string())


if __name__ == "__main__":
    {"refit": refit, "fc": fc, "checks": checks}[sys.argv[1]]()
