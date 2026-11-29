#!/usr/bin/env python
"""
intero2023_loc_block_physio.py -- EXPLORATORY LOC-G (Preregistration/localizer_deviations.md,
2026-11-29, "within-person, block-level breathing model of the localizer contrasts").
Logged and committed (475ad06) before any block beta was computed.

  python Scripts/intero2023_loc_block_physio.py betas    # per-run LSA block betas -> mask means
  python Scripts/intero2023_loc_block_physio.py table    # merge with block breathing / PetCO2; validity check
  Rscript Scripts/intero2023_loc_block_physio_mixed.R    # M0 / M1 / M2 / interaction (lme4)
  python Scripts/intero2023_loc_block_physio.py match    # depth-matched Intero / Extero block pairs

Block responses: one regressor per compliant Intero, Extero and Match block (least squares all);
self, instruction and intero_nc as registered. 6 mm, PSC per run, SPM HRF, 200 s DCT, swc7p base
nuisance sheet, AR(1) (intero2023_firstlevel.fit), fitted in the union of the outcome masks.
Breathing: step-1 per-block table (physio_stage.pkl) via intero2023_loc_depth_c1.block_table.
Intermediates (per block, per participant) stay outside the repo: $OUT/loc_c3/block_physio/.
Group-level tables: Analysis/results/EXPLORATORY_LOC_block_{checks,models,matched}.csv.
"""
import os, sys, json, warnings
import numpy as np, pandas as pd
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import intero2023_loc_common as L
import intero2023_loc_depth_c1 as D
g = L.g
warnings.simplefilter("ignore")

RD = os.path.join(g.REPO, "Analysis", "results")
OD = os.path.join(g.OUT, "loc_c3", "block_physio")
PFX = "EXPLORATORY_LOC_block_"
ROIS = D.MASKS + [D.GM]
BLOCK_CONDS = ["intero", "extero", "match"]
CALIPER = 0.15


def block_set():
    """Physiology block set: L1 set x depth-x-C1 run set, logged counts 35 / 62 / 338."""
    S, _, _ = L.participant_sets()
    B = D.block_table()
    B = B[B.subject.isin(S["intero"])].copy()
    return B


def masks():
    import nibabel as nib
    from nilearn import image
    ref = nib.load(g.GROUP_MASK); bm = ref.get_fdata() > 0
    M = {}
    for r in D.MASKS:
        M[r] = bm & (image.resample_to_img(os.path.join(g.REPO, "ROIs", f"{r}.nii"), ref, interpolation="nearest",
                                           force_resample=True, copy_header=True).get_fdata() > 0)
    ho = image.resample_to_img(D.HO, ref, interpolation="nearest", force_resample=True, copy_header=True).get_fdata()
    M[D.GM] = bm & np.isin(ho, D.HO_CORTEX)
    return M, ref


def lsa_events(sub, run, n_vol):
    """Registered coding (L.read_events), with each compliant Intero / Extero / Match block renamed
    blk<index>. Asserts it agrees row by row with the registered events."""
    ev = pd.read_csv(L.events_path(sub, run), sep="\t")
    ev = ev[["onset", "duration", "trial_type", "block_index", "n_presses"]].copy()
    it = ev.trial_type == "intero"
    nc = it & (pd.to_numeric(ev.n_presses, errors="coerce") < L.MIN_PRESSES)
    ev.loc[nc, "trial_type"] = "intero_nc"
    ev = ev[ev.trial_type != "rest"]
    end = n_vol * g.TR
    over = (ev.onset + ev.duration) > end
    ev.loc[over, "duration"] = (end - ev.loc[over, "onset"]).clip(lower=0)
    ev = ev[ev.duration > 0].reset_index(drop=True)
    ref, _ = L.read_events(sub, run, n_vol)
    assert np.allclose(ref.onset.values, ev.onset.values) and (ref.trial_type.values == ev.trial_type.values).all()
    lab = ev.trial_type.isin(BLOCK_CONDS)
    key = ev.loc[lab, ["block_index", "trial_type"]].rename(columns={"trial_type": "condition"})
    ev.loc[lab, "trial_type"] = ["blk%02d" % int(b) for b in ev.loc[lab, "block_index"]]
    return ev[["onset", "duration", "trial_type"]], key


def betas_one(sub, run, n_vol, mask_img, roi_idx):
    from nilearn.maskers import NiftiMasker
    from nilearn.glm.first_level.first_level import mean_scaling
    from intero2023_firstlevel import fit
    mk = NiftiMasker(mask_img=mask_img, smoothing_fwhm=6, standardize=False).fit()
    y = mk.transform(g.bold_path(sub, L.entity(run)))
    assert y.shape[0] == n_vol
    y, _ = mean_scaling(y, axis=0)
    ev, key = lsa_events(sub, run, n_vol)
    cf = L.read_confounds(sub, run, n_vol, ())
    dm = L.design(ev, cf, n_vol, L.HP_PRIMARY)
    specs = {c: {c: 1.0} for c in dm.columns if c.startswith("blk")}
    out, dof = fit(y, dm, specs)
    rows = []
    for k in key.itertuples():
        c = "blk%02d" % int(k.block_index)
        e, v = out[c]
        r = dict(subject=sub, run=int(run), block_index=int(k.block_index), condition=k.condition, dof=dof)
        for roi, ix in roi_idx.items():
            r[roi] = float(e[ix].mean()); r[roi + "_var"] = float(v[ix].mean())
        rows.append(r)
    return rows


def betas():
    import nibabel as nib
    from joblib import Parallel, delayed
    os.makedirs(OD, exist_ok=True)
    B = block_set()
    runs = B[["subject", "run"]].drop_duplicates().merge(L.run_list(), on=["subject", "run"])
    print("participants", runs.subject.nunique(), "runs", len(runs), "blocks with breathing", len(B))
    M, ref = masks()
    U = np.zeros(ref.shape, bool)
    for m in M.values():
        U |= m
    mask_img = nib.Nifti1Image(U.astype(np.uint8), ref.affine, ref.header)
    lin = np.flatnonzero(U.ravel())
    roi_idx = {r: np.flatnonzero(np.isin(lin, np.flatnonzero(m.ravel()))) for r, m in M.items()}
    print({r: len(i) for r, i in roi_idx.items()})
    res = Parallel(n_jobs=8, verbose=5)(delayed(betas_one)(r.subject, int(r.run), int(r.n_vol), mask_img, roi_idx)
                                        for r in runs.itertuples())
    T = pd.DataFrame([x for rr in res for x in rr])
    T.to_csv(os.path.join(OD, "block_betas.csv"), index=False)
    print(T.shape, T.groupby("condition").size().to_dict())


def petco2_block(B):
    man = L.run_list().set_index(["subject", "run"])
    val = np.full(len(B), np.nan)
    for (s, r), d in B.groupby(["subject", "run"]):
        if not bool(man.loc[(s, r), "has_petco2"]):
            continue
        f = os.path.join(L.REGDIR, f"{s}_{L.entity(r)}_petco2.tsv")
        if not os.path.exists(f):
            continue
        p = pd.read_csv(f, sep="\t", na_values="n/a").petco2_raw.values
        vt = g.TR * np.arange(len(p))
        for i, b in zip(d.index, d.itertuples()):
            m = (vt >= b.onset + D.SKIP) & (vt < b.onset + b.duration)
            v = p[m]
            if np.isfinite(v).sum() >= 3:
                val[B.index.get_loc(i)] = np.nanmean(v)
    return val


def table():
    import nibabel as nib
    B = block_set().reset_index(drop=True)
    T = pd.read_csv(os.path.join(OD, "block_betas.csv"))
    # validity: mean LSA block beta per condition vs registered joint 6 mm condition effect (mask mean)
    M, _ = masks()
    chk = []
    for con in BLOCK_CONDS:
        a = T[T.condition == con].groupby("subject")[ROIS].mean()
        ref = {}
        for s in a.index:
            img = nib.load(L.fl_name(s, "joint", 6, "base", con, "effect")).get_fdata(dtype=np.float32)
            ref[s] = {r: float(img[m].mean()) for r, m in M.items()}
        ref = pd.DataFrame(ref).T.loc[a.index]
        for r in ROIS:
            chk.append(dict(check="LSA block mean vs registered joint condition effect", condition=con, roi=r,
                            n=len(a), r=float(np.corrcoef(a[r], ref[r])[0, 1]),
                            mean_lsa=float(a[r].mean()), mean_registered=float(ref[r].mean())))
    X = B.merge(T, on=["subject", "run", "block_index", "condition"], how="left", validate="1:1")
    assert X[ROIS].notna().all().all()
    X["c_logdepth"] = np.log(X.depth_rel) - X.groupby(["subject", "run"]).depth_rel.transform(lambda v: np.log(v).mean())
    X["c_lograte"] = np.log(X.rate_brpm) - X.groupby(["subject", "run"]).rate_brpm.transform(lambda v: np.log(v).mean())
    X["c_logrvt"] = X.c_logdepth + X.c_lograte
    X["petco2"] = petco2_block(X)
    X["c_petco2"] = X.petco2 - X.groupby(["subject", "run"]).petco2.transform("mean")
    keep = ["subject", "run", "block_index", "condition", "n_breaths", "c_logdepth", "c_lograte", "c_logrvt",
            "petco2", "c_petco2"] + ROIS
    X[keep].to_csv(os.path.join(OD, "block_model_table.csv"), index=False)
    chk.append(dict(check="block set", n=X.subject.nunique(), r=np.nan, condition="all", roi="",
                    mean_lsa=len(X), mean_registered=X.groupby(["subject", "run"]).ngroups))
    chk.append(dict(check="blocks with PetCO2", n=X[X.c_petco2.notna()].subject.nunique(), r=np.nan,
                    condition="all", roi="", mean_lsa=int(X.c_petco2.notna().sum()), mean_registered=np.nan))
    C = pd.DataFrame(chk); C.to_csv(os.path.join(RD, PFX + "checks.csv"), index=False)
    print(C.round(3).to_string())


def match():
    from scipy.optimize import linear_sum_assignment
    X = pd.read_csv(os.path.join(OD, "block_model_table.csv"))
    X = X[X.condition.isin(["intero", "extero"])]
    pairs = []
    for s, d in X.groupby("subject"):
        a, b = d[d.condition == "intero"], d[d.condition == "extero"]
        if not len(a) or not len(b):
            continue
        cost = np.abs(a.c_logrvt.values[:, None] - b.c_logrvt.values[None, :])
        ia, ib = linear_sum_assignment(cost)
        for i, j in zip(ia, ib):
            if cost[i, j] <= CALIPER:
                ra, rb = a.iloc[i], b.iloc[j]
                p = dict(subject=s, d_logrvt=ra.c_logrvt - rb.c_logrvt, d_logdepth=ra.c_logdepth - rb.c_logdepth,
                         d_lograte=ra.c_lograte - rb.c_lograte, same_run=int(ra.run == rb.run))
                for r in ROIS:
                    p[r] = ra[r] - rb[r]
                pairs.append(p)
    P = pd.DataFrame(pairs)
    S = P.groupby("subject").mean(numeric_only=True)
    n_pairs = P.groupby("subject").size()
    rows = []

    def one(y, what, roi=""):
        n = len(y); m = y.mean(); sd = y.std(ddof=1); se = sd / np.sqrt(n); tc = stats.t.ppf(.975, n - 1)
        t = m / se; p = 2 * stats.t.sf(abs(t), n - 1)
        return dict(measure=what, roi=roi, n_participants=n, n_pairs=int(len(P)), mean=m, ci_lo=m - tc * se,
                    ci_hi=m + tc * se, dz=m / sd, t=t, p=p)
    for v in ("d_logrvt", "d_logdepth", "d_lograte", "same_run"):
        rows.append(one(S[v], "balance: " + v))
    test = [one(S[r], "matched Intero - Extero beta", r) for r in ROIS]
    ps = D.holm(np.array([t["p"] for t in test[:3]]))
    for t, ph in zip(test[:3], ps):
        t["p_holm3"] = ph
    rows += test
    # descriptive: participants whose mean Intero - Extero log RVT <= 0 (all blocks)
    X2 = pd.read_csv(os.path.join(OD, "block_model_table.csv"))
    pm = X2[X2.condition.isin(["intero", "extero"])].groupby(["subject", "condition"])
    xr = pm.c_logrvt.mean().unstack().dropna(); xs = xr.index[(xr.intero - xr.extero) <= 0]
    for r in ROIS:
        b = pm[r].mean().unstack().loc[xs]
        rr = one(b.intero - b.extero, "descriptive: participants with Intero - Extero log RVT <= 0", r)
        rr["n_pairs"] = np.nan; rows.append(rr)
    R = pd.DataFrame(rows)
    R.to_csv(os.path.join(RD, PFX + "matched.csv"), index=False)
    print("pairs per participant", n_pairs.describe().round(2).to_dict())
    print(R.round(4).to_string())


if __name__ == "__main__":
    {"betas": betas, "table": table, "match": match}[sys.argv[1]]()
