#!/usr/bin/env python
"""
intero2023_loc_farb2023_block.py -- EXPLORATORY LOC-I (Preregistration/localizer_deviations.md, 2026-11-30):
LOC-G's within-person, block-level breathing model applied to the Farb et al. (2023) localizer data.

  python Scripts/intero2023_loc_farb2023_block.py physio   # block breathing table (no brain value)
  python Scripts/intero2023_loc_farb2023_block.py betas    # per-run LSA block betas -> mask means
  python Scripts/intero2023_loc_farb2023_block.py table    # merge + validity check
  Rscript Scripts/intero2023_loc_farb2023_block_mixed.R    # M0 / M1 / MX (lme4)
  python Scripts/intero2023_loc_farb2023_block.py match    # depth-matched AI / AE block pairs

Breathing: the 2023 per-volume RVT and breathing-frequency covariates (RVTcovs.csv, FREQcovs.csv), averaged
over the volumes whose mid-time falls in [onset + 3 s, onset + 30 s). log depth = log RVT - log frequency
(LOC-G's definition, log RVT = log depth + log rate). Each centred within run.
Block responses: per run, least squares all (every one of the 10 blocks its own regressor), the 2023 model
otherwise (SPM HRF, 180 s cosine, AR(1), PSC, 6 mm). Nuisance: dvars, framewise_displacement, 6 motion
("base"); and, secondary, plus the 2023 freqcov / rvtcov ("2cov", the 2023 model as scripted).
Everything from the 2023 study stays outside the repo ($OUT/farb2023/block). Group tables only in the repo.
"""
import os, sys, warnings
import numpy as np, pandas as pd, nibabel as nib
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import intero2023_loc_farb2023 as F
import intero2023_loc_depth_c1 as D
g = F.g
warnings.simplefilter("ignore")

OD = os.path.join(F.OD, "block")
RD = F.RD
PFX = "EXPLORATORY_LOC_farb2023_block_"
COND = {"BreathReport": "intero", "CircleReport": "extero", "CircleMatch": "match",
        "BreathWatch": "p_intero", "CircleWatch": "p_extero"}
ROIS = D.MASKS + [D.GM, "pub_AEvAI"]
VARIANTS = ("base", "2cov")
CALIPER = 0.15
MIN_VOL = 12                                         # blocks entirely inside the run (6 of 880 end after it)


def runs():
    o = pd.read_csv(os.path.join(F.MABT, "ReferenceFiles", "localizer_onsets_addresprates.csv"))
    return o


def physio():
    o = runs()
    rv = pd.read_csv(os.path.join(F.MABT, "AnalysisFiles", "RVTcovs.csv"))
    fr = pd.read_csv(os.path.join(F.MABT, "AnalysisFiles", "FREQcovs.csv"))
    rows = []
    for r in o.itertuples():
        key = f"{r.Pnum}_{r.Session}_{r.Run}"
        v, f = rv[key].values, fr[key].values
        mt = F.TR * (np.arange(len(v)) + 0.5)
        for c, lab in COND.items():
            for k in (1, 2):
                on = float(getattr(r, f"{c}_{k}"))
                w = (mt >= on + D.SKIP) & (mt < on + 30.0)
                rows.append(dict(pid=int(r.Pnum), ses=int(r.Session), run=int(r.Run), cond2023=c, rep=k,
                                 condition=lab, onset=on, n_vol=int(w.sum()), rvt=v[w].mean(), freq=f[w].mean(),
                                 freq_block_file=float(getattr(r, f"Freq_{c}_{k}"))))
    B = pd.DataFrame(rows)
    B["run_id"] = B.pid.astype(str) + "_" + B.ses.astype(str) + "_" + B.run.astype(str)
    B["logrvt"] = np.log(B.rvt); B["lograte"] = np.log(B.freq); B["logdepth"] = B.logrvt - B.lograte
    for v in ("logrvt", "lograte", "logdepth"):
        B["c_" + v] = B[v] - B.groupby("run_id")[v].transform("mean")
    os.makedirs(OD, exist_ok=True)
    B.to_csv(os.path.join(OD, "block_physio.csv"), index=False)
    # descriptives (physiology only)
    print("participants", B.pid.nunique(), "runs", B.run_id.nunique(), "blocks", len(B),
          "n_vol per block", B.n_vol.min(), "-", B.n_vol.max())
    print("r(block-mean FREQ, onsets-file block Freq)", round(np.corrcoef(B.freq, B.freq_block_file)[0, 1], 3))
    w = B.pivot_table(index=["run_id", "condition"], columns="rep", values=["c_logrvt", "c_logdepth", "c_lograte"])
    for v in ("c_logrvt", "c_logdepth", "c_lograte"):
        print("same-condition block r", v, round(np.corrcoef(w[(v, 1)], w[(v, 2)])[0, 1], 3), "pairs", len(w))
    pm = B.groupby(["pid", "condition"])[["c_logrvt", "c_logdepth", "c_lograte"]].mean().unstack()
    for v in ("c_logrvt", "c_logdepth", "c_lograte"):
        for a, b in (("intero", "extero"), ("match", "intero"), ("p_intero", "p_extero")):
            d = pm[(v, a)] - pm[(v, b)]
            t = stats.ttest_1samp(d, 0)
            print(f"{v} {a}-{b}: mean {d.mean():.3f} sd {d.std():.3f} t {t.statistic:.2f} p {t.pvalue:.4f} "
                  f"n<=0 {(d <= 0).sum()}/{len(d)}")


def masks():
    from nilearn import image
    ref = nib.load(g.GROUP_MASK); bm = ref.get_fdata() > 0
    m23 = F.mask_img().get_fdata() > 0
    M = {}
    for r in D.MASKS:
        M[r] = bm & m23 & (image.resample_to_img(os.path.join(g.REPO, "ROIs", f"{r}.nii"), ref, interpolation="nearest",
                                                 force_resample=True, copy_header=True).get_fdata() > 0)
    ho = image.resample_to_img(D.HO, ref, interpolation="nearest", force_resample=True, copy_header=True).get_fdata()
    M[D.GM] = bm & m23 & np.isin(ho, D.HO_CORTEX)
    M["pub_AEvAI"] = bm & m23 & (nib.load(F.PUB).get_fdata() > 0)
    return M, ref


def design(pid, ses, run, n_vol, variant):
    from nilearn.glm.first_level import make_first_level_design_matrix
    o = runs(); row = o[(o.Pnum == pid) & (o.Session == ses) & (o.Run == run)].iloc[0]
    ev = pd.DataFrame([dict(onset=float(row[f"{c}_{k}"]), duration=30.0, trial_type=f"blk_{c}_{k}")
                       for c in F.CONDS for k in (1, 2)])
    cf = pd.read_csv(F.conf(pid, ses, run), sep="\t", na_values="n/a")[F.NUIS].fillna(0.0).reset_index(drop=True)
    assert len(cf) == n_vol
    if variant == "2cov":
        key = f"{pid}_{ses}_{run}"
        fr = pd.read_csv(os.path.join(F.MABT, "AnalysisFiles", "FREQcovs.csv"))[key].values
        rv = pd.read_csv(os.path.join(F.MABT, "AnalysisFiles", "RVTcovs.csv"))[key].values
        cf = pd.concat([pd.DataFrame(dict(freqcov=fr, rvtcov=rv)), cf], axis=1)
    ft = F.TR * (np.arange(n_vol) + 0.5)
    return make_first_level_design_matrix(ft, events=ev, hrf_model="spm", drift_model="cosine",
                                          high_pass=1.0 / F.HP, add_regs=cf.values, add_reg_names=list(cf.columns))


def betas_one(pid, ses, run, mask_img, roi_idx):
    from nilearn.maskers import NiftiMasker
    from nilearn.glm.first_level.first_level import mean_scaling
    from intero2023_firstlevel import fit
    mk = NiftiMasker(mask_img=mask_img, smoothing_fwhm=6, standardize=False).fit()
    y = mk.transform(F.bold(pid, ses, run)); y, _ = mean_scaling(y, axis=0)
    rows = []
    for variant in VARIANTS:
        dm = design(pid, ses, run, y.shape[0], variant)
        specs = {c: {c: 1.0} for c in dm.columns if c.startswith("blk_")}
        out, dof = fit(y, dm, specs)
        for c, (e, v) in out.items():
            _, c23, k = c.split("_")
            r = dict(pid=pid, ses=ses, run=run, cond2023=c23, rep=int(k), variant=variant, dof=dof)
            for roi, ix in roi_idx.items():
                r[roi] = float(e[ix].mean())
            rows.append(r)
    return rows


def betas():
    from joblib import Parallel, delayed
    os.makedirs(OD, exist_ok=True)
    M, ref = masks()
    U = np.zeros(ref.shape, bool)
    for m in M.values():
        U |= m
    mask_img = nib.Nifti1Image(U.astype(np.uint8), ref.affine, ref.header)
    lin = np.flatnonzero(U.ravel())
    roi_idx = {r: np.flatnonzero(np.isin(lin, np.flatnonzero(m.ravel()))) for r, m in M.items()}
    print({r: len(i) for r, i in roi_idx.items()}, flush=True)
    o = runs()
    res = Parallel(n_jobs=8, verbose=5)(delayed(betas_one)(int(r.Pnum), int(r.Session), int(r.Run), mask_img, roi_idx)
                                        for r in o.itertuples())
    T = pd.DataFrame([x for rr in res for x in rr])
    T.to_csv(os.path.join(OD, "block_betas.csv"), index=False)
    print(T.shape)


def table():
    B = pd.read_csv(os.path.join(OD, "block_physio.csv"))
    T = pd.read_csv(os.path.join(OD, "block_betas.csv"))
    M, _ = masks()
    chk = []
    # validity: per participant, mean AI blocks - mean AE blocks vs the LOC-H 6 mm AI - AE FFX effect (mask mean)
    for variant in VARIANTS:
        t = T[T.variant == variant]
        a = t.groupby(["pid", "cond2023"])[ROIS].mean()
        dd = a.xs("BreathReport", level=1) - a.xs("CircleReport", level=1)
        ref = {}
        for p in dd.index:
            img = nib.load(os.path.join(F.OD, "firstlevel", f"ID{p:02d}_sm-6_con-AImAE_effect.nii.gz")).get_fdata(dtype=np.float32)
            ref[p] = {r: float(img[m].mean()) for r, m in M.items()}
        ref = pd.DataFrame(ref).T.loc[dd.index]
        for r in ROIS:
            chk.append(dict(check=f"LSA ({variant}) AI - AE block mean vs LOC-H 6 mm AI - AE effect", roi=r, n=len(dd),
                            r=float(np.corrcoef(dd[r], ref[r])[0, 1]), mean_lsa=float(dd[r].mean()),
                            mean_ffx=float(ref[r].mean())))
    X = B.merge(T, on=["pid", "ses", "run", "cond2023", "rep"], how="left", validate="1:m")
    assert X[ROIS].notna().all().all() and len(X) == 2 * len(B)
    X = X.rename(columns={"pid": "subject"})
    keep = ["subject", "ses", "run", "run_id", "variant", "cond2023", "rep", "condition", "n_vol", "c_logdepth", "c_lograte",
            "c_logrvt"] + ROIS
    X[keep].to_csv(os.path.join(OD, "block_model_table.csv"), index=False)
    chk.append(dict(check="block set", roi="", n=X.subject.nunique(), r=np.nan, mean_lsa=len(B),
                    mean_ffx=B.run_id.nunique()))
    C = pd.DataFrame(chk); C.to_csv(os.path.join(RD, PFX + "checks.csv"), index=False)
    print(C.round(3).to_string())


def match():
    from scipy.optimize import linear_sum_assignment
    X0 = pd.read_csv(os.path.join(OD, "block_model_table.csv"))
    X0 = X0[X0.n_vol >= MIN_VOL]                     # blocks entirely inside the run
    rows = []

    def one(y, what, variant, roi="", n_pairs=np.nan):
        n = len(y); m = y.mean(); sd = y.std(ddof=1); se = sd / np.sqrt(n); tc = stats.t.ppf(.975, n - 1)
        t = m / se; p = 2 * stats.t.sf(abs(t), n - 1)
        return dict(variant=variant, measure=what, roi=roi, n_participants=n, n_pairs=n_pairs, mean=m,
                    ci_lo=m - tc * se, ci_hi=m + tc * se, dz=m / sd, t=t, p=p)
    for variant in VARIANTS:
        X = X0[(X0.variant == variant) & X0.condition.isin(["intero", "extero"])]
        pairs = []
        for s, d in X.groupby("subject"):
            a, b = d[d.condition == "intero"], d[d.condition == "extero"]
            cost = np.abs(a.c_logrvt.values[:, None] - b.c_logrvt.values[None, :])
            ia, ib = linear_sum_assignment(cost)
            for i, j in zip(ia, ib):
                if cost[i, j] <= CALIPER:
                    ra, rb = a.iloc[i], b.iloc[j]
                    p = dict(subject=s, d_logrvt=ra.c_logrvt - rb.c_logrvt, d_logdepth=ra.c_logdepth - rb.c_logdepth,
                             d_lograte=ra.c_lograte - rb.c_lograte, same_run=int(ra.run_id == rb.run_id))
                    for r in ROIS:
                        p[r] = ra[r] - rb[r]
                    pairs.append(p)
        P = pd.DataFrame(pairs); S = P.groupby("subject").mean(numeric_only=True)
        for v in ("d_logrvt", "d_logdepth", "d_lograte", "same_run"):
            rows.append(one(S[v], "balance: " + v, variant, n_pairs=len(P)))
        test = [one(S[r], "matched Intero - Extero beta", variant, r, len(P)) for r in ROIS]
        for t, ph in zip(test[:3], D.holm(np.array([t["p"] for t in test[:3]]))):
            t["p_holm3"] = ph
        rows += test
        # descriptive: participants whose mean Intero - Extero log RVT <= 0 (all blocks)
        pm = X.groupby(["subject", "condition"])
        xr = pm.c_logrvt.mean().unstack(); xs = xr.index[(xr.intero - xr.extero) <= 0]
        if len(xs) >= 3:
            for r in ROIS:
                b = pm[r].mean().unstack().loc[xs]
                rows.append(one(b.intero - b.extero, "descriptive: participants with Intero - Extero log RVT <= 0", variant, r))
    R = pd.DataFrame(rows); R.to_csv(os.path.join(RD, PFX + "matched.csv"), index=False)
    print(R.round(4).to_string())


if __name__ == "__main__":
    {"physio": physio, "betas": betas, "table": table, "match": match}[sys.argv[1]]()
