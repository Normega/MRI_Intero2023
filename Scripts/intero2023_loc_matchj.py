#!/usr/bin/env python
"""
intero2023_loc_matchj.py -- EXPLORATORY LOC-J (Preregistration/localizer_deviations.md, 2026-11-30):
is Match < Intero (and Match < Extero) explained by heart rate, pulse amplitude or breathing regularity?
And where do the breathing-adjusted condition effects sit (Schaefer-400 parcels, both data sets)?

  python Scripts/intero2023_loc_matchj.py table           # LOC-G blocks + pulse + regularity -> model table
  python Scripts/intero2023_loc_matchj.py parcels_ours    # LOC-G LSA refit, Schaefer-400 parcel means
  python Scripts/intero2023_loc_matchj.py parcels_2023    # LOC-I LSA refit, Schaefer-400 parcel means
  Rscript Scripts/intero2023_loc_matchj_mixed.R           # mask-level models
  Rscript Scripts/intero2023_loc_matchj_parcels.R         # parcel-level models
  python Scripts/intero2023_loc_matchj.py spin            # cross-data-set parcel correspondence

Physiology inputs: Scripts/intero2023_loc_pulse.py (beats, regularity). Per-block and per-participant
intermediates stay outside the repo ($OUT/loc_c3/matchj/). Group-level tables only in the repo.
"""
import os, sys, warnings
import numpy as np, pandas as pd, nibabel as nib
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import intero2023_loc_common as L
g = L.g
warnings.simplefilter("ignore")

OD = os.path.join(g.OUT, "loc_c3", "matchj")
PD = os.path.join(g.OUT, "loc_c3", "pulse")
GD = os.path.join(g.OUT, "loc_c3", "block_physio")
RD = os.path.join(g.REPO, "Analysis", "results")
PFX = "EXPLORATORY_LOC_matchj_"
MASKS = ["caren_AInsL", "caren_AInsR", "caren_dACC", "cortex_gm"]


def centre(X, v, by=("subject", "run")):
    return X[v] - X.groupby(list(by))[v].transform("mean")


def table():
    X = pd.read_csv(os.path.join(GD, "block_model_table.csv"))            # LOC-G set (338 blocks)
    P = pd.read_csv(os.path.join(PD, "pulse_blocks.csv"))
    R = pd.read_csv(os.path.join(PD, "block_breath_regularity.csv"))
    X = X.merge(P[["subject", "run", "block_index", "hr_bpm", "pulse_amp_rel", "usable"]].rename(columns={"usable": "pulse_ok"}),
                on=["subject", "run", "block_index"], how="left", validate="1:1")
    X = X.merge(R[["subject", "run", "block_index", "period_cv", "amp_cv"]], on=["subject", "run", "block_index"],
                how="left", validate="1:1")
    X["pulse_ok"] = X.pulse_ok.fillna(False).astype(bool)
    J = X[X.pulse_ok & (X.period_cv > 0) & (X.amp_cv > 0)].copy()
    # every covariate re-centred within run over the analysed blocks (LOC-G's rule)
    J["c_logdepth"] = centre(J.assign(v=J.c_logdepth), "v"); J["c_lograte"] = centre(J.assign(v=J.c_lograte), "v")
    for v, src in (("c_loghr", "hr_bpm"), ("c_logpamp", "pulse_amp_rel"), ("c_logpcv", "period_cv"), ("c_logacv", "amp_cv")):
        J[v] = centre(J.assign(v=np.log(J[src])), "v")
    J["c_petco2"] = centre(J.assign(v=J.petco2), "v")
    os.makedirs(OD, exist_ok=True)
    J.to_csv(os.path.join(OD, "matchj_block_table.csv"), index=False)
    # physiology-only descriptives: per participant, condition means of the run-centred covariates
    rows = [dict(measure="block set", contrast="", n=J.subject.nunique(), mean=len(J), sd=J.groupby(["subject", "run"]).ngroups)]
    rows += [dict(measure="blocks per condition", contrast=c, n=np.nan, mean=int((J.condition == c).sum()), sd=np.nan)
             for c in ("intero", "extero", "match")]
    pm = J.groupby(["subject", "condition"])[["c_logdepth", "c_lograte", "c_loghr", "c_logpamp", "c_logpcv", "c_logacv"]].mean().unstack()
    for v in ("c_logdepth", "c_lograte", "c_loghr", "c_logpamp", "c_logpcv", "c_logacv"):
        for a, b in (("intero", "extero"), ("match", "intero"), ("match", "extero")):
            d = (pm[(v, a)] - pm[(v, b)]).dropna()
            t = stats.ttest_1samp(d, 0)
            rows.append(dict(measure=v, contrast=f"{a} - {b}", n=len(d), mean=d.mean(), sd=d.std(ddof=1),
                             t=t.statistic, p=t.pvalue, n_le0=int((d <= 0).sum())))
    # within-condition, within-run correlations among the covariates (collinearity, reported)
    cv = ["c_logdepth", "c_lograte", "c_loghr", "c_logpamp", "c_logpcv", "c_logacv"]
    C = J[cv].corr()
    for i, a in enumerate(cv):
        for b in cv[i + 1:]:
            rows.append(dict(measure="within-run r", contrast=f"{a} x {b}", n=len(J), mean=C.loc[a, b]))
    D = pd.DataFrame(rows); D.to_csv(os.path.join(RD, PFX + "physio.csv"), index=False)
    print(D.round(3).to_string())


# ------------------------------------------------------------------------------- parcels
def parcel_index(ref_mask):
    import intero2023_loc_cortgrad as Q
    lab, gm, n_all, n_in, names, keep = Q.vol_parcels()
    import intero2023_loc_farb2023 as F
    both = gm & (F.mask_img().get_fdata() > 0)
    kid = np.flatnonzero(keep) + 1
    U = np.isin(lab, kid) & both
    lin = np.flatnonzero(U.ravel())
    lv = lab.ravel()[lin]
    roi_idx = {f"p{k:03d}": np.flatnonzero(lv == k) for k in kid}
    roi_idx = {k: v for k, v in roi_idx.items() if len(v)}
    img = nib.Nifti1Image(U.astype(np.uint8), ref_mask.affine, ref_mask.header)
    return img, roi_idx


def parcels_ours():
    from joblib import Parallel, delayed
    import intero2023_loc_block_physio as P
    os.makedirs(OD, exist_ok=True)
    ref = nib.load(g.GROUP_MASK)
    img, roi_idx = parcel_index(ref)
    B = P.block_set()
    runs = B[["subject", "run"]].drop_duplicates().merge(L.run_list(), on=["subject", "run"])
    print("parcels", len(roi_idx), "runs", len(runs), flush=True)
    res = Parallel(n_jobs=8, verbose=5)(delayed(P.betas_one)(r.subject, int(r.run), int(r.n_vol), img, roi_idx)
                                        for r in runs.itertuples())
    T = pd.DataFrame([x for rr in res for x in rr])
    T = T[[c for c in T.columns if not c.endswith("_var")]]
    T.to_csv(os.path.join(OD, "parcel_betas_ours.csv"), index=False)
    print(T.shape)


def parcels_2023():
    from joblib import Parallel, delayed
    import intero2023_loc_farb2023_block as FB
    os.makedirs(OD, exist_ok=True)
    ref = nib.load(g.GROUP_MASK)
    img, roi_idx = parcel_index(ref)
    o = FB.runs()
    print("parcels", len(roi_idx), "runs", len(o), flush=True)
    res = Parallel(n_jobs=8, verbose=5)(delayed(FB.betas_one)(int(r.Pnum), int(r.Session), int(r.Run), img, roi_idx)
                                        for r in o.itertuples())
    T = pd.DataFrame([x for rr in res for x in rr])
    T = T[T.variant == "base"]
    B = pd.read_csv(os.path.join(FB.OD, "block_model_table.csv"))
    B = B[B.variant == "base"][["subject", "ses", "run", "run_id", "cond2023", "rep", "condition", "n_vol",
                                "c_logdepth", "c_lograte", "c_logrvt"]]
    T = T.rename(columns={"pid": "subject"}).merge(B, on=["subject", "ses", "run", "cond2023", "rep"], validate="1:1")
    T.to_csv(os.path.join(OD, "parcel_betas_2023.csv"), index=False)
    print(T.shape)


def spin():
    import intero2023_loc_cortgrad as Q
    lab, gm, n_all, n_in, names, keep = Q.vol_parcels()
    kid = np.flatnonzero(keep) + 1
    spins = np.load(os.path.join(Q.QD, f"spins_vasa_{Q.N_PERM}_seed{Q.SEED}.npy"))
    T = pd.read_csv(os.path.join(RD, PFX + "parcels.csv"))
    rows = []

    def vec(model, contrast):
        d = T[(T.model == model) & (T.contrast == contrast)].set_index("parcel").t
        return np.array([d.get(f"p{k:03d}", np.nan) for k in kid])
    pairs = [("ours M1", "2023 M1"), ("ours M4", "2023 M1"), ("ours M0", "2023 M0")]
    for a, b in pairs:
        for c in ("intero - extero", "match - intero", "match - extero"):
            va, vb = vec(a, c), vec(b, c)
            ok = np.isfinite(va) & np.isfinite(vb)
            if ok.sum() < 50:
                continue
            assert ok.all(), (a, b, c, ok.sum())
            r = np.corrcoef(va, vb)[0, 1]
            null = np.array([np.corrcoef(va[spins[:, i]], vb)[0, 1] for i in range(spins.shape[1])])
            rows.append(dict(map_a=a, map_b=b, contrast=c, n_parcels=int(ok.sum()), pearson_r=r,
                             p_spin=float((np.abs(null) >= abs(r)).mean())))
    R = pd.DataFrame(rows); R.to_csv(os.path.join(RD, PFX + "spin.csv"), index=False)
    print(R.round(4).to_string())


if __name__ == "__main__":
    {"table": table, "parcels_ours": parcels_ours, "parcels_2023": parcels_2023, "spin": spin}[sys.argv[1]]()
