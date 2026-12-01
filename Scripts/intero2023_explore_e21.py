#!/usr/bin/env python
"""
intero2023_explore_e21.py -- EXPLORATORY E21 (Preregistration/deviations.md, 2026-12-01): is H1 (paced < free)
explained by epoch-level breathing depth and rate? LOC-G's within-run block model, applied to the breathing runs.

  python Scripts/intero2023_explore_e21.py table     # physiology only: epoch set, covariates, descriptives
  python Scripts/intero2023_explore_e21.py betas     # least-squares-all epoch betas, H1 masks + cortical GM
  python Scripts/intero2023_explore_e21.py checks    # validity check vs the registered C1 + depth-matched epochs
  Rscript Scripts/intero2023_explore_e21_mixed.R     # mixed models

Epochs: the registered event model (FirstLevel/*_desc-model_events.tsv, run list of 90 runs / 47 participants).
Each paced epoch (all four paced conditions) and each free epoch gets its own regressor; rating and subrating are
modelled as registered (Model A). Registered base confounds, 'spm + derivative' HRF, AR(1), PSC (mean scaling),
6 mm, group mask. Analysed epochs: H1's paced side (aware, unaware, nochange) and free, with usable breath measures
($OUT/e20/epoch_breath.csv: E16a's log median breath amplitude = depth, log 60 / median breath period = rate,
>= 3 breaths, belt-measured). Run kept if >= 2 usable paced-side and >= 2 usable free epochs.
Covariates centred within run over the analysed epochs. PetCO2 (secondary): E16a's per-epoch mean of the
per-volume end-tidal series (runs with has_petco2), centred within run.
Per-epoch intermediates stay outside the repo ($OUT/e21/). Group-level tables only in the repo.
"""
import os, sys, json, warnings
import numpy as np, pandas as pd
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import intero2023_glm_common as g
q = g.q
warnings.simplefilter("ignore")

OD = os.path.join(g.OUT, "e21")
RD = os.path.join(g.REPO, "Analysis", "results")
PFX = "EXPLORATORY_E21_"
H1 = ["caren_PIns", "caren_COper", "caren_SM"]
GM = "cortex_gm"
from intero2023_loc_depth_c1 import HO  # noqa: E402  (LOC-G cortical GM definition)
MIN_EPOCHS = 2
CALIPER = 0.15


def centre(X, v):
    return X[v] - X.groupby(["subject", "bids_entity"])[v].transform("mean")


def epoch_co2(sub, ent, ev):
    f = os.path.join(g.REPO, "Data", "regressors", f"{sub}_{ent}_petco2.tsv")
    if not os.path.exists(f):
        return [np.nan] * len(ev)
    x = pd.read_csv(f, sep="\t", na_values=["n/a", "NA"]).petco2_raw.values.astype(float)
    tv = np.arange(len(x)) * g.TR
    out = []
    for o, d in zip(ev.onset, ev.duration):
        v = x[(tv >= o) & (tv < o + d)]
        out.append(np.nanmean(v) if len(v) and np.isfinite(v).mean() >= 0.5 else np.nan)
    return out


def epochs():
    """All modelled paced / free epochs of the registered runs, with breath measures."""
    man = g.run_list()
    E = pd.read_csv(os.path.join(g.OUT, "e20", "epoch_breath.csv"))
    rows = []
    for r in man.itertuples():
        ev, cf, _ = g.read_run_physio(r.subject, r.bids_entity, int(r.n_vol), [])
        e = ev[ev.condition.isin(q.PACED_MOD + ["free"])][["onset", "duration", "condition", "epoch_index"]].copy()
        e["trial_type"] = np.where(e.condition == "free", "free_breathing", "paced_breathing")
        e["subject"], e["bids_entity"], e["n_vol"] = r.subject, r.bids_entity, int(r.n_vol)
        e["has_petco2"] = str(r.has_petco2).upper() == "TRUE"
        e["co2"] = epoch_co2(r.subject, r.bids_entity, e) if e.has_petco2.iloc[0] else np.nan
        rows.append(e)
    X = pd.concat(rows, ignore_index=True)
    X = X.merge(E[["subject", "bids_entity", "trial_type", "epoch_index", "onset", "log_amp", "log_rate", "usable"]],
                on=["subject", "bids_entity", "trial_type", "epoch_index"], how="left", suffixes=("", "_b"),
                validate="1:1")
    assert X.onset_b.notna().all() and np.allclose(X.onset, X.onset_b, rtol=0, atol=0.01), "epoch windows disagree"
    X["usable"] = X.usable.fillna(False).astype(bool)
    X["type"] = np.where(X.condition == "free", "free", "paced")
    return X.drop(columns="onset_b")


def epoch_set(X):
    S = X[X.usable & X.condition.isin(q.PACED_SIDE + ["free"])].copy()
    n = S.groupby(["subject", "bids_entity", "type"]).size().unstack(fill_value=0)
    ok = n[(n.get("paced", 0) >= MIN_EPOCHS) & (n.get("free", 0) >= MIN_EPOCHS)].index
    S = S.set_index(["subject", "bids_entity"]).loc[ok].reset_index()
    S["c_logdepth"] = centre(S, "log_amp")
    S["c_lograte"] = centre(S, "log_rate")
    S["c_petco2"] = centre(S, "co2")
    return S


def table():
    X = epochs()
    S = epoch_set(X)
    os.makedirs(OD, exist_ok=True)
    X.to_csv(os.path.join(OD, "epochs_all.csv"), index=False)
    S.to_csv(os.path.join(OD, "epoch_set.csv"), index=False)
    rows = [dict(measure="registered runs / participants", n=X.subject.nunique(), value=X.groupby(["subject", "bids_entity"]).ngroups),
            dict(measure="modelled epochs", n=np.nan, value=len(X)),
            dict(measure="usable breath epochs (paced side + free)", n=np.nan,
                 value=int((X.usable & X.condition.isin(q.PACED_SIDE + ["free"])).sum())),
            dict(measure="analysed runs / participants", n=S.subject.nunique(), value=S.groupby(["subject", "bids_entity"]).ngroups),
            dict(measure="analysed epochs paced / free", n=int((S.type == "paced").sum()), value=int((S.type == "free").sum())),
            dict(measure="epochs with PetCO2 (participants)", n=S[S.c_petco2.notna()].subject.nunique(),
                 value=int(S.c_petco2.notna().sum()))]
    pm = S.groupby(["subject", "type"])[["c_logdepth", "c_lograte", "c_petco2"]].mean().unstack()
    for v in ("c_logdepth", "c_lograte", "c_petco2"):
        d = (pm[(v, "paced")] - pm[(v, "free")]).dropna()
        t = stats.ttest_1samp(d, 0)
        rows.append(dict(measure=f"paced - free {v}", n=len(d), value=d.mean(), sd=d.std(ddof=1), t=t.statistic, p=t.pvalue,
                         n_le0=int((d <= 0).sum())))
    # same-type epoch reliability within run (adjacent same-type epochs), as LOC-G's block r
    for v in ("c_logdepth", "c_lograte"):
        a, b = [], []
        for _, gdf in S.sort_values("onset").groupby(["subject", "bids_entity", "type"]):
            x = gdf[v].values
            a += list(x[:-1]); b += list(x[1:])
        rows.append(dict(measure=f"adjacent same-type epoch r {v}", n=len(a), value=np.corrcoef(a, b)[0, 1]))
    rows.append(dict(measure="within-run r c_logdepth x c_lograte", n=len(S), value=S[["c_logdepth", "c_lograte"]].corr().iloc[0, 1]))
    D = pd.DataFrame(rows)
    D.to_csv(os.path.join(RD, PFX + "physio.csv"), index=False)
    print(D.round(3).to_string())


# ------------------------------------------------------------------------------- betas
def masks():
    import nibabel as nib
    from nilearn import image
    ref = nib.load(g.GROUP_MASK); bm = ref.get_fdata() > 0
    M = {}
    for r in H1:
        M[r] = bm & (image.resample_to_img(os.path.join(g.REPO, "ROIs", f"{r}.nii"), ref, interpolation="nearest",
                                           force_resample=True, copy_header=True).get_fdata() > 0)
    ho = image.resample_to_img(HO, ref, interpolation="nearest", force_resample=True, copy_header=True).get_fdata()
    M[GM] = bm & np.isin(ho, [2, 13])
    return M, ref


def betas_one(sub, ent, n_vol, mask_img, roi_idx):
    from nilearn.maskers import NiftiMasker
    from nilearn.glm.first_level.first_level import mean_scaling
    from intero2023_firstlevel import fit
    mk = NiftiMasker(mask_img=mask_img, smoothing_fwhm=6, standardize=False).fit()
    y = mk.transform(g.bold_path(sub, ent))
    assert y.shape[0] == n_vol
    y, _ = mean_scaling(y, axis=0)
    ev, cf, _ = g.read_run_physio(sub, ent, n_vol, [])
    e = ev[["onset", "duration", "condition", "epoch_index"]].copy()
    lab = e.condition.isin(q.PACED_MOD + ["free"])
    e["trial_type"] = e.condition
    e.loc[lab, "trial_type"] = [("ep_free_%02d" if c == "free" else "ep_paced_%02d") % int(k)
                                for c, k in zip(e.condition[lab], e.epoch_index[lab])]
    assert e.loc[lab, "trial_type"].is_unique
    dm = q.design(e[["onset", "duration", "trial_type"]].assign(modulation=1.0), cf, n_vol)
    specs = {c: {c: 1.0} for c in dm.columns if c.startswith("ep_") and not c.endswith("_derivative")}
    out, dof = fit(y, dm, specs)
    rows = []
    for c, (eff, var) in out.items():
        r = dict(subject=sub, bids_entity=ent, type=c.split("_")[1], epoch_index=int(c.split("_")[2]), dof=dof)
        for roi, ix in roi_idx.items():
            r[roi] = float(eff[ix].mean())
        rows.append(r)
    return rows


def betas():
    import nibabel as nib
    from joblib import Parallel, delayed
    S = pd.read_csv(os.path.join(OD, "epoch_set.csv"))
    runs = S[["subject", "bids_entity", "n_vol"]].drop_duplicates()
    M, ref = masks()
    U = np.zeros(ref.shape, bool)
    for m in M.values():
        U |= m
    mask_img = nib.Nifti1Image(U.astype(np.uint8), ref.affine, ref.header)
    lin = np.flatnonzero(U.ravel())
    roi_idx = {r: np.flatnonzero(np.isin(lin, np.flatnonzero(m.ravel()))) for r, m in M.items()}
    print("runs", len(runs), {r: len(i) for r, i in roi_idx.items()}, flush=True)
    res = Parallel(n_jobs=8, verbose=5)(delayed(betas_one)(r.subject, r.bids_entity, int(r.n_vol), mask_img, roi_idx)
                                        for r in runs.itertuples())
    T = pd.DataFrame([x for rr in res for x in rr])
    T.to_csv(os.path.join(OD, "epoch_betas.csv"), index=False)
    B = S.merge(T, on=["subject", "bids_entity", "type", "epoch_index"], how="left", validate="1:1")
    assert B[H1].notna().all().all()
    B.to_csv(os.path.join(OD, "epoch_model_table.csv"), index=False)
    print(B.shape)


def checks():
    """(1) validity: per participant, mean paced-side - free epoch beta vs the registered C1 mask mean;
    (2) depth-matched epochs (within run, greedy nearest pairs on c_logdepth, caliper 0.15)."""
    import nibabel as nib
    B = pd.read_csv(os.path.join(OD, "epoch_model_table.csv"))
    M, ref = masks()
    rows = []
    pm = B.groupby(["subject", "type"])[H1 + [GM]].mean().unstack()
    reg = {}
    for s in B.subject.unique():
        f = os.path.join(g.OUT, "firstlevel", s, f"{s}_var-base_con-C1_effect.nii.gz")
        if os.path.exists(f):
            a = nib.load(f).get_fdata(dtype=np.float32)
            reg[s] = {r: float(a[m].mean()) for r, m in M.items()}
    R = pd.DataFrame(reg).T
    for r in H1 + [GM]:
        d = (pm[(r, "paced")] - pm[(r, "free")]).rename("lsa")
        x = pd.concat([d, R[r].rename("reg")], axis=1).dropna()
        rows.append(dict(check="validity r (LSA paced - free vs registered C1)", roi=r, n=len(x),
                         value=np.corrcoef(x.lsa, x.reg)[0, 1]))
    pairs = []
    for (s, e), gdf in B.groupby(["subject", "bids_entity"]):
        P = gdf[gdf.type == "paced"].copy(); F = gdf[gdf.type == "free"].copy()
        cand = sorted((abs(a - b), i, j) for i, a in P.c_logdepth.items() for j, b in F.c_logdepth.items())
        used_i, used_j = set(), set()
        for dist, i, j in cand:
            if dist > CALIPER or i in used_i or j in used_j:
                continue
            used_i.add(i); used_j.add(j)
            pairs.append(dict(subject=s, ddepth=P.c_logdepth[i] - F.c_logdepth[j],
                              **{r: P.loc[i, r] - F.loc[j, r] for r in H1 + [GM]}))
    Pp = pd.DataFrame(pairs)
    ps = Pp.groupby("subject").mean()
    rows.append(dict(check="matched pairs / participants", roi="", n=ps.shape[0], value=len(Pp)))
    t = stats.ttest_1samp(ps.ddepth, 0)
    rows.append(dict(check="matched balance: paced - free c_logdepth", roi="", n=len(ps), value=ps.ddepth.mean(),
                     ci_lo=ps.ddepth.mean() - stats.t.ppf(.975, len(ps) - 1) * ps.ddepth.sem(),
                     ci_hi=ps.ddepth.mean() + stats.t.ppf(.975, len(ps) - 1) * ps.ddepth.sem(), p=t.pvalue))
    ph = []
    for r in H1 + [GM]:
        x = ps[r]; t = stats.ttest_1samp(x, 0); h = stats.t.ppf(.975, len(x) - 1) * x.sem()
        rows.append(dict(check="matched paced - free", roi=r, n=len(x), value=x.mean(), ci_lo=x.mean() - h,
                         ci_hi=x.mean() + h, dz=x.mean() / x.std(ddof=1), p=t.pvalue))
    D = pd.DataFrame(rows)
    ix = D.index[(D.check == "matched paced - free") & D.roi.isin(H1)]
    order = D.loc[ix, "p"].sort_values()
    adj = np.minimum(1, np.maximum.accumulate(order.values * np.arange(len(order), 0, -1)))
    D.loc[order.index, "p_holm3"] = adj
    D.to_csv(os.path.join(RD, PFX + "checks.csv"), index=False)
    print(D.round(4).to_string())


if __name__ == "__main__":
    {"table": table, "betas": betas, "checks": checks}[sys.argv[1]]()
