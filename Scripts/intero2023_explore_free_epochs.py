#!/usr/bin/env python
"""
intero2023_explore_free_epochs.py -- EXPLORATORY E15 (deviations.md, "After the update", 2026-11-28):
free-epoch judgements and the brain. Free epochs have no pacer on screen; E14 showed their report tracks the
measured paced -> free change in breath period, so they carry the task's only demonstrated breath-based judgement.

  python Scripts/intero2023_explore_free_epochs.py qc              # label-free design QC: rank, VIF, N (no BOLD)
  python Scripts/intero2023_explore_free_epochs.py subject <sub>   # (a) first level: free-epoch confidence modulator
  python Scripts/intero2023_explore_free_epochs.py group           # (a) group tests in the H3 masks
  python Scripts/intero2023_explore_free_epochs.py svm             # (b) localizer-SVM score vs confidence, free epochs
  python Scripts/intero2023_explore_free_epochs.py holm            # Holm x2 over (a) and (b)
  python Scripts/intero2023_explore_free_epochs.py descriptive     # secondary, descriptive
  (Rscript Scripts/intero2023_explore_free_epochs.R builds the per-epoch transition ratio used by `descriptive`.)

(a) Per run, the registered Model A design (q.model_a: paced_aware / _unaware / _wrongdir / _nochange, free,
    rating, subrating boxcars; SPM + derivative; nuisance sheet; drift none) plus one parametric modulator
    `free_conf_pm` on the free epochs: the free-epoch confidence (1-7), centred within the run (as the
    registered H2 conf_pm, which is centred within run, i.e. within participant). 6 mm, group mask, PSC per
    run, AR(1). Run eligibility (fixed before any fit): >= 3 free epochs with a confidence, >= 2 distinct
    values, full-rank design, VIF(free_conf_pm) <= 10. Participant contrast: precision-weighted FFX over the
    eligible runs (as H2). Group: nilearn sign-flip permutation, voxel max-t within each H3 mask (CAREN AInsL,
    AInsR, dACC), 10,000 permutations, seed 20261128, TWO-sided, Bonferroni x3; mask-mean dz; JZS BF01 (r .707).
(b) The SAL u SMN localizer Intero-Extero pattern SVM score (Scripts/intero2023_loc_svm_transfer.py) on free
    epochs, centred on the participant x run free mean; confidence centred on the participant x run free mean.
    Statistic: within-participant Spearman rho, averaged over participants with >= 3 free epochs and varying
    centred confidence. Null: 5,000 permutations of confidence within participant x run (seed 20261128);
    two-sided. CI: participant bootstrap (10,000, seed 20261129).
Holm x2: (a) enters as the smallest Bonferroni-x3 mask p; (b) as its permutation p.
"""
import os, sys, json, warnings
import numpy as np, pandas as pd
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import intero2023_glm_common as g
q = g.q
warnings.simplefilter("ignore")
RD = os.path.join(g.REPO, "Analysis", "results")
TAG = "E15"
OD = os.path.join(g.OUT, "group", f"EXPLORATORY_{TAG}")
H3 = ["caren_AInsL", "caren_AInsR", "caren_dACC"]
PM = "free_conf_pm"
CON = "E15freeconf"
VIF_MAX, MIN_FREE = 10.0, 3
SEED, BOOT_SEED, N_PERM_B, N_BOOT = 20261128, 20261129, 5000, 10000
CLEAR_TRANS = 0.377      # E14: SD of the measured log period ratio in No Change paced epochs


# --------------------------------------------------------------------------- (a) design
def free_design(ev, cf, n):
    """Model A boxcars + the free-epoch confidence modulator (centred within run). Returns (design, info)."""
    base = ev[["onset", "duration", "condition"]].rename(columns={"condition": "trial_type"}).assign(modulation=1.0)
    fr = ev[(ev.condition == "free")].copy()
    fr["confidence"] = pd.to_numeric(fr.confidence, errors="coerce")
    fr = fr[fr.confidence.notna()]
    info = dict(n_free=int((ev.condition == "free").sum()), n_free_conf=len(fr), n_distinct=int(fr.confidence.nunique()),
                conf_sd=float(fr.confidence.std()) if len(fr) > 1 else np.nan)
    parts = [base]
    if len(fr) >= 2 and fr.confidence.std() > 0:
        parts.append(fr[["onset", "duration"]].assign(trial_type=PM, modulation=(fr.confidence - fr.confidence.mean()).values))
    return q.design(pd.concat(parts, ignore_index=True), cf, n), info


def run_qc(sub, r):
    from intero2023_explore_fir import vif, rank_def
    n = int(r.n_vol)
    ev, cf, _ = g.read_run_physio(sub, r.bids_entity, n, [])
    dm, info = free_design(ev, cf, n)
    has = PM in dm.columns
    v = vif(dm, [PM]).get(PM, np.nan) if has else np.nan
    rd = int(rank_def(dm))
    se = q.se_of(dm, {PM: 1.0})[0] if has else np.nan
    ok = info["n_free_conf"] >= MIN_FREE and info["n_distinct"] >= 2 and has and not rd and v <= VIF_MAX
    return dict(subject=sub, entity=r.bids_entity, **info, has_pm=has, rank_deficient=rd, vif_pm=v, se_pm=se,
                r_pm_free=float(np.corrcoef(dm[PM], dm["free"])[0, 1]) if has else np.nan,
                r_pm_rating=float(np.corrcoef(dm[PM], dm["rating"])[0, 1]) if has and "rating" in dm else np.nan,
                eligible=bool(ok)), dm


def qc():
    man = g.run_list(); rows = []
    for r in man.itertuples():
        rows.append(run_qc(r.subject, r)[0])
    d = pd.DataFrame(rows)
    d.to_csv(os.path.join(RD, f"EXPLORATORY_{TAG}_design_qc_runs.csv"), index=False)
    el = d[d.eligible]
    print(f"runs {len(d)}; eligible {len(el)}; participants eligible {el.subject.nunique()} of {d.subject.nunique()}")
    print("fails:", dict(few_conf=int((d.n_free_conf < MIN_FREE).sum()), constant=int((d.n_distinct < 2).sum()),
                         rank_def=int(d.rank_deficient.sum()), vif_gt=int((d.vif_pm > VIF_MAX).sum())))
    print(d[["n_free_conf", "n_distinct", "conf_sd", "vif_pm", "se_pm", "r_pm_free", "r_pm_rating"]].describe().round(3).to_string())


def subject(sub):
    from nilearn.maskers import NiftiMasker
    from nilearn.glm.first_level.first_level import mean_scaling
    from intero2023_firstlevel import fit, ffx
    man = g.run_list(); runs = man[man.subject == sub]; assert len(runs), sub
    od = os.path.join(g.OUT, "firstlevel", sub); os.makedirs(od, exist_ok=True)
    todo = []
    for r in runs.itertuples():
        rec, dm = run_qc(sub, r)
        if rec["eligible"]:
            todo.append((r, dm))
    if not todo:
        print(sub, "no eligible run"); return
    masker = NiftiMasker(mask_img=g.GROUP_MASK, smoothing_fwhm=6, standardize=False).fit()
    pairs, log = [], dict(subject=sub, runs=[])
    for r, dm in todo:
        Y = masker.transform(g.bold_path(sub, r.bids_entity)); assert Y.shape[0] == int(r.n_vol)
        Y, _ = mean_scaling(Y, axis=0)
        out, dof = fit(Y, dm, {CON: {PM: 1.0}})
        e, v = out[CON]
        if not (v > 0).all():
            raise ValueError(f"{sub} {r.bids_entity}: non-positive variances")
        pairs.append((e, v)); log["runs"].append(dict(entity=r.bids_entity, dof=dof, n_reg=dm.shape[1]))
    e, v = ffx(pairs)
    for arr, kind in ((e, "effect"), (v, "variance")):
        g.save_float32(masker.inverse_transform(arr), os.path.join(od, f"{sub}_var-base_con-{CON}_{kind}.nii.gz"))
    json.dump(log, open(os.path.join(od, f"{sub}_e15.json"), "w"))
    print(sub, "done", len(pairs), "runs", flush=True)


def group():
    import nibabel as nib
    from nilearn.maskers import NiftiMasker
    from nilearn.glm.second_level import non_parametric_inference
    import intero2023_group as G
    from intero2023_explore_awareness import jzs_bf10
    man = g.run_list(); allsubs = sorted(man.subject.unique()); rows = []
    subs = [s for s in allsubs if os.path.exists(G.fl(s, "base", CON, "effect"))]
    files = [G.fl(s, "base", CON, "effect") for s in subs]
    imgs = [nib.load(f) for f in files]
    dm = pd.DataFrame({"intercept": np.ones(len(files))})
    json.dump(dict(N=len(subs), subjects=subs), open(os.path.join(RD, f"EXPLORATORY_{TAG}_subjects.json"), "w"))
    for roi in H3:
        rmask = nib.load(G.ROI(roi)).get_fdata() > 0
        lp = non_parametric_inference(imgs, design_matrix=dm, second_level_contrast="intercept", mask=G.ROI(roi),
                                      n_perm=G.N_PERM, two_sided_test=True, random_state=SEED, n_jobs=G.N_JOBS)
        tmap = G.ols_t(imgs, dm, "intercept", G.ROI(roi))
        lpv = lp.get_fdata()[rmask]; tv = tmap.get_fdata()[rmask]
        k = int(np.nanargmax(np.abs(tv))); ijk = np.argwhere(rmask)[k]
        pmin = float(10 ** -np.nanmax(lpv))
        mk = NiftiMasker(mask_img=G.ROI(roi)).fit()
        y = np.array([mk.transform(f).mean() for f in files])
        row = dict(analysis=f"EXPLORATORY {TAG} (a)", contrast=CON, roi=roi, N=len(files),
                   peak_abs_t_signed=round(float(tv[k]), 3),
                   peak_mni=[round(float(c), 1) for c in nib.affines.apply_affine(tmap.affine, ijk)],
                   p_fwe=pmin, p_fwe_bonf3=min(1.0, 3 * pmin), n_vox_p_lt_05=int((lpv > -np.log10(0.05)).sum()),
                   mask_mean=float(y.mean()), mask_mean_dz=float(y.mean() / y.std(ddof=1)),
                   mask_mean_t=float(stats.ttest_1samp(y, 0).statistic),
                   mask_mean_p=float(stats.ttest_1samp(y, 0).pvalue), n_perm=G.N_PERM, seed=SEED)
        for r in (0.5, 0.707, 1.0):
            row[f"BF10_r{r}"] = jzs_bf10(row["mask_mean_t"], len(y), r)
        row["BF01_r0.707"] = 1 / row["BF10_r0.707"]
        rows.append(row); print(row, flush=True)
    pd.DataFrame(rows).to_csv(os.path.join(RD, f"EXPLORATORY_{TAG}_h3masks.csv"), index=False)


# --------------------------------------------------------------------------- (b)
def free_table():
    E = pd.read_csv(os.path.join(RD, "EXPLORATORY_LOC_svmtransfer_epochs.csv"))
    F = E[E.epoch_type == "free"].copy()
    k = F.groupby(["subject", "run"])
    F["score_c"] = F.s_ie_pattern - k.s_ie_pattern.transform("mean")
    F["conf_c"] = F.confidence - k.confidence.transform("mean")
    return F


def within_spearman(F, y, x, min_n=3):
    out = {}
    for s, u in F.groupby("subject"):
        if len(u) >= min_n and u[y].std() > 0 and u[x].std() > 0:
            out[s] = stats.spearmanr(u[y], u[x]).statistic
    return out


def svm():
    F = free_table(); F = F[F.confidence.notna()].reset_index(drop=True)
    rho = within_spearman(F, "conf_c", "score_c"); v = np.array(list(rho.values())); obs = float(v.mean())
    st = (F.subject + "_" + F.run.astype(str)).values
    rng = np.random.default_rng(SEED); null = np.empty(N_PERM_B)
    c = F.conf_c.values.copy()
    for i in range(N_PERM_B):
        cp = c.copy()
        for s in np.unique(st):
            ix = np.flatnonzero(st == s); cp[ix] = c[rng.permutation(ix)]
        null[i] = np.mean(list(within_spearman(F.assign(conf_c=cp), "conf_c", "score_c").values()))
    p = float((1 + (np.abs(null) >= abs(obs) - 1e-12).sum()) / (N_PERM_B + 1))
    rb = np.random.default_rng(BOOT_SEED)
    bs = np.array([v[rb.integers(0, len(v), len(v))].mean() for _ in range(N_BOOT)])
    out = pd.DataFrame([dict(analysis=f"EXPLORATORY {TAG} (b)", test="free epochs: within-participant Spearman(score, confidence)",
                             score="s_ie_pattern (SAL u SMN, Intero-Extero, pattern), centred within participant x run",
                             n_participants_scored=len(v), n_epochs=len(F), mean_rho=obs,
                             ci95_lo=float(np.percentile(bs, 2.5)), ci95_hi=float(np.percentile(bs, 97.5)),
                             median_rho=float(np.median(v)), n_above_0=int((v > 0).sum()), n_below_0=int((v < 0).sum()),
                             null_mean=float(null.mean()), null_sd=float(null.std()), p_two_sided=p, n_perm=N_PERM_B, seed=SEED)])
    out.to_csv(os.path.join(RD, f"EXPLORATORY_{TAG}_svm_confidence.csv"), index=False)
    print(out.T.to_string())


def holm():
    A = pd.read_csv(os.path.join(RD, f"EXPLORATORY_{TAG}_h3masks.csv"))
    B = pd.read_csv(os.path.join(RD, f"EXPLORATORY_{TAG}_svm_confidence.csv"))
    fam = [("(a) free-epoch confidence modulator, H3 masks (smallest Bonferroni x3 p)", float(A.p_fwe_bonf3.min())),
           ("(b) SVM score vs confidence, free epochs", float(B.p_two_sided.iloc[0]))]
    p = np.array([x for _, x in fam]); o = np.argsort(p); adj = np.empty(2); mx = 0
    for i, k in enumerate(o):
        mx = max(mx, (2 - i) * p[k]); adj[k] = min(1.0, mx)
    H = pd.DataFrame(dict(test=[n for n, _ in fam], p=p, p_holm=adj, holm_m=2))
    H.to_csv(os.path.join(RD, f"EXPLORATORY_{TAG}_holm.csv"), index=False); print(H.to_string())


# --------------------------------------------------------------------------- descriptive
def descriptive():
    """Free epochs in the T4 set: SVM score and per-epoch H3-mask means of the T4 LSS betas (4 mm), each centred
    on the participant x run free mean. (i) reported a change vs No Change; (ii) belt subset with a clear
    transition (|trans| > CLEAR_TRANS) and a directional report: report agrees vs disagrees with sign(trans)."""
    import nibabel as nib
    import intero2023_loc_t4 as t4
    F = free_table()
    _, m = t4.union_mask()
    sel = {r: (nib.load(os.path.join(g.REPO, "ROIs", f"{r}.nii")).get_fdata() > 0)[m] for r in H3}
    for r in H3:
        assert ((nib.load(os.path.join(g.REPO, "ROIs", f"{r}.nii")).get_fdata() > 0) <= m).all(), r
    mm = {r: np.full(len(F), np.nan) for r in H3}
    for s in F.subject.unique():
        B = np.load(os.path.join(t4.OD, f"{s}_lss.npz"))["beta"].astype(np.float64)
        Et = pd.read_csv(os.path.join(t4.OD, f"{s}_lss_epochs.csv"))
        Et["epoch_index"] = Et.epoch_index.astype(int)
        ix = np.flatnonzero(F.subject.values == s)
        for j in ix:
            row = np.flatnonzero((Et.entity == F.entity.values[j]) & (Et.epoch_index == int(F.epoch_index.values[j]))
                                 & (Et.condition == "free"))
            assert len(row) == 1
            for r in H3:
                mm[r][j] = B[row[0]][sel[r]].mean()
    for r in H3:
        F[r] = mm[r]
        F[r + "_c"] = F[r] - F.groupby(["subject", "run"])[r].transform("mean")
    T = pd.read_csv(os.path.join(OD, "free_transition.csv")).rename(columns={"bids_entity": "entity"})
    F["epoch_index"] = F.epoch_index.astype(int)
    F = F.merge(T, on=["subject", "entity", "epoch_index"], how="left", validate="1:1")
    meas = ["score_c"] + [r + "_c" for r in H3]
    rng = np.random.default_rng(BOOT_SEED); rows = []

    def compare(d, flag, label):
        # per participant with both groups: mean(flag) - mean(not flag); and pooled epoch difference, cluster bootstrap
        for v in meas:
            g1 = d.groupby(["subject", flag])[v].mean().unstack()
            both = g1.dropna()
            pdiff = (both[True] - both[False]) if len(both) else pd.Series(dtype=float)
            subs = d.subject.unique()
            pooled = d[d[flag]][v].mean() - d[~d[flag]][v].mean()
            bs = []
            for _ in range(2000):
                ss = rng.choice(subs, len(subs))
                dd = pd.concat([d[d.subject == x] for x in ss])
                if dd[flag].any() and (~dd[flag]).any():
                    bs.append(dd[dd[flag]][v].mean() - dd[~dd[flag]][v].mean())
            rows.append(dict(comparison=label, measure=v, n_epochs_true=int(d[flag].sum()), n_epochs_false=int((~d[flag]).sum()),
                             n_participants=d.subject.nunique(), n_participants_both=len(both),
                             pooled_diff=float(pooled), pooled_ci95_lo=float(np.percentile(bs, 2.5)),
                             pooled_ci95_hi=float(np.percentile(bs, 97.5)),
                             participant_mean_diff=float(pdiff.mean()) if len(pdiff) else np.nan,
                             participant_dz=float(pdiff.mean() / pdiff.std(ddof=1)) if len(pdiff) > 2 else np.nan))
    d1 = F[F.response.notna()].assign(changed=lambda x: x.response != "No Change")
    compare(d1, "changed", "reported a change (Faster or Slower) vs No Change, all free epochs")
    d2 = F[F.trans.notna() & (F.trans.abs() > CLEAR_TRANS) & F.response.isin(["Faster", "Slower"])].copy()
    d2["agree"] = np.sign(d2.trans) == np.where(d2.response == "Slower", 1, -1)
    compare(d2, "agree", f"belt subset, |trans| > {CLEAR_TRANS}, directional report: agrees vs disagrees with sign(trans)")
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(RD, f"EXPLORATORY_{TAG}_descriptive.csv"), index=False)
    cnt = dict(free_epochs=len(F), with_report=len(d1), with_trans=int(F.trans.notna().sum()),
               clear=int((F.trans.abs() > CLEAR_TRANS).sum()), clear_directional=len(d2),
               agree=int(d2.agree.sum()), disagree=int((~d2.agree).sum()))
    print(cnt); print(out.round(3).to_string())
    pd.DataFrame([cnt]).to_csv(os.path.join(RD, f"EXPLORATORY_{TAG}_counts.csv"), index=False)


if __name__ == "__main__":
    a = sys.argv[1]
    {"qc": qc, "subject": lambda: subject(sys.argv[2]), "group": group, "svm": svm, "holm": holm,
     "descriptive": descriptive}[a]()
