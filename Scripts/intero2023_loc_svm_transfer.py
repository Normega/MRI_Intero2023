#!/usr/bin/env python
"""
intero2023_loc_svm_transfer.py -- EXPLORATORY (localizer_deviations.md, 2026-11-28, "SVM transfer"):
does the localizer-trained Intero-vs-Extero classifier predict the paced-epoch report in the breathing runs?

  python Scripts/intero2023_loc_svm_transfer.py lss_dmn <sub>  # T4 LSS design refitted in CAREN DMN (betas only)
  python Scripts/intero2023_loc_svm_transfer.py train          # LOSO SVMs on localizer maps; weights; per-epoch scores
  python Scripts/intero2023_loc_svm_transfer.py step0          # label-free: score vs T4 dot_loso / corr_loso
  python Scripts/intero2023_loc_svm_transfer.py run            # the logged tests (positive control, primary, secondaries)
  Rscript Scripts/intero2023_loc_svm_transfer_mixed.R          # mixed models (secondaries 1-2, breathing control)

Classifier. Linear SVM (sklearn SVC, precomputed linear kernel), C = 1, untuned, as stage C3. Training maps:
per-run 4 mm localizer `intero` and `extero` effect maps (each vs Rest, PSC) of the localizer Intero set
(48 participants, 92 runs), leaving the test participant out (47 per fold). Primary features: pattern only
(each map centred and scaled over the mask voxels; each test epoch likewise). Secondary: raw PSC.
Alternative axis (secondary): `match` vs `extero`, pattern only.

Epoch betas. The stage-C3 T4 LSS betas (`loc_c3/t4/`, by-condition LSS of the registered Model A design,
4 mm, PSC, CAREN SAL u SMN, 13,189 voxels; 44 participants; 595 paced, 594 free epochs). The label-free
`e13_lss1` betas cover paced epochs only, so they are not used. DMN (secondary mask): the same T4 LSS
design and code (intero2023_loc_t4.lss_designs + intero2023_firstlevel.fit), refitted in CAREN DMN.

Score. s = w . x (the SVM intercept cancels in every comparison). Centred on the mean score of the
participant x run's paced epochs (label-free); only within-run differences are interpreted.
Outputs: Analysis/results/EXPLORATORY_LOC_svmtransfer_*.csv; weights and DMN betas in
$OUT/loc_c3/svmtransfer/ (outside the repo).
"""
import os, sys, json, time, warnings
import numpy as np, pandas as pd, nibabel as nib
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import intero2023_glm_common as g
import intero2023_loc_common as L
q = g.q
warnings.simplefilter("ignore")
RD = os.path.join(g.REPO, "Analysis", "results")
T4D = os.path.join(g.OUT, "loc_c3", "t4")
OD = os.path.join(g.OUT, "loc_c3", "svmtransfer")
DMND = os.path.join(OD, "dmn_lss")
TAG = "EXPLORATORY_LOC_svmtransfer"
C = 1.0
N_PERM, SEED, N_BOOT, BOOT_SEED = 5000, 20261130, 10000, 20261131


# --------------------------------------------------------------------------- DMN LSS (betas only)
def lss_dmn(sub):
    """intero2023_loc_t4.lss() with the CAREN DMN mask in place of SAL u SMN; design unchanged."""
    import intero2023_loc_t4 as t4
    from intero2023_firstlevel import fit
    from nilearn.maskers import NiftiMasker
    from nilearn.glm.first_level.first_level import mean_scaling
    t0 = time.time()
    img = nib.load(os.path.join(g.REPO, "ROIs", "net_DMN.nii"))
    img = nib.Nifti1Image((img.get_fdata() > 0).astype(np.uint8), img.affine)
    masker = NiftiMasker(mask_img=img, smoothing_fwhm=t4.FWHM, standardize=False).fit()
    man = g.run_list(); runs = man[man.subject == sub]
    B, rows = [], []
    for r in runs.itertuples():
        n = int(r.n_vol)
        Y = masker.transform(g.bold_path(sub, r.bids_entity)); assert Y.shape[0] == n
        Y, _ = mean_scaling(Y, axis=0)
        ev, cf, _ = g.read_run_physio(sub, r.bids_entity, n, [])
        ev = ev.reset_index(drop=True)
        for i, dm in t4.lss_designs(ev, cf, n):
            out, dof = fit(Y, dm, {"target": {"target": 1.0}})
            B.append(out["target"][0])
            rows.append(dict(subject=sub, entity=r.bids_entity, run=int(r.bids_entity[-1]),
                             epoch_index=ev.epoch_index[i], condition=ev.condition[i], dof=dof, n_reg=dm.shape[1]))
    os.makedirs(DMND, exist_ok=True)
    np.savez_compressed(os.path.join(DMND, f"{sub}_lss.npz"), beta=np.array(B, np.float32))
    pd.DataFrame(rows).to_csv(os.path.join(DMND, f"{sub}_lss_epochs.csv"), index=False)
    print(f"{sub}: {len(rows)} epochs in {time.time() - t0:.0f} s", flush=True)


# --------------------------------------------------------------------------- masks, maps
def masks3d():
    import intero2023_loc_t4 as t4
    _, union = t4.union_mask()
    dmn = nib.load(os.path.join(g.REPO, "ROIs", "net_DMN.nii")).get_fdata() > 0
    return {"union": union, "dmn": dmn}


def pattern(X):
    X = np.asarray(X, np.float64)
    X = X - X.mean(1, keepdims=True)
    return X / X.std(1, keepdims=True)


def load_localizer(M):
    """Per-run 4 mm intero / extero / match effect maps of the localizer Intero set, in each mask."""
    s, _, _ = L.participant_sets()
    rows, X = [], {k: [] for k in M}
    for x in s["intero"]:
        for k in ("run1", "run2"):
            ps = {c: L.fl_name(x, k, 4, "base", c, "effect") for c in ("intero", "extero", "match")}
            if not all(os.path.exists(p) for p in ps.values()):
                continue
            for c, p in ps.items():
                v = nib.load(p).get_fdata(dtype=np.float32)
                for mk, m in M.items():
                    X[mk].append(v[m])
                rows.append(dict(subject=x, run=k, condition=c))
    meta = pd.DataFrame(rows)
    assert meta.subject.nunique() == 48 and meta.groupby(["subject", "run"]).ngroups == 92, meta.subject.nunique()
    return meta, {k: np.array(v, np.float64) for k, v in X.items()}


AXES = {"ie": ("intero", "extero"), "me": ("match", "extero")}
SCORES = [("union", "pattern", "ie"), ("union", "raw", "ie"), ("union", "pattern", "me"), ("dmn", "pattern", "ie")]


def sname(mask, feat, axis):
    return f"s_{axis}_{feat}" + ("" if mask == "union" else f"_{mask}")


def fit_svm(Xtr, ytr):
    from sklearn.svm import SVC
    K = Xtr @ Xtr.T
    clf = SVC(kernel="precomputed", C=C).fit(K, ytr)
    w = clf.dual_coef_[0] @ Xtr[clf.support_]
    assert list(clf.classes_) == [-1, 1]
    return w, float(clf.intercept_[0])


def load_epochs(mask):
    """Epoch betas (T4 design) and the epoch table for the 44 T4 participants."""
    d = T4D if mask == "union" else DMND
    subs = sorted(f[:-8] for f in os.listdir(T4D) if f.endswith("_lss.npz"))
    assert len(subs) == 44
    B, E = {}, []
    for s in subs:
        B[s] = np.load(os.path.join(d, f"{s}_lss.npz"))["beta"].astype(np.float64)
        e = pd.read_csv(os.path.join(d, f"{s}_lss_epochs.csv"))
        assert len(e) == len(B[s])
        E.append(e)
    return subs, B, pd.concat(E, ignore_index=True)


def train():
    """LOSO SVMs (one per test participant per mask x features x axis); weights; per-epoch raw scores.
    No breathing-run outcome is read here."""
    M = masks3d()
    meta, X = load_localizer(M)
    subs, Bu, E0 = load_epochs("union")
    have_dmn = all(os.path.exists(os.path.join(DMND, f"{s}_lss.npz")) for s in subs)
    Bd = load_epochs("dmn")[1] if have_dmn else None
    if have_dmn:
        Ed = load_epochs("dmn")[2]
        assert (Ed[["entity", "epoch_index", "condition"]].values == E0[["entity", "epoch_index", "condition"]].values).all()
    E0 = E0.copy()
    loc_subs = sorted(meta.subject.unique())
    W, rows = {}, []
    for mask, feat, axis in SCORES:
        if mask == "dmn" and not have_dmn:
            continue
        Xm = X[mask] if feat == "raw" else pattern(X[mask])
        pos, neg = AXES[axis]
        sel = meta.condition.isin([pos, neg]).values
        y = np.where(meta.condition == pos, 1, -1)
        ws, bs, pred = [], [], []
        for x in loc_subs:                          # 48 folds: localizer accuracy uses all; epochs use the 44
            tr = sel & (meta.subject != x).values
            w, b = fit_svm(Xm[tr], y[tr])
            te = sel & (meta.subject == x).values
            for i in np.flatnonzero(te):
                pred.append(dict(mask=mask, features=feat, axis=axis, subject=x, run=meta.run[i],
                                 condition=meta.condition[i], decision=float(Xm[i] @ w + b)))
            if x in subs:
                ws.append(w); bs.append(b)
        W[(mask, feat, axis)] = (np.array(ws, np.float32), np.array(bs))
        rows += pred
    os.makedirs(OD, exist_ok=True)
    np.savez_compressed(os.path.join(OD, "weights.npz"), subjects=np.array(subs),
                        **{f"w_{m}_{f}_{a}": W[(m, f, a)][0] for (m, f, a) in W},
                        **{f"b_{m}_{f}_{a}": W[(m, f, a)][1] for (m, f, a) in W})
    pd.DataFrame(rows).to_csv(os.path.join(OD, "localizer_loso_decisions.csv"), index=False)
    # per-epoch scores (w . x; the intercept is stored separately and cancels in every comparison)
    for (mask, feat, axis), (ws, bs) in W.items():
        col = sname(mask, feat, axis); B = Bu if mask == "union" else Bd
        v = np.empty(len(E0))
        for k, s in enumerate(subs):
            ix = np.flatnonzero(E0.subject.values == s)
            Xe = B[s] if feat == "raw" else pattern(B[s])
            v[ix] = Xe @ ws[k].astype(np.float64)
        E0[col] = v
    E0["mean_beta"] = np.concatenate([Bu[s].mean(1) for s in subs])
    E0["epoch_type"] = np.where(E0.condition == "free", "free", "paced")
    E0.drop(columns=["onset", "duration"]).to_csv(os.path.join(OD, "epoch_scores_raw.csv"), index=False)
    print(f"train: {len(subs)} test participants, {len(E0)} epochs, scores {[sname(*k) for k in W]}; DMN {'yes' if have_dmn else 'no'}")


def centre(E, cols, ref="paced"):
    """Subtract the mean of the participant x run's `ref` epochs (label-free)."""
    E = E.copy()
    for c in cols:
        mu = E[E.epoch_type == ref].groupby(["subject", "run"])[c].mean()
        E[c + "_c"] = E[c].values - mu.reindex(pd.MultiIndex.from_arrays([E.subject, E.run])).values
    return E


def rm_corr(d, a, b):
    """Repeated-measures r: both variables centred within participant x run, pooled."""
    k = d.groupby(["subject", "run"])
    x = d[a] - k[a].transform("mean"); y = d[b] - k[b].transform("mean")
    return float(np.corrcoef(x, y)[0, 1])


def step0():
    """Label-free redundancy check (no outcome label used): paced-epoch score vs T4 dot_loso / corr_loso."""
    import intero2023_loc_t4 as t4
    E = pd.read_csv(os.path.join(OD, "epoch_scores_raw.csv"))
    T = pd.read_csv(os.path.join(RD, "EXPLORATORY_LOC_C3_T4_epochs.csv"))
    key = ["subject", "entity", "epoch_index", "condition"]
    E = E.merge(T[key + ["dot_loso", "corr_loso"]], on=key, how="left", validate="1:1")
    assert E.dot_loso.notna().all()
    P = E[E.epoch_type == "paced"]
    rows = []
    for col in ("s_ie_pattern", "s_ie_raw", "s_me_pattern"):
        for t in ("dot_loso", "corr_loso"):
            per = pd.Series({x: rm_corr(u, col, t) for x, u in P.groupby("subject")})
            rows.append(dict(check="paced epochs: within participant x run r(score, T4 index)", score=col, t4_index=t,
                             n_epochs=len(P), n_participants=P.subject.nunique(), r_pooled=rm_corr(P, col, t),
                             r_participant_median=float(per.median()), r_participant_q25=float(per.quantile(.25)),
                             r_participant_q75=float(per.quantile(.75))))
    # weight map vs the T4 LOSO t template, per fold (label-free)
    s, _, _ = L.participant_sets(); it = s["intero"]
    _, m = t4.union_mask()
    own = np.vstack([nib.load(L.fl_name(x, "joint", 4, "base", "C1", "effect")).get_fdata(dtype=np.float32)[m] for x in it])
    Tt = t4.loso_t(own.astype(np.float64)); tm = {x: Tt[i] for i, x in enumerate(it)}
    Z = np.load(os.path.join(OD, "weights.npz"))
    subs = list(Z["subjects"])
    for f in ("pattern", "raw"):
        w = Z[f"w_union_{f}_ie"]
        r = [np.corrcoef(w[k], tm[x])[0, 1] for k, x in enumerate(subs)]
        rows.append(dict(check="per fold: r(SVM weight map, T4 LOSO t template of C1)", score=f"s_ie_{f}",
                         n_participants=len(r), r_participant_median=float(np.median(r)),
                         r_participant_q25=float(np.percentile(r, 25)), r_participant_q75=float(np.percentile(r, 75))))
    out = pd.DataFrame(rows)
    gov = out[(out.score == "s_ie_pattern") & out.t4_index.notna()].r_pooled.max()
    out["rule"] = ""
    out.loc[0, "rule"] = f"governing r = max pooled r of s_ie_pattern with dot_loso / corr_loso = {gov:.3f}; redundant if > .80"
    out.to_csv(os.path.join(RD, f"{TAG}_step0.csv"), index=False)
    with pd.option_context("display.width", 250, "display.max_columns", 20):
        print(out.round(3).to_string())
    print("STEP 0:", "REDUNDANT (r > .80)" if gov > .8 else "not redundant (r <= .80)")


# --------------------------------------------------------------------------- the logged tests
DRY = os.environ.get("SVMT_DRYRUN_DIR", "")      # label-free code check: outcomes and confidence permuted
OUTCOME = {"paced_aware": "aware", "paced_unaware": "unaware", "paced_wrongdir": "wrongdir",
           "paced_nochange": "nochange", "free": "free"}


def within_auc(y, d, groups):
    from sklearn.metrics import roc_auc_score
    out = {}
    for s in np.unique(groups):
        k = groups == s
        if 0 < y[k].sum() < k.sum():
            out[s] = roc_auc_score(y[k], d[k])
    return out


def perm_within(y, strata, rng):
    y2 = y.copy()
    for st in np.unique(strata):
        k = np.flatnonzero(strata == st)
        y2[k] = y[rng.permutation(k)]
    return y2


def boot_ci(v, seed=BOOT_SEED, n=N_BOOT):
    rng = np.random.default_rng(seed); v = np.asarray(v, float)
    m = np.array([v[rng.integers(0, len(v), len(v))].mean() for _ in range(n)])
    return float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))


def epoch_table():
    """Per-epoch scores, centred on the participant x run's paced mean, plus codes and breathing features."""
    import intero2023_explore_awareness_decoder as e13
    E = pd.read_csv(os.path.join(OD, "epoch_scores_raw.csv"))
    _, _, Et = load_epochs("union")
    assert (Et[["entity", "epoch_index", "condition"]].values == E[["entity", "epoch_index", "condition"]].values).all()
    E["onset"], E["duration"] = Et.onset.values, Et.duration.values
    E["epoch_index"] = E.epoch_index.astype(int)
    P0 = (E.epoch_type == "paced").values      # breathing features are data of the epoch, computed before any dry-run shuffle
    F = e13.physio_features(E[P0].reset_index(drop=True))
    for c in F.columns:
        E[c] = np.nan; E.loc[P0, c] = F[c].values
    if DRY:
        rng = np.random.default_rng(1)
        st = (E.subject + "_" + E.run.astype(str)).values
        lab = ["condition", "confidence", "response", "change_direction", "salience", "epoch_type"]
        idx = perm_within(np.arange(len(E)), st, rng)      # whole label rows move together, within run
        E[lab] = E[lab].values[idx]
    cols = [c for c in E.columns if c.startswith("s_")]
    E = centre(E, cols, "paced")
    P = E.epoch_type == "paced"
    for c in cols:                      # z units: pooled within-run SD of the centred paced scores
        k = E[P].groupby(["subject", "run"])[c + "_c"]
        sd = float(np.sqrt(((E.loc[P, c + "_c"]) ** 2).sum() / (P.sum() - k.ngroups)))
        E[c + "_z"] = E[c + "_c"] / sd
    E["outcome"] = E.condition.map(OUTCOME)
    E["sal"] = np.select([E.outcome.isin(["nochange", "free"]), E.salience == "high", E.salience == "low"], [0, .5, -.5], np.nan)
    E["dir"] = np.select([E.outcome.isin(["nochange", "free"]), E.change_direction == "Faster", E.change_direction == "Slower"],
                         [0, .5, -.5], np.nan)
    E["confidence"] = pd.to_numeric(E.confidence, errors="coerce")
    E["mean_beta_c"] = E.mean_beta - E[P].groupby(["subject", "run"]).mean_beta.mean() \
        .reindex(pd.MultiIndex.from_arrays([E.subject, E.run])).values
    return E


def auc_test(E, col, name, role, rows, y_def=("aware", "unaware"), seed_off=0):
    A = E[E.outcome.isin(y_def)].reset_index(drop=True)
    y = (A.outcome == y_def[0]).astype(int).values; d = A[col].values; grp = A.subject.values
    st = (A.subject + "_" + A.run.astype(str)).values
    auc = within_auc(y, d, grp); v = np.array(list(auc.values())); obs = float(v.mean())
    rng = np.random.default_rng(SEED + seed_off)
    null = np.array([np.mean(list(within_auc(perm_within(y, st, rng), d, grp).values())) for _ in range(N_PERM)])
    p2 = float((1 + (np.abs(null - .5) >= abs(obs - .5) - 1e-12).sum()) / (N_PERM + 1))
    lo, hi = boot_ci(v)
    # two-run sign agreement of the participant-level effect
    run_auc = {}
    for r in (1, 2):
        k = A.run.values == r
        run_auc[r] = within_auc(y[k], d[k], grp[k])
    both = sorted(set(run_auc[1]) & set(run_auc[2]))
    a1 = np.array([run_auc[1][s] for s in both]); a2 = np.array([run_auc[2][s] for s in both])
    nz = (a1 != .5) & (a2 != .5)
    rows.append(dict(test=name, role=role, score=col, n_participants_scored=len(v), n_epochs=len(A),
                     n_pos=int(y.sum()), n_neg=int(len(y) - y.sum()), mean_within_auc=obs, ci95_lo=lo, ci95_hi=hi,
                     median_within_auc=float(np.median(v)), n_above_05=int((v > .5).sum()), n_below_05=int((v < .5).sum()),
                     null_mean=float(null.mean()), null_sd=float(null.std()), p_two_sided=p2, n_perm=N_PERM,
                     seed=SEED + seed_off, n_two_run=len(both),
                     two_run_sign_agree=float((np.sign(a1[nz] - .5) == np.sign(a2[nz] - .5)).mean()) if nz.any() else np.nan,
                     two_run_r=float(np.corrcoef(a1, a2)[0, 1]) if len(both) > 2 else np.nan))
    print({k: (round(x, 4) if isinstance(x, float) else x) for k, x in rows[-1].items()}, flush=True)
    return auc


def run():
    rd = DRY or RD; os.makedirs(rd, exist_ok=True)
    E = epoch_table()
    have_dmn = "s_ie_pattern_dmn" in E.columns
    rows = []
    # (0) localizer LOSO accuracy of each classifier (held-out participant's localizer maps)
    Dl = pd.read_csv(os.path.join(OD, "localizer_loso_decisions.csv"))
    acc = []
    for (m, f, a), u in ([] if DRY else Dl.groupby(["mask", "features", "axis"], sort=False)):
        pos = AXES[a][0]
        u = u.assign(correct=np.where(u.condition == pos, u.decision > 0, u.decision < 0))
        ba = float(u.groupby("condition").correct.mean().mean())
        per = u.groupby("subject").correct.mean().values; lo, hi = boot_ci(per)
        acc.append(dict(test="localizer LOSO balanced accuracy (held-out participant's localizer maps)",
                        role="positive control (classifier)", score=sname(m, f, a), n_participants_scored=len(per),
                        n_epochs=len(u), balanced_accuracy=ba, ci95_lo=lo, ci95_hi=hi))
    rows += acc
    # (1) positive control: paced vs free, within run
    for col in [sname(*k) for k in SCORES if have_dmn or k[0] == "union"]:
        d = E.groupby(["subject", "run", "epoch_type"])[col + "_z"].mean().unstack()
        d = (d.paced - d.free).groupby("subject").mean()
        t = stats.ttest_1samp(d, 0); lo, hi = boot_ci(d.values)
        rows.append(dict(test="positive control: paced - free score (z units), within run", role="positive control",
                         score=col, n_participants_scored=len(d), n_epochs=len(E), mean_diff=float(d.mean()),
                         ci95_lo=lo, ci95_hi=hi, dz=float(d.mean() / d.std(ddof=1)), t=float(t.statistic),
                         p_two_sided=float(t.pvalue), passes=bool(t.pvalue < .05),
                         direction="paced more Intero-like" if d.mean() > 0 else "free more Intero-like"))
        print(rows[-1], flush=True)
    # (2) primary and AUC secondaries
    auc = auc_test(E, "s_ie_pattern_c", "PRIMARY: within-participant AUC aware vs unaware, Intero-Extero SVM, pattern, SAL u SMN",
                   "primary", rows, seed_off=0)
    auc_test(E, "s_me_pattern_c", "S3: AUC aware vs unaware, Match-Extero SVM, pattern, SAL u SMN", "secondary (Holm)", rows, seed_off=1)
    if have_dmn:
        auc_test(E, "s_ie_pattern_dmn_c", "S4: AUC aware vs unaware, Intero-Extero SVM, pattern, DMN", "secondary (Holm)", rows, seed_off=2)
    auc_test(E, "s_ie_raw_c", "feature sensitivity: AUC aware vs unaware, Intero-Extero SVM, raw PSC, SAL u SMN",
             "sensitivity (not in Holm)", rows, seed_off=3)
    # (3) breathing control, descriptive parts: label-free r(score, RVT); AUCs on the physiology subset
    P = E[E.epoch_type == "paced"]
    Pr = P[P.rvt.notna()]
    rows.append(dict(test="label-free: within participant x run r(score, epoch RVT), paced epochs", role="breathing control",
                     score="s_ie_pattern_c", n_participants_scored=Pr.subject.nunique(), n_epochs=len(Pr),
                     r_pooled=rm_corr(Pr, "s_ie_pattern", "rvt"), flag_gt_02=bool(abs(rm_corr(Pr, "s_ie_pattern", "rvt")) > .2)))
    rows.append(dict(test="label-free: within participant x run r(score, epoch mean beta), paced epochs", role="breathing control",
                     score="s_ie_pattern_c", n_participants_scored=P.subject.nunique(), n_epochs=len(P),
                     r_pooled=rm_corr(P, "s_ie_pattern", "mean_beta")))
    cc = P[P[["plv", "mae", "ratio_dev", "rvt"]].notna().all(1) & P.outcome.isin(["aware", "unaware"])]
    y = (cc.outcome == "aware").astype(int).values; grp = cc.subject.values
    for col, lab in (("s_ie_pattern_c", "score"), ("rvt", "RVT alone"), ("ratio_dev", "ratio deviation alone"),
                     ("mae", "MAE alone"), ("plv", "PLV alone")):
        v = np.array(list(within_auc(y, cc[col].values, grp).values()))
        rows.append(dict(test=f"physiology subset (complete RVT, ratio deviation, PLV, MAE): within-participant AUC, {lab}",
                         role="breathing control (descriptive)", score=col, n_participants_scored=len(v), n_epochs=len(cc),
                         mean_within_auc=float(v.mean()), ci95_lo=boot_ci(v)[0], ci95_hi=boot_ci(v)[1]))
    # (4) descriptive: cosine of the E13 aware-vs-unaware SVM weights (refit on all epochs) with the localizer weights
    if not DRY:
        from sklearn.svm import SVC
        subs, B, Et = load_epochs("union")
        Xs, ys = [], []
        for s in subs:
            e = Et[Et.subject == s]; pk = e.condition.isin(q.PACED_MOD).values
            Bp = B[s][pk] - B[s][pk].mean(0, keepdims=True); c = e.condition.values[pk]
            k = np.isin(c, ["paced_aware", "paced_unaware"])
            Xs.append(Bp[k]); ys.append(np.where(c[k] == "paced_aware", 1, -1))
        Xs = np.vstack(Xs); ys = np.concatenate(ys)
        clf = SVC(kernel="precomputed", C=1.0, class_weight="balanced").fit(Xs @ Xs.T, ys)
        w13 = clf.dual_coef_[0] @ Xs[clf.support_]
        Z = np.load(os.path.join(OD, "weights.npz"))
        for f in ("pattern", "raw"):
            wl = Z[f"w_union_{f}_ie"].astype(np.float64).mean(0)
            rows.append(dict(test=f"descriptive: cosine(E13 aware-unaware SVM weights, mean localizer Intero-Extero weights, {f})",
                             role="descriptive (uses awareness labels)", score=f"s_ie_{f}", n_epochs=len(ys),
                             cosine=float(w13 @ wl / (np.linalg.norm(w13) * np.linalg.norm(wl)))))
        np.save(os.path.join(OD, "w_E13_refit_all.npy"), w13.astype(np.float32))
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(rd, f"{TAG}_tests.csv"), index=False)
    keep = ["subject", "entity", "run", "epoch_index", "condition", "outcome", "epoch_type", "confidence", "response",
            "change_direction", "salience", "sal", "dir", "mean_beta", "mean_beta_c", "plv", "mae", "ratio_dev", "rvt"] + \
           [c for c in E.columns if c.startswith("s_")]
    E[keep].round(6).to_csv(os.path.join(rd, f"{TAG}_epochs.csv"), index=False)
    pp = pd.DataFrame([dict(subject=s, auc_primary=auc.get(s)) for s in sorted(E.subject.unique())])
    pp.to_csv(os.path.join(rd, f"{TAG}_participants.csv"), index=False)


def holm():
    """Holm over the logged secondary family: S1 mixed aware - unaware, S2 confidence slope, S3 Match axis, S4 DMN."""
    rd = DRY or RD
    T = pd.read_csv(os.path.join(rd, f"{TAG}_tests.csv")); Mx = pd.read_csv(os.path.join(rd, f"{TAG}_mixed.csv"))
    fam = [("S1 mixed: aware - unaware", float(Mx[Mx.family == "S1"].p.iloc[0])),
           ("S2 mixed: confidence ~ score slope", float(Mx[Mx.family == "S2"].p.iloc[0])),
           ("S3 Match-Extero AUC", float(T[T.test.str.startswith("S3")].p_two_sided.iloc[0]))]
    if T.test.str.startswith("S4").any():
        fam.append(("S4 DMN AUC", float(T[T.test.str.startswith("S4")].p_two_sided.iloc[0])))
    p = np.array([x for _, x in fam]); o = np.argsort(p); m = len(p); adj = np.empty(m); run_max = 0
    for i, k in enumerate(o):
        run_max = max(run_max, (m - i) * p[k]); adj[k] = min(1.0, run_max)
    H = pd.DataFrame(dict(test=[n for n, _ in fam], p=p, p_holm=adj, holm_m=m))
    H.to_csv(os.path.join(rd, f"{TAG}_holm.csv"), index=False); print(H.to_string())


if __name__ == "__main__":
    a = sys.argv[1]
    {"lss_dmn": lambda: lss_dmn(sys.argv[2]), "train": train, "step0": step0, "run": run, "holm": holm}[a]()
