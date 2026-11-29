#!/usr/bin/env python
"""
intero2023_loc_free_epochs.py -- EXPLORATORY LOC-F, "free epochs vs the localizer"
(Preregistration/localizer_deviations.md, row of 2026-11-29). Logged and committed before any
confidence-, MAIA- or similarity-outcome value was computed.

  Rscript Scripts/intero2023_loc_free_epochs_petco2.R     # per-breath absolute PetCO2 (from the caches)
  python Scripts/intero2023_loc_free_epochs.py prep       # belt breaths, both tasks, one detector (raw .acq)
  python Scripts/intero2023_loc_free_epochs.py check      # label-free checks (counts, coverage, collinearity)
  python Scripts/intero2023_loc_free_epochs.py run        # steps 1-4 and Holm

Step 1 (breathing; descriptive, within participant). One breath detector for both tasks: the
  localizer step-1 detector (intero2023_localizer_qc.breath_table on the band-passed belt of the raw
  .acq), applied to the localizer runs (physio_segments) and to the breathing runs (segments located
  as in intero2023_loc_behaviour.breathing_runs). Window per block / epoch: onset + 3 s to its end
  (ENTRAIN_SKIP_S); a breath counts if it starts and ends inside. Per unit: rate = 60 / median period
  (>= 2 breaths), log depth = log median breath amplitude (>= 2), PetCO2 = mean of the cache's ok
  end-tidal values in the window (>= 2; absolute %CO2). Period variability = pooled within-unit SD of
  log breath period (sum of squared deviations from each unit's mean / sum of (n - 1); >= 3 df per
  participant and condition); a per-unit CV is not used because a free epoch holds a median of 2
  complete breaths.
  Usable runs: localizer = registered run list x belt_usability `usable_rate_depth`; breathing =
  registered swc7p runs with belt grade good / degraded and timing grade exact / good (the same rule).
  Units: free epochs; localizer Rest; localizer Intero (compliant blocks, >= 4 presses).
  Participant value = mean over units. Differences: free - Rest, free - Intero.
  Depth: D2 (primary depth measure) bridged and gain-free = [log depth free - paced, within breathing
  run] - [Rest - Match, within localizer run] (each within-run difference cancels the belt gain;
  assumes paced and Match depth are alike). D1 (secondary) direct = mean log depth free - mean log
  depth Rest (same detector, same belt; only participants whose localizer and breathing runs come from
  ONE .acq recording); the label-free check shows run-to-run belt gain is unstable (SD of the log
  run-median amplitude difference .44-.49 within task), so D1 is read only alongside D2.
  Sensitivity: localizer windows cut to the participant's median free-epoch window length; and only
  units whose window is >= 80% spanned by detected breaths (the detector's prominence threshold is
  relative to the whole run, so shallow Rest breathing in a run with deep Match breathing is missed).
  Summary: n, median [IQR], mean [participant bootstrap 95% CI], Wilcoxon signed-rank p.
  Pre-set descriptive label: "similar" if the CI of the mean lies inside +-margin
  (rate 1 brpm, CV .05, log depth .10, PetCO2 .10 %CO2); "different" if it excludes 0; else "unclear".
Step 2 (placement; descriptive). Per epoch (free and paced), Pearson r over voxels between the T4
  LSS beta (4 mm; SAL u SMN, and the DMN refit) and the participant's own joint 4 mm localizer
  Intero, Extero, Match and Self (C6) maps (each vs Rest). Participant mean per epoch type; group
  mean [bootstrap CI]; which condition each participant's free epochs resemble most; dIE = r(Intero)
  - r(Extero). Rest is the localizer baseline and has no map.
Step 3 (confidence, within participant). E15(b)'s statistic: score and confidence centred on the
  participant x run free mean; within-participant Spearman rho over the participant's free epochs
  (>= 3 with confidence, both varying); mean over participants; 5,000 permutations of confidence
  within participant x run (seed 20261128, E15's, one permutation set for all outcomes); two-sided;
  participant bootstrap CI (10,000, seed 20261129). Outcomes: s_ie_pattern_dmn; dIE in SAL u SMN and
  DMN; s_ie_pattern (SAL u SMN) = E15(b) repeated (already seen, not a new test).
  Physiology sensitivity (descriptive): both centred confidence and score residualised on the
  within-run-centred free-epoch log rate, log depth (this script's belt units) and |E14 transition
  ratio| (E15's free_transition.csv), same statistic on the complete-case subset.
Step 4 (MAIA, between participant). Participant mean over all free epochs of the raw (uncentred)
  s_ie_pattern_dmn, s_ie_pattern, dIE SAL u SMN, dIE DMN, vs maia_ieat_total. Spearman rho, 10,000
  permutations of MAIA (seed 20261132), two-sided; bootstrap CI (10,000, seed 20261133); Pearson r and
  JZS BF10 (s = 1) descriptive. Sensitivity: partial Spearman given the participant's mean paced-epoch
  value of the same measure (ranks residualised; permutation of the MAIA residual). Subscales
  (noticing, attention_regulation, trusting, body_listening): rho [CI], descriptive.
Primary family (Holm x7): confidence x {DMN SVM, dIE SAL u SMN, dIE DMN}; MAIA x {DMN SVM, SAL u SMN
  SVM, dIE SAL u SMN, dIE DMN}. Everything else descriptive.

Tables: Analysis/results/EXPLORATORY_LOC_free_*.csv. Intermediates (breaths, units, per-epoch
similarities) in $OUT/loc_c3/free_epochs/ (outside the repo). No wall-clock time or log filename is
written anywhere.
"""
import os, sys, pickle, warnings
import numpy as np, pandas as pd, nibabel as nib
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import intero2023_glm_common as g
import intero2023_loc_common as L
warnings.simplefilter("ignore")

RD = os.path.join(g.REPO, "Analysis", "results")
OD = os.path.join(g.OUT, "loc_c3", "free_epochs")
T4D = os.path.join(g.OUT, "loc_c3", "t4")
DMND = os.path.join(g.OUT, "loc_c3", "svmtransfer", "dmn_lss")
CACHE = os.path.join(g.ROOT, "derivatives", "localizer_qc_cache")
TAG = "EXPLORATORY_LOC_free"
SKIP = 3.0
MIN_PRESSES = L.MIN_PRESSES
SEED_C, BOOT_C, N_PERM_C = 20261128, 20261129, 5000
SEED_M, BOOT_M, N_PERM_M, N_BOOT = 20261132, 20261133, 10000, 10000
MARGIN = {"rate_brpm": 1.0, "sd_logperiod": 0.05, "log_depth": 0.10, "petco2": 0.10}
MAPS = {"intero": "intero", "extero": "extero", "match": "match", "self": "C6"}
SUBSCALES = ["noticing", "attention_regulation", "trusting", "body_listening"]
STALE = "sub-070"
COV_MIN = 0.8                                   # sensitivity: share of the window spanned by detected breaths
DRY = os.environ.get("LOCF_DRYRUN_DIR", "")     # code check only: noise betas and scores, shuffled confidence / MAIA
if DRY:
    N_PERM_C = N_PERM_M = N_BOOT = 50


# =========================================================================== prep (raw belt)
def breathing_segments(qc, LB, polarity):
    """Belt segments of the registered swc7p runs, located as intero2023_loc_behaviour.breathing_runs."""
    man = g.run_list()
    rr = pd.read_csv(os.path.join(g.REPO, "Data", "resp_runs.csv"))
    parts = qc.acq_parts()
    runs, seg = [], {}
    for sub in sorted(man.subject.unique()):
        pid = int(sub[4:])
        atts = LB.log_attempts_cd(pid)
        bold = qc.acq_bold_blocks(parts[parts.pid == pid])
        for m in man[man.subject == sub].itertuples():
            ent = m.bids_entity
            pt = pd.read_csv(os.path.join(qc.EVDIR, f"{sub}_{ent}_pacertrace.tsv"), sep="\t", na_values="n/a")
            rec = dict(subject=sub, task="breathing", bids_entity=ent)
            g_ = rr[(rr.subject == sub) & (rr.bids_entity == ent)]
            rec["belt_grade"] = g_.belt_grade.iloc[0] if len(g_) else "no_belt_record"
            best, score = None, 0.0
            for a in atts:
                if not len(a["t"]):
                    continue
                j = np.searchsorted(a["t"], pt.onset.values).clip(0, len(a["t"]) - 1)
                jm = (j - 1).clip(0)
                dmin = np.minimum(np.abs(a["t"][j] - pt.onset.values), np.abs(a["t"][jm] - pt.onset.values))
                sc = float((dmin < 1e-3).mean())
                if sc > score:
                    best, score = a, sc
            if best is None or score < 0.99 or not bold or pd.isna(best["tw"]):
                rec["grade_time"] = "no_log_match" if (best is None or score < 0.99) else "no_bold_block"
                rec["usable"] = False; runs.append(rec); continue
            b, dt, margin, pdel, gr = qc.grade_block(bold, best["tw"], m.n_vol)
            rec.update(grade_time=gr, acq_part=b["part"])
            rec["usable"] = rec["belt_grade"] in ("good", "degraded") and gr in ("exact", "good")
            runs.append(rec)
            if rec["usable"]:
                seg[(sub, ent)] = qc.cut_segment(b, m.n_vol)
        print(f"  {sub}: breathing runs located", flush=True)
    return pd.DataFrame(runs), seg


def prep():
    import intero2023_localizer_qc as qc
    import intero2023_loc_behaviour as LB
    x, blocks, presses, U, seg, POL, polarity = qc.physio_segments()
    Ub = pd.read_csv(os.path.join(L.QCDIR, "belt_usability.csv"))
    reg = L.run_list()[["subject", "run"]]
    ok = set(map(tuple, Ub[Ub.usable_rate_depth][["subject", "run"]].merge(reg).values))
    rows, runs = [], []
    for (sub, run), sg in seg.items():
        u = U[(U.subject == sub) & (U.run == run)].iloc[0]
        use = (sub, run) in ok
        runs.append(dict(subject=sub, task="localizer", bids_entity=L.entity(run), belt_grade=u.belt_grade,
                         grade_time=u.grade_time, acq_part=u.acq_part, usable=use))
        if not use:
            continue
        pol = polarity.get(sub, 0)
        bt = qc.breath_table(qc.bandpass(sg["belt"], sg["fs"]), sg["fs"], pol if pol else 1)
        rows.append(bt.assign(subject=sub, task="localizer", bids_entity=L.entity(run)))
    BR, bseg = breathing_segments(qc, LB, polarity)
    for (sub, ent), (belt, fs) in bseg.items():
        pol = polarity.get(sub, 0)
        bt = qc.breath_table(qc.bandpass(belt, fs), fs, pol if pol else 1)
        rows.append(bt.assign(subject=sub, task="breathing", bids_entity=ent))
    runs = pd.concat([pd.DataFrame(runs), BR], ignore_index=True)
    runs["polarity"] = runs.subject.map(polarity).fillna(0).astype(int)
    os.makedirs(OD, exist_ok=True)
    pd.concat(rows, ignore_index=True).to_csv(os.path.join(OD, "breaths.csv"), index=False)
    runs.to_csv(os.path.join(OD, "belt_runs.csv"), index=False)
    print(runs.groupby(["task", "usable"]).size())


# =========================================================================== units (label-free)
def units():
    """Per block / epoch breathing measures in both tasks (no brain, confidence or MAIA value)."""
    Bt = pd.read_csv(os.path.join(OD, "breaths.csv"))
    R = pd.read_csv(os.path.join(OD, "belt_runs.csv"))
    R = R[R.usable]
    P = pd.read_csv(os.path.join(OD, "petco2_breaths.csv"))
    blk = pd.read_csv(os.path.join(CACHE, "blocks.csv"))
    U = []
    for r in R[R.task == "localizer"].itertuples():
        run = int(r.bids_entity[-1])
        b = blk[(blk.subject == r.subject) & (blk.run == run)]
        for x in b.itertuples():
            if x.trial_type == "intero" and not (x.n_presses >= MIN_PRESSES):
                cond = "intero_nc"
            else:
                cond = x.trial_type
            U.append(dict(subject=r.subject, task="localizer", bids_entity=r.bids_entity, unit=int(x.block_index),
                          condition=cond, onset=x.onset, duration=x.duration))
    for r in R[R.task == "breathing"].itertuples():
        ev = pd.read_csv(os.path.join(g.REPO, "Data", "events", f"{r.subject}_{r.bids_entity}_events.tsv"),
                         sep="\t", na_values="n/a")
        for x in ev[ev.trial_type.isin(["paced_breathing", "free_breathing"])].itertuples():
            U.append(dict(subject=r.subject, task="breathing", bids_entity=r.bids_entity, unit=int(x.epoch_index),
                          condition="free" if x.trial_type == "free_breathing" else "paced",
                          onset=x.onset, duration=x.duration))
    U = pd.DataFrame(U)
    # participant's median free window length (for the length-matched localizer sensitivity)
    fw = U[U.condition == "free"].assign(w=lambda d: d.duration - SKIP).groupby("subject").w.median()
    bk = {k: d for k, d in Bt.groupby(["subject", "bids_entity"])}
    pk = {k: d for k, d in P.groupby(["subject", "bids_entity"])}
    out = []
    for u in U.itertuples():
        on = u.onset + SKIP
        wins = {"": u.onset + u.duration}
        if u.task == "localizer" and u.subject in fw.index:
            wins["_lm"] = min(u.onset + u.duration, on + fw[u.subject])
        rec = u._asdict(); rec.pop("Index")
        bt = bk.get((u.subject, u.bids_entity)); pc = pk.get((u.subject, u.bids_entity))
        for sfx, off in wins.items():
            inb = bt[(bt.t_in >= on) & (bt.t_end <= off)] if bt is not None else bt
            n = 0 if inb is None else len(inb)
            rec[f"n_breaths{sfx}"] = n
            if bt is not None:                  # share of the window spanned by detected breaths (incl. partial)
                ab = bt[(bt.t_end > on) & (bt.t_in < off)]
                rec[f"coverage{sfx}"] = float((ab.t_end.clip(upper=off) - ab.t_in.clip(lower=on)).sum() / (off - on))
            rec[f"rate_brpm{sfx}"] = 60 / inb.period.median() if n >= 2 else np.nan
            rec[f"period_cv{sfx}"] = inb.period.std() / inb.period.mean() if n >= 3 else np.nan
            lp = np.log(inb.period.values) if n else np.array([])
            rec[f"ss_logp{sfx}"] = float(((lp - lp.mean()) ** 2).sum()) if n >= 2 else np.nan
            rec[f"df_logp{sfx}"] = n - 1 if n >= 2 else np.nan
            rec[f"log_depth{sfx}"] = np.log(inb.amp.median()) if n >= 2 else np.nan
            v = pc[(pc.t_s >= on) & (pc.t_s <= off)].petco2 if pc is not None else pd.Series(dtype=float)
            rec[f"petco2{sfx}"] = v.mean() if len(v) >= 2 else np.nan
        out.append(rec)
    out = pd.DataFrame(out)
    out["run_acq_part"] = out.merge(R[["subject", "bids_entity", "acq_part"]], how="left",
                                    on=["subject", "bids_entity"]).acq_part.values
    return out


# =========================================================================== brain inputs
def masks():
    import intero2023_loc_t4 as t4
    _, union = t4.union_mask()
    dmn = nib.load(os.path.join(g.REPO, "ROIs", "net_DMN.nii")).get_fdata() > 0
    return {"union": union, "dmn": dmn}


def localizer_maps(subs, M):
    out = {}
    for s in subs:
        for c, con in MAPS.items():
            v = nib.load(L.fl_name(s, "joint", 4, "base", con, "effect")).get_fdata(dtype=np.float32)
            for mk, m in M.items():
                out[(s, c, mk)] = v[m].astype(np.float64)
    return out


def pearson_rows(B, w):
    Bc = B - B.mean(1, keepdims=True); wc = w - w.mean()
    return (Bc @ wc) / (np.linalg.norm(Bc, axis=1) * np.linalg.norm(wc))


def similarity():
    """Per-epoch Pearson r with the participant's own localizer maps (SAL u SMN and DMN)."""
    E = pd.read_csv(os.path.join(RD, "EXPLORATORY_LOC_svmtransfer_epochs.csv"))
    subs = sorted(E.subject.unique()); assert len(subs) == 44
    M = masks(); Mp = localizer_maps(subs, M)
    key = ["subject", "entity", "epoch_index", "condition"]
    parts = []
    for s in subs:
        for mk, d in (("union", T4D), ("dmn", DMND)):
            B = np.load(os.path.join(d, f"{s}_lss.npz"))["beta"].astype(np.float64)
            assert B.shape[1] == M[mk].sum(), (s, mk)
            if DRY:
                B = np.random.default_rng(1).standard_normal(B.shape)
            e = pd.read_csv(os.path.join(d, f"{s}_lss_epochs.csv"))[key]
            for c in MAPS:
                e[f"r_{c}_{mk}"] = pearson_rows(B, Mp[(s, c, mk)])
            parts.append(e.assign(mask=mk))
    S = None
    for mk in ("union", "dmn"):
        x = pd.concat([p for p in parts if p["mask"].iloc[0] == mk]).drop(columns="mask")
        S = x if S is None else S.merge(x, on=key, validate="1:1")
    for mk in ("union", "dmn"):
        S[f"d_ie_{mk}"] = S[f"r_intero_{mk}"] - S[f"r_extero_{mk}"]
    S = E.merge(S, on=key, how="left", validate="1:1")
    assert S[[c for c in S.columns if c.startswith("r_")]].notna().all().all()
    if DRY:
        rng = np.random.default_rng(2)
        for c in ("s_ie_pattern", "s_ie_pattern_dmn"):
            S[c] = rng.standard_normal(len(S))
    S.round(6).to_csv(os.path.join(DRY or OD, "epoch_similarity.csv"), index=False)
    return S


# =========================================================================== stats helpers
def boot_mean(v, seed, n=N_BOOT):
    v = np.asarray(v, float); rng = np.random.default_rng(seed)
    m = np.array([v[rng.integers(0, len(v), len(v))].mean() for _ in range(n)])
    return float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))


def paired_summary(d, label, measure, seed, margin=None, **extra):
    d = pd.Series(d).dropna()
    lo, hi = boot_mean(d.values, seed)
    w = stats.wilcoxon(d.values) if len(d) >= 5 and (d != 0).any() else None
    rec = dict(comparison=label, measure=measure, n_participants=len(d), median=float(d.median()),
               q25=float(d.quantile(.25)), q75=float(d.quantile(.75)), mean=float(d.mean()), ci95_lo=lo, ci95_hi=hi,
               dz=float(d.mean() / d.std(ddof=1)) if len(d) > 2 else np.nan,
               n_pos=int((d > 0).sum()), n_neg=int((d < 0).sum()),
               wilcoxon_p=float(w.pvalue) if w is not None else np.nan, **extra)
    if margin is not None:
        rec["margin"] = margin
        rec["label"] = "similar" if (lo > -margin and hi < margin) else ("different" if (lo > 0 or hi < 0) else "unclear")
    return rec


def holm(p):
    p = np.asarray(p, float); o = np.argsort(p); m = len(p); adj = np.empty(m); mx = 0
    for i, k in enumerate(o):
        mx = max(mx, (m - i) * p[k]); adj[k] = min(1.0, mx)
    return adj


# =========================================================================== label-free checks
def check():
    rows = []
    add = lambda **k: rows.append(k)
    # --- breathing coverage
    Un = units(); Un.to_csv(os.path.join(OD, "breath_units.csv"), index=False)
    R = pd.read_csv(os.path.join(OD, "belt_runs.csv"))
    Br = pd.read_csv(os.path.join(OD, "breaths.csv"))
    for t in ("localizer", "breathing"):
        r = R[R.task == t]
        add(check="belt runs located / usable", task=t, n_runs=len(r), n_usable=int(r.usable.sum()),
            n_participants_usable=r[r.usable].subject.nunique())
    # breathing-run location agrees with stage C1 (stageC1_measures.pkl BRUN)
    BRUN = pickle.load(open(os.path.join(CACHE, "stageC1_measures.pkl"), "rb"))["BRUN"]
    k = R[R.task == "breathing"].merge(BRUN[["subject", "bids_entity", "grade_time", "belt_grade"]],
                                       on=["subject", "bids_entity"], suffixes=("", "_c1"))
    add(check="breathing runs: timing / belt grade identical to stage C1", n_runs=len(k),
        n_agree=int(((k.grade_time == k.grade_time_c1) & (k.belt_grade == k.belt_grade_c1)).sum()))
    # reproduction of the step-1 localizer block measures (BR in physio_stage.pkl)
    _, _, BRk, _, _ = pickle.load(open(os.path.join(CACHE, "physio_stage.pkl"), "rb"))
    BRk = BRk.assign(bids_entity=BRk.run.map(L.entity))
    lu = Un[Un.task == "localizer"].merge(BRk[["subject", "bids_entity", "block_index", "rate_brpm", "period_cv",
                                                "depth_rel", "n_breaths"]].rename(columns={"block_index": "unit"}),
                                           on=["subject", "bids_entity", "unit"], suffixes=("", "_br"), how="left")
    ramp = Br[Br.task == "localizer"].groupby(["subject", "bids_entity"]).amp.median().rename("amp_run")
    lu = lu.merge(ramp.reset_index(), how="left")
    for a, b in (("rate_brpm", "rate_brpm_br"), ("period_cv", "period_cv_br"), ("n_breaths", "n_breaths_br")):
        k = lu[[a, b]].dropna()
        add(check="reproduces step-1 localizer block measure (max |diff|)", measure=a, n_units=len(k),
            max_abs_diff=float((k[a] - k[b]).abs().max()))
    k = lu.dropna(subset=["log_depth", "depth_rel"])
    add(check="reproduces step-1 localizer block measure (max |diff|)", measure="depth_rel", n_units=len(k),
        max_abs_diff=float((np.exp(k.log_depth) / k.amp_run - k.depth_rel).abs().max()))
    # analysable units per participant
    have = lambda c, m: Un[(Un.condition == c) & Un[m].notna()].groupby("subject").size()
    for m in ("rate_brpm", "df_logp", "log_depth", "petco2"):
        f, re_, it = have("free", m), have("rest", m), have("intero", m)
        both_r = sorted(set(f.index) & set(re_.index)); both_i = sorted(set(f.index) & set(it.index))
        add(check="units with a value; participants with free AND Rest / free AND Intero", measure=m,
            n_free_units=int(f.sum()), n_rest_units=int(re_.sum()), n_intero_units=int(it.sum()),
            n_participants_free_rest=len(both_r), n_participants_free_intero=len(both_i),
            median_free_units=float(f.reindex(both_r).median()) if both_r else np.nan,
            median_rest_units=float(re_.reindex(both_r).median()) if both_r else np.nan)
    # breaths per unit (window length differs: 20 s free vs 30 s blocks) and detector coverage
    for c in ("free", "paced", "rest", "intero", "match"):
        d = Un[Un.condition == c]
        add(check="window, breaths and coverage per unit", measure=c, n_units=len(d),
            median_window_s=float((d.duration - SKIP).median()), median_breaths=float(d.n_breaths.median()),
            mean_coverage=float(d.coverage.mean()), share_coverage_lt_08=float((d.coverage < COV_MIN).mean()))
    # one recording for both tasks? (direct depth D1)
    rp = R[R.usable].groupby("subject").agg(nparts=("acq_part", "nunique"), tasks=("task", "nunique"))
    add(check="participants with usable belt runs in both tasks / of those, all runs in one .acq recording",
        n_participants=int((rp.tasks == 2).sum()), n_one_recording=int(((rp.tasks == 2) & (rp.nparts == 1)).sum()))
    # belt gain stability (label-free: run median of all breaths, no condition label)
    ra = Br.merge(R[R.usable][["subject", "bids_entity", "task"]]).groupby(["subject", "task", "bids_entity"]) \
        .amp.median().apply(np.log).reset_index()
    wt = ra.groupby(["subject", "task"]).amp.agg(["size", lambda v: v.iloc[-1] - v.iloc[0]]).reset_index()
    wt.columns = ["subject", "task", "k", "d"]
    for t in ("localizer", "breathing"):
        d = wt[(wt.task == t) & (wt.k == 2)].d
        add(check="label-free gain stability: SD of log run-median breath amplitude difference, run 2 - run 1",
            task=t, n_participants=len(d), sd=float(d.std(ddof=1)))
    bm = ra.groupby(["subject", "task"]).amp.mean().unstack().dropna()
    dd = bm.breathing - bm.localizer
    add(check="label-free gain stability: SD of (breathing-run mean - localizer-run mean) log run-median amplitude",
        task="across", n_participants=len(dd), sd=float(dd.std(ddof=1)))
    # --- brain inputs (no epoch value): map availability, map-map similarity
    E = pd.read_csv(os.path.join(RD, "EXPLORATORY_LOC_svmtransfer_epochs.csv"))
    subs = sorted(E.subject.unique()); M = masks()
    miss = sum(not os.path.exists(L.fl_name(s, "joint", 4, "base", c, "effect")) for s in subs for c in MAPS.values())
    add(check="participants / localizer joint 4 mm maps missing (intero, extero, match, C6)", n_participants=len(subs),
        n_missing=miss, n_vox_union=int(M["union"].sum()), n_vox_dmn=int(M["dmn"].sum()))
    if not miss:
        Mp = localizer_maps(subs, M)
        for mk in M:
            for a, b in (("intero", "extero"), ("intero", "match"), ("extero", "match"), ("intero", "self"),
                         ("extero", "self")):
                r = [np.corrcoef(Mp[(s, a, mk)], Mp[(s, b, mk)])[0, 1] for s in subs]
                add(check="label-free: own localizer map-map Pearson r (participant median [IQR])", mask=mk,
                    measure=f"{a}-{b}", n_participants=len(r), median=float(np.median(r)),
                    q25=float(np.percentile(r, 25)), q75=float(np.percentile(r, 75)))
    # --- confidence (counts and spread only)
    F = E[E.epoch_type == "free"]
    Fc = F[F.confidence.notna()]
    add(check="free epochs (LSS) / with confidence", n_epochs=len(F), n_with_conf=len(Fc),
        n_participants=F.subject.nunique())
    sd = Fc.groupby(["subject", "run"]).confidence.agg(["size", "std", "nunique"])
    add(check="free-epoch confidence within participant x run", n_runs=len(sd), n_runs_constant=int((sd["nunique"] < 2).sum()),
        median_sd=float(sd["std"].median()), median_n=float(sd["size"].median()),
        median=float(Fc.confidence.median()), q25=float(Fc.confidence.quantile(.25)), q75=float(Fc.confidence.quantile(.75)))
    Fc = Fc.assign(conf_c=Fc.confidence - Fc.groupby(["subject", "run"]).confidence.transform("mean"))
    ok = Fc.groupby("subject").filter(lambda u: len(u) >= 3 and u.conf_c.std() > 0)
    add(check="participants scored in step 3 (>= 3 free epochs with confidence, centred confidence varying)",
        n_participants=ok.subject.nunique(), n_epochs=len(ok))
    # physiology covariates for the step-3 sensitivity (collinearity, no confidence or brain value)
    cov = covariates(F)
    cc = cov.dropna(subset=["rate_c", "depth_c", "abs_trans_c"])
    C = cc[["rate_c", "depth_c", "abs_trans_c"]].values
    vif = np.diag(np.linalg.inv(np.corrcoef(C.T)))
    add(check="step-3 physiology covariates: complete free epochs / participants", n_epochs=len(cc),
        n_participants=cc.subject.nunique(), r_rate_depth=float(np.corrcoef(C[:, 0], C[:, 1])[0, 1]),
        r_rate_abstrans=float(np.corrcoef(C[:, 0], C[:, 2])[0, 1]), r_depth_abstrans=float(np.corrcoef(C[:, 1], C[:, 2])[0, 1]),
        max_vif=float(vif.max()))
    # --- MAIA
    mai = pd.read_csv(os.path.join(g.REPO, "Data", "maia_scores.csv")).set_index("subject")
    have_m = [s for s in subs if s in mai.index and pd.notna(mai.loc[s, "maia_ieat_total"])]
    add(check="step 4: participants with free epochs and MAIA (IEAT total)", n_participants=len(have_m),
        median=float(mai.loc[have_m, "maia_ieat_total"].median()), sd=float(mai.loc[have_m, "maia_ieat_total"].std()))
    for s_ in SUBSCALES:
        add(check="MAIA subscale vs IEAT total, Pearson r (label-free)", measure=s_, n_participants=len(have_m),
            median=float(np.corrcoef(mai.loc[have_m, s_], mai.loc[have_m, "maia_ieat_total"])[0, 1]))
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(RD, f"{TAG}_checks.csv"), index=False)
    with pd.option_context("display.width", 250, "display.max_columns", 30, "display.max_colwidth", 70):
        print(out.round(3).to_string())


def covariates(F):
    """Free-epoch physiology covariates, centred within participant x run: log rate, log depth (belt units of
    this script) and |E14 transition ratio| (E15 free_transition.csv)."""
    Un = pd.read_csv(os.path.join(OD, "breath_units.csv"))
    fu = Un[(Un.task == "breathing") & (Un.condition == "free")][["subject", "bids_entity", "unit", "rate_brpm", "log_depth"]]
    fu = fu.rename(columns={"bids_entity": "entity", "unit": "epoch_index"})
    T = pd.read_csv(os.path.join(g.OUT, "group", "EXPLORATORY_E15", "free_transition.csv")) \
        .rename(columns={"bids_entity": "entity"})
    T = T[T.subject != STALE]
    x = F[["subject", "entity", "run", "epoch_index"]].copy(); x["epoch_index"] = x.epoch_index.astype(int)
    x = x.merge(fu, how="left", on=["subject", "entity", "epoch_index"], validate="1:1") \
         .merge(T, how="left", on=["subject", "entity", "epoch_index"], validate="1:1")
    x["log_rate"] = np.log(x.rate_brpm); x["abs_trans"] = x.trans.abs()
    for a, b in (("log_rate", "rate_c"), ("log_depth", "depth_c"), ("abs_trans", "abs_trans_c")):
        x[b] = x[a] - x.groupby(["subject", "run"])[a].transform("mean")
    x.index = F.index
    return x


# =========================================================================== run
def step1(rows):
    U0 = pd.read_csv(os.path.join(OD, "breath_units.csv"))
    for variant in ("all", "cov80"):
        Un = U0 if variant == "all" else U0[U0.coverage >= COV_MIN]
        _step1(Un, rows, variant)


def _step1(Un, rows, variant):
    R = pd.read_csv(os.path.join(OD, "belt_runs.csv"))
    rp = R[R.usable].groupby("subject").acq_part.nunique()
    one_rec = set(rp[rp == 1].index)
    def pm(c, m):
        d = Un[Un.condition == c]
        if m.startswith("sd_logperiod"):          # pooled within-unit SD of log breath period
            sfx_ = m[len("sd_logperiod"):]
            k = d.groupby("subject")[[f"ss_logp{sfx_}", f"df_logp{sfx_}"]].sum(min_count=1)
            return np.sqrt(k.iloc[:, 0] / k.iloc[:, 1]).where(k.iloc[:, 1] >= 3)
        return d.groupby("subject")[m].mean()
    seed = 20261134 if variant == "all" else 20261144
    vlab = "" if variant == "all" else f", units with coverage >= {COV_MIN}"
    for sfx, lab in (("", "full windows" + vlab), ("_lm", "localizer windows length-matched to the free epochs" + vlab)):
        if variant != "all" and sfx:
            continue
        for m in ("rate_brpm", "sd_logperiod", "log_depth", "petco2"):
            f = pm("free", m)
            levels = {c: pm(c, m + sfx) for c in ("rest", "intero", "match", "extero")}
            levels["paced"] = pm("paced", m)
            for ref in ("rest", "intero"):
                d = (f - levels[ref]).dropna()
                if m == "log_depth":
                    d = d[d.index.isin(one_rec)]
                lvl = {f"free_median": float(f.reindex(d.index).median()),
                       f"ref_median": float(levels[ref].reindex(d.index).median()),
                       f"paced_median": float(levels["paced"].reindex(d.index).median())}
                rows.append(paired_summary(d, f"free - {ref} ({lab})", m + ("_D1_direct_one_recording" if m == "log_depth" else ""),
                                           seed, MARGIN[m], role="secondary (D1)" if m == "log_depth" else "descriptive",
                                           **lvl)); seed += 1
            if m == "log_depth":
                # D2 bridged: within-run differences cancel the belt gain
                br = Un[Un.task == "breathing"].groupby(["subject", "bids_entity", "condition"])[m].mean().unstack()
                br = (br["free"] - br["paced"]).groupby("subject").mean()
                lo = Un[Un.task == "localizer"].groupby(["subject", "bids_entity", "condition"])[m + sfx].mean().unstack()
                for ref in ("rest", "intero"):
                    lr = (lo[ref] - lo["match"]).groupby("subject").mean()
                    d = (br - lr).dropna()
                    rows.append(paired_summary(d, f"[free - paced] - [{ref} - match] ({lab})", "log_depth_D2_bridged",
                                               seed, MARGIN[m], role="primary depth measure (D2)",
                                               free_minus_paced_median=float(br.reindex(d.index).median()),
                                               ref_minus_match_median=float(lr.reindex(d.index).median()))); seed += 1


def step2(S, rows):
    seed = 20261150
    for mk in ("union", "dmn"):
        P = S.groupby(["subject", "epoch_type"])[[f"r_{c}_{mk}" for c in MAPS] + [f"d_ie_{mk}"]].mean()
        for et in ("free", "paced"):
            X = P.xs(et, level="epoch_type")
            win = X[[f"r_{c}_{mk}" for c in MAPS]].idxmax(axis=1).str.split("_").str[1].value_counts()
            for c in MAPS:
                v = X[f"r_{c}_{mk}"]; lo, hi = boot_mean(v.values, seed); seed += 1
                rows.append(dict(analysis="placement", mask=mk, epoch_type=et, measure=f"r_{c}", n_participants=len(v),
                                 mean=float(v.mean()), ci95_lo=lo, ci95_hi=hi, median=float(v.median()),
                                 n_participants_most_similar=int(win.get(c, 0))))
            rows.append(dict(analysis="placement", **paired_summary(X[f"d_ie_{mk}"], f"r(Intero) - r(Extero), {et} epochs",
                                                                     f"d_ie_{mk}", seed), mask=mk, epoch_type=et)); seed += 1
            for c in ("match", "self"):
                rows.append(dict(analysis="placement", **paired_summary(X[f"r_intero_{mk}"] - X[f"r_{c}_{mk}"],
                                 f"r(Intero) - r({c.capitalize()}), {et} epochs", f"d_i{c[0]}_{mk}", seed),
                                 mask=mk, epoch_type=et)); seed += 1
        d = P.xs("free", level="epoch_type")[f"d_ie_{mk}"] - P.xs("paced", level="epoch_type")[f"d_ie_{mk}"]
        rows.append(dict(analysis="placement", **paired_summary(d, "dIE free - paced", f"d_ie_{mk}", seed),
                         mask=mk, epoch_type="free - paced")); seed += 1


def _wsp(conf, score, groups):
    """Mean within-participant Spearman rho (as e15.within_spearman: >= 3 epochs, both varying)."""
    v = []
    for ix in groups:
        x, y = conf[ix], score[ix]
        if len(ix) >= 3 and x.std() > 0 and y.std() > 0:
            v.append(np.corrcoef(stats.rankdata(x), stats.rankdata(y))[0, 1])
    return np.array(v)


def within_conf(F, cols, seed=SEED_C, n_perm=N_PERM_C, boot_seed=BOOT_C):
    """E15(b) statistic for several outcomes with one permutation set (confidence permuted within
    participant x run, in E15's order, so seed 20261128 reproduces E15(b) exactly)."""
    import intero2023_explore_free_epochs as e15
    F = F.reset_index(drop=True)
    st = (F.subject + "_" + F.run.astype(str)).values
    psub = [np.flatnonzero(F.subject.values == s) for s in sorted(F.subject.unique())]
    rgroups = [np.flatnonzero(st == s) for s in np.unique(st)]
    cvals = F.conf_c.values.copy()
    obs = {c: _wsp(cvals, F[c].values, psub) for c in cols}
    for c in cols:                                       # equals e15.within_spearman
        ref = np.array(list(e15.within_spearman(F, "conf_c", c).values()))
        assert np.allclose(np.sort(ref), np.sort(obs[c])), c
    null = {c: np.empty(n_perm) for c in cols}
    rng = np.random.default_rng(seed)
    for i in range(n_perm):
        cp = cvals.copy()
        for ix in rgroups:
            cp[ix] = cvals[rng.permutation(ix)]
        for c in cols:
            null[c][i] = _wsp(cp, F[c].values, psub).mean()
    out = {}
    for c in cols:
        v = obs[c]; o = float(v.mean())
        rb = np.random.default_rng(boot_seed)
        bs = np.array([v[rb.integers(0, len(v), len(v))].mean() for _ in range(N_BOOT)])
        out[c] = dict(n_participants_scored=len(v), n_epochs=len(F), mean_rho=o, ci95_lo=float(np.percentile(bs, 2.5)),
                      ci95_hi=float(np.percentile(bs, 97.5)), median_rho=float(np.median(v)), n_above_0=int((v > 0).sum()),
                      n_below_0=int((v < 0).sum()), null_mean=float(null[c].mean()), null_sd=float(null[c].std()),
                      p_two_sided=float((1 + (np.abs(null[c]) >= abs(o) - 1e-12).sum()) / (n_perm + 1)), n_perm=n_perm, seed=seed)
    return out


OUTC = {"score_dmn_svm": ("s_ie_pattern_dmn", "DMN Intero-Extero SVM score (pattern)"),
        "score_union_svm": ("s_ie_pattern", "SAL u SMN Intero-Extero SVM score (pattern) = E15(b), already seen"),
        "d_ie_union": ("d_ie_union", "own-map r(Intero) - r(Extero), SAL u SMN"),
        "d_ie_dmn": ("d_ie_dmn", "own-map r(Intero) - r(Extero), DMN")}


def step3(S, rows):
    import intero2023_explore_free_epochs as e15
    F0 = e15.free_table()                                 # E15's table and order (score_c = SAL u SMN, conf_c)
    key = ["subject", "entity", "epoch_index", "condition"]
    if DRY:
        rng = np.random.default_rng(3)
        F0 = F0.drop(columns=["s_ie_pattern", "s_ie_pattern_dmn"]).merge(
            S[key + ["s_ie_pattern", "s_ie_pattern_dmn"]], on=key, how="left", validate="1:1")
        F0["confidence"] = F0.groupby(["subject", "run"]).confidence.transform(lambda v: rng.permutation(v.values))
        k = F0.groupby(["subject", "run"])
        F0["score_c"] = F0.s_ie_pattern - k.s_ie_pattern.transform("mean")
        F0["conf_c"] = F0.confidence - k.confidence.transform("mean")
    F0 = F0.merge(S[key + ["d_ie_union", "d_ie_dmn"]], on=key, how="left", validate="1:1")
    k = F0.groupby(["subject", "run"])
    for name, (col, _) in OUTC.items():
        F0[name] = F0[col] - k[col].transform("mean")
    F = F0[F0.confidence.notna()].reset_index(drop=True)
    assert np.allclose(F.score_union_svm, F.score_c)
    res = within_conf(F, list(OUTC))
    for name, (col, lab) in OUTC.items():
        rows.append(dict(analysis="confidence (within participant)", outcome=name, description=lab,
                         role="already seen (E15 b)" if name == "score_union_svm" else "primary (Holm x7)", **res[name]))
    # physiology sensitivity: residualise centred confidence and score on the covariates (complete cases)
    cov = covariates(F.assign(epoch_index=F.epoch_index.astype(int)))
    Fs = pd.concat([F, cov[["rate_c", "depth_c", "abs_trans_c"]]], axis=1).dropna(subset=["rate_c", "depth_c", "abs_trans_c"])
    Fs = Fs.reset_index(drop=True)
    X = np.c_[np.ones(len(Fs)), Fs[["rate_c", "depth_c", "abs_trans_c"]].values]
    res_u = within_conf(Fs, list(OUTC))
    Fr = Fs.copy()
    for c in ["conf_c"] + list(OUTC):
        beta = np.linalg.lstsq(X, Fs[c].values, rcond=None)[0]
        Fr[c] = Fs[c].values - X @ beta
    res_a = within_conf(Fr, list(OUTC))
    for name in OUTC:
        for tag, rr in (("same subset, unadjusted", res_u), ("adjusted for log rate, log depth, |transition|", res_a)):
            rows.append(dict(analysis="confidence: physiology sensitivity (descriptive)", outcome=name,
                             description=OUTC[name][1], role=tag, **rr[name]))


def corr_test(x, y, seed, n_perm=N_PERM_M, boot_seed=BOOT_M):
    from intero2023_explore_maia_conf import jzs_corr_bf10
    x = np.asarray(x, float); y = np.asarray(y, float)
    rho = stats.spearmanr(x, y).statistic
    rng = np.random.default_rng(seed)
    null = np.array([stats.spearmanr(x, rng.permutation(y)).statistic for _ in range(n_perm)])
    rb = np.random.default_rng(boot_seed); bs = []
    for _ in range(N_BOOT):
        i = rb.integers(0, len(x), len(x)); bs.append(stats.spearmanr(x[i], y[i]).statistic)
    r = float(np.corrcoef(x, y)[0, 1])
    return dict(n_participants=len(x), rho=float(rho), ci95_lo=float(np.nanpercentile(bs, 2.5)),
                ci95_hi=float(np.nanpercentile(bs, 97.5)),
                p_two_sided=float((1 + (np.abs(null) >= abs(rho) - 1e-12).sum()) / (n_perm + 1)),
                pearson_r=r, bf10_pearson=jzs_corr_bf10(r, len(x)), n_perm=n_perm, seed=seed)


def partial_spearman(x, y, z, seed, n_perm=N_PERM_M):
    rk = lambda v: stats.rankdata(v)
    X = np.c_[np.ones(len(z)), rk(z)]
    res = lambda v: rk(v) - X @ np.linalg.lstsq(X, rk(v), rcond=None)[0]
    a, b = res(x), res(y)
    r = float(np.corrcoef(a, b)[0, 1])
    rng = np.random.default_rng(seed)
    null = np.array([np.corrcoef(a, rng.permutation(b))[0, 1] for _ in range(n_perm)])
    return dict(partial_rho=r, partial_p_two_sided=float((1 + (np.abs(null) >= abs(r) - 1e-12).sum()) / (n_perm + 1)))


def step4(S, rows):
    mai = pd.read_csv(os.path.join(g.REPO, "Data", "maia_scores.csv")).set_index("subject")
    if DRY:
        mai[["maia_ieat_total"] + SUBSCALES] = mai[["maia_ieat_total"] + SUBSCALES].sample(frac=1, random_state=4).values
    cols = {"score_dmn_svm": "s_ie_pattern_dmn", "score_union_svm": "s_ie_pattern", "d_ie_union": "d_ie_union",
            "d_ie_dmn": "d_ie_dmn"}
    P = S.groupby(["subject", "epoch_type"])[list(cols.values())].mean()
    Fm = P.xs("free", level="epoch_type"); Pm = P.xs("paced", level="epoch_type")
    subs = [s for s in Fm.index if s in mai.index and pd.notna(mai.loc[s, "maia_ieat_total"])]
    seed = SEED_M
    for name, col in cols.items():
        x = mai.loc[subs, "maia_ieat_total"].values; y = Fm.loc[subs, col].values
        rec = corr_test(x, y, seed, boot_seed=BOOT_M + seed - SEED_M)
        rec.update(partial_spearman(x, y, Pm.loc[subs, col].values, seed + 100))
        rec["rho_maia_paced_mean"] = float(stats.spearmanr(x, Pm.loc[subs, col].values).statistic)
        rows.append(dict(analysis="MAIA (between participant)", outcome=name, predictor="maia_ieat_total",
                         role="primary (Holm x7)", description=OUTC[name][1].replace(" = E15(b), already seen", ""), **rec))
        for k_, sname in enumerate(SUBSCALES):
            xs = mai.loc[subs, sname].values
            rs = stats.spearmanr(xs, y).statistic
            rb = np.random.default_rng(BOOT_M + 50 + k_); bs = []
            for _ in range(N_BOOT):
                i = rb.integers(0, len(xs), len(xs)); bs.append(stats.spearmanr(xs[i], y[i]).statistic)
            rows.append(dict(analysis="MAIA subscales (descriptive)", outcome=name, predictor=sname, role="descriptive",
                             n_participants=len(xs), rho=float(rs), ci95_lo=float(np.nanpercentile(bs, 2.5)),
                             ci95_hi=float(np.nanpercentile(bs, 97.5))))
        seed += 1


def run():
    od = DRY or RD
    os.makedirs(od, exist_ok=True)
    rb, rp, rc = [], [], []
    step1(rb)
    pd.DataFrame(rb).to_csv(os.path.join(od, f"{TAG}_breathing.csv"), index=False)
    S = similarity()
    step2(S, rp)
    pd.DataFrame(rp).to_csv(os.path.join(od, f"{TAG}_placement.csv"), index=False)
    step3(S, rc)
    step4(S, rc)
    T = pd.DataFrame(rc)
    pr = T.role.eq("primary (Holm x7)")
    assert pr.sum() == 7, pr.sum()
    T["p_holm7"] = np.nan
    T.loc[pr, "p_holm7"] = holm(T.loc[pr, "p_two_sided"].values)
    T.to_csv(os.path.join(od, f"{TAG}_tests.csv"), index=False)
    # participant table (no identifiers beyond the study code)
    P = S.groupby(["subject", "epoch_type"])[["s_ie_pattern", "s_ie_pattern_dmn", "d_ie_union", "d_ie_dmn"] +
                                            [f"r_{c}_{m}" for m in ("union", "dmn") for c in MAPS]].mean().unstack()
    P.columns = [f"{a}_{b}" for a, b in P.columns]
    P.round(6).to_csv(os.path.join(od, f"{TAG}_participants.csv"))
    if DRY:
        print("dry run complete:", len(rb), len(rp), len(T), "rows; not viewed"); return
    with pd.option_context("display.width", 250, "display.max_columns", 30, "display.max_colwidth", 60):
        print(pd.DataFrame(rb).round(3).to_string()); print(pd.DataFrame(rp).round(3).to_string())
        print(T.round(4).to_string())


if __name__ == "__main__":
    {"prep": prep, "check": check, "run": run}[sys.argv[1]]()
