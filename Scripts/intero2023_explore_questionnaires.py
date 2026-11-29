#!/usr/bin/env python
"""
intero2023_explore_questionnaires.py -- EXPLORATORY E19 (deviations.md, "After the update", 2026-11-29):
questionnaire structure, and whether questionnaire scores predict localizer differences, classifier fit or
the breath change-detection effects. Requested by the PI.

  python Scripts/intero2023_explore_questionnaires.py structure   # Phase 1: no outcome value is read
  python Scripts/intero2023_explore_questionnaires.py outcomes    # Phase 2: the logged associations

PRIVACY. Data/screener_clean.csv and Data/postscan_clean.csv are gitignored (health screening, free text).
Nothing per participant is written inside the repository: per-participant merged tables go to
derivatives/intero2023_questionnaires/ (outside the repo). Committed tables are group level only. Free-text
columns are never read. Demographic cells with fewer than 5 people are pooled.

PHASE 1 (structure). Sample: participants of the registered H1 sample (breathing runs, N 47) or the L1 sample
(localizer, N 48), union. Screener rows -> participant via the repo's ID rules (R/intero_ids.R, ported below:
pid_num, pilot exclusion 0/1/50/999; a participant with several rows keeps the most complete one).
  * every pre-scored score is recomputed from its items (reverse-coding checked against item wording);
  * attention checks (PSS embedded item, catch question); missingness; distributions;
  * internal consistency: Cronbach alpha and McDonald omega-total (one-factor ML on standardised items) for
    scales of >= 3 items; Spearman-Brown coefficient and inter-item r for 2-item scales (BFI-10, WB domains,
    PHQ-4 halves);
  * the scale-score correlation matrix (Spearman), and a reduction: Horn parallel analysis (PCA eigenvalues
    vs the 95th percentile of 5,000 random-normal data sets of the same N x p), PCA on the Pearson
    correlation matrix of complete cases, varimax rotation, component scores (regression method). Check:
    ML factor analysis with the same number of factors, varimax, Tucker congruence with the PCA loadings.
PHASE 2 is defined in the deviations row and implemented in outcomes().
"""
import os, re, sys, json, warnings
import numpy as np, pandas as pd
from scipy import stats, special, integrate

warnings.simplefilter("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
RD = os.path.join(REPO, "Analysis", "results")
FD = os.path.join(REPO, "Figures", "questionnaires")
DERIV = "/media/normega/FB_Cluster_Data/intero2024/derivatives"
QD = os.path.join(DERIV, "intero2023_questionnaires")
TAG = "EXPLORATORY_E19"
SEED = 20261129
N_PA = 5000
PILOT = {0, 1, 50, 999}

# ------------------------------------------------------------------ ids (port of R/intero_ids.R)
def pid_num(x):
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return None
    s = str(x)
    if re.fullmatch(r"\s*\d+(\.0)?\s*", s):
        return int(float(s))
    m = re.search(r"(?:sub-|P)0*([0-9]+)", s, re.I)
    return int(m.group(1)) if m else None


def pid_bids(n):
    return None if n is None else f"sub-{n:03d}"


# ------------------------------------------------------------------ item map
def items(prefix, idx):
    return [f"{prefix}{i}" for i in idx]


PSS_ITEMS = items("PSS_Q1_", [1, 2, 3, 4, 5, 6, 7, 9, 10, 11])   # Q1_8 is the embedded attention check
PSS_REV = items("PSS_Q1_", [4, 5, 7, 9])                          # confident, going your way, control irritations, on top
MAIA_SUB = {"noticing": range(1, 5), "not_distracting": range(5, 11), "not_worrying": range(11, 16),
            "attention_regulation": range(16, 23), "emotional_awareness": range(23, 28),
            "self_regulation": range(28, 32), "body_listening": range(32, 35), "trusting": range(35, 38)}
MAIA_REV = set(range(5, 11)) | {11, 12, 15}                       # MAIA-2 manual: all ND items, NW 11/12/15
MAIA_COL = {"noticing": "MAIA_noticing", "not_distracting": "MAIA_notdist", "not_worrying": "MAIA_notworry",
            "attention_regulation": "MAIA_attnreg", "emotional_awareness": "MAIA_emotaware",
            "self_regulation": "MAIA_selfreg", "body_listening": "MAIA_bodylisten", "trusting": "MAIA_trusting"}
IEAT = ["noticing", "attention_regulation", "emotional_awareness", "self_regulation", "body_listening", "trusting"]
BFI = {"extraversion": (1, 6), "agreeableness": (7, 2), "conscientiousness": (3, 8), "neuroticism": (4, 9),
       "openness": (5, 10)}                                       # first of each pair is reverse-keyed
BFI_REV = {1, 3, 4, 5, 7}
WB = {"d1_happiness": ["WBmulti_Q5_1", "WBmulti_Q5_2"], "d2_health": ["WBmulti_Q6_1", "WBmulti_Q6_2"],
      "d3_meaning": ["WBmulti_Q7_1", "WBmulti_Q7_2"], "d4_character": ["WBmulti_Q8_1", "WBmulti_Q8_2"],
      "d5_social": ["WBmulti_Q9_1", "WBmulti_Q9_2"],
      "d6_financial": ["WBmulti_Domain 6: Financial_1", "WBmulti_Domain 6: Financial_2"]}
EMO_POS = items("Q4_", [4, 5, 6, 7, 9, 10, 11])   # joy, contentment, compassion, pride, love, amusement, awe
EMO_NEG = items("Q4_", [1, 2, 3, 8, 12, 13, 14])  # anger, shame, worry, sadness, jealousy, guilt, selfishness

# scale definitions: name -> (item columns after reversal, method, pre-scored column or None)
# method: 'sum' or 'mean'; items are reversed in score_items() before this table is used.
def scale_defs():
    S = {"PSS": (PSS_ITEMS, "sum", "PSS_score"),
         "GAD2": (items("PHQ4_Q1_", [1, 2]), "sum", "PHQ4_GAD2"),
         "PHQ2": (items("PHQ4_Q1_", [3, 4]), "sum", "PHQ4_PHQ2"),
         "PHQ4": (items("PHQ4_Q1_", [1, 2, 3, 4]), "sum", "PHQ4_total")}
    for k, r in MAIA_SUB.items():
        S[f"MAIA_{k}"] = (items("MAIA_Q1_", r), "mean", MAIA_COL[k])
    S["MAIA_ieat_items"] = (sum([items("MAIA_Q1_", MAIA_SUB[k]) for k in IEAT], []), "mean", None)
    S["MPoD_observer"] = (items("MPoD_Q1_", range(1, 6)), "mean", "MPoD_observer")
    S["MPoD_transcendent"] = (items("MPoD_Q1_", range(6, 11)), "mean", "MPoD_transcendent")
    S["MPoD_nonreactive"] = (items("MPoD_Q1_", range(11, 16)), "mean", "MPoD_nonreactive")
    S["MPoD_total"] = (items("MPoD_Q1_", range(1, 16)), "mean", "MPoD_total")
    for k, (a, b) in BFI.items():
        S[f"BFI_{k}"] = ([f"BFI_Q1_{a}", f"BFI_Q1_{b}"], "mean", f"BFI_{k}")
    S["SWLS"] = (["SWLS_1", "SWLS_2", "SWLS_3"], "sum", "SWLS_total")
    S["SDT_autonomy"] = (items("SDT_", [1, 2, 3]), "mean", "SDT_autonomy")
    S["SDT_competence"] = (items("SDT_", [4, 5, 6]), "mean", "SDT_competence")
    S["SDT_relatedness"] = (items("SDT_", [7, 8, 9]), "mean", "SDT_relatedness")
    for k, c in WB.items():
        S[f"WB_{k}"] = (c, "mean", f"WBmulti_{k}")
    S["PWB8"] = (items("PWB8_", range(1, 9)), "mean", "PWB8_total")
    S["EMO_pos"] = (EMO_POS, "mean", None)
    S["EMO_neg"] = (EMO_NEG, "mean", None)
    return S


# minimum answered items, as in Scripts/intero2023_clean.R (PSS 9/10, PHQ-4 total 3/4, MAIA 80%, MPoD 4/5,
# 12/15, PWB8 6/8, SDT 2/3, all others complete)
def min_valid(name, k):
    if name == "PSS": return 9
    if name == "PHQ4": return 3
    if name.startswith("MAIA_"): return int(np.ceil(0.8 * k))
    if name.startswith("MPoD_"): return 12 if name == "MPoD_total" else 4
    if name == "PWB8": return 6
    if name.startswith("SDT_"): return 2
    if name.startswith("EMO_"): return 6
    return k


# Primary reduction input: every pre-scored subscale, no derived totals (PHQ-4 total = GAD2 + PHQ2; MPoD total).
PCA_VARS = ["PSS", "GAD2", "PHQ2",
            "BFI_extraversion", "BFI_agreeableness", "BFI_conscientiousness", "BFI_neuroticism", "BFI_openness",
            "SWLS", "PWB8", "SDT_autonomy", "SDT_competence", "SDT_relatedness",
            "WB_d1_happiness", "WB_d2_health", "WB_d3_meaning", "WB_d4_character", "WB_d5_social",
            "WB_d6_financial",
            "MAIA_noticing", "MAIA_not_distracting", "MAIA_not_worrying", "MAIA_attention_regulation",
            "MAIA_emotional_awareness", "MAIA_self_regulation", "MAIA_body_listening", "MAIA_trusting",
            "MPoD_observer", "MPoD_transcendent", "MPoD_nonreactive"]


def imaging_sample():
    h1 = json.load(open(os.path.join(RD, "H1_var-base_set-all_subjects.json")))["subjects"]
    l1 = pd.read_csv(os.path.join(RD, "LOC_L1_subjects.csv")).subject.unique().tolist()
    return sorted(set(h1) | set(l1)), set(h1), set(l1)


def all_item_cols():
    S = scale_defs()
    cols = sorted({c for v in S.values() for c in v[0]})
    return cols + ["PSS_Q1_8"]


def load_screener():
    """One row per participant (most complete), pilots removed. Returns raw items (numeric) + pre-scored."""
    d = pd.read_csv(os.path.join(REPO, "Data", "screener_clean.csv"), low_memory=False)
    n_rows = len(d)
    d["pid"] = d.participant_id.map(pid_num)
    n_noid = int(d.pid.isna().sum())
    d = d[d.pid.notna()].copy(); d["pid"] = d.pid.astype(int)
    n_pilot = int(d.pid.isin(PILOT).sum())
    d = d[~d.pid.isin(PILOT)].copy()
    ic = all_item_cols()
    for c in ic:
        d[c] = pd.to_numeric(d[c], errors="coerce")
    d["_n_ans"] = d[ic].notna().sum(1)
    n_dup_rows = int(d.pid.duplicated(keep=False).sum())
    d = d.sort_values(["pid", "_n_ans"], ascending=[True, False]).drop_duplicates("pid")
    d["subject"] = d.pid.map(pid_bids)
    flow = dict(screener_rows=n_rows, rows_without_participant_id=n_noid, pilot_rows=n_pilot,
                rows_of_participants_with_several_rows=n_dup_rows, participants=len(d))
    return d.set_index("subject"), flow


def reversed_items(d):
    """Item matrix with reverse-keyed items flipped on their administered anchors."""
    X = d[all_item_cols()].copy()
    for c in PSS_REV:
        X[c] = 8 - X[c]                     # PSS administered 1-7 (Never 1 ... Always 7)
    for i in range(1, 38):                  # MAIA administered 1-6 -> canonical 0-5
        c = f"MAIA_Q1_{i}"; X[c] = X[c] - 1
        if i in MAIA_REV:
            X[c] = 5 - X[c]
    for i in BFI_REV:                       # BFI administered 1-5
        X[f"BFI_Q1_{i}"] = 6 - X[f"BFI_Q1_{i}"]
    return X


def score_items(X):
    S = scale_defs(); out = {}
    for name, (cols, how, _) in S.items():
        M = X[cols]; ok = M.notna().sum(1) >= min_valid(name, len(cols))
        v = M.sum(1, min_count=1) if how == "sum" else M.mean(1)
        out[name] = v.where(ok)
    return pd.DataFrame(out)


def item_total_signs(X, cols):
    M = X[cols].dropna()
    r = [stats.pearsonr(M[c], M.drop(columns=c).sum(1))[0] if M[c].std() > 0 else np.nan for c in cols]
    return np.array(r)


def cronbach(M):
    M = M.dropna(); k = M.shape[1]
    if k < 2 or len(M) < 3: return np.nan
    return k / (k - 1) * (1 - M.var(ddof=1).sum() / M.sum(1).var(ddof=1))


def omega_total(M):
    from sklearn.decomposition import FactorAnalysis
    M = M.dropna()
    if M.shape[1] < 3: return np.nan
    Z = (M - M.mean()) / M.std(ddof=1)
    fa = FactorAnalysis(n_components=1, random_state=0).fit(Z.values)
    lam = fa.components_[0]; psi = fa.noise_variance_
    if lam.sum() < 0: lam = -lam
    return float(lam.sum() ** 2 / (lam.sum() ** 2 + psi.sum()))


def varimax(L, gamma=1.0, it=500, tol=1e-8):
    p, k = L.shape; R = np.eye(k); d = 0
    for _ in range(it):
        Lr = L @ R
        u, s, vh = np.linalg.svd(L.T @ (Lr ** 3 - (gamma / p) * Lr @ np.diag((Lr ** 2).sum(0))))
        R = u @ vh; d_new = s.sum()
        if d_new < d * (1 + tol): break
        d = d_new
    return L @ R, R


def pca(Z, k):
    C = np.corrcoef(Z, rowvar=False)
    ev, V = np.linalg.eigh(C); o = np.argsort(ev)[::-1]; ev, V = ev[o], V[:, o]
    L = V[:, :k] * np.sqrt(ev[:k])
    Lr, R = varimax(L)
    sg = np.sign(Lr.sum(0)); sg[sg == 0] = 1
    Lr = Lr * sg
    o = np.argsort(-(Lr ** 2).sum(0)); Lr = Lr[:, o]
    W = np.linalg.solve(C, Lr)        # regression-method score weights
    return ev, Lr, W


def parallel_analysis(n, p, rng):
    E = np.empty((N_PA, p))
    for b in range(N_PA):
        X = rng.standard_normal((n, p))
        E[b] = np.sort(np.linalg.eigvalsh(np.corrcoef(X, rowvar=False)))[::-1]
    return E.mean(0), np.percentile(E, 95, axis=0)


def congruence(A, B):
    return (A * B).sum(0) / np.sqrt((A ** 2).sum(0) * (B ** 2).sum(0))


def pooled_counts(series, min_cell=5):
    vc = series.fillna("not reported").value_counts()
    small = vc[vc < min_cell]
    vc = vc[vc >= min_cell]
    vc = vc.astype(object)
    if small.sum():
        tot = int(small.sum())
        vc["other categories (pooled cells < 5)"] = tot if tot >= min_cell else "<5"
    return vc


def structure():
    os.makedirs(QD, exist_ok=True); os.makedirs(FD, exist_ok=True)
    sample, h1, l1 = imaging_sample()
    d, flow = load_screener()
    flow["imaging_sample_(H1_or_L1)"] = len(sample)
    flow["imaging_sample_in_H1"] = len(h1); flow["imaging_sample_in_L1"] = len(l1)
    have = [s for s in sample if s in d.index]
    flow["imaging_sample_with_screener_row"] = len(have)
    flow["imaging_sample_without_screener_row"] = len(sample) - len(have)
    D = d.loc[have]
    X = reversed_items(D)
    SC = score_items(X)
    S = scale_defs()
    # ---------- recompute agreement
    rec = []
    for name, (cols, how, pre) in S.items():
        if pre is None: continue
        a = SC[name]; b = pd.to_numeric(D[pre], errors="coerce")
        both = a.notna() & b.notna()
        diff = (a[both] - b[both]).abs()
        rec.append(dict(scale=name, prescored_column=pre, n_recomputed=int(a.notna().sum()),
                        n_prescored=int(b.notna().sum()), n_both=int(both.sum()),
                        n_only_recomputed=int((a.notna() & b.isna()).sum()),
                        n_only_prescored=int((a.isna() & b.notna()).sum()),
                        n_mismatch_gt_1e6=int((diff > 1e-6).sum()), max_abs_diff=float(diff.max()) if both.any() else np.nan,
                        pearson_r=float(np.corrcoef(a[both], b[both])[0, 1]) if both.sum() > 2 else np.nan))
    # registered MAIA scores (Data/maia_scores.csv, intero2023_maia.R)
    ms = pd.read_csv(os.path.join(REPO, "Data", "maia_scores.csv")).set_index("subject")
    for k in MAIA_SUB:
        a = SC[f"MAIA_{k}"]; b = ms[k].reindex(a.index)
        both = a.notna() & b.notna(); diff = (a[both] - b[both]).abs()
        rec.append(dict(scale=f"MAIA_{k}", prescored_column=f"maia_scores.csv:{k}", n_recomputed=int(a.notna().sum()),
                        n_prescored=int(b.notna().sum()), n_both=int(both.sum()),
                        n_only_recomputed=int((a.notna() & b.isna()).sum()), n_only_prescored=int((a.isna() & b.notna()).sum()),
                        n_mismatch_gt_1e6=int((diff > 1e-6).sum()), max_abs_diff=float(diff.max()),
                        pearson_r=float(np.corrcoef(a[both], b[both])[0, 1])))
    ieat_sub = SC[[f"MAIA_{k}" for k in IEAT]].mean(1).where(SC[[f"MAIA_{k}" for k in IEAT]].notna().all(1))
    b = ms.maia_ieat_total.reindex(ieat_sub.index); both = ieat_sub.notna() & b.notna(); diff = (ieat_sub[both] - b[both]).abs()
    rec.append(dict(scale="MAIA_ieat_total (mean of 6 subscales)", prescored_column="maia_scores.csv:maia_ieat_total",
                    n_recomputed=int(ieat_sub.notna().sum()), n_prescored=int(b.notna().sum()), n_both=int(both.sum()),
                    n_only_recomputed=int((ieat_sub.notna() & b.isna()).sum()), n_only_prescored=int((ieat_sub.isna() & b.notna()).sum()),
                    n_mismatch_gt_1e6=int((diff > 1e-6).sum()), max_abs_diff=float(diff.max()),
                    pearson_r=float(np.corrcoef(ieat_sub[both], b[both])[0, 1])))
    REC = pd.DataFrame(rec)
    # reverse-keying check: corrected item-total r of each reverse-keyed item after reversal (should be > 0)
    rk = []
    for name, cols, rev in [("PSS", PSS_ITEMS, PSS_REV),
                            ("MAIA_not_distracting", items("MAIA_Q1_", MAIA_SUB["not_distracting"]), items("MAIA_Q1_", MAIA_SUB["not_distracting"])),
                            ("MAIA_not_worrying", items("MAIA_Q1_", MAIA_SUB["not_worrying"]), items("MAIA_Q1_", [11, 12, 15]))]:
        r = item_total_signs(X, cols)
        for c, v in zip(cols, r):
            rk.append(dict(scale=name, item=c, reverse_keyed=c in rev, corrected_item_total_r=v))
    for k, (a, b_) in BFI.items():
        M = X[[f"BFI_Q1_{a}", f"BFI_Q1_{b_}"]].dropna()
        rk.append(dict(scale=f"BFI_{k}", item=f"BFI_Q1_{a} (R) vs BFI_Q1_{b_}", reverse_keyed=True,
                       corrected_item_total_r=float(np.corrcoef(M.iloc[:, 0], M.iloc[:, 1])[0, 1])))
    M = X[WB["d6_financial"] + WB["d1_happiness"]].dropna()
    rk.append(dict(scale="WB_d6_financial", item="d6 (worry items, unreversed) vs d1 happiness", reverse_keyed=False,
                   corrected_item_total_r=float(stats.spearmanr(M.iloc[:, :2].mean(1), M.iloc[:, 2:].mean(1))[0])))
    RK = pd.DataFrame(rk)
    # ---------- attention checks
    att = dict(n_with_PSS_check=int(D.PSS_Q1_8.notna().sum()),
               n_failed_PSS_check_recomputed=int((D.PSS_Q1_8.notna() & (D.PSS_Q1_8 != 7)).sum()),
               n_flag_pss_attention_true=int((D.flag_pss_attention.astype(str) == "True").sum()),
               n_with_catch_q=int(D.CatchQ.notna().sum()),
               n_flag_catch_q_true=int((D.flag_catch_q.astype(str) == "True").sum()))
    pss_fail = set(D.index[(D.PSS_Q1_8.notna() & (D.PSS_Q1_8 != 7))])
    # ---------- reliability + descriptives
    rel, desc = [], []
    for name, (cols, how, pre) in S.items():
        M = X[cols]; k = len(cols); comp = M.dropna()
        row = dict(scale=name, n_items=k, n_complete=len(comp))
        if k >= 3:
            row.update(alpha=cronbach(M), omega_total=omega_total(M))
        if k == 2:
            r = float(np.corrcoef(comp.iloc[:, 0], comp.iloc[:, 1])[0, 1])
            row.update(inter_item_r=r, spearman_brown=2 * r / (1 + r))
        if k >= 3:
            R = np.corrcoef(comp.values, rowvar=False); row["mean_inter_item_r"] = float(R[np.triu_indices(k, 1)].mean())
        rel.append(row)
        v = SC[name].dropna()
        # possible range from the administered anchors (never from observed values)
        lo, hi = {"PSS": (10, 70), "GAD2": (0, 6), "PHQ2": (0, 6), "PHQ4": (0, 12), "SWLS": (3, 21)}.get(name, (None, None))
        if lo is None:
            lo, hi = {"MAIA": (0, 5), "MPoD": (1, 7), "BFI_": (1, 5), "SDT_": (1, 5), "PWB8": (1, 7),
                      "EMO_": (1, 7), "WB_d": (0, 10)}[name[:4]]
        desc.append(dict(scale=name, n=len(v), n_missing=len(D) - len(v), mean=v.mean(), sd=v.std(ddof=1),
                         median=v.median(), skew=stats.skew(v), possible_min=lo, possible_max=hi,
                         pct_at_floor=100 * (v <= lo + 1e-9).mean(), pct_at_ceiling=100 * (v >= hi - 1e-9).mean()))
    REL = pd.DataFrame(rel); DESC = pd.DataFrame(desc)
    # ---------- correlations + reduction
    Y = SC[PCA_VARS]
    cc = Y.dropna(); n, p = cc.shape
    rho = Y.corr(method="spearman")
    Z = ((cc - cc.mean()) / cc.std(ddof=1)).values
    C = np.corrcoef(Z, rowvar=False)
    # KMO and Bartlett
    Ci = np.linalg.inv(C); Pc = -Ci / np.sqrt(np.outer(np.diag(Ci), np.diag(Ci)))
    off = ~np.eye(p, dtype=bool)
    kmo = (C[off] ** 2).sum() / ((C[off] ** 2).sum() + (Pc[off] ** 2).sum())
    chi = -(n - 1 - (2 * p + 5) / 6) * np.log(np.linalg.det(C)); dfb = p * (p - 1) / 2
    rng = np.random.default_rng(SEED)
    ev_all = np.sort(np.linalg.eigvalsh(C))[::-1]
    pa_mean, pa95 = parallel_analysis(n, p, rng)
    k = 0
    while k < p and ev_all[k] > pa95[k]: k += 1
    PA = pd.DataFrame(dict(component=np.arange(1, p + 1), eigenvalue=ev_all, pa_mean=pa_mean, pa_95th=pa95,
                           retained=np.arange(p) < k, pct_variance=100 * ev_all / p))
    ev, L, W = pca(Z, k)
    names = name_components(L)
    LD = pd.DataFrame(L, index=PCA_VARS, columns=names)
    LD["communality"] = (L ** 2).sum(1)
    LD["primary_component"] = [names[i] for i in np.abs(L).argmax(1)]
    # ML-FA check (same k, varimax)
    from sklearn.decomposition import FactorAnalysis
    fa = FactorAnalysis(n_components=k, rotation="varimax", random_state=0).fit(Z)
    Lf = fa.components_.T
    # match FA factors to PCA components by absolute congruence
    cong = np.array([[abs(congruence(L[:, [i]], Lf[:, [j]])[0]) for j in range(k)] for i in range(k)])
    from scipy.optimize import linear_sum_assignment
    ri, ci = linear_sum_assignment(-cong)
    tucker = [float(congruence(L[:, [i]], Lf[:, [j]] * np.sign(congruence(L[:, [i]], Lf[:, [j]])[0]))[0]) for i, j in zip(ri, ci)]
    # component scores for all participants with complete scale data (regression method, standardised on the
    # complete-case sample)
    Zall = (Y - cc.mean()) / cc.std(ddof=1)
    scores = pd.DataFrame(Zall.values @ W, index=Y.index, columns=names).where(Y.notna().all(1))
    # ---------- demographics (pooled small cells)
    age = pd.to_numeric(D.Q1, errors="coerce")
    g = pd.Series("not reported", index=D.index)
    g[D.get("Q2_1_dup1").notna()] = "man"; g[D.get("Q2_2_dup1").notna()] = "woman"
    nmulti = D[[f"Q2_{i}_dup1" for i in range(1, 7)]].notna().sum(1)
    g[(nmulti > 1) | D.Q2_3_dup1.notna() | D.Q2_4_dup1.notna() | D.Q2_5_dup1.notna()] = "other"
    demo = [dict(variable="age (years)", level="mean (SD)", value=f"{age.mean():.1f} ({age.std(ddof=1):.1f})", n=int(age.notna().sum()))]
    for lev, c in pooled_counts(g).items():
        demo.append(dict(variable="gender", level=lev, value=c, n=len(D)))
    ses = pd.to_numeric(D.Q11_1, errors="coerce")
    demo.append(dict(variable="SES ladder (1-10)", level="mean (SD)", value=f"{ses.mean():.2f} ({ses.std(ddof=1):.2f})", n=int(ses.notna().sum())))
    for var, col in [("tried meditation", "Q3_dup1"), ("meditation duration", "Q5_dup1"), ("meditation minutes per day", "Q6")]:
        for lev, c in pooled_counts(D[col]).items():
            demo.append(dict(variable=var, level=lev, value=c, n=len(D)))
    DEMO = pd.DataFrame(demo)
    # ---------- postscan rating (structure only)
    ps = load_postscan()
    psd = dict(n_postscan_participants=int(ps.index.isin(have).sum()),
               n_task_ability_rated=int(ps.task_ability.reindex(have).notna().sum()),
               task_ability_mean=float(ps.task_ability.reindex(have).mean()),
               task_ability_sd=float(ps.task_ability.reindex(have).std(ddof=1)),
               task_ability_n_levels_used=int(ps.task_ability.reindex(have).nunique()))
    # ---------- write group-level tables
    SUM = pd.DataFrame([dict(item=k_, value=v_) for k_, v_ in {**flow, **att, **psd,
        "pca_n_complete_cases": n, "pca_n_variables": p, "kmo": kmo, "bartlett_chi2": chi, "bartlett_df": dfb,
        "bartlett_p": stats.chi2.sf(chi, dfb), "n_components_parallel_analysis": k,
        "pct_variance_retained": 100 * ev_all[:k].sum() / p,
        "ml_fa_tucker_congruence": ";".join(f"{names[i]}={t:.3f}" for i, t in zip(ri, tucker)),
        "pss_check_failures_in_pca_complete_cases": len(pss_fail & set(cc.index))}.items()])
    SUM.to_csv(os.path.join(RD, f"{TAG}_structure_summary.csv"), index=False)
    REC.to_csv(os.path.join(RD, f"{TAG}_recompute.csv"), index=False)
    RK.to_csv(os.path.join(RD, f"{TAG}_reverse_keying.csv"), index=False)
    REL.to_csv(os.path.join(RD, f"{TAG}_reliability.csv"), index=False)
    DESC.to_csv(os.path.join(RD, f"{TAG}_descriptives.csv"), index=False)
    rho.to_csv(os.path.join(RD, f"{TAG}_scale_correlations.csv"))
    PA.to_csv(os.path.join(RD, f"{TAG}_parallel_analysis.csv"), index=False)
    LD.to_csv(os.path.join(RD, f"{TAG}_loadings.csv"))
    DEMO.to_csv(os.path.join(RD, f"{TAG}_demographics.csv"), index=False)
    # ---------- per participant (outside the repo)
    per = SC.join(scores).join(pd.DataFrame(dict(age=age, gender=g, ses=ses)))
    per["pss_check_failed"] = per.index.isin(pss_fail)
    per["in_H1"] = per.index.isin(h1); per["in_L1"] = per.index.isin(l1)
    per = per.join(ps[["task_ability"]], how="left")
    per.to_csv(os.path.join(QD, "E19_participant_scores.csv"))
    json.dump(dict(pca_vars=PCA_VARS, component_names=names, k=k,
                   means=cc.mean().to_dict(), sds=cc.std(ddof=1).to_dict(), weights=W.tolist()),
              open(os.path.join(QD, "E19_pca_model.json"), "w"), indent=1)
    heatmap(Y, LD, names)
    print(SUM.to_string()); print(REC.to_string()); print(REL.round(3).to_string()); print(DESC.round(2).to_string())
    print(PA.head(8).round(3).to_string()); print(LD.round(2).to_string()); print(DEMO.to_string()); print(RK.round(3).to_string())


def name_components(L):
    """Name each component by its marker variables (largest |loading|) -- descriptive labels set after the
    loadings are computed, from the loadings alone."""
    # Rule (fixed after the first structure run, which used no outcome value): the component on which the
    # life-satisfaction / flourishing markers load most is 'wellbeing'; the one on which the MAIA
    # body-awareness markers load most is 'body_awareness'; the remaining one, carried by MAIA Not-Worrying,
    # the MPoD decentering scales and (negatively) BFI neuroticism and PSS, is 'equanimity'.
    out = [None] * L.shape[1]
    ix = {v: i for i, v in enumerate(PCA_VARS)}
    wb = np.abs(L[[ix[v] for v in ("SWLS", "PWB8", "WB_d1_happiness")]]).sum(0)
    ba = np.abs(L[[ix[v] for v in ("MAIA_noticing", "MAIA_emotional_awareness", "MAIA_body_listening")]]).sum(0)
    out[int(np.argmax(wb))] = "wellbeing"
    j = int(np.argmax(np.where([o is None for o in out], ba, -1))); out[j] = "body_awareness"
    for j in range(len(out)):
        if out[j] is None:
            out[j] = "equanimity" if L.shape[1] == 3 else f"PC{j + 1}"
    return out


def load_postscan():
    p = pd.read_csv(os.path.join(REPO, "Data", "postscan_clean.csv"))
    col = [c for c in p.columns if c.startswith("5. On a scale of 1-7")][0]
    p["pid"] = p.participant_id.map(pid_num)
    p = p[p.pid.notna()].copy(); p["pid"] = p.pid.astype(int)
    p = p[~p.pid.isin(PILOT)]
    p["task_ability"] = pd.to_numeric(p[col], errors="coerce")
    p = p.sort_values(["pid", "task_ability"], na_position="last").drop_duplicates("pid")
    p["subject"] = p.pid.map(pid_bids)
    return p.set_index("subject")[["task_ability"]]


def heatmap(Y, LD, names):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
    order = []
    for nm in names:
        sub = LD[LD.primary_component == nm].sort_values(nm, ascending=False)
        order += sub.index.tolist()
    R = Y[order].corr(method="spearman").values
    cmap = LinearSegmentedColormap.from_list("bgo", ["#2a78d6", "#d9d8d4", "#eb6834"])
    ink, ink2, surf = "#0b0b0b", "#52514e", "#fcfcfb"
    fig, ax = plt.subplots(figsize=(10.5, 9.2), facecolor=surf)
    ax.set_facecolor(surf)
    im = ax.imshow(R, cmap=cmap, vmin=-1, vmax=1)
    lab = [o.replace("MAIA_", "MAIA ").replace("MPoD_", "MPoD ").replace("BFI_", "BFI ").replace("SDT_", "SDT ")
           .replace("WB_", "WB ").replace("_", " ") for o in order]
    ax.set_xticks(range(len(order))); ax.set_xticklabels(lab, rotation=90, fontsize=8, color=ink2)
    ax.set_yticks(range(len(order))); ax.set_yticklabels(lab, fontsize=8, color=ink2)
    pos = 0
    for nm in names:
        m = int((LD.primary_component == nm).sum())
        ax.add_patch(plt.Rectangle((pos - .5, pos - .5), m, m, fill=False, ec=ink, lw=1.2))
        ax.text(pos + m - .4, pos - .7, nm.replace("_", " "), fontsize=8.5, color=ink, ha="right", va="bottom")
        pos += m
    for s in ax.spines.values(): s.set_visible(False)
    ax.tick_params(length=0)
    cb = fig.colorbar(im, ax=ax, fraction=.035, pad=.02); cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=8, colors=ink2, length=0); cb.set_label("Spearman ρ", color=ink2, fontsize=9)
    n = int(Y.dropna().shape[0])
    ax.set_title(f"E19: questionnaire scale correlations, ordered by varimax PCA component (N {n} complete cases)",
                 fontsize=10, color=ink, loc="left", pad=22)
    fig.tight_layout()
    fig.savefig(os.path.join(FD, "EXPLORATORY_E19_scale_correlations.png"), dpi=170, facecolor=surf)


# ====================================================================== PHASE 2
# Outcomes: existing per-participant values only (no new fit). Mask means of existing first-level effect maps.
GLM = os.path.join(DERIV, "intero2023_glm")
N_PERM, N_BOOT, N_PERM_SEC = 10000, 10000, 5000
H1_MASKS = ["caren_PIns", "caren_COper", "caren_SM"]
PRIMARY_OUT = {
    # family A: localizer differences (registered localizer masks)
    "A1_loc_C1_salience": "A: localizer Intero - Extero (C1), mean of the three L1 masks (CAREN AInsL, AInsR, dACC)",
    "A2_loc_C5_somatomotor": "A: localizer Match - Intero (C5), mean of the three L2 masks (CAREN PIns, COper, SM)",
    # family B: classifier fit
    "B1_loc_svm_margin": "B: localizer LOSO SVM (SAL u SMN, pattern, Intero vs Extero): mean decision Intero - mean decision Extero, held-out participant",
    "B2_breath_svm_paced_free": "B: same localizer classifier applied to breathing-run epochs: paced - free score (z units), within run, mean over runs",
    # family C: breath change detection (breathing runs)
    "C1_p_correct_dir": "C: direction accuracy (paced change epochs with a direction report)",
    "C2_p_say_change": "C: p(report a change), paced epochs",
    "C3_type2_auc": "C: metacognitive type-2 AUC (confidence for correct vs incorrect)",
    "C4_H1_paced_free_somatomotor": "C: H1 paced - free (Model A C1, FFX over runs), mean of the three H1 masks (CAREN PIns, COper, SM)",
}
SECONDARY_OUT = {  # descriptive, overlap with earlier analyses
    "S_conf": "mean paced confidence (E9 related MAIA to it)",
    "S_arousal": "mean arousal rating (E16)",
    "S_H6_sphere": "H1 paced - free in the IEAT ACC sphere (the H6 region; H6, E9, E18 already related MAIA to it)",
}


def mask_means(subs, masks, fname):
    import nibabel as nib
    M = {m: nib.load(os.path.join(REPO, "ROIs", f"{m}.nii")).get_fdata() > 0 for m in masks}
    out = {}
    for s in subs:
        d = nib.load(fname(s)).get_fdata(dtype=np.float32)
        out[s] = {m: float(d[M[m]].mean()) for m in masks}
    return pd.DataFrame(out).T


def outcome_table():
    h1 = json.load(open(os.path.join(RD, "H1_var-base_set-all_subjects.json")))["subjects"]
    O = pd.DataFrame(index=sorted(set(h1) | set(pd.read_csv(os.path.join(RD, "LOC_L1_subjects.csv")).subject)))
    l1 = pd.read_csv(os.path.join(RD, "LOC_L1_subjects.csv")).pivot(index="subject", columns="roi", values="mask_mean")
    O["A1_loc_C1_salience"] = l1[["caren_AInsL", "caren_AInsR", "caren_dACC"]].mean(1)
    l2 = pd.read_csv(os.path.join(RD, "LOC_L2_subjects.csv")).pivot(index="subject", columns="roi", values="mask_mean")
    O["A2_loc_C5_somatomotor"] = l2[H1_MASKS].mean(1)
    D = pd.read_csv(os.path.join(GLM, "loc_c3", "svmtransfer", "localizer_loso_decisions.csv"))
    D = D[(D["mask"] == "union") & (D.features == "pattern") & (D.axis == "ie")]
    m = D.groupby(["subject", "condition"]).decision.mean().unstack()
    O["B1_loc_svm_margin"] = m["intero"] - m["extero"]
    E = pd.read_csv(os.path.join(RD, "EXPLORATORY_LOC_svmtransfer_epochs.csv"))
    e = E.groupby(["subject", "run", "epoch_type"]).s_ie_pattern_z.mean().unstack()
    O["B2_breath_svm_paced_free"] = (e.paced - e.free).groupby("subject").mean()
    B = pd.read_csv(os.path.join(REPO, "Data", "behaviour_subject.csv")).set_index("subject").reindex(h1)
    O["C1_p_correct_dir"] = B.p_correct_dir
    O["C2_p_say_change"] = B.p_say_change
    O["C3_type2_auc"] = B.type2_auc
    O["S_conf"] = B.conf
    O["S_arousal"] = B.arousal
    fl = lambda s: os.path.join(GLM, "firstlevel", s, f"{s}_var-base_con-C1_effect.nii.gz")
    mm = mask_means(h1, H1_MASKS + ["ieat_ACCsphere"], fl)
    # reproduction check against the registered H1 table (group mean of each mask)
    reg = pd.read_csv(os.path.join(RD, "H1_var-base_set-all_roi.csv"))
    reg = reg[reg.test == "predicted"].set_index("roi").roi_mean
    for r in H1_MASKS:
        assert abs(mm[r].mean() - reg[r]) < 1e-4, (r, mm[r].mean(), reg[r])
    O["C4_H1_paced_free_somatomotor"] = mm[H1_MASKS].mean(1)
    O["S_H6_sphere"] = mm["ieat_ACCsphere"]
    return O


def spearman_perm(x, y, n_perm, rng):
    rx, ry = stats.rankdata(x), stats.rankdata(y)
    r = np.corrcoef(rx, ry)[0, 1]
    P = np.array([rng.permutation(ry) for _ in range(n_perm)])
    rp = ((P - P.mean(1, keepdims=True)) @ (rx - rx.mean())) / (np.sqrt(((P - P.mean(1, keepdims=True)) ** 2).sum(1)) * np.sqrt(((rx - rx.mean()) ** 2).sum()))
    return float(r), float((1 + (np.abs(rp) >= abs(r) - 1e-12).sum()) / (1 + n_perm))


def boot_ci(x, y, n_boot, rng):
    n = len(x); idx = rng.integers(0, n, (n_boot, n)); out = np.empty(n_boot)
    for b in range(n_boot):
        out[b] = stats.spearmanr(x[idx[b]], y[idx[b]])[0]
    return np.nanpercentile(out, [2.5, 97.5])


def jzs_corr_bf10(r, n, s=1.0):
    """As Scripts/intero2023_explore_maia_conf.py (Wetzels & Wagenmakers 2012, eq. 13)."""
    a = s ** 2 * n / 2
    f = lambda gg: np.exp(0.5 * np.log(a) - special.gammaln(0.5) - 1.5 * np.log(gg) - a / gg
                          + (n - 2) / 2 * np.log1p(gg) - (n - 1) / 2 * np.log1p((1 - r ** 2) * gg))
    return float(integrate.quad(f, 0, np.inf, limit=200)[0])


def bh(p):
    p = np.asarray(p, float); m = len(p); o = np.argsort(p); q = np.empty(m)
    q[o] = np.minimum.accumulate((p[o] * m / np.arange(1, m + 1))[::-1])[::-1]
    return np.minimum(q, 1)


def partial_spearman_perm(x, y, Z, n_perm, rng):
    rx, ry = stats.rankdata(x), stats.rankdata(y)
    Zc = np.column_stack([np.ones(len(x)), Z])
    res = lambda v: v - Zc @ np.linalg.lstsq(Zc, v, rcond=None)[0]
    ex, ey = res(rx), res(ry)
    r = np.corrcoef(ex, ey)[0, 1]
    rp = np.array([np.corrcoef(rng.permutation(ex), ey)[0, 1] for _ in range(n_perm)])
    return float(r), float((1 + (np.abs(rp) >= abs(r) - 1e-12).sum()) / (1 + n_perm))


def grid(P, O, preds, outs, n_perm, seed, boot=True, bf=True, cov=None):
    rng = np.random.default_rng(seed); rows = []
    for a in preds:
        for b in outs:
            d = P[[a]].join(O[[b]], how="inner")
            if cov is not None:
                d = d.join(cov, how="inner")
            d = d.dropna()
            x, y = d[a].values.astype(float), d[b].values.astype(float)
            row = dict(predictor=a, outcome=b, n=len(d))
            if cov is not None:
                row["partial_rho"], row["p_perm"] = partial_spearman_perm(x, y, d[cov.columns].values.astype(float), n_perm, rng)
            else:
                row["rho"], row["p_perm"] = spearman_perm(x, y, n_perm, rng)
            if boot:
                row["ci95_lo"], row["ci95_hi"] = boot_ci(x, y, N_BOOT, rng)
            if bf:
                r = float(np.corrcoef(x, y)[0, 1]); row["pearson_r"] = r; row["bf10_jzs_s1"] = jzs_corr_bf10(r, len(d))
            rows.append(row)
    G = pd.DataFrame(rows); G["q_bh"] = bh(G.p_perm.values)
    return G


def outcomes():
    os.makedirs(QD, exist_ok=True)
    per = pd.read_csv(os.path.join(QD, "E19_participant_scores.csv"), index_col=0)
    model = json.load(open(os.path.join(QD, "E19_pca_model.json")))
    comps = model["component_names"]
    O = outcome_table()
    O.to_csv(os.path.join(QD, "E19_outcomes.csv"))
    prim = list(PRIMARY_OUT)
    # primary grid
    G = grid(per, O, comps, prim, N_PERM, SEED)
    G["family"] = G.outcome.str[0]
    G["lead"] = (G.q_bh < .05) & ((G.ci95_lo > 0) | (G.ci95_hi < 0))
    G.to_csv(os.path.join(RD, f"{TAG}_primary.csv"), index=False)
    # sensitivities of the primary grid
    cov = pd.DataFrame(dict(age=per.age, woman=(per.gender == "woman").astype(float)), index=per.index)
    Gc = grid(per, O, comps, prim, N_PERM, SEED + 1, boot=False, bf=False, cov=cov)
    keep = per.index[~per.pss_check_failed.astype(bool)]
    Ga = grid(per.loc[keep], O, comps, prim, N_PERM, SEED + 2, boot=False, bf=False)
    S = G[["predictor", "outcome", "n", "rho", "p_perm", "q_bh"]].merge(
        Gc.rename(columns=dict(n="n_cov", p_perm="p_perm_cov", q_bh="q_bh_cov")), on=["predictor", "outcome"]).merge(
        Ga.rename(columns=dict(n="n_attn", rho="rho_attn", p_perm="p_perm_attn", q_bh="q_bh_attn")), on=["predictor", "outcome"])
    S.to_csv(os.path.join(RD, f"{TAG}_primary_sensitivity.csv"), index=False)
    # secondary: every scale x primary outcomes (BH within), descriptive
    scales = [c for c in PCA_VARS] + ["PHQ4", "MPoD_total", "MAIA_ieat_items", "EMO_pos", "EMO_neg"]
    G2 = grid(per, O, scales, prim, N_PERM_SEC, SEED + 3, boot=False, bf=False)
    G2.to_csv(os.path.join(RD, f"{TAG}_secondary_scales.csv"), index=False)
    # secondary: postscan task-ability rating x outcomes and x components (BH within)
    G3a = grid(per, O, ["task_ability"], prim + list(SECONDARY_OUT), N_PERM_SEC, SEED + 4, boot=True, bf=False)
    G3b = grid(per, per[comps], ["task_ability"], comps, N_PERM_SEC, SEED + 5, boot=True, bf=False)
    G3 = pd.concat([G3a, G3b]); G3["q_bh"] = bh(G3.p_perm.values)
    G3.to_csv(os.path.join(RD, f"{TAG}_secondary_task_ability.csv"), index=False)
    # descriptive: components x secondary outcomes (overlap with earlier analyses; no FDR claim)
    G4 = grid(per, O, comps, list(SECONDARY_OUT), N_PERM_SEC, SEED + 6, boot=True, bf=True)
    G4.to_csv(os.path.join(RD, f"{TAG}_secondary_outcomes.csv"), index=False)
    pd.set_option("display.width", 250)
    print(G.round(4).to_string()); print(S.round(4).to_string())
    print(G2[G2.q_bh < .10].round(4).to_string()); print(G2.sort_values("p_perm").head(10).round(4).to_string())
    print(G3.round(4).to_string()); print(G4.round(4).to_string())


def counts():
    """Label-free: N per primary outcome among participants with component scores (no outcome value used
    beyond its presence)."""
    per = pd.read_csv(os.path.join(QD, "E19_participant_scores.csv"), index_col=0)
    comps = json.load(open(os.path.join(QD, "E19_pca_model.json")))["component_names"]
    have = per.index[per[comps].notna().all(1)]
    h1 = json.load(open(os.path.join(RD, "H1_var-base_set-all_subjects.json")))["subjects"]
    l1 = set(pd.read_csv(os.path.join(RD, "LOC_L1_subjects.csv")).subject)
    dec = set(pd.read_csv(os.path.join(GLM, "loc_c3", "svmtransfer", "localizer_loso_decisions.csv")).subject)
    ep = set(pd.read_csv(os.path.join(RD, "EXPLORATORY_LOC_svmtransfer_epochs.csv")).subject)
    B = pd.read_csv(os.path.join(REPO, "Data", "behaviour_subject.csv")).set_index("subject").reindex(h1)
    print("component scores", len(have))
    print("A (L1/L2)", len(set(have) & l1), "B1", len(set(have) & dec), "B2", len(set(have) & ep))
    for c in ["p_correct_dir", "p_say_change", "type2_auc"]:
        print(c, int(B[c].notna().reindex(have).fillna(False).sum()))
    print("C4 H1", len(set(have) & set(h1)), "task ability", int(per.loc[have, "task_ability"].notna().sum()))


if __name__ == "__main__":
    {"structure": structure, "outcomes": outcomes, "counts": counts}[sys.argv[1]]()
