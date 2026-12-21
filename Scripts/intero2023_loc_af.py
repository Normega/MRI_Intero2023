#!/usr/bin/env python
"""
intero2023_loc_af.py -- EXPLORATORY LOC-AF / E32 (Preregistration/localizer_deviations.md and deviations.md,
2026-12-21): is breath focus decodable at equal breathing, does it transfer, and does it steepen reports?

  python Scripts/intero2023_loc_af.py betas    # 4 mm LSA block betas, CAREN SAL u SMN (T4 voxels), 48 participants
  python Scripts/intero2023_loc_af.py step0    # label-free counts; pipeline dry run on shuffled labels (result discarded)
  python Scripts/intero2023_loc_af.py step1    # localizer gate
  python Scripts/intero2023_loc_af.py step2    # transfer control and epoch scores (only if the gate passed)
  python Scripts/intero2023_loc_af.py dims     # reliability gate for tracking, confidence and report sensitivity

Everything is done in block space: the adjustment is a linear map A on blocks (rows), so the adjusted, voxel-centred
kernel is A K A' and pattern scaling divides by its diagonal. Intermediates: $OUT/loc_af (outside the repo).
"""
import os, sys, json, warnings
import numpy as np, pandas as pd, nibabel as nib
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import intero2023_loc_common as L
import intero2023_loc_block_physio as BP
import intero2023_loc_t4 as T4
g = L.g
warnings.simplefilter("ignore")
RD = os.path.join(g.REPO, "Analysis", "results"); PFX = os.path.join(RD, "EXPLORATORY_LOC_AF_")
OD = os.path.join(g.OUT, "loc_af"); BD = os.path.join(OD, "betas")
SEED, NP, NB = 20261222, 5000, 10000
COV = ["c_logdepth", "c_lograte", "c_fd"]
AXES = {"breath vs Extero": (("intero", "match"), ("extero",)), "Intero vs Extero": (("intero",), ("extero",)),
        "Match vs Intero": (("match",), ("intero",))}


# ------------------------------------------------------------------ block betas
def beta_one(sub, run, n):
    from nilearn.maskers import NiftiMasker
    from nilearn.glm.first_level.first_level import mean_scaling
    from intero2023_firstlevel import fit
    f = os.path.join(BD, f"{sub}_run-{int(run)}.npz")
    if os.path.exists(f):
        return
    img, _ = T4.union_mask()
    y = NiftiMasker(mask_img=img, smoothing_fwhm=4, standardize=False).fit().transform(g.bold_path(sub, L.entity(run)))
    assert y.shape[0] == n
    y, _ = mean_scaling(y, axis=0)
    ev, key = BP.lsa_events(sub, run, n)
    dm = L.design(ev, L.read_confounds(sub, run, n, ()), n, L.HP_PRIMARY)
    out, _ = fit(y, dm, {c: {c: 1.0} for c in dm.columns if c.startswith("blk")})
    fd = pd.read_csv(L.sheet_path(sub, run), sep="\t").framewise_displacement.values.astype(float)[:n]
    raw = pd.read_csv(L.events_path(sub, run), sep="\t").dropna(subset=["block_index"])
    raw = raw[raw.trial_type.isin(BP.BLOCK_CONDS)].set_index("block_index"); vt = g.TR * (np.arange(n) + .5)
    bf = [np.nanmean(fd[(vt >= raw.onset[b]) & (vt < raw.onset[b] + raw.duration[b])]) for b in key.block_index]
    np.savez(f, beta=np.stack([out["blk%02d" % int(b)][0] for b in key.block_index]).astype(np.float32),
             block_index=key.block_index.values.astype(int), condition=key.condition.values.astype(str), fd=np.array(bf))


def betas():
    from joblib import Parallel, delayed
    os.makedirs(BD, exist_ok=True)
    s, _, _ = L.participant_sets(); r = L.run_list(); r = r[r.subject.isin(s["intero"])]
    Parallel(n_jobs=8)(delayed(beta_one)(x.subject, x.run, int(x.n_vol)) for x in r.itertuples())
    print("participants", r.subject.nunique(), "runs", len(r), "files", len(os.listdir(BD)))


def blocks():
    """Belt (LOC-G) and pulse-unit (LOC-Q) blocks with depth and rate; betas; run-centred block FD."""
    c = ["subject", "run", "block_index", "condition", "c_logdepth", "c_lograte"]
    X = pd.concat([pd.read_csv(os.path.join(BP.OD, "block_model_table.csv"))[c].assign(source="belt"),
                   pd.read_csv(os.path.join(g.OUT, "loc_c3", "locq", "s1_pmu_physio.csv"))[c].assign(source="pmu")], ignore_index=True)
    Y, fd = [], []
    for (s, r), d in X.groupby(["subject", "run"], sort=False):
        z = np.load(os.path.join(BD, f"{s}_run-{int(r)}.npz"), allow_pickle=True); pos = {int(b): i for i, b in enumerate(z["block_index"])}
        for i, b in zip(d.index, d.itertuples()):
            k = pos[int(b.block_index)]; assert z["condition"][k] == b.condition
            Y.append((i, z["beta"][k])); fd.append((i, z["fd"][k]))
    Y = np.stack([v for _, v in sorted(Y, key=lambda t: t[0])]).astype(float); fd = pd.Series(dict(fd)).sort_index()
    X["run_id"] = X.subject + "_" + X.run.astype(str)
    X["c_fd"] = fd - fd.groupby(X.run_id).transform("mean")
    return X, Y


# ------------------------------------------------------------------ block-space pipeline
class Pipe:
    def __init__(self, X, Y, axis, cov=COV):
        pos, neg = AXES[axis]; k = X.condition.isin(pos + neg).values
        self.X = X[k].reset_index(drop=True); Yc = Y[k] - Y[k].mean(1, keepdims=True); self.Yc = Yc
        self.K = Yc @ Yc.T; self.y = np.where(self.X.condition.isin(pos), 1, -1)
        self.C = self.X[cov].values.astype(float); self.run = pd.factorize(self.X.run_id)[0]
        self.sub = pd.factorize(self.X.subject)[0]; self.S = self.X.subject.values
        n = len(self.run); D = np.zeros((n, self.run.max() + 1)); D[np.arange(n), self.run] = 1
        self.D = D / np.sqrt(D.sum(0)); self.folds = [np.flatnonzero(self.sub == s) for s in range(self.sub.max() + 1)]

    def slopes(self, tr, y):
        """Row vector map M (cov x blocks): slope = M @ Y, from Y ~ run + condition + covariates on training blocks."""
        dm = lambda v: v - self.D[tr] @ (self.D[tr].T @ v)       # training folds hold whole runs
        c = dm((y[tr] > 0).astype(float)[:, None]); Z = dm(self.C[tr])
        Zr = Z - c @ (c.T @ Z) / (c.T @ c)
        M = np.zeros((self.C.shape[1], len(y))); M[:, tr] = np.linalg.solve(Zr.T @ Zr, Zr.T)
        return M

    def svm(self, K, y, tr, te):
        from sklearn.svm import SVC
        d = np.sqrt(np.diag(K)); K = K / np.outer(d, d) * self.Yc.shape[1]
        return SVC(kernel="precomputed", C=1.0, class_weight="balanced").fit(K[np.ix_(tr, tr)], y[tr]).decision_function(K[np.ix_(te, tr)])

    def brain(self, y, adjust):
        out = np.empty(len(y)); n = np.arange(len(y))
        for te in self.folds:
            tr = np.setdiff1d(n, te); K = self.K
            if adjust:
                A = np.eye(len(y)) - self.C @ self.slopes(tr, y); K = A @ K @ A.T
            out[te] = self.svm(K, y, tr, te)
        return out

    def breath(self, y):
        from sklearn.linear_model import LogisticRegression
        out = np.empty(len(y)); n = np.arange(len(y))
        for te in self.folds:
            tr = np.setdiff1d(n, te); sd = self.C[tr].std(0)
            out[te] = LogisticRegression(C=1.0, class_weight="balanced").fit(self.C[tr] / sd, y[tr]).decision_function(self.C[te] / sd)
        return out

    def shuffle(self, rng):
        y = self.y.copy()
        for r in range(self.run.max() + 1):
            i = np.flatnonzero(self.run == r); y[i] = y[rng.permutation(i)]
        return y


def bacc(d, y):
    ok = (d > 0) == (y > 0); return .5 * (ok[y > 0].mean() + ok[y < 0].mean())


def boot(P, D, nb=NB):
    """Participant bootstrap of pooled balanced accuracy for several decision vectors, same draws."""
    rng = np.random.default_rng(SEED); m = len(P.folds); W = np.array([np.bincount(rng.integers(0, m, m), minlength=m) for _ in range(nb)], float)
    T = {s: np.array([(P.y[f] == s).sum() for f in P.folds]) for s in (1, -1)}
    return {k: .5 * sum(W @ np.array([((d[f] > 0) == (P.y[f] > 0))[P.y[f] == s].sum() for f in P.folds]) / (W @ T[s]) for s in (1, -1)) for k, d in D.items()}


def null_one(P, seed):
    from threadpoolctl import threadpool_limits
    with threadpool_limits(1):
        y = P.shuffle(np.random.default_rng([SEED, seed])); return bacc(P.breath(y), y), bacc(P.brain(y, False), y), bacc(P.brain(y, True), y)


def step0():
    X, Y = blocks()
    print("blocks", len(X), "participants", X.subject.nunique(), "runs", X.run_id.nunique(), X.condition.value_counts().to_dict(), "voxels", Y.shape[1])
    print("missing", int(X[COV].isna().sum().sum()), "non-finite betas", int((~np.isfinite(Y)).sum()))
    P = Pipe(X, Y, "breath vs Extero"); y = P.shuffle(np.random.default_rng(1))
    # block-space algebra vs explicit voxel computation, one fold, shuffled labels
    te = P.folds[0]; tr = np.setdiff1d(np.arange(len(y)), te); M = P.slopes(tr, y); Ya = P.Yc - P.C @ (M @ P.Yc)
    A = np.eye(len(y)) - P.C @ M; print("kernel algebra max rel. error", float(np.abs(A @ P.K @ A.T - Ya @ Ya.T).max() / np.abs(P.K).max()))
    P.breath(y); P.brain(y, True); print("dry run on shuffled labels completed (accuracy not viewed)")
    Z = np.column_stack([P.C, P.y]); Z = Z - pd.DataFrame(Z).groupby(P.run).transform("mean").values
    R = np.linalg.inv(np.corrcoef(Z.T)); print("VIF (depth, rate, FD, condition), within run:", np.diag(R).round(2))


def step1():
    from joblib import Parallel, delayed
    X, Y = blocks(); rows = []; gate = None
    for ax in AXES:
        P = Pipe(X, Y, ax); D = {"breathing only": P.breath(P.y), "brain, unadjusted": P.brain(P.y, False), "brain, equal breathing": P.brain(P.y, True)}
        B = boot(P, D); N = np.array(Parallel(n_jobs=20)(delayed(null_one)(P, k) for k in range(NP if ax == "breath vs Extero" else 1000)))
        q = lambda v: np.percentile(v, [2.5, 97.5])
        for j, (k, d) in enumerate(D.items()):
            a = bacc(d, P.y); lo, hi = q(B[k])
            rows.append(dict(axis=ax, classifier=k, n_participants=len(P.folds), n_blocks=len(P.y), balanced_accuracy=a, ci_lo=lo, ci_hi=hi,
                             null_mean=N[:, j].mean(), p_perm=(1 + (N[:, j] >= a - 1e-12).sum()) / (len(N) + 1), n_perm=len(N)))
        for k in ("brain, unadjusted", "brain, equal breathing"):
            lo, hi = q(B[k] - B["breathing only"])
            rows.append(dict(axis=ax, classifier=f"{k} minus breathing only", n_participants=len(P.folds), n_blocks=len(P.y),
                             balanced_accuracy=bacc(D[k], P.y) - bacc(D["breathing only"], P.y), ci_lo=lo, ci_hi=hi))
        if ax == "breath vs Extero":
            a, b = rows[2], rows[4]; gate = bool(a["ci_lo"] > .55 and b["ci_lo"] > 0)
            for c in ("intero", "match", "extero"):       # descriptive: which condition is classified correctly
                k = (P.X.condition == c).values
                for nm, d in D.items():
                    rows.append(dict(axis=ax, classifier=f"{nm}: % correct, {c}", n_blocks=int(k.sum()), balanced_accuracy=((d > 0) == (P.y > 0))[k].mean()))
    R = pd.DataFrame(rows); R["gate_passed"] = gate; R.to_csv(PFX + "gate.csv", index=False)
    json.dump(dict(gate=gate), open(os.path.join(OD, "gate.json"), "w"))
    with pd.option_context("display.width", 220): print(R.round(4).to_string(index=False))
    print("GATE", "PASSED" if gate else "FAILED")


# ------------------------------------------------------------------ transfer
def step2():
    assert json.load(open(os.path.join(OD, "gate.json")))["gate"], "gate failed: step 2 is not run"
    X, Y = blocks(); E = pd.read_csv(os.path.join(g.OUT, "e23", "epoch_model_table.csv"))[["subject", "bids_entity", "epoch_index", "trial_type", "c_logdepth", "c_lograte"]]
    ent = []; subs = sorted(f[:-8] for f in os.listdir(T4.OD) if f.endswith("_lss.npz"))
    from sklearn.svm import SVC
    from sklearn.linear_model import LogisticRegression
    pat = lambda v: (v - v.mean(1, keepdims=True)) / v.std(1, keepdims=True)
    for s in subs:
        e = pd.read_csv(os.path.join(T4.OD, f"{s}_lss_epochs.csv")); B = np.load(os.path.join(T4.OD, f"{s}_lss.npz"))["beta"].astype(float)
        e["trial_type"] = np.where(e.condition == "free", "free_breathing", "paced_breathing"); e = e.rename(columns={"entity": "bids_entity"})
        e = e.merge(E, on=["subject", "bids_entity", "epoch_index", "trial_type"], how="left", validate="1:1")
        fd = []
        for b, x in e.groupby("bids_entity", sort=False):
            f = pd.read_csv(g.sheet_path(s, b), sep="\t").framewise_displacement.values.astype(float); vt = g.TR * (np.arange(len(f)) + .5)
            v = pd.Series([np.nanmean(f[(vt >= o) & (vt < o + d)]) for o, d in zip(x.onset, x.duration)], index=x.index); fd.append(v - v.mean())
        e["c_fd"] = pd.concat(fd); C = e[COV].values.astype(float); ok = np.isfinite(C).all(1)
        for ax, tag in (("breath vs Extero", "s"), ("Intero vs Extero", "sIE"), ("Match vs Intero", "sMI")):
            P = Pipe(X, Y, ax); tr = np.flatnonzero(P.S != s); M = P.slopes(tr, P.y) @ P.Yc
            for nm, tY, eB in (("un", P.Yc[tr], B - B.mean(1, keepdims=True)), ("adj", P.Yc[tr] - P.C[tr] @ M, B - B.mean(1, keepdims=True) - np.nan_to_num(C) @ M)):
                Xt = pat(tY); m = SVC(kernel="precomputed", C=1.0, class_weight="balanced").fit(Xt @ Xt.T, P.y[tr]); w = m.dual_coef_[0] @ Xt[m.support_]
                e[f"{tag}_{nm}"] = pat(eB) @ w
                if nm == "adj": e.loc[~ok, f"{tag}_{nm}"] = np.nan
            if tag == "s":
                sd = P.C[tr].std(0); lr = LogisticRegression(C=1.0, class_weight="balanced").fit(P.C[tr] / sd, P.y[tr])
                e["s_kb"] = np.where(ok, np.nan_to_num(C) / sd @ lr.coef_[0], np.nan)
        e["mean_beta"] = B.mean(1); ent.append(e)
    E = pd.concat(ent, ignore_index=True); E.to_csv(os.path.join(OD, "epoch_scores.csv"), index=False)
    E["paced"] = (E.trial_type == "paced_breathing").astype(float); F = E[E.s_adj.notna()].copy(); rows = []; rng = np.random.default_rng(SEED)
    for d, st in ((F, "equal-breathing set"), (E, "all epochs")):
        for col in ("s_un", "s_adj", "s_kb", "sIE_un", "sIE_adj", "sMI_un", "sMI_adj"):
            if st == "all epochs" and not col.endswith("_un"): continue
            r = d[col] - d.groupby(["subject", "bids_entity"])[col].transform("mean"); sd = r.std(); est = {}
            for cv in ([], ["c_logdepth", "c_lograte"]):
                if cv and (st == "all epochs" or col == "s_kb"): continue
                v = {}
                for p, x in d.assign(z=d[col] / sd).groupby("subject"):
                    D = np.column_stack([pd.get_dummies(x.bids_entity).values.astype(float), x[["paced"] + cv].values]).astype(float)
                    if np.linalg.matrix_rank(D) == D.shape[1] < len(x): v[p] = np.linalg.lstsq(D, x.z.values, rcond=None)[0][pd.unique(x.bids_entity).size]
                v = pd.Series(v); est[bool(cv)] = v; b = np.array([v.values[rng.integers(0, len(v), len(v))].mean() for _ in range(NB)])
                sg = np.array([(v.values * rng.choice([-1, 1], len(v))).mean() for _ in range(NB)])
                rows.append(dict(set=st, score=col, covariates="depth + rate (own slopes)" if cv else "none", n=len(v), paced_minus_free=v.mean(), ci_lo=np.percentile(b, 2.5),
                                 ci_hi=np.percentile(b, 97.5), dz=v.mean() / v.std(), p_signflip=(1 + (abs(sg) >= abs(v.mean()) - 1e-12).sum()) / (NB + 1)))
            if len(est) == 2:
                j = est[True].index.intersection(est[False].index); a, b_ = est[True][j].values, est[False][j].values; ix = rng.integers(0, len(j), (NB, len(j)))
                t = a[ix].mean(1) / b_[ix].mean(1); rows.append(dict(set=st, score=col, covariates="ratio adjusted / unadjusted", n=len(j), paced_minus_free=a.mean() / b_.mean(),
                                                                       ci_lo=np.percentile(t, 2.5), ci_hi=np.percentile(t, 97.5)))
    R = pd.DataFrame(rows); R.to_csv(PFX + "transfer.csv", index=False)
    with pd.option_context("display.width", 220): print(R.round(4).to_string(index=False))


# ------------------------------------------------------------------ gated dimensions (C1, option b)
def dims():
    r = lambda n: pd.read_csv(os.path.join(RD, f"EXPLORATORY_LOC_C1_{n}.csv"))
    z = lambda v: (v - v.mean()) / v.std()
    a, b, c = r("tracking_runs"), r("localizer_pacer_runs"), r("changedetection_pacer_runs"); c["run"] = c.bids_entity.str[-1].astype(int)
    q = pd.read_csv(os.path.join(g.REPO, "Data", "resp_epochs.csv")).groupby(["subject", "bids_entity"]).adhere_mae_run_s.first().reset_index(); q["run"] = q.bids_entity.str[-1].astype(int)
    a = a[a.usable_run.astype(bool)]; c = c[c.usable_phase.astype(bool)]
    m = {"Intero press-breath locking": a.assign(v=a.tracking_plv - a.tracking_plv_chance_mean), "Match locking": b.assign(v=b.match_index),
         "Paced locking": c.assign(v=c.paced_plv), "pacer adherence r": c.assign(v=c.adhere_r), "-log period error": q.assign(v=-np.log(q.adhere_mae_run_s))}
    L_ = pd.concat([d[["subject", "run", "v"]].dropna().assign(measure=k) for k, d in m.items()]); L_["z"] = L_.groupby("measure").v.transform(z)
    comp = L_.groupby(["subject", "run"]).z.agg(["mean", "size"]); T1 = comp[comp["size"] >= 3]["mean"].unstack().dropna()
    t = pd.read_csv(os.path.join(g.REPO, "Data", "breathing_trials.csv"), na_values=["n/a"]); t["run"] = t.bids_entity.str[-1].astype(int)
    T2 = t.groupby(["subject", "run"]).confidence.mean().unstack().dropna()
    S = []
    for f in ("paced", "free"):
        d = pd.read_csv(os.path.join(OD, f"{f}_reports.csv")); d["run"] = d.bids_entity.str[-1].astype(int); d["y"] = d.resp.map({"Faster": -1, "No Change": 0, "Slower": 1})
        for (s, k), x in d.groupby(["subject", "run"]):
            if len(x) >= 4 and x.x.std() > 0: S.append(dict(subject=s, run=k, f=f, v=np.polyfit(x.x, x.y, 1)[0]))
    S = pd.DataFrame(S); S["z"] = S.groupby("f").v.transform(z); rows = []; K = {}
    P = {f: d.pivot(index="subject", columns="run", values="z").dropna() for f, d in S.groupby("f")}
    T3 = S.groupby(["subject", "run"]).z.agg(["mean", "size"]); T3 = T3[T3["size"] == 2]["mean"].unstack().dropna()
    for nm, T, role in (("tracking", T1, "dimension"), ("confidence", T2, "dimension"), ("report sensitivity", T3, "dimension"),
                        ("report sensitivity, Paced only", P["paced"], "component"), ("report sensitivity, Free only", P["free"], "component")):
        f = lambda v: np.corrcoef(v.T)[0, 1]; sb = lambda x: 2 * x / (1 + x); v = T.values; rng = np.random.default_rng(SEED)
        bt = sb(np.array([f(v[rng.integers(0, len(v), len(v))]) for _ in range(NB)])); e = sb(f(v))
        rows.append(dict(measure=nm, role=role, n_two_runs=len(v), run_to_run_r=f(v), reliability_sb=e, ci_lo=np.percentile(bt, 2.5), ci_hi=np.percentile(bt, 97.5),
                         kept=bool(e >= .6) if role == "dimension" else None)); K[nm] = T.mean(1)
    n3 = ("tracking", "confidence", "report sensitivity")
    for i in range(3):
        for j in range(i):
            d = pd.concat([K[n3[j]], K[n3[i]]], axis=1).dropna(); rho, p = stats.spearmanr(d.iloc[:, 0], d.iloc[:, 1])
            rows.append(dict(measure=f"{n3[j]} x {n3[i]}", role="correlation (Spearman)", n_two_runs=len(d), run_to_run_r=rho, p=p))
    pd.concat({k: K[k] for k in n3}, axis=1).to_csv(os.path.join(OD, "dimensions.csv"))
    R = pd.DataFrame(rows); R.to_csv(PFX + "dimensions.csv", index=False)
    with pd.option_context("display.width", 220): print(R.round(3).to_string(index=False))


if __name__ == "__main__":
    {"betas": betas, "step0": step0, "step1": step1, "step2": step2, "dims": dims}[sys.argv[1]]()
