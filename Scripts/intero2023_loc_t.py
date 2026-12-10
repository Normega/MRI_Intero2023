#!/usr/bin/env python
"""
intero2023_loc_t.py -- EXPLORATORY LOC-T (Preregistration/localizer_deviations.md, 2026-12-10) and the
breathing-run arm E24 (Preregistration/deviations.md, 2026-12-10): how much block-to-block (epoch-to-epoch)
BOLD variance do breathing depth and rate explain, compared with the task? Logged and committed (df0c185)
before any value was computed.

  python Scripts/intero2023_loc_t.py tables      # writes the per-block input tables to $OUT/loc_c3/loct/
  python Scripts/intero2023_loc_t.py commonality # ours, 2023 (LOC-T) and E21 epochs (E24), bootstrap CIs
  python Scripts/intero2023_loc_t.py voxelwise   # LOC-S block betas: per-voxel commonality by tissue class
  Rscript Scripts/intero2023_loc_t_boot.R        # share removed (1 - M1/M0) with bootstrap CIs

Commonality, within run (outcome and predictors demeaned within run):
  C = condition dummies (or epoch type), B = {c_logdepth, c_lograte}
  unique B = R2(CB) - R2(C); unique C = R2(CB) - R2(B); shared = R2(C) + R2(B) - R2(CB)
Participant-cluster bootstrap (2,000, seed 20261210) via multiplicity weights on per-participant
cross-products (runs are nested in participants, so within-run demeaning is unchanged by resampling).
Tables: Analysis/results/EXPLORATORY_LOC_T_{commonality,voxelwise}.csv, EXPLORATORY_E24_commonality.csv
"""
import os, sys, warnings
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import intero2023_glm_common as g
warnings.simplefilter("ignore")

RD = os.path.join(g.REPO, "Analysis", "results")
OD = os.path.join(g.OUT, "loc_c3", "loct")
SEED, NB = 20261210, 2000
LOC_ROIS = ["caren_AInsL", "caren_AInsR", "caren_dACC", "cortex_gm", "caren_PIns", "caren_COper", "caren_SM"]
E21_ROIS = ["caren_PIns", "caren_COper", "caren_SM", "cortex_gm", "caren_AInsL", "caren_AInsR", "caren_dACC",
            "ieat_ACCsphere"]
LEVELS = {"ours": ["extero", "intero", "match"], "2023": ["extero", "intero", "match"], "e21": ["free", "paced"]}


def load(ds):
    """Per-block (per-epoch) table: pid, run_id, condition, c_logdepth, c_lograte, regions."""
    if ds in ("ours", "2023"):
        import intero2023_loc_p as P
        T = P.pooled()
        T = T[T.dataset == ds].reset_index(drop=True)
        return T[["pid", "run_id", "condition", "c_logdepth", "c_lograte"] + LOC_ROIS]
    E = pd.read_csv(os.path.join(g.OUT, "e23", "epoch_model_table.csv"))
    E = E.assign(pid=E.subject, run_id=E.subject + "_" + E.bids_entity, condition=E.type)
    return E[["pid", "run_id", "condition", "c_logdepth", "c_lograte"] + E21_ROIS].reset_index(drop=True)


def tables():
    os.makedirs(OD, exist_ok=True)
    for ds in LEVELS:
        T = load(ds)
        assert T[["c_logdepth", "c_lograte"]].notna().all().all()
        T.to_csv(os.path.join(OD, f"input_{ds}.csv"), index=False)
        print(ds, len(T), T.pid.nunique(), T.run_id.nunique(), T.condition.value_counts().to_dict())


def demean(A, groups):
    A = np.asarray(A, float)
    return A - pd.DataFrame(A).groupby(np.asarray(groups)).transform("mean").values


def design(T, ds):
    lv = LEVELS[ds]
    C = np.column_stack([(T.condition == c).astype(float) for c in lv[1:]])
    B = T[["c_logdepth", "c_lograte"]].values
    X = demean(np.column_stack([C, B]), T.run_id.values)
    nC = C.shape[1]
    return X, {"C": list(range(nC)), "B": [nC, nC + 1], "CB": list(range(nC + 2)),
               "C+rate": list(range(nC)) + [nC + 1]}


def r2_from(XtX, Xty, yty, cols):
    A = XtX[np.ix_(cols, cols)]; b = Xty[cols]
    return float(b @ np.linalg.solve(A, b) / yty)


def terms(XtX, Xty, yty, S):
    R = {k: r2_from(XtX, Xty, yty, v) for k, v in S.items()}
    return dict(r2_full=R["CB"], r2_C=R["C"], r2_B=R["B"], unique_B=R["CB"] - R["C"], unique_C=R["CB"] - R["B"],
                shared=R["C"] + R["B"] - R["CB"], unique_depth=R["CB"] - R["C+rate"],
                partial_r2_B=(R["CB"] - R["C"]) / (1 - R["C"]), uniqueB_minus_uniqueC=(R["CB"] - R["C"]) - (R["CB"] - R["B"]))


def boot_weights(pids, rng):
    u = np.unique(pids); W = np.zeros((NB, len(u)))
    for k in range(NB):
        np.add.at(W[k], rng.integers(0, len(u), len(u)), 1.0)
    return u, W


def commonality():
    rng = np.random.default_rng(SEED)
    out = {"loc": [], "e24": []}
    for ds in LEVELS:
        T = pd.read_csv(os.path.join(OD, f"input_{ds}.csv"))
        X, S = design(T, ds)
        u, W = boot_weights(T.pid.values, rng)
        idx = {p: np.flatnonzero(T.pid.values == p) for p in u}
        rois = E21_ROIS if ds == "e21" else LOC_ROIS
        for roi in rois:
            y = demean(T[roi].values[:, None], T.run_id.values)[:, 0]
            parts = [(X[ix].T @ X[ix], X[ix].T @ y[ix], float(y[ix] @ y[ix])) for ix in idx.values()]
            XtX = np.stack([p[0] for p in parts]); Xty = np.stack([p[1] for p in parts]); yty = np.array([p[2] for p in parts])
            est = terms(XtX.sum(0), Xty.sum(0), yty.sum(), S)
            bt = pd.DataFrame([terms(np.tensordot(w, XtX, 1), w @ Xty, w @ yty, S) for w in W])
            for k, v in est.items():
                lo, hi = np.percentile(bt[k], [2.5, 97.5])
                out["e24" if ds == "e21" else "loc"].append(dict(
                    dataset={"ours": "ours (LOC-G)", "2023": "2023 (LOC-I)", "e21": "breathing runs (E21)"}[ds],
                    roi=roi, term=k, estimate=v, ci_lo=lo, ci_hi=hi, n_participants=len(u),
                    n_runs=T.run_id.nunique(), n_blocks=len(T)))
    for key, fn in (("loc", "EXPLORATORY_LOC_T_commonality.csv"), ("e24", "EXPLORATORY_E24_commonality.csv")):
        D = pd.DataFrame(out[key]); D.to_csv(os.path.join(RD, fn), index=False)
        show = D[D.term.isin(["unique_B", "unique_C", "shared", "unique_depth", "partial_r2_B", "uniqueB_minus_uniqueC"])]
        print(show.assign(**{c: (100 * show[c]).round(2) for c in ("estimate", "ci_lo", "ci_hi")})
              [["dataset", "roi", "term", "estimate", "ci_lo", "ci_hi"]].to_string())


def tissue_classes(masker, thr=0.5):
    """FSL avg152 priors resampled to the group-mask grid; class = largest prior if >= thr (0 = none)."""
    import nibabel as nib
    from nilearn import image
    TP = os.path.join(os.environ.get("FSLDIR", "/home/normega/fsl"), "data", "standard", "tissuepriors", "avg152T1_%s.img")
    ref = nib.load(g.GROUP_MASK)
    P = np.stack([masker.transform(image.resample_to_img(TP % k, ref, interpolation="linear", force_resample=True,
                                                         copy_header=True)).ravel() for k in ("gray", "white", "csf")])
    P = P / max(1.0, P.max())          # priors stored 0..255 or 0..1
    cls = np.argmax(P, 0) + 1
    cls[P.max(0) < thr] = 0
    return cls, P


def voxelwise():
    from scipy import stats
    import intero2023_loc_s_maps as S_
    X0, Y = S_.load_blocks()
    T = X0.assign(pid=X0.subject, run_id=X0.subject + "_" + X0.run.astype(str))
    X, S = design(T, "ours")
    Yd = demean(Y.astype(np.float64), T.run_id.values)
    tss = (Yd ** 2).sum(0)

    def ss(cols):
        Q, _ = np.linalg.qr(X[:, cols]); Z = Q.T @ Yd
        return (Z ** 2).sum(0)
    R = {k: ss(v) / tss for k, v in S.items()}
    uB, uC = R["CB"] - R["C"], R["CB"] - R["B"]
    sh = R["C"] + R["B"] - R["CB"]
    n, p = len(T), X.shape[1] + T.run_id.nunique()
    F = (uB / 2) / ((1 - R["CB"]) / (n - p))
    pF = stats.f.sf(F, 2, n - p)
    mk = S_.masker()
    os.makedirs(OD, exist_ok=True)
    for nm, v in (("uniqueB", uB), ("uniqueC", uC), ("shared", sh)):
        g.save_float32(mk.inverse_transform(v.astype(np.float32)), os.path.join(OD, f"voxel_{nm}.nii.gz"))
    cls, _ = tissue_classes(mk)
    rows = []
    for c, nm in enumerate(["unclassified", "GM", "WM", "CSF"]):
        m = cls == c
        for term, v in (("unique_B", uB), ("unique_C", uC), ("shared", sh), ("r2_full", R["CB"])):
            rows.append(dict(tissue=nm, term=term, n_voxels=int(m.sum()), mean=v[m].mean(), median=np.median(v[m]),
                             q25=np.percentile(v[m], 25), q75=np.percentile(v[m], 75),
                             pct_F_B_p001=100 * (pF[m] < 0.001).mean() if term == "unique_B" else np.nan,
                             pct_uniqueB_gt_uniqueC=100 * (uB[m] > uC[m]).mean() if term == "unique_B" else np.nan))
    D = pd.DataFrame(rows); D["df_resid"] = n - p
    D.to_csv(os.path.join(RD, "EXPLORATORY_LOC_T_voxelwise.csv"), index=False)
    print(D.round(4).to_string())


if __name__ == "__main__":
    {"tables": tables, "commonality": commonality, "voxelwise": voxelwise}[sys.argv[1]]()
