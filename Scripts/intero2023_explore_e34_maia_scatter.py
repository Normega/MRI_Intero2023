#!/usr/bin/env python
"""
intero2023_explore_e34_maia_scatter.py -- EXPLORATORY E34 (Preregistration/deviations.md, 2026-12-22):
MAIA x Paced - Free and MAIA x Intero - Extero in the IEAT ACC sphere, with and without breathing adjustment.

  python Scripts/intero2023_explore_e34_maia_scatter.py

Table (group level): Analysis/results/EXPLORATORY_E34_maia_breathing.csv. Per-participant values stay in $OUT/e34/.
"""
import os, sys, warnings
import numpy as np, pandas as pd, nibabel as nib
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import intero2023_loc_common as L
import intero2023_loc_s_maps as S_
import intero2023_explore_maia_conf as E9
from intero2023_loc_ah import resid
g = L.g
warnings.simplefilter("ignore")
SEED, NB, ROI, COV = 20261222, 10000, "ieat_ACCsphere", ["c_logdepth", "c_lograte"]
OD = os.path.join(g.OUT, "e34")


def sphere():
    from nilearn import image
    gm = nib.load(g.GROUP_MASK); mask = gm.get_fdata() > 0
    s = image.resample_to_img(os.path.join(g.REPO, "ROIs", f"{ROI}.nii"), gm, interpolation="nearest", force_resample=True,
                              copy_header=True).get_fdata() > 0
    return s & mask, mask


def parts(d, a, b):
    """Per participant: cross-products for the common slope, and a - b for y and covariates (run intercepts)."""
    P = {}
    for p, x in d.groupby("subject"):
        R = pd.get_dummies(x.run_id).values.astype(float); C = pd.get_dummies(x.condition).values.astype(float)
        Z, y = x[COV].values.astype(float), x.y.values.astype(float); F = np.column_stack([R, C])
        Zr, yr = resid(F, Z), resid(F, y[:, None])
        e = dict(A=Zr.T @ Zr, B=(Zr.T @ yr)[:, 0], c=None, own=np.nan)
        if {a, b} <= set(x.condition):
            oth = [c for c in sorted(set(x.condition)) if c not in (a, b)]
            D = np.column_stack([(x.condition == a).values, R] + [(x.condition == c).values for c in oth]).astype(float)
            if np.linalg.matrix_rank(D) == D.shape[1]:
                e["c"] = np.linalg.lstsq(D, np.column_stack([y, Z]), rcond=None)[0][0]
                D2 = np.column_stack([D, Z])
                if np.linalg.matrix_rank(D2) == D2.shape[1] and len(x) > D2.shape[1]:
                    e["own"] = np.linalg.lstsq(D2, y, rcond=None)[0][0]
        P[p] = e
    return P


def pear(x, y):
    return np.corrcoef(x, y)[0, 1]


def rk(x):
    return pd.Series(x).rank().values


def stat(m, v, rng):
    r, rho = pear(m, v), pear(rk(m), rk(v)); n = len(m)
    nul = np.array([pear(m[rng.permutation(n)], v) for _ in range(NB)])
    return dict(n=n, r=r, rho=rho, p_perm=(1 + (abs(nul) >= abs(r) - 1e-12).sum()) / (NB + 1), slope_per_point=np.polyfit(m, v, 1)[0], mean_effect=v.mean())


def main():
    os.makedirs(OD, exist_ok=True)
    s, M, _ = L.participant_sets(); M = M.maia_ieat_total.astype(float); sph, mask = sphere()
    mean = lambda f: float(nib.load(f).get_fdata(dtype=np.float32)[sph].mean())
    full = {"Paced - Free": {x: mean(E9.fl(x, "C1")) for x in M.index if os.path.exists(E9.fl(x, "C1")) and pd.notna(M[x])},
            "Intero - Extero": {x: mean(L.fl_name(x, "joint", 6, "base", "C1", "effect")) for x in s["L3"]}}
    e = pd.read_csv(os.path.join(g.OUT, "e23", "epoch_model_table.csv")); e["y"], e["condition"] = e[ROI], e.type
    e["run_id"] = e.subject + e.bids_entity
    X, Y = S_.load_blocks(); chk = np.corrcoef(Y[:, dacc_idx(mask)].mean(1), X.caren_dACC)[0, 1]; assert chk > .999, chk
    X["y"] = Y[:, sph[mask]].mean(1); X["run_id"] = X.subject + X.run.astype(str)
    sets = {"Intero - Extero": (X, "intero", "extero"), "Paced - Free": (e, "paced", "free")}; rows, vals = [], []
    for nm, (d, a, b) in sets.items():
        rng = np.random.default_rng(SEED); fv = full[nm]; k = list(fv); m, v = M[k].values, np.array([fv[x] for x in k])
        bt = [pear(m[i], v[i]) for i in rng.integers(0, len(k), (NB, len(k)))]
        rows.append(dict(contrast=nm, values="first-level, full sample", **stat(m, v, rng), ci_lo=np.percentile(bt, 2.5), ci_hi=np.percentile(bt, 97.5)))
        vals += [dict(contrast=nm, kind="full", subject=x, maia=M[x], value=fv[x]) for x in k]
        P = parts(d, a, b); ids = list(P); AA = np.stack([P[p]["A"] for p in ids]); BB = np.stack([P[p]["B"] for p in ids])
        ok = np.array([P[p]["c"] is not None and p in M.index and pd.notna(M.get(p, np.nan)) and (nm != "Intero - Extero" or p in s["L3"]) for p in ids])
        Cc = np.stack([P[p]["c"] if o else np.full(3, np.nan) for p, o in zip(ids, ok)]); mm = np.array([M.get(p, np.nan) for p in ids])
        own = np.array([P[p]["own"] for p in ids]); sl = np.linalg.solve(AA.sum(0), BB.sum(0)); adj = Cc[:, 0] - Cc[:, 1:] @ sl
        print(nm, "common depth, rate slopes", sl.round(4), "n slope set", len(ids), "n correlated", ok.sum(), "own slopes estimable", (ok & np.isfinite(own)).sum())
        V = {"unadjusted, belt subset": (Cc[:, 0], ok), "equal breathing, common slopes": (adj, ok), "equal breathing, own slopes": (own, ok & np.isfinite(own))}
        B = {q: [] for q in V}; dl = {q: [] for q in V}
        for _ in range(NB):
            i = rng.integers(0, len(ids), len(ids)); bs = np.linalg.solve(AA[i].sum(0), BB[i].sum(0)); aj = Cc[:, 0] - Cc[:, 1:] @ bs
            for q, (v, o) in V.items():
                w = aj if "common" in q else v; j = i[o[i]]
                r = pear(mm[j], w[j]); B[q].append(r); dl[q].append(r - pear(mm[j], Cc[j, 0]))
        for q, (v, o) in V.items():
            rows.append(dict(contrast=nm, values=q, **stat(mm[o], v[o], rng), ci_lo=np.nanpercentile(B[q], 2.5), ci_hi=np.nanpercentile(B[q], 97.5),
                             delta_r=pear(mm[o], v[o]) - pear(mm[o], Cc[o, 0]), delta_lo=np.nanpercentile(dl[q], 2.5), delta_hi=np.nanpercentile(dl[q], 97.5)))
            vals += [dict(contrast=nm, kind=q, subject=ids[j], maia=mm[j], value=v[j]) for j in np.flatnonzero(o)]
    R = pd.DataFrame(rows); R.to_csv(os.path.join(g.REPO, "Analysis", "results", "EXPLORATORY_E34_maia_breathing.csv"), index=False)
    pd.DataFrame(vals).to_csv(os.path.join(OD, "values.csv"), index=False); print(R.round(4).to_string())


def dacc_idx(mask):
    from nilearn import image
    gm = nib.load(g.GROUP_MASK)
    m = image.resample_to_img(os.path.join(g.REPO, "ROIs", "caren_dACC.nii"), gm, interpolation="nearest", force_resample=True, copy_header=True).get_fdata() > 0
    return m[mask]


if __name__ == "__main__":
    main()
