"""
intero2023_loc_r.py -- EXPLORATORY LOC-R (Preregistration/localizer_deviations.md, 2026-12-09):
four attentional shifts as a hierarchy of contrasts over the five localizer conditions.

    python Scripts/intero2023_loc_r.py

Steps (weights on Rest, Self, Intero, Extero, Match; positive = first-named side higher):
  a  Self - Rest              (-1,   +1,   0,    0,    0  )  = C6
  b  sensory - Rest/Self      (-1/2, -1/2, +1/3, +1/3, +1/3)
  c  breath - Extero          (0,    0,    +1/2, -1,   +1/2)  = (C1 + C4) / 2
  d  Intero - Match           (0,    0,    +1,   0,    -1  )  = -C5
Rest is the implicit baseline of the localizer model, so its value is 0 in every map.

Part 1  : mask means of each participant's condition-vs-Rest maps (descriptive group stacks, base variant),
          one-sample t per step and mask (BH-FDR over 32), then the same step at equal breathing:
          brain step ~ 1 + depth step + rate step (OLS; log relative depth and log rate per condition).
Part 1b : the same on stage-C2 per-condition network coupling (SAL-DMN, ECN-DMN; z and z_gs).
Outputs : Analysis/results/EXPLORATORY_LOC_R_{steps,coupling,correlations}.csv (group tables only).
Part 2 (block-level replication of c and d) is Scripts/intero2023_loc_r_mixed.R.
"""
import os, sys, json, warnings
import numpy as np, pandas as pd, nibabel as nib
from scipy import stats
from nilearn import image

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import intero2023_loc_common as L
g = L.g
warnings.simplefilter("ignore")

REPO = g.REPO
RD = os.path.join(REPO, "Analysis", "results")
GRP = os.path.join(g.OUT, "group")
CONN = os.path.join(g.OUT, "loc_conn")
MASKS = ["caren_AInsL", "caren_AInsR", "caren_dACC", "caren_PIns", "caren_COper", "caren_SM", "ieat_ACCsphere"]
GM = "cortex_gm"
HO = os.path.join(os.environ.get("FSLDIR", "/home/normega/fsl"), "data", "atlases", "HarvardOxford",
                  "HarvardOxford-sub-maxprob-thr25-2mm.nii.gz")
HO_CORTEX = [2, 13]
COND = ["rest", "self", "intero", "extero", "match"]
STACK = {"self": "LOC_C6", "intero": "LOC_intero", "extero": "LOC_extero", "match": "LOC_match"}
STEPS = {"a: self - rest": [-1, 1, 0, 0, 0],
         "b: sensory - rest/self": [-1 / 2, -1 / 2, 1 / 3, 1 / 3, 1 / 3],
         "c: breath (intero, match) - extero": [0, 0, 1 / 2, -1, 1 / 2],
         "d: intero - match": [0, 0, 1, 0, -1]}
W = np.array(list(STEPS.values()))
assert np.allclose(W @ W.T - np.diag(np.diag(W @ W.T)), 0)   # orthogonal over the five condition means


def bh(p):
    p = np.asarray(p, float); out = np.full_like(p, np.nan); ok = np.isfinite(p)
    if ok.any():
        q = p[ok]; o = np.argsort(q); r = q[o] * len(q) / np.arange(1, len(q) + 1)
        r = np.minimum.accumulate(r[::-1])[::-1]; x = np.empty_like(q); x[o] = np.minimum(r, 1); out[ok] = x
    return out


def mask_values():
    ref = nib.load(g.GROUP_MASK); bm = ref.get_fdata() > 0
    masks = {r: bm & (image.resample_to_img(os.path.join(REPO, "ROIs", f"{r}.nii"), ref, interpolation="nearest",
                                            force_resample=True, copy_header=True).get_fdata() > 0) for r in MASKS}
    ho = image.resample_to_img(HO, ref, interpolation="nearest", force_resample=True, copy_header=True).get_fdata()
    masks[GM] = bm & np.isin(ho, HO_CORTEX)
    rows = []
    for cond, lab in STACK.items():
        d = os.path.join(GRP, lab)
        subs = json.load(open(os.path.join(d, "loc_meta.json")))["subjects"]
        cope = nib.load(os.path.join(d, "cope.nii.gz")).get_fdata(dtype=np.float32)
        assert cope.shape[-1] == len(subs)
        for r, m in masks.items():
            for s, v in zip(subs, cope[m].mean(0)):
                rows.append(dict(subject=s, condition=cond, roi=r, value=float(v)))
    V = pd.DataFrame(rows).pivot_table(index=["subject", "roi"], columns="condition", values="value").reset_index()
    V["rest"] = 0.0
    return V.dropna(subset=list(STACK)), {r: int(m.sum()) for r, m in masks.items()}


def breathing():
    b = pd.read_csv(os.path.join(L.QCDIR, "breathing_by_condition.csv"))
    b = b[(b.level == "run") & b.depth_rel.gt(0) & b.rate_brpm.gt(0)].copy()
    b["ldepth"], b["lrate"] = np.log(b.depth_rel), np.log(b.rate_brpm)
    p = b.groupby(["subject", "condition"])[["ldepth", "lrate"]].mean().unstack("condition")
    out = {}
    for k in ("ldepth", "lrate"):
        x = p[k].reindex(columns=COND)
        out[k] = pd.DataFrame({s: x.values @ np.array(w) for s, w in STEPS.items()}, index=x.index)
    return out


def one_sample(y):
    y = np.asarray(y, float); n = len(y); m, sd = y.mean(), y.std(ddof=1); se = sd / np.sqrt(n)
    t = m / se; p = 2 * stats.t.sf(abs(t), n - 1); h = stats.t.ppf(.975, n - 1) * se
    return dict(n=n, estimate=m, se=se, ci_lo=m - h, ci_hi=m + h, t=t, p=p, dz=m / sd)


def adjusted(y, dep, rat):
    X = np.column_stack([np.ones(len(y)), dep, rat]); n, k = X.shape
    beta, *_ = np.linalg.lstsq(X, y, rcond=None); res = y - X @ beta
    s2 = res @ res / (n - k); cov = s2 * np.linalg.inv(X.T @ X); se = np.sqrt(np.diag(cov))
    t = beta / se; p = 2 * stats.t.sf(np.abs(t), n - k); h = stats.t.ppf(.975, n - k) * se[0]
    return dict(n_adj=n, est_adj=beta[0], se_adj=se[0], ci_lo_adj=beta[0] - h, ci_hi_adj=beta[0] + h, t_adj=t[0],
                p_adj=p[0], depth_slope=beta[1], depth_slope_p=p[1], rate_slope=beta[2], rate_slope_p=p[2],
                mean_depth_step=float(np.mean(dep)), mean_rate_step=float(np.mean(rat)))


def run_steps(V, unit_cols, BR, label):
    rows, corr = [], []
    for key, d in V.groupby(unit_cols):
        key = key if isinstance(key, tuple) else (key,)
        Y = pd.DataFrame({s: d[COND].values @ np.array(w) for s, w in STEPS.items()}, index=d.subject.values)
        for s in STEPS:
            r = dict(zip(unit_cols, key)); r.update(step=s, **one_sample(Y[s]))
            both = Y.index.intersection(BR["ldepth"].dropna(subset=[s]).index)
            dd = BR["ldepth"].loc[both, s]; rr = BR["lrate"].loc[both, s]; ok = dd.notna() & rr.notna()
            r.update(adjusted(Y.loc[both][s][ok].values, dd[ok].values, rr[ok].values))
            r["unadj_in_adj_set"] = Y.loc[both][s][ok].mean()
            r["share_removed"] = 1 - r["est_adj"] / r["unadj_in_adj_set"]
            rows.append(r)
        C = Y.corr()
        for i, s1 in enumerate(STEPS):
            for s2 in list(STEPS)[i + 1:]:
                corr.append(dict(table=label, **dict(zip(unit_cols, key)), step_1=s1, step_2=s2, r=C.loc[s1, s2], n=len(Y)))
    R = pd.DataFrame(rows)
    return R, pd.DataFrame(corr)


def main():
    BR = breathing()
    # Part 1 ---------------------------------------------------------------
    V, nvox = mask_values()
    l1 = pd.read_csv(os.path.join(RD, "LOC_L1_subjects.csv"))
    chk = V.merge(l1[["subject", "roi", "mask_mean"]], on=["subject", "roi"])
    dev = (chk.intero - chk.extero - chk.mask_mean).abs()
    print(f"[check] intero - extero vs registered L1 mask means: {len(chk)} rows, max |diff| {dev.max():.2e}, "
          f"rows > 1e-4: {(dev > 1e-4).sum()}")
    S, C1 = run_steps(V, ["roi"], BR, "masks")
    S["n_voxels"] = S.roi.map(nvox)
    S["q_fdr32"] = bh(S.p); S["q_fdr32_adj"] = bh(S.p_adj)
    S.insert(0, "dataset", "ours")
    # Part 1b --------------------------------------------------------------
    fc = []
    for f in sorted(x for x in os.listdir(CONN) if x.endswith("_locfc.csv")):
        d = pd.read_csv(os.path.join(CONN, f))
        d = d[(d.task == "background") & (d.physio == "base") & (d["summary"] == "median") & (d["shift"] == 4.0)
              & d.pair.isin(["SAL-DMN", "ECN-DMN"])]
        fc.append(d[["subject", "condition", "pair", "z", "z_gs"]])
    F = pd.concat(fc).melt(id_vars=["subject", "condition", "pair"], value_vars=["z", "z_gs"], var_name="measure")
    F = F.pivot_table(index=["subject", "pair", "measure"], columns="condition", values="value").reset_index()
    F = F.dropna(subset=COND)
    K, C2 = run_steps(F, ["pair", "measure"], BR, "coupling")
    K["q_fdr16"] = bh(K.p); K["q_fdr16_adj"] = bh(K.p_adj)
    K.insert(0, "dataset", "ours")
    # condition means for the figure (descriptive)
    M = F.groupby(["pair", "measure"])[COND].mean().reset_index()
    M.to_csv(os.path.join(RD, "EXPLORATORY_LOC_R_coupling_condition_means.csv"), index=False)
    S.to_csv(os.path.join(RD, "EXPLORATORY_LOC_R_steps.csv"), index=False)
    K.to_csv(os.path.join(RD, "EXPLORATORY_LOC_R_coupling.csv"), index=False)
    pd.concat([C1, C2]).to_csv(os.path.join(RD, "EXPLORATORY_LOC_R_correlations.csv"), index=False)
    cols = ["step", "n", "estimate", "dz", "p", "q_fdr32", "n_adj", "est_adj", "p_adj", "q_fdr32_adj", "share_removed"]
    with pd.option_context("display.width", 220, "display.max_columns", 30):
        print(S[["roi"] + cols].round(3).to_string(index=False))
        print(K[["pair", "measure"] + [c.replace("32", "16") for c in cols]].round(3).to_string(index=False))
        print(pd.concat([C1, C2]).groupby(["step_1", "step_2"]).r.agg(["mean", "min", "max"]).round(2))


if __name__ == "__main__":
    main()
