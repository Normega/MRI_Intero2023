#!/usr/bin/env python
"""
intero2023_explore_fir_outcome.py -- EXPLORATORY E17 (deviations.md, "After the update", 2026-11-28):
awareness x time within the paced epoch. The H3 boxcar averages the whole epoch, but the pacer change starts
at ~4.5 s (ramp) or ~9.5 s (step). Is there an aware - unaware difference only after the change, or a
pre-change state that predicts the report? Per E14, "aware" = reported the direction of the VISIBLE pacer change.

  python Scripts/intero2023_explore_fir_outcome.py qc               # design only, no BOLD
  python Scripts/intero2023_explore_fir_outcome.py subject sub-057  # joint two-run FIR first level
  python Scripts/intero2023_explore_fir_outcome.py group            # logged group tests + time courses

Design: E7's joint FIR code (Scripts/intero2023_explore_fir.py) with the paced epochs split by OUTCOME instead
of change type: FIR 15 x 2 s bins (0-30 s from epoch onset) for aware, unaware, wrong-direction and No Change
(Model A's four paced conditions; step and ramp pooled). free, rating, subrating and the nuisance columns as in
Model A; the 16 long v1 epochs (> 25 s) enter one convolved boxcar of no interest (as E7). Joint two-run model
(build_joint_design), PSC per run, AR(1), 6 mm on the group mask. A FIR bin whose every volume is censored is
dropped (as E7); each window averages the bins present for both aware and unaware.
Windows (s from epoch onset; bin b covers volumes acquired in [2b, 2b + 2)):
  PRE  [0, 6)  bins 0-2: before the BOLD response to the earliest change (ramp, median 4.5 s, min 3.4 s, plus
               >= 2 s HRF onset).
  POST [12, 18) bins 6-8: after the step change (9.5 s) plus the HRF lag; ends before the earliest rating-onset
               response (shortest epoch 17.5 s; E7's late window).
Contrasts: E17pre = (aware - unaware)[PRE]; E17post = (aware - unaware)[POST].
Group: sign-flip permutation voxel max-t in each H3 mask, two-sided, 10,000 permutations, seed 20261128,
Bonferroni x3 within window; Holm x2 across the two windows (each enters as its smallest x3 p); mask-mean dz,
JZS BF10/BF01 (r .5, .707, 1.0). Descriptive: per-bin aware, unaware and aware - unaware mask means.
"""
import os, sys, json, warnings
import numpy as np, pandas as pd, nibabel as nib
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import intero2023_glm_common as g
import intero2023_explore_fir as E7
q, hj = g.q, g.hj
warnings.simplefilter("ignore")
RD = os.path.join(g.REPO, "Analysis", "results")
TAG = "E17"
TYPES = ("aware", "unaware", "wrongdir", "nochange")
NBIN, BINW, LONG_S = E7.NBIN, E7.BINW, E7.LONG_S
WIN = {"E17pre": [0, 1, 2], "E17post": [6, 7, 8]}
SEED = 20261128
H3 = ["caren_AInsL", "caren_AInsR", "caren_dACC"]
col = E7.col


def fir_design(sub, ent, n_vol):
    """Model A with the four paced boxcars replaced by FIR by outcome + paced_long (E7's construction)."""
    ev, cf, _ = g.read_run_physio(sub, ent, n_vol, [])
    paced = ev[ev.condition.isin(q.PACED_MOD)].copy()
    paced["etype"] = paced.condition.str.replace("paced_", "", regex=False)
    long_ = paced[paced.duration > LONG_S]
    fir = paced[paced.duration <= LONG_S]
    other = ev[~ev.condition.isin(q.PACED_MOD)][["onset", "duration", "condition"]] \
        .rename(columns={"condition": "trial_type"})
    if len(long_):
        other = pd.concat([other, long_[["onset", "duration"]].assign(trial_type="paced_long")])
    dm = q.design(other.assign(modulation=1.0), cf, n_vol)
    ft = g.TR * (np.arange(n_vol) + 0.5)
    cols = {}
    for t in TYPES:
        on = fir[fir.etype == t].onset.values
        if not len(on):
            continue
        for b in range(NBIN):
            x = np.zeros(n_vol)
            for o in on:
                rel = ft - o
                x[(rel >= b * BINW) & (rel < (b + 1) * BINW)] = 1.0
            cols[col(t, b)] = x
    dm = pd.concat([pd.DataFrame(cols, index=dm.index), dm], axis=1)
    counts = {t: int((fir.etype == t).sum()) for t in TYPES}
    counts["long"] = len(long_)
    for t in ("aware", "unaware"):
        f = fir[fir.etype == t]
        counts[f"{t}_faster"] = int((f.change_direction == "Faster").sum())
        counts[f"{t}_slower"] = int((f.change_direction == "Slower").sum())
        counts[f"{t}_step"] = int((f.salience == "high").sum())
        counts[f"{t}_ramp"] = int((f.salience == "low").sum())
    return dm, counts


def joint_design(sub, runs):
    dms, cnts = [], []
    for r in runs.itertuples():
        dm, cnt = fir_design(sub, r.bids_entity, int(r.n_vol)); dms.append(dm); cnts.append(cnt)
    J, gone = E7.drop_censored(hj.build_joint_design(dms))
    return J, dms, cnts, gone


def window_specs(columns):
    cols = set(columns); out = {}
    for name, bins in WIN.items():
        w = [b for b in bins if col("aware", b) in cols and col("unaware", b) in cols]
        if w:
            out[name] = {**{col("aware", b): 1 / len(w) for b in w}, **{col("unaware", b): -1 / len(w) for b in w}}
    return out


def qc():
    man = g.run_list(); jrows = []
    firnames = [col(t, b) for t in TYPES for b in range(NBIN)]
    for sub, runs in man.groupby("subject"):
        J, dms, cnts, gone = joint_design(sub, runs)
        C = window_specs(J.columns)
        v = E7.vif(J, firnames + ["free", "rating", "subrating"])
        fv = [v[n] for n in firnames if n in v]
        tot = {k: sum(c[k] for c in cnts) for k in cnts[0]}
        jr = dict(subject=sub, n_runs=len(dms), n_reg=J.shape[1], rank_deficient=int(E7.rank_def(J)),
                  fir_censored=";".join(gone), **{f"n_{k}": x for k, x in tot.items()},
                  vif_fir_median=np.median(fv) if fv else np.nan, vif_fir_max=max(fv) if fv else np.nan,
                  vif_rating=v.get("rating"))
        for name in WIN:
            jr[f"var_{name}"] = hj.cvar(J, C[name]) if name in C else np.nan
            jr[f"nbins_{name}"] = sum(1 for k in C.get(name, {}) if k.startswith("paced_aware"))
        jrows.append(jr)
    j = pd.DataFrame(jrows)
    j.to_csv(os.path.join(RD, f"EXPLORATORY_{TAG}_design_qc_joint.csv"), index=False)
    print(f"joint designs: {len(j)} participants; rank-deficient {j.rank_deficient.sum()}; censored bins: "
          f"{dict(zip(j.subject[j.fir_censored != ''], j.fir_censored[j.fir_censored != '']))}")
    print("VIF joint: FIR median %.2f, FIR max %.2f; rating median %.2f"
          % (j.vif_fir_median.median(), j.vif_fir_max.max(), j.vif_rating.median()))
    for name in WIN:
        ok = j[f"var_{name}"].notna()
        print(f"{name}: estimable in {ok.sum()} / {len(j)}; variance multiplier median {j.loc[ok, f'var_{name}'].median():.3f} "
              f"[{j.loc[ok, f'var_{name}'].min():.3f}, {j.loc[ok, f'var_{name}'].max():.3f}]; bins<3: "
              f"{dict(zip(j.subject[ok & (j[f'nbins_{name}'] < 3)], j[f'nbins_{name}'][ok & (j[f'nbins_{name}'] < 3)]))}")
    e = j[j.var_E17pre.notna()]
    print("FIR epochs in estimable participants (median [min, max]):")
    for k in ("aware", "unaware", "wrongdir", "nochange", "long"):
        print(f"  {k}: {e[f'n_{k}'].median()} [{e[f'n_{k}'].min()}, {e[f'n_{k}'].max()}]  total {e[f'n_{k}'].sum()}")
    for t in ("aware", "unaware"):
        print(f"  {t}: Faster {e[f'n_{t}_faster'].sum()}, Slower {e[f'n_{t}_slower'].sum()}, "
              f"step {e[f'n_{t}_step'].sum()}, ramp {e[f'n_{t}_ramp'].sum()}")
    print("not estimable:", sorted(j.subject[j.var_E17pre.isna()]))


def subject(sub):
    from nilearn.maskers import NiftiMasker
    from nilearn.glm.first_level.first_level import mean_scaling
    from intero2023_firstlevel import fit
    man = g.run_list(); runs = man[man.subject == sub]; assert len(runs), sub
    od = os.path.join(g.OUT, "firstlevel", sub); os.makedirs(od, exist_ok=True)
    J, dms, cnts, gone = joint_design(sub, runs)
    specs = {n: s for n, s in window_specs(J.columns).items() if np.isfinite(hj.cvar(J, s))}
    log = dict(subject=sub, counts=cnts, n_reg=J.shape[1], fir_censored=gone, specs=specs)
    if not specs:
        log["contrasts"] = []; json.dump(log, open(os.path.join(od, f"{sub}_e17.json"), "w"))
        print(sub, "no E17 contrast estimable"); return
    for t in ("aware", "unaware"):
        for b in range(NBIN):
            if col(t, b) in J.columns:
                specs[col(t, b)] = {col(t, b): 1.0}
    masker = NiftiMasker(mask_img=g.GROUP_MASK, smoothing_fwhm=6, standardize=False).fit()
    Ys = []
    for r in runs.itertuples():
        Y = masker.transform(g.bold_path(sub, r.bids_entity)); assert Y.shape[0] == int(r.n_vol)
        Ys.append(mean_scaling(Y, axis=0)[0])
    out, dof = fit(np.vstack(Ys), J, specs)
    def save(arr, name):
        if "variance" in name and not (arr > 0).all():
            raise ValueError(f"{sub} {name}: {(arr <= 0).sum()} non-positive variances")
        g.save_float32(masker.inverse_transform(arr), os.path.join(od, name))
    for name in [k for k in out if k.startswith("E17")]:
        e, v = out[name]
        save(e, f"{sub}_var-base_con-{name}joint_effect.nii.gz")
        save(v, f"{sub}_var-base_con-{name}joint_variance.nii.gz")
    for t in ("aware", "unaware"):
        nv = next(len(out[col(t, b)][0]) for b in range(NBIN) if col(t, b) in out)
        E = np.vstack([out[col(t, b)][0] if col(t, b) in out else np.full(nv, np.nan, np.float32) for b in range(NBIN)])
        save(E, f"{sub}_var-base_con-E17fir{t}joint_effect.nii.gz")       # 4-D, 15 bins; censored bin = NaN
    log.update(dof=dof, contrasts=sorted(k for k in out if k.startswith("E17")))
    json.dump(log, open(os.path.join(od, f"{sub}_e17.json"), "w"))
    print(sub, "done", log["contrasts"], "dof", dof, flush=True)


def group():
    from nilearn.maskers import NiftiMasker
    from nilearn.glm.second_level import non_parametric_inference
    import intero2023_group as G
    from intero2023_explore_awareness import jzs_bf10
    man = g.run_list(); allsubs = sorted(man.subject.unique()); rows = []; subj = {}
    for name in WIN:
        subs = [s for s in allsubs if os.path.exists(G.fl(s, "base", f"{name}joint", "effect"))]
        files = [G.fl(s, "base", f"{name}joint", "effect") for s in subs]
        imgs = [nib.load(f) for f in files]; subj[name] = subs
        dm = pd.DataFrame({"intercept": np.ones(len(files))})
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
            tt = stats.ttest_1samp(y, 0); se = y.std(ddof=1) / np.sqrt(len(y)); tc = stats.t.ppf(.975, len(y) - 1)
            row = dict(analysis=f"EXPLORATORY {TAG}", contrast=name, window_s=f"[{2 * WIN[name][0]}, {2 * WIN[name][-1] + 2})",
                       roi=roi, N=len(files), peak_abs_t_signed=round(float(tv[k]), 3),
                       peak_mni=[round(float(c), 1) for c in nib.affines.apply_affine(tmap.affine, ijk)],
                       p_fwe=pmin, p_fwe_bonf3=min(1.0, 3 * pmin), n_vox_p_lt_05=int((lpv > -np.log10(0.05)).sum()),
                       mask_mean=float(y.mean()), mask_mean_ci95_lo=float(y.mean() - tc * se),
                       mask_mean_ci95_hi=float(y.mean() + tc * se), mask_mean_dz=float(y.mean() / y.std(ddof=1)),
                       mask_mean_t=float(tt.statistic), mask_mean_p=float(tt.pvalue), n_perm=G.N_PERM, seed=SEED)
            for r in (0.5, 0.707, 1.0):
                row[f"BF10_r{r}"] = jzs_bf10(row["mask_mean_t"], len(y), r)
            row["BF01_r0.707"] = 1 / row["BF10_r0.707"]
            rows.append(row); print({k_: row[k_] for k_ in ("contrast", "roi", "N", "peak_abs_t_signed", "p_fwe_bonf3",
                                                            "mask_mean_dz", "BF01_r0.707")}, flush=True)
    R = pd.DataFrame(rows)
    p = np.array([R[R.contrast == n].p_fwe_bonf3.min() for n in WIN]); o = np.argsort(p); adj = np.empty(2); mx = 0
    for i, k in enumerate(o):
        mx = max(mx, (2 - i) * p[k]); adj[k] = min(1.0, mx)
    R["p_holm_window"] = R.contrast.map(dict(zip(WIN, adj)))
    R.to_csv(os.path.join(RD, f"EXPLORATORY_{TAG}_h3masks.csv"), index=False)
    pd.DataFrame(dict(test=list(WIN), p_min_bonf3=p, p_holm=adj, holm_m=2)).to_csv(
        os.path.join(RD, f"EXPLORATORY_{TAG}_holm.csv"), index=False)
    json.dump({k: dict(N=len(v), subjects=v) for k, v in subj.items()},
              open(os.path.join(RD, f"EXPLORATORY_{TAG}_subjects.json"), "w"), indent=1)
    # descriptive per-bin time courses
    subs = [s for s in allsubs if all(os.path.exists(G.fl(s, "base", f"E17fir{t}joint", "effect")) for t in ("aware", "unaware"))]
    tc = []
    for roi in H3:
        mk = NiftiMasker(mask_img=G.ROI(roi)).fit()
        B = {t: np.vstack([np.nanmean(mk.transform(G.fl(s, "base", f"E17fir{t}joint", "effect")), 1) for s in subs])
             for t in ("aware", "unaware")}
        for name, M in dict(B, aware_minus_unaware=B["aware"] - B["unaware"]).items():
            for b in range(NBIN):
                x = M[:, b]; x = x[np.isfinite(x)]
                tc.append(dict(roi=roi, series=name, bin=b, t_start_s=b * BINW, t_mid_s=b * BINW + 1, N=len(x),
                               mean=float(x.mean()), se=float(x.std(ddof=1) / np.sqrt(len(x)))))
    tc = pd.DataFrame(tc); tc.to_csv(os.path.join(RD, f"EXPLORATORY_{TAG}_timecourse_h3masks.csv"), index=False)
    print(R[["contrast", "roi", "N", "peak_abs_t_signed", "p_fwe_bonf3", "p_holm_window", "mask_mean_dz", "BF01_r0.707"]].to_string())
    plot(tc)


def plot(tc):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    rois = list(dict.fromkeys(tc.roi))
    fig, ax = plt.subplots(2, len(rois), figsize=(4.2 * len(rois), 6.5), sharex=True)
    for j, roi in enumerate(rois):
        for row, sers in enumerate((("aware", "unaware"), ("aware_minus_unaware",))):
            a = ax[row, j]
            for s, c in zip(sers, ("#c0392b", "#2471a3") if row == 0 else ("#444444",)):
                d = tc[(tc.roi == roi) & (tc.series == s)]
                a.plot(d.t_mid_s, d["mean"], color=c, label=s.replace("_", " "))
                a.fill_between(d.t_mid_s, d["mean"] - d.se, d["mean"] + d.se, color=c, alpha=.2)
            for lo, hi in ((0, 6), (12, 18)):
                a.axvspan(lo, hi, color="0.9", zorder=0)
            for x, ls in ((4.5, ":"), (9.5, "--"), (17.5, "-.")):
                a.axvline(x, color="k", ls=ls, lw=.7)
            a.axhline(0, color="k", lw=.5); a.set_title(roi.replace("caren_", "") if row == 0 else ""); a.legend(fontsize=7)
            if row == 1:
                a.set_xlabel("s from epoch onset")
        ax[0, 0].set_ylabel("FIR beta (PSC; no implicit baseline)"); ax[1, 0].set_ylabel("aware − unaware (PSC)")
    fig.suptitle("EXPLORATORY E17: FIR by outcome (mean ± SE). Shaded: pre [0, 6) and post [12, 18) windows; "
                 "ramp 4.5 s, step 9.5 s, shortest epoch end 17.5 s", fontsize=9)
    fig.tight_layout()
    fig.savefig(os.path.join(g.REPO, "Figures", f"EXPLORATORY_{TAG}_fir_outcome.png"), dpi=130)


if __name__ == "__main__":
    a = sys.argv[1]
    {"qc": qc, "subject": lambda: subject(sys.argv[2]), "group": group}[a]()
