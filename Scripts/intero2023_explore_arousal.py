#!/usr/bin/env python
"""
intero2023_explore_arousal.py -- EXPLORATORY E16b (deviations.md, "After the update", 2026-11-28):
arousal as a parametric modulator (plan §7 and §10: "fitted in a separate model of the same form as
Model B, never added to A or C"). The behaviour (E16a) is Scripts/intero2023_explore_arousal.R.

  python Scripts/intero2023_explore_arousal.py qc              # label-free design QC: rank, VIF, N (no BOLD)
  python Scripts/intero2023_explore_arousal.py subject <sub>   # first levels (all three models)
  python Scripts/intero2023_explore_arousal.py group           # group tests in the H3 masks + whole brain
  python Scripts/intero2023_explore_arousal.py holm            # Holm x2 over primary and secondary

Models (per run; 6 mm, group mask, PSC per run, AR(1), SPM + derivative, nuisance sheet, drift none):
  PRIMARY  E16arousal     Model B's form (twomodel_qc.model_b with trial set = all paced epochs incl. No
                          Change) with the arousal modulator `arousal_pm` in place of `conf_pm`: arousal (1-7)
                          mean-centred within run over the modelled paced trials.
  SECONDARY E16freearousal E15(a)'s form: registered Model A + `free_arousal_pm` on the free epochs (free-
                          epoch arousal, centred within run).
  SENSITIVITY E16arousaladj / E16confadj: Model B's form with BOTH conf_pm and arousal_pm (each centred within
                          run over the modelled paced trials); collinearity reported.
Run rule (E15's, fixed before any fit), per modulator: >= 3 rated epochs, >= 2 distinct values, full-rank
design, VIF(modulator) <= 10 (the sensitivity model needs both modulators to pass). Participant estimate:
precision-weighted FFX over the eligible runs (as H2).
Group: nilearn sign-flip permutation, voxel max-t within each H3 mask (CAREN AInsL, AInsR, dACC), 10,000
permutations, seed 20261128, TWO-sided, Bonferroni x3; mask-mean dz, t; JZS BF10/BF01 (r .5, .707, 1.0).
Whole brain (primary and secondary, descriptive): two-sided cluster FWE, cluster-forming p < .001 per tail.
Holm x2: primary and secondary, each entering as its smallest Bonferroni-x3 mask p.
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
TAG = "E16"
H3 = ["caren_AInsL", "caren_AInsR", "caren_dACC"]
VIF_MAX, MIN_RATED = 10.0, 3
SEED = 20261128
MODELS = {"E16arousal": "primary", "E16freearousal": "secondary", "E16arousaladj": "sensitivity",
          "E16confadj": "sensitivity (descriptive)"}


def _pm(rows, col, name):
    x = pd.to_numeric(rows[col], errors="coerce")
    ok = x.notna()
    r = rows[ok]; x = x[ok]
    info = dict(n=int(len(x)), n_distinct=int(x.nunique()), sd=float(x.std()) if len(x) > 1 else np.nan)
    part = None
    if len(x) >= 2 and x.std() > 0:
        part = r[["onset", "duration"]].assign(trial_type=name, modulation=(x - x.mean()).values)
    return part, info


def designs(ev, cf, n):
    """Returns {model: (design, info)} for the three E16 designs of one run."""
    paced = ev[ev.condition.isin(q.PACED_MOD)]
    other = ev[~ev.condition.isin(q.PACED_MOD)][["onset", "duration", "condition"]] \
        .rename(columns={"condition": "trial_type"}).assign(modulation=1.0)
    trial = paced[["onset", "duration"]].assign(trial_type="trial", modulation=1.0)
    a_part, a_info = _pm(paced, "arousal", "arousal_pm")
    c_part, c_info = _pm(paced, "confidence", "conf_pm")
    out = {}
    out["B_arousal"] = (q.design(pd.concat([other, trial] + ([a_part] if a_part is not None else []),
                                           ignore_index=True), cf, n), dict(arousal=a_info))
    out["B_both"] = (q.design(pd.concat([other, trial] + [p for p in (a_part, c_part) if p is not None],
                                        ignore_index=True), cf, n), dict(arousal=a_info, confidence=c_info))
    base = ev[["onset", "duration", "condition"]].rename(columns={"condition": "trial_type"}).assign(modulation=1.0)
    f_part, f_info = _pm(ev[ev.condition == "free"], "arousal", "free_arousal_pm")
    out["A_free"] = (q.design(pd.concat([base] + ([f_part] if f_part is not None else []), ignore_index=True), cf, n),
                     dict(free_arousal=f_info))
    return out


def run_qc(sub, r):
    from intero2023_explore_fir import vif, rank_def
    n = int(r.n_vol)
    ev, cf, _ = g.read_run_physio(sub, r.bids_entity, n, [])
    D = designs(ev, cf, n)
    rec = dict(subject=sub, entity=r.bids_entity)
    ok = lambda inf: inf["n"] >= MIN_RATED and inf["n_distinct"] >= 2

    def check(model, pms, infos, prefix):
        dm = D[model][0]
        has = all(p in dm.columns for p in pms)
        rd = int(rank_def(dm))
        v = vif(dm, pms) if has else {}
        for p, inf in zip(pms, infos):
            rec[f"{prefix}_{p}_n"] = inf["n"]; rec[f"{prefix}_{p}_n_distinct"] = inf["n_distinct"]
            rec[f"{prefix}_{p}_vif"] = v.get(p, np.nan)
        rec[f"{prefix}_rank_deficient"] = rd
        el = has and not rd and all(ok(i) for i in infos) and all(v.get(p, np.inf) <= VIF_MAX for p in pms)
        rec[f"{prefix}_eligible"] = bool(el)
        return el
    check("B_arousal", ["arousal_pm"], [D["B_arousal"][1]["arousal"]], "B")
    check("A_free", ["free_arousal_pm"], [D["A_free"][1]["free_arousal"]], "F")
    el = check("B_both", ["arousal_pm", "conf_pm"], [D["B_both"][1]["arousal"], D["B_both"][1]["confidence"]], "J")
    dmj = D["B_both"][0]
    rec["J_r_arousal_conf"] = float(np.corrcoef(dmj.arousal_pm, dmj.conf_pm)[0, 1]) \
        if {"arousal_pm", "conf_pm"} <= set(dmj.columns) else np.nan
    pa = ev[ev.condition.isin(q.PACED_MOD)]
    a = pd.to_numeric(pa.arousal, errors="coerce"); c = pd.to_numeric(pa.confidence, errors="coerce")
    rec["J_r_ratings"] = float(np.corrcoef(a, c)[0, 1]) if a.std() > 0 and c.std() > 0 else np.nan
    return rec, D


def qc():
    man = g.run_list(); rows = [run_qc(r.subject, r)[0] for r in man.itertuples()]
    d = pd.DataFrame(rows)
    d.to_csv(os.path.join(RD, f"EXPLORATORY_{TAG}_design_qc_runs.csv"), index=False)
    for p, lab in (("B", "primary (Model B form, arousal)"), ("F", "secondary (free-epoch arousal)"),
                   ("J", "sensitivity (confidence + arousal)")):
        el = d[d[f"{p}_eligible"]]
        print(f"{lab}: runs eligible {len(el)} of {len(d)}; participants {el.subject.nunique()} of {d.subject.nunique()}; "
              f"rank-deficient {int(d[f'{p}_rank_deficient'].sum())}")
        vc = [c for c in d.columns if c.startswith(p + "_") and c.endswith("_vif")]
        print(d.loc[d[f"{p}_eligible"], vc].describe().round(3).to_string())
    print("not eligible (primary):", d.loc[~d.B_eligible, ["subject", "entity", "B_arousal_pm_n", "B_arousal_pm_n_distinct"]].to_string())
    print("not eligible (secondary):", d.loc[~d.F_eligible, ["subject", "entity", "F_free_arousal_pm_n", "F_free_arousal_pm_n_distinct"]].to_string())
    el = d[d.J_eligible]
    print("joint: r(arousal_pm, conf_pm) design columns: median %.3f, IQR [%.3f, %.3f], max |r| %.3f"
          % (el.J_r_arousal_conf.median(), el.J_r_arousal_conf.quantile(.25), el.J_r_arousal_conf.quantile(.75),
             el.J_r_arousal_conf.abs().max()))


def subject(sub):
    from nilearn.maskers import NiftiMasker
    from nilearn.glm.first_level.first_level import mean_scaling
    from intero2023_firstlevel import fit, ffx
    man = g.run_list(); runs = man[man.subject == sub]; assert len(runs), sub
    od = os.path.join(g.OUT, "firstlevel", sub); os.makedirs(od, exist_ok=True)
    todo = []
    for r in runs.itertuples():
        rec, D = run_qc(sub, r)
        if rec["B_eligible"] or rec["F_eligible"] or rec["J_eligible"]:
            todo.append((r, rec, D))
    if not todo:
        print(sub, "no eligible run"); return
    masker = NiftiMasker(mask_img=g.GROUP_MASK, smoothing_fwhm=6, standardize=False).fit()
    pairs = {k: [] for k in MODELS}; log = dict(subject=sub, runs=[])
    for r, rec, D in todo:
        Y = masker.transform(g.bold_path(sub, r.bids_entity)); assert Y.shape[0] == int(r.n_vol)
        Y, _ = mean_scaling(Y, axis=0)
        rl = dict(entity=r.bids_entity, models=[])
        for flag, model, specs in (("B_eligible", "B_arousal", {"E16arousal": {"arousal_pm": 1.0}}),
                                   ("F_eligible", "A_free", {"E16freearousal": {"free_arousal_pm": 1.0}}),
                                   ("J_eligible", "B_both", {"E16arousaladj": {"arousal_pm": 1.0},
                                                             "E16confadj": {"conf_pm": 1.0}})):
            if not rec[flag]:
                continue
            out, dof = fit(Y, D[model][0], specs)
            for con, (e, v) in out.items():
                if not (v > 0).all():
                    raise ValueError(f"{sub} {r.bids_entity} {con}: non-positive variances")
                pairs[con].append((e, v))
            rl["models"].append(dict(model=model, dof=dof, n_reg=D[model][0].shape[1]))
        log["runs"].append(rl)
    for con, pr in pairs.items():
        if not pr:
            continue
        e, v = ffx(pr)
        for arr, kind in ((e, "effect"), (v, "variance")):
            g.save_float32(masker.inverse_transform(arr), os.path.join(od, f"{sub}_var-base_con-{con}_{kind}.nii.gz"))
        log[con] = len(pr)
    json.dump(log, open(os.path.join(od, f"{sub}_e16.json"), "w"))
    print(sub, "done", {k: len(v) for k, v in pairs.items()}, flush=True)


def group():
    import nibabel as nib
    from nilearn.maskers import NiftiMasker
    from nilearn.glm.second_level import non_parametric_inference
    import intero2023_group as G
    from intero2023_explore_awareness import jzs_bf10
    man = g.run_list(); allsubs = sorted(man.subject.unique()); rows = []; subj = {}
    for con, role in MODELS.items():
        subs = [s for s in allsubs if os.path.exists(G.fl(s, "base", con, "effect"))]
        files = [G.fl(s, "base", con, "effect") for s in subs]
        imgs = [nib.load(f) for f in files]
        dm = pd.DataFrame({"intercept": np.ones(len(files))})
        subj[con] = subs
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
            tt = stats.ttest_1samp(y, 0)
            se = y.std(ddof=1) / np.sqrt(len(y)); tc = stats.t.ppf(.975, len(y) - 1)
            row = dict(analysis=f"EXPLORATORY {TAG}b", contrast=con, role=role, roi=roi, N=len(files),
                       peak_abs_t_signed=round(float(tv[k]), 3),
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
        if role in ("primary", "secondary"):
            od = os.path.join(g.OUT, "group", f"EXPLORATORY_{TAG}_{con}"); os.makedirs(od, exist_ok=True)
            wb = non_parametric_inference(files, design_matrix=dm, second_level_contrast="intercept",
                                          mask=g.GROUP_MASK, n_perm=G.N_PERM, two_sided_test=True,
                                          threshold=0.002, random_state=SEED, n_jobs=G.N_JOBS)
            for kk in ("t", "logp_max_size"):
                g.save_float32(wb[kk], os.path.join(od, f"wholebrain_{kk}.nii.gz"))
            cl = G.cluster_table(wb["t"], wb["logp_max_size"], len(files) - 1)
            cl.to_csv(os.path.join(RD, f"EXPLORATORY_{TAG}_{con}_wholebrain.csv"), index=False)
            print(con, "whole brain:", cl.head(8).to_string() if len(cl) else "no cluster", flush=True)
    pd.DataFrame(rows).to_csv(os.path.join(RD, f"EXPLORATORY_{TAG}_h3masks.csv"), index=False)
    json.dump({k: dict(N=len(v), subjects=v) for k, v in subj.items()},
              open(os.path.join(RD, f"EXPLORATORY_{TAG}_subjects.json"), "w"), indent=1)


def holm():
    A = pd.read_csv(os.path.join(RD, f"EXPLORATORY_{TAG}_h3masks.csv"))
    fam = [(f"{con} ({role}), smallest Bonferroni x3 mask p", float(A[A.contrast == con].p_fwe_bonf3.min()))
           for con, role in MODELS.items() if role in ("primary", "secondary")]
    p = np.array([x for _, x in fam]); o = np.argsort(p); adj = np.empty(len(p)); mx = 0
    for i, k in enumerate(o):
        mx = max(mx, (len(p) - i) * p[k]); adj[k] = min(1.0, mx)
    H = pd.DataFrame(dict(test=[n for n, _ in fam], p=p, p_holm=adj, holm_m=len(p)))
    H.to_csv(os.path.join(RD, f"EXPLORATORY_{TAG}_holm.csv"), index=False); print(H.to_string())


if __name__ == "__main__":
    a = sys.argv[1]
    {"qc": qc, "subject": lambda: subject(sys.argv[2]), "group": group, "holm": holm}[a]()
