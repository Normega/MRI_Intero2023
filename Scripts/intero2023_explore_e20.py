#!/usr/bin/env python
"""
intero2023_explore_e20.py -- EXPLORATORY E20a/b (Preregistration/deviations.md, 2026-11-29; logged
and committed f220e7f before any value): do the awareness and confidence signals survive at equal
breathing depth?

  python Scripts/intero2023_explore_e20.py qc               # label-free: eligibility, VIF, rank (no BOLD)
  python Scripts/intero2023_explore_e20.py subject <sub>    # first levels
  python Scripts/intero2023_explore_e20.py group            # H3-mask tests, adjusted vs unadjusted

Breath PMs: per paced epoch, log depth and log rate from $OUT/e20/epoch_breath.csv
(intero2023_explore_e20_breath.R; E16a's measures), centred within run over the usable paced
epochs; unusable paced epochs get 0. Run rule: >= 80% of PACED_MOD epochs usable ("strict"
sensitivity: 100%). PMs are named depth_pm / rate_pm, so the H3 joint design keeps them run-specific.

Maps ($OUT/firstlevel/<sub>/<sub>_var-base_con-<name>_{effect,variance}.nii.gz), each with a strict twin
suffixed "S":
  E20awadj / E20awunadj        H3 joint Model A (+ depth_pm, rate_pm) aware - unaware, same runs
  E20confadj / E20confunadj    E16 sensitivity design (conf_pm + arousal_pm) (+ depth_pm, rate_pm): conf_pm
  E20confBadj / E20confBunadj  Model B (conf_pm) (+ depth_pm, rate_pm): conf_pm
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
OD = os.path.join(g.OUT, "e20")
H3 = ["caren_AInsL", "caren_AInsR", "caren_dACC"]
VIF_MAX, COVER, SEED = 10.0, 0.8, 20261128
C2 = {"paced_aware": 1.0, "paced_unaware": -1.0}
PAIRS = [("E20awadj", "E20awunadj"), ("E20confadj", "E20confunadj"), ("E20confBadj", "E20confBunadj")]


def breath():
    E = pd.read_csv(os.path.join(OD, "epoch_breath.csv"))
    return E[E.trial_type == "paced_breathing"].set_index(["subject", "bids_entity", "epoch_index"])


def breath_pms(sub, ent, ev, E):
    """depth_pm / rate_pm event frames over the PACED_MOD epochs; coverage."""
    p = ev[ev.condition.isin(q.PACED_MOD)].copy()
    idx = [(sub, ent, int(k)) for k in p.epoch_index]
    sub_E = E.reindex(idx)
    u = sub_E.usable.fillna(False).astype(bool).values
    parts = []
    for col, name in (("log_amp", "depth_pm"), ("log_rate", "rate_pm")):
        x = sub_E[col].values.astype(float)
        m = np.where(u, x - (x[u].mean() if u.any() else 0.0), 0.0)
        parts.append(p[["onset", "duration"]].assign(trial_type=name, modulation=m))
    return parts, float(u.mean()) if len(u) else 0.0


def run_designs(sub, r, E):
    """All E20 designs for one run, with QC info."""
    from intero2023_explore_arousal import _pm
    from intero2023_explore_fir import vif, rank_def
    n = int(r.n_vol)
    ev, cf, _ = g.read_run_physio(sub, r.bids_entity, n, [])
    bp, cover = breath_pms(sub, r.bids_entity, ev, E)
    base = ev[["onset", "duration", "condition"]].rename(columns={"condition": "trial_type"}).assign(modulation=1.0)
    paced = ev[ev.condition.isin(q.PACED_MOD)]
    other = ev[~ev.condition.isin(q.PACED_MOD)][["onset", "duration", "condition"]] \
        .rename(columns={"condition": "trial_type"}).assign(modulation=1.0)
    trial = paced[["onset", "duration"]].assign(trial_type="trial", modulation=1.0)
    a_part, a_info = _pm(paced, "arousal", "arousal_pm")
    c_part, c_info = _pm(paced, "confidence", "conf_pm")
    D = {}
    D["A_unadj"] = q.design(base, cf, n)
    D["A_adj"] = q.design(pd.concat([base] + bp, ignore_index=True), cf, n)
    if a_part is not None and c_part is not None:
        D["J_unadj"] = q.design(pd.concat([other, trial, c_part, a_part], ignore_index=True), cf, n)
        D["J_adj"] = q.design(pd.concat([other, trial, c_part, a_part] + bp, ignore_index=True), cf, n)
    if c_part is not None:
        D["B_unadj"] = q.design(pd.concat([other, trial, c_part], ignore_index=True), cf, n)
        D["B_adj"] = q.design(pd.concat([other, trial, c_part] + bp, ignore_index=True), cf, n)
    rec = dict(subject=sub, entity=r.bids_entity, cover=cover, n_paced=len(paced),
               n_aware=int((ev.condition == "paced_aware").sum()), n_unaware=int((ev.condition == "paced_unaware").sum()))
    for k, dm in D.items():
        rec[f"{k}_rankdef"] = bool(rank_def(dm))
        if k.endswith("_adj"):
            v = vif(dm, ["depth_pm", "rate_pm", "conf_pm", "arousal_pm"])
            for p_, val in v.items():
                rec[f"{k}_vif_{p_}"] = val
            rec[f"{k}_vif_ok"] = all(x <= VIF_MAX for x in v.values()) and {"depth_pm", "rate_pm"} <= set(v)
    return D, rec, ev


def eligibility(rec, J, B):
    """Per run: which E20 families it enters (adjusted and unadjusted share the rule)."""
    ok = rec["cover"] >= COVER
    s = dict(A=ok and rec["A_adj_vif_ok"] and not rec["A_adj_rankdef"] and not rec["A_unadj_rankdef"],
             J=ok and (rec["subject"], rec["entity"]) in J and rec.get("J_adj_vif_ok", False)
             and not rec.get("J_adj_rankdef", True),
             B=ok and (rec["subject"], rec["entity"]) in B and rec.get("B_adj_vif_ok", False)
             and not rec.get("B_adj_rankdef", True))
    s["strict"] = rec["cover"] >= 1.0
    return s


def qc_tables():
    Q = pd.read_csv(os.path.join(RD, "EXPLORATORY_E16_design_qc_runs.csv"))
    J = set(map(tuple, Q[Q.J_eligible][["subject", "entity"]].values))
    B = set(map(tuple, Q[Q.B_eligible][["subject", "entity"]].values))
    h3 = pd.read_csv(os.path.join(g.REPO, "Data", "h3_sets.csv")); H3set = set(h3.subject[h3.in_H3])
    return J, B, H3set


def qc():
    E = breath(); J, B, H3set = qc_tables(); rows = []
    for r in g.run_list().itertuples():
        _, rec, _ = run_designs(r.subject, r, E)
        rec.update({f"el_{k}": v for k, v in eligibility(rec, J, B).items()})
        rows.append(rec)
    d = pd.DataFrame(rows)
    d["in_H3"] = d.subject.isin(H3set)
    os.makedirs(OD, exist_ok=True); d.to_csv(os.path.join(OD, "e20_design_qc_runs.csv"), index=False)
    out = []
    for fam, extra in (("A", d.in_H3), ("J", True), ("B", True)):
        for strict in (False, True):
            e = d[d[f"el_{fam}"] & extra & (d.el_strict if strict else True)]
            if fam == "A":
                gp = e.groupby("subject")[["n_aware", "n_unaware"]].sum()
                keep = gp[(gp.n_aware > 0) & (gp.n_unaware > 0)].index; e = e[e.subject.isin(keep)]
            vc = [c for c in d.columns if c.startswith(f"{fam}_adj_vif_")]
            out.append(dict(family=fam, strict=strict, runs=len(e), participants=e.subject.nunique(),
                            dropped_vif_or_rank=int((d.cover >= COVER).sum() - d[f"el_{fam}"].sum()) if fam == "A" else np.nan,
                            **{f"max_{c}": float(e[c].max()) for c in vc}))
    O = pd.DataFrame(out); O.to_csv(os.path.join(RD, "EXPLORATORY_E20_design_qc.csv"), index=False)
    print(O.round(2).to_string())


def subject(sub):
    from nilearn.maskers import NiftiMasker
    from nilearn.glm.first_level.first_level import mean_scaling
    from intero2023_firstlevel import fit, ffx
    import intero2023_h3_joint_qc as hj
    E = breath(); J, B, H3set = qc_tables()
    man = g.run_list(); runs = man[man.subject == sub]
    od = os.path.join(g.OUT, "firstlevel", sub)
    todo = []
    for r in runs.itertuples():
        D, rec, ev = run_designs(sub, r, E)
        el = eligibility(rec, J, B)
        if el["A"] or el["J"] or el["B"]:
            todo.append((r, D, rec, el))
    if not todo:
        print(sub, "no eligible run"); return
    masker = NiftiMasker(mask_img=g.GROUP_MASK, smoothing_fwhm=6, standardize=False).fit()
    per = {}; joint = {"": [], "S": []}; log = dict(subject=sub, runs=[])

    def save(arr, con, kind):
        if kind == "variance" and not (arr > 0).all():
            raise ValueError(f"{sub} {con}: non-positive variances")
        g.save_float32(masker.inverse_transform(arr), os.path.join(od, f"{sub}_var-base_con-{con}_{kind}.nii.gz"))
    for r, D, rec, el in todo:
        Y = masker.transform(g.bold_path(sub, r.bids_entity)); assert Y.shape[0] == int(r.n_vol)
        Y, _ = mean_scaling(Y, axis=0)
        sfx = ["", "S"] if el["strict"] else [""]
        if el["A"] and sub in H3set:
            for s in sfx:
                joint[s].append((Y, D["A_unadj"], D["A_adj"], rec))
        for fam, con in (("J", "E20conf"), ("B", "E20confB")):
            if not el[fam]:
                continue
            for adj in ("adj", "unadj"):
                out, _ = fit(Y, D[f"{fam}_{adj}"], {"c": {"conf_pm": 1.0}})
                for s in sfx:
                    per.setdefault(f"{con}{adj}{s}", []).append(out["c"])
        log["runs"].append(dict(entity=r.bids_entity, **{k: bool(v) for k, v in el.items()}, cover=rec["cover"]))
    for con, pr in per.items():
        e, v = ffx(pr); save(e, con, "effect"); save(v, con, "variance"); log[con] = len(pr)
    for s, parts in joint.items():
        if not parts or sum(p[3]["n_aware"] for p in parts) == 0 or sum(p[3]["n_unaware"] for p in parts) == 0:
            continue
        Yj = np.vstack([p[0] for p in parts])
        for adj, k in (("unadj", 1), ("adj", 2)):
            Jd = hj.build_joint_design([p[k] for p in parts])
            out, dof = fit(Yj, Jd, {"C2joint": C2})
            if "C2joint" in out:
                e, v = out["C2joint"]; save(e, f"E20aw{adj}{s}", "effect"); save(v, f"E20aw{adj}{s}", "variance")
                log[f"E20aw{adj}{s}"] = len(parts)
    json.dump(log, open(os.path.join(od, f"{sub}_e20.json"), "w"))
    print(sub, "done", {k: v for k, v in log.items() if k.startswith("E20")}, flush=True)


def group():
    import nibabel as nib
    from nilearn.maskers import NiftiMasker
    from nilearn.glm.second_level import non_parametric_inference
    import intero2023_group as G
    from intero2023_explore_awareness import jzs_bf10
    allsubs = sorted(g.run_list().subject.unique()); rows = []; mm = {}; subj = {}
    for s in ("", "S"):
        for a, b in PAIRS:
            for con in (a + s, b + s):
                subs = [x for x in allsubs if os.path.exists(G.fl(x, "base", con, "effect"))]
                files = [G.fl(x, "base", con, "effect") for x in subs]; subj[con] = subs
                imgs = [nib.load(f) for f in files]
                dm = pd.DataFrame({"intercept": np.ones(len(files))})
                for roi in H3:
                    rmask = nib.load(G.ROI(roi)).get_fdata() > 0
                    lp = non_parametric_inference(imgs, design_matrix=dm, second_level_contrast="intercept",
                                                  mask=G.ROI(roi), n_perm=G.N_PERM, two_sided_test=True,
                                                  random_state=SEED, n_jobs=G.N_JOBS)
                    tmap = G.ols_t(imgs, dm, "intercept", G.ROI(roi))
                    lpv = lp.get_fdata()[rmask]; tv = tmap.get_fdata()[rmask]
                    k = int(np.nanargmax(np.abs(tv))); ijk = np.argwhere(rmask)[k]
                    pmin = float(10 ** -np.nanmax(lpv))
                    mk = NiftiMasker(mask_img=G.ROI(roi)).fit()
                    y = pd.Series([mk.transform(f).mean() for f in files], index=subs); mm[(con, roi)] = y
                    tt = stats.ttest_1samp(y, 0); se = y.std(ddof=1) / np.sqrt(len(y)); tc = stats.t.ppf(.975, len(y) - 1)
                    row = dict(analysis="EXPLORATORY E20", map=con, strict=bool(s), roi=roi, N=len(files),
                               peak_abs_t_signed=round(float(tv[k]), 3),
                               peak_mni=[round(float(c), 1) for c in nib.affines.apply_affine(tmap.affine, ijk)],
                               p_fwe=pmin, p_fwe_bonf3=min(1.0, 3 * pmin), n_vox_p_lt_05=int((lpv > -np.log10(.05)).sum()),
                               mask_mean=float(y.mean()), ci_lo=float(y.mean() - tc * se), ci_hi=float(y.mean() + tc * se),
                               mask_mean_dz=float(y.mean() / y.std(ddof=1)), mask_mean_t=float(tt.statistic),
                               mask_mean_p=float(tt.pvalue), BF01_r0707=1 / jzs_bf10(tt.statistic, len(y), 0.707),
                               n_perm=G.N_PERM, seed=SEED)
                    rows.append(row)
                    print({kk: (round(v, 4) if isinstance(v, float) else v) for kk, v in row.items()
                           if kk in ("map", "roi", "N", "peak_abs_t_signed", "p_fwe_bonf3", "mask_mean", "mask_mean_dz")}, flush=True)
    pd.DataFrame(rows).to_csv(os.path.join(RD, "EXPLORATORY_E20_h3masks.csv"), index=False)
    pr = []
    for s in ("", "S"):
        for a, b in PAIRS:
            for roi in H3:
                ya, yb = mm[(a + s, roi)], mm[(b + s, roi)]
                ix = ya.index.intersection(yb.index); dd = ya[ix] - yb[ix]
                se = dd.std(ddof=1) / np.sqrt(len(dd)); tc = stats.t.ppf(.975, len(dd) - 1)
                ratio = ya[ix].mean() / yb[ix].mean()
                pr.append(dict(adjusted=a + s, unadjusted=b + s, roi=roi, N=len(ix), mean_adj=ya[ix].mean(),
                               mean_unadj=yb[ix].mean(), diff=dd.mean(), ci_lo=dd.mean() - tc * se,
                               ci_hi=dd.mean() + tc * se, kept_share=ratio,
                               survives=bool(ratio >= 0.5 and (dd.mean() - tc * se) > -yb[ix].mean()
                                             if yb[ix].mean() > 0 else ratio >= 0.5 and (dd.mean() + tc * se) < -yb[ix].mean()),
                               r_adj_unadj=float(np.corrcoef(ya[ix], yb[ix])[0, 1])))
    P = pd.DataFrame(pr); P.to_csv(os.path.join(RD, "EXPLORATORY_E20_paired.csv"), index=False)
    print(P.round(4).to_string())
    json.dump({k: dict(N=len(v), subjects=v) for k, v in subj.items()},
              open(os.path.join(RD, "EXPLORATORY_E20_subjects.json"), "w"), indent=1)


if __name__ == "__main__":
    {"qc": qc, "subject": lambda: subject(sys.argv[2]), "group": group}[sys.argv[1]]()
