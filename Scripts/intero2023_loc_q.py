#!/usr/bin/env python
"""
intero2023_loc_q.py -- EXPLORATORY LOC-Q (Preregistration/localizer_deviations.md, 2026-12-01): recovering excluded
runs (Siemens PMU respiration) and blocks (breath-detection-free measures) for the block breathing model; within-block
split-half reliability of block depth (input to LOC-P).

  python Scripts/intero2023_loc_q.py physio   # PMU index / decode / gates / polarity / block measures; detection-free
                                              # measures; split-half reliability
  python Scripts/intero2023_loc_q.py betas    # LSA block betas (LOC-G model) for the PMU-recovered runs
  Rscript Scripts/intero2023_loc_pq_mixed.R   # pooled S0 / S1 / S2 models

PMU log paths and per-block tables stay outside the repo ($OUT/loc_c3/locq/). Group counts: Analysis/results/.
"""
import os, sys, glob, json, warnings
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import intero2023_loc_common as L
g = L.g
warnings.simplefilter("ignore")

OD = os.path.join(g.OUT, "loc_c3", "locq")
RD = os.path.join(g.REPO, "Analysis", "results")
PMU_DIR = os.environ.get("INTERO_PMU_PULS", "/media/normega/FB_Cluster_Data/intero2024/sourcedata/physio/pmu_puls")
FS_IN, FS_OUT, CAL, PMU_MAX = 400.0, 50.0, 0.62, 4095
MIN_COVER, MAX_SAT, MIN_BREATHS = 0.95, 0.10, 20
SKIP = 3.0
CONDS = ["intero", "extero", "match"]


def resp_index(runs):
    import intero2023_loc_pulse as P
    files = sorted(glob.glob(os.path.join(PMU_DIR, "**", "*.resp"), recursive=True))
    F = pd.DataFrame([dict(path=f, pid=P.pid_of(os.path.relpath(f, PMU_DIR)), **P.pmu_read(f, footer_only=True))
                      for f in files])
    rows = []
    for r in runs.itertuples():
        pid = int(r.subject.split("-")[1]); acq = P.acq_seconds(r.subject, r.run)
        c = F[(F.pid == pid) & (F.mdh_start_ms / 1000 <= acq) & (F.mdh_stop_ms / 1000 >= acq)] if np.isfinite(acq) else F.iloc[:0]
        row = dict(subject=r.subject, run=int(r.run), n_vol=int(r.n_vol), n_candidates=len(c))
        if len(c) == 1:
            row.update(path=c.path.iloc[0], offset_s=acq - c.mdh_start_ms.iloc[0] / 1000 + CAL)
        rows.append(row)
    return pd.DataFrame(rows), len(F)


def pmu_segment(path, offset, n_vol):
    import intero2023_loc_pulse as P
    from scipy.signal import resample_poly
    p = P.pmu_read(path)
    x = p["signal"].astype(float)
    i0 = int(round(offset * FS_IN)); n = int(round(n_vol * g.TR * FS_IN))
    seg = x[max(i0, 0):i0 + n]
    cover = len(seg) / n if i0 >= 0 else 0.0
    sat = float(((seg <= 0) | (seg >= PMU_MAX)).mean()) if len(seg) else 1.0
    y = resample_poly(seg, 1, int(FS_IN / FS_OUT)) if len(seg) else seg
    return y, cover, sat


def polarity_from_match(segs, blocks):
    """Per-participant polarity from Match blocks vs the pacer, step-1 rule (|mean r| >= .30)."""
    import intero2023_localizer_qc as qc
    rows = []
    for (sub, run), x in segs.items():
        xf = qc.bandpass(x, FS_OUT); t = np.arange(len(xf)) / FS_OUT
        for b in blocks[(blocks.subject == sub) & (blocks.run == run) & (blocks.trial_type == "match")].itertuples():
            w = (t >= b.onset + qc.ENTRAIN_SKIP_S) & (t < b.onset + b.duration)
            if w.sum() < 10 * FS_OUT:
                continue
            best = None
            for lag in np.arange(0, 2.51, 0.25):
                rr, _ = qc.pacer_radius(t[w] - lag, b.onset, b.half_cycle_s)
                cc = np.corrcoef(xf[w], rr)[0, 1]
                if best is None or abs(cc) > abs(best):
                    best = cc
            rows.append(dict(subject=sub, r=best))
    if not rows:
        return {}
    ps = pd.DataFrame(rows).groupby("subject").r.mean()
    return {k: (int(np.sign(v)) if abs(v) >= qc.POL_MIN_R else 0) for k, v in ps.items()}


def block_measures(xf, bt, b):
    on, off = b.onset + SKIP, b.onset + b.duration
    inb = bt[(bt.t_in >= on) & (bt.t_end <= off)]
    t = np.arange(len(xf)) / FS_OUT
    w = xf[(t >= on) & (t < off)]
    dz = w - w.mean() if len(w) else w
    cross = int((np.diff(np.sign(dz)) != 0).sum()) if len(w) > 1 else 0
    return dict(n_breaths=len(inb),
                depth_rel_raw=inb.amp.median() if len(inb) >= 2 else np.nan,
                rate_brpm=60 / inb.period.median() if len(inb) >= 2 else np.nan,
                sd_resp=float(w.std()) if len(w) > 10 else np.nan,
                cross_rate=cross / 2 / (off - on) * 60 if len(w) > 10 else np.nan)


def physio():
    import intero2023_localizer_qc as qc
    os.makedirs(OD, exist_ok=True)
    S, _, _ = L.participant_sets()
    G = pd.read_csv(os.path.join(g.OUT, "loc_c3", "block_physio", "block_model_table.csv"))
    gruns = set(map(tuple, G[["subject", "run"]].drop_duplicates().values))
    runs = L.run_list(); runs = runs[runs.subject.isin(S["intero"])]
    cand = runs[[(s, r) not in gruns for s, r in zip(runs.subject, runs.run)]]
    blocks = pd.read_csv(os.path.join(qc.CACHE, "blocks.csv"))
    out = []
    # ---- (a) PMU
    idx, n_files = resp_index(cand)
    idx.to_csv(os.path.join(OD, "resp_index.csv"), index=False)          # log paths: outside the repo
    segs, gate = {}, []
    for r in idx.itertuples():
        rec = dict(subject=r.subject, run=r.run, matched=r.n_candidates == 1)
        if r.n_candidates == 1:
            y, cover, sat = pmu_segment(r.path, r.offset_s, r.n_vol)
            rec.update(cover=cover, sat=sat)
            if cover >= MIN_COVER and sat < MAX_SAT:
                bt = qc.breath_table(qc.bandpass(y, FS_OUT), FS_OUT, 1)
                rec["n_breaths_run"] = len(bt)
                if len(bt) >= MIN_BREATHS:
                    segs[(r.subject, r.run)] = y
        gate.append(rec)
    gate = pd.DataFrame(gate)
    pol = polarity_from_match(segs, blocks)
    gate["polarity"] = gate.subject.map(pol).fillna(0).astype(int)
    gate["kept"] = [((s, r) in segs) and pol.get(s, 0) != 0 for s, r in zip(gate.subject, gate.run)]
    rows = []
    for (sub, run), y in segs.items():
        p = pol.get(sub, 0)
        if not p:
            continue
        xf = qc.bandpass(y, FS_OUT); bt = qc.breath_table(xf, FS_OUT, p)
        amp_run = bt.amp.median()
        B = blocks[(blocks.subject == sub) & (blocks.run == run) & blocks.trial_type.isin(CONDS)]
        for b in B.itertuples():
            if b.trial_type == "intero" and not (b.n_presses >= qc.MIN_PRESSES):
                continue
            m = block_measures(xf, bt, b)
            m["depth_rel"] = m.pop("depth_rel_raw") / amp_run
            rows.append(dict(subject=sub, run=int(run), block_index=int(b.block_index), condition=b.trial_type,
                             source="pmu", **m))
    Pq = pd.DataFrame(rows)
    # ---- (b) detection-free measures and (c) split-half, belt runs of LOC-G
    x_, blocks_, presses, U, seg, POL, polarity = qc.physio_segments()
    rows, sh = [], []
    for (sub, run) in sorted(gruns):
        sg = seg[(sub, run)]
        xf = qc.bandpass(sg["belt"], sg["fs"])
        if sg["fs"] != FS_OUT:
            raise ValueError("belt fs")
        bt = qc.breath_table(xf, FS_OUT, polarity.get(sub, 0) or 1)
        B = blocks[(blocks.subject == sub) & (blocks.run == run) & blocks.trial_type.isin(CONDS)]
        for b in B.itertuples():
            if b.trial_type == "intero" and not (b.n_presses >= qc.MIN_PRESSES):
                continue
            m = block_measures(xf, bt, b)
            rows.append(dict(subject=sub, run=int(run), block_index=int(b.block_index), condition=b.trial_type,
                             source="belt", n_breaths=m["n_breaths"], sd_resp=m["sd_resp"], cross_rate=m["cross_rate"]))
            inb = bt[(bt.t_in >= b.onset + SKIP) & (bt.t_end <= b.onset + b.duration)]
            if len(inb) >= 4:
                sh.append(dict(subject=sub, run=int(run), block_index=int(b.block_index),
                               odd=np.log(inb.amp.values[0::2]).mean(), even=np.log(inb.amp.values[1::2]).mean(),
                               odd_med=np.log(np.median(inb.amp.values[0::2])), even_med=np.log(np.median(inb.amp.values[1::2]))))
    Db = pd.DataFrame(rows)
    Pd = Pq[["subject", "run", "block_index", "condition", "source", "n_breaths", "sd_resp", "cross_rate"]] if len(Pq) else Pq
    D = pd.concat([Db, Pd], ignore_index=True)
    for v, src in (("sd_resp", "c_logsd"), ("cross_rate", "c_logcross")):
        lv = np.log(D[v])
        D[src] = lv - lv.groupby([D.subject, D.run]).transform("mean")
    D.to_csv(os.path.join(OD, "s2_physio.csv"), index=False)
    if len(Pq):
        Pq = Pq[np.isfinite(Pq.depth_rel) & (Pq.depth_rel > 0) & np.isfinite(Pq.rate_brpm)].copy()
        Pq["c_logdepth"] = np.log(Pq.depth_rel) - Pq.groupby(["subject", "run"]).depth_rel.transform(lambda v: np.log(v).mean())
        Pq["c_lograte"] = np.log(Pq.rate_brpm) - Pq.groupby(["subject", "run"]).rate_brpm.transform(lambda v: np.log(v).mean())
        Pq["c_logrvt"] = Pq.c_logdepth + Pq.c_lograte
    Pq.to_csv(os.path.join(OD, "s1_pmu_physio.csv"), index=False)
    H = pd.DataFrame(sh)
    for a, b_ in (("odd", "even"), ("odd_med", "even_med")):
        for c in (a, b_):
            H["c_" + c] = H[c] - H.groupby(["subject", "run"])[c].transform("mean")
    r_mean = np.corrcoef(H.c_odd, H.c_even)[0, 1]; r_med = np.corrcoef(H.c_odd_med, H.c_even_med)[0, 1]
    rel = dict(split_half_r_logmean=r_mean, reliability_logmean=2 * r_mean / (1 + r_mean),
               split_half_r_logmedian=r_med, reliability_logmedian=2 * r_med / (1 + r_med), n_blocks=len(H))
    json.dump(rel, open(os.path.join(OD, "reliability.json"), "w"), indent=1)
    cnt = [dict(item="Intero-set runs not in LOC-G", n=len(cand)), dict(item="PMU .resp files", n=n_files),
           dict(item="candidate runs matched to one .resp log", n=int(gate.matched.sum())),
           dict(item="passed coverage / saturation / breath gates", n=len(segs)),
           dict(item="runs kept (polarity resolved)", n=int(gate.kept.sum())),
           dict(item="participants in kept PMU runs", n=gate[gate.kept].subject.nunique()),
           dict(item="new participants (not in LOC-G)", n=len(set(gate[gate.kept].subject) - set(G.subject))),
           dict(item="PMU blocks with depth and rate (>= 2 breaths)", n=len(Pq)),
           dict(item="S2 blocks (all compliant, detection-free measures)", n=len(D)),
           dict(item="S2 Extero blocks", n=int((D.condition == "extero").sum())),
           dict(item="within-block split-half blocks (>= 4 breaths)", n=len(H))]
    cnt += [dict(item=k, value=v) for k, v in rel.items() if k != "n_blocks"]
    C = pd.DataFrame(cnt)
    C.to_csv(os.path.join(RD, "EXPLORATORY_LOC_Q_recovery.csv"), index=False)
    print(C.to_string())
    print(gate.drop(columns=[]).groupby(["matched", "kept"]).size())


def betas():
    import nibabel as nib
    from joblib import Parallel, delayed
    import intero2023_loc_block_physio as BP
    import intero2023_loc_l as LL
    Pq = pd.read_csv(os.path.join(OD, "s1_pmu_physio.csv"))
    runs = Pq[["subject", "run"]].drop_duplicates().merge(L.run_list(), on=["subject", "run"])
    M, ref = BP.masks()
    _, _ = None, None
    from nilearn import image
    bm = nib.load(g.GROUP_MASK).get_fdata() > 0
    for r in LL.MASKS:
        M[r] = bm & (image.resample_to_img(os.path.join(g.REPO, "ROIs", f"{r}.nii"), ref, interpolation="nearest",
                                           force_resample=True, copy_header=True).get_fdata() > 0)
    U = np.zeros(ref.shape, bool)
    for m in M.values():
        U |= m
    mask_img = nib.Nifti1Image(U.astype(np.uint8), ref.affine, ref.header)
    lin = np.flatnonzero(U.ravel())
    roi_idx = {r: np.flatnonzero(np.isin(lin, np.flatnonzero(m.ravel()))) for r, m in M.items()}
    print("runs", len(runs), {r: len(i) for r, i in roi_idx.items()}, flush=True)
    res = Parallel(n_jobs=8, verbose=2)(delayed(BP.betas_one)(r.subject, int(r.run), int(r.n_vol), mask_img, roi_idx)
                                        for r in runs.itertuples())
    T = pd.DataFrame([x for rr in res for x in rr])
    T = T[[c for c in T.columns if not c.endswith("_var")]]
    T.to_csv(os.path.join(OD, "pmu_block_betas.csv"), index=False)
    print(T.shape)


if __name__ == "__main__":
    {"physio": physio, "betas": betas}[sys.argv[1]]()
