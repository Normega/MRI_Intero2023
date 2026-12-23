#!/usr/bin/env python
"""
intero2023_explore_e36.py -- EXPLORATORY E36 (Preregistration/deviations.md, 2026-12-23): recovering participants for the
breathing-adjusted Paced - Free test (E21), with breathing measures that need no breath detection.

  Rscript Scripts/intero2023_explore_e36_belt.R      # belt traces, scan window
  python  Scripts/intero2023_explore_e36.py physio   # epoch measures, sources, validation (breathing only)
  python  Scripts/intero2023_explore_e36.py betas    # E21 epoch betas for every run in T2; check against E21 / E23
  Rscript Scripts/intero2023_explore_e36_mixed.R     # models

Per-epoch files stay outside the repo ($OUT/e36/). Group tables: Analysis/results/EXPLORATORY_E36_*.csv.
"""
import os, sys, glob, warnings
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import intero2023_glm_common as g
import intero2023_localizer_qc as qc
import intero2023_loc_q as Q
import intero2023_loc_pulse as P
q = g.q
warnings.simplefilter("ignore")
OD = os.path.join(g.OUT, "e36"); RD = os.path.join(g.REPO, "Analysis", "results"); PFX = "EXPLORATORY_E36_"
KEY = ["subject", "bids_entity"]; EK = KEY + ["type", "epoch_index"]
MIN_CROSS, SD_FLOOR, MIN_EP, SKIP = 4, 0.10, 2, 3.0
BELT_FLOOR = 1e-3                                                              # V, IQR; registered run minimum (amendment)
H1 = ["caren_PIns", "caren_COper", "caren_SM"]; SEC = ["cortex_gm", "caren_AInsL", "caren_AInsR", "caren_dACC", "ieat_ACCsphere"]


def window_measures(xf, fs, on, off):
    """Breath-detection-free measures of the band-passed signal in [on, off): SD, 5-95% range, rate from the first to
    the last mean crossing, and LOC-Q's rate (crossing count / window length)."""
    t = np.arange(len(xf)) / fs; w = xf[(t >= on) & (t < off)]
    if off > len(xf) / fs + 0.5 or len(w) < 5 * fs:
        return dict(sd=np.nan, rng=np.nan, iqr=np.nan, n_cross=0, rate=np.nan, rate_count=np.nan)
    z = w - w.mean(); s = z >= 0
    c = np.flatnonzero(s[1:] != s[:-1])
    tc = c + z[c] / (z[c] - z[c + 1])                                          # interpolated crossing (samples)
    n = len(c); rate = 60 * ((n - 1) / 2) / ((tc[-1] - tc[0]) / fs) if n >= 2 else np.nan
    return dict(sd=w.std(), rng=np.subtract(*np.percentile(w, [95, 5])), iqr=np.subtract(*np.percentile(w, [75, 25])), n_cross=n, rate=rate, rate_count=n / 2 / (off - on) * 60)


def acq_seconds(sub, ent):
    import json
    f = os.path.join(P.BIDS, sub, "func", f"{sub}_{ent}_bold.json")
    if not os.path.exists(f):
        return np.nan
    h, m, s = json.load(open(f))["AcquisitionTime"].split(":")
    return int(h) * 3600 + int(m) * 60 + float(s)


def pmu_signals(runs):
    """Gate-passing PMU respiration per run (LOC-Q's decode, alignment and gates; no polarity gate)."""
    files = sorted(glob.glob(os.path.join(P.PMU_DIR, "**", "*.resp"), recursive=True))
    F = pd.DataFrame([dict(path=f, pid=P.pid_of(os.path.relpath(f, P.PMU_DIR)), **P.pmu_read(f, footer_only=True)) for f in files])
    sig, gate = {}, []
    for r in runs.itertuples():
        a = acq_seconds(r.subject, r.bids_entity); pid = int(r.subject[4:])
        c = F[(F.pid == pid) & (F.mdh_start_ms / 1000 <= a) & (F.mdh_stop_ms / 1000 >= a)]
        rec = dict(subject=r.subject, bids_entity=r.bids_entity, n_logs=len(c), cover=np.nan, sat=np.nan, n_breaths=np.nan)
        if len(c) == 1:
            y, rec["cover"], rec["sat"] = Q.pmu_segment(c.path.iloc[0], a - c.mdh_start_ms.iloc[0] / 1000 + Q.CAL, r.n_vol)
            if rec["cover"] >= Q.MIN_COVER and rec["sat"] < Q.MAX_SAT:
                xf = qc.bandpass(y, Q.FS_OUT); rec["n_breaths"] = len(qc.breath_table(xf, Q.FS_OUT, 1))
                if rec["n_breaths"] >= Q.MIN_BREATHS:
                    sig[(r.subject, r.bids_entity)] = (xf, Q.FS_OUT)
        gate.append(rec)
    return sig, pd.DataFrame(gate)


def measures(sig, ev, source):
    rows = []
    for (s, e), (xf, fs) in sig.items():
        for k in ev[(ev.subject == s) & (ev.bids_entity == e)].itertuples():
            m = window_measures(xf, fs, k.onset, k.onset + k.duration)
            m3 = window_measures(xf, fs, k.onset + SKIP, k.onset + k.duration)
            rows.append(dict(subject=s, bids_entity=e, type=k.type, epoch_index=k.epoch_index, onset=k.onset, duration=k.duration,
                             source=source, **m, sd3=m3["sd"], rate3=m3["rate"]))
    D = pd.DataFrame(rows)
    med = D.groupby(KEY).sd.transform("median")
    D["usable"] = (D.n_cross >= MIN_CROSS) & (D.sd >= SD_FLOOR * med) & np.isfinite(D.rate)
    return D


def with_floor(D):
    return D.assign(usable=D.usable & ((D.source != "belt") | (D.iqr >= BELT_FLOOR)))


def centre(D, cols):
    for v in cols:
        lv = np.log(D[v]); D["c_" + v] = lv - lv.groupby([D.subject, D.bids_entity]).transform("mean")
    return D


def keep_runs(D):
    U = D[D.usable].copy(); n = U.groupby(KEY + ["type"]).size().unstack(fill_value=0)
    ok = n[(n.paced >= MIN_EP) & (n.free >= MIN_EP)].index
    return U[U.set_index(KEY).index.isin(ok)].copy()


def physio():
    X = pd.read_csv(os.path.join(g.OUT, "e21", "epochs_all.csv"))
    ev = X[X.condition.isin(q.PACED_SIDE + ["free"])].copy()
    runs = X[KEY + ["n_vol"]].drop_duplicates()
    sig_b = {}
    for r in runs.itertuples():
        f = os.path.join(OD, "belt", f"{r.subject}_{r.bids_entity}.txt")
        if os.path.exists(f):
            sig_b[(r.subject, r.bids_entity)] = (qc.bandpass(np.loadtxt(f), 100.0), 100.0)
    sig_p, gate = pmu_signals(runs)
    B = measures(sig_b, ev, "belt"); Pm = measures(sig_p, ev, "pmu")
    MC = ["sd", "rng", "rate", "rate_count", "sd3", "rate3"]
    need = [k not in sig_b for k in zip(Pm.subject, Pm.bids_entity)]
    B0 = B; B = with_floor(B)
    T1 = centre(keep_runs(B), MC); T1["set"] = "T1"
    Pn = centre(keep_runs(Pm[need]), MC); Pn["set"] = "T2"
    D = pd.concat([T1, Pn], ignore_index=True)
    S = pd.read_csv(os.path.join(g.OUT, "e21", "epoch_set.csv")); old = set(S.subject)
    D["recovered"] = (~D.subject.isin(old)).astype(int)
    fr = D[D.type == "free"].groupby("subject").rate.median(); D["free_rate"] = D.subject.map(fr)
    D.to_csv(os.path.join(OD, "epoch_physio.csv"), index=False)
    N = pd.concat([centre(keep_runs(B0), MC).assign(set="T1"), Pn], ignore_index=True)          # as first logged
    N.to_csv(os.path.join(OD, "epoch_physio_nofloor.csv"), index=False)
    gate.to_csv(os.path.join(OD, "pmu_gate.csv"), index=False)
    # ---- counts
    allp = set(runs.subject); bp = {k[0] for k in sig_b}; ng = gate[[k not in sig_b for k in zip(gate.subject, gate.bids_entity)]]
    cnt = [("registered runs / participants", len(runs), len(allp)), ("belt-usable runs", len(sig_b), len(bp)),
           ("T0 (E21) epochs", len(S), S.subject.nunique()), ("belt epochs below the signal floor", int((B0.usable & ~B.usable).sum()), B0[B0.usable & ~B.usable].subject.nunique()), ("T1 runs", T1.groupby(KEY).ngroups, T1.subject.nunique()), ("T1 epochs", len(T1), T1.subject.nunique()),
           ("runs without a usable belt", len(ng), ng.subject.nunique()), ("  matched to one PMU log", int((ng.n_logs == 1).sum()), ng[ng.n_logs == 1].subject.nunique()),
           ("  PMU passed all gates", int(sum((s, e) in sig_p for s, e in zip(ng.subject, ng.bids_entity))), len({s for s, e in zip(ng.subject, ng.bids_entity) if (s, e) in sig_p})),
           ("T2 runs", D.groupby(KEY).ngroups, D.subject.nunique()), ("T2 epochs", len(D), D.subject.nunique()),
           ("T2 Free epochs", int((D.type == "free").sum()), D[D.type == "free"].subject.nunique())]
    C = pd.DataFrame(cnt, columns=["item", "n", "n_participants"]); C.to_csv(os.path.join(RD, PFX + "recovery.csv"), index=False); print(C.to_string())
    # ---- validation (breathing only)
    V = []
    def wr(a, b, run):
        a = a - a.groupby(run).transform("mean"); b = b - b.groupby(run).transform("mean"); return np.corrcoef(a, b)[0, 1]
    m = S[EK + ["log_amp", "log_rate"]].merge(B[B.usable], on=EK)
    run = m.subject + m.bids_entity
    for a, b in (("log_amp", "sd"), ("log_amp", "rng"), ("log_rate", "rate"), ("log_rate", "rate_count")):
        V.append(dict(check="E21 breath-based vs new measure, belt, within run", x=a, y=b, r=wr(m[a], np.log(m[b]), run), n_epochs=len(m), n_participants=m.subject.nunique()))
    for a, b in (("log_amp", "sd"), ("log_rate", "rate")):
        for ty in ("free", "paced"):
            z = m[m.type == ty]; V.append(dict(check=f"  same, {ty} epochs", x=a, y=b, r=wr(z[a], np.log(z[b]), z.subject + z.bids_entity), n_epochs=len(z), n_participants=z.subject.nunique()))
    d = B[B.usable].merge(Pm[Pm.usable], on=EK, suffixes=("", "_p")); run = d.subject + d.bids_entity
    for v in ("sd", "rate"):
        V.append(dict(check="belt vs PMU, same runs, within run", x=v, y=v, r=wr(np.log(d[v]), np.log(d[v + "_p"]), run), n_epochs=len(d), n_participants=d.subject.nunique()))
    for nm, z in (("T1", T1), ("T2", D), ("T2, PMU runs", Pn), ("T1, E21 participants", D[(D.set == "T1") & (D.recovered == 0)]), ("T1, recovered", D[(D.set == "T1") & (D.recovered == 1)])):
        pm = z.groupby(["subject", "type"])[["c_sd", "c_rate"]].mean().unstack()
        for v in ("c_sd", "c_rate"):
            x = (pm[(v, "paced")] - pm[(v, "free")]).dropna()
            V.append(dict(check=f"Paced - Free, {nm}", x=v, y="", r=np.nan, mean=x.mean(), sd=x.std(ddof=1), n_epochs=len(z), n_participants=len(x)))
        V.append(dict(check=f"median Free rate per min, {nm}", x="rate", y="", mean=z[z.type == "free"].groupby("subject").rate.median().median(), n_participants=z.subject.nunique()))
    V = pd.DataFrame(V); V.to_csv(os.path.join(RD, PFX + "validation.csv"), index=False); print(V.round(3).to_string())


def betas():
    import nibabel as nib
    from joblib import Parallel, delayed
    from nilearn import image
    import intero2023_explore_e21 as E21
    D = pd.read_csv(os.path.join(OD, "epoch_physio_nofloor.csv"))                # superset of runs
    runs = D[KEY].drop_duplicates().merge(pd.read_csv(os.path.join(g.OUT, "e21", "epochs_all.csv"))[KEY + ["n_vol"]].drop_duplicates(), on=KEY)
    M, ref = E21.masks(); bm = nib.load(g.GROUP_MASK).get_fdata() > 0
    for r in ("ieat_ACCsphere", "caren_dACC", "caren_AInsL", "caren_AInsR"):
        M[r] = bm & (image.resample_to_img(os.path.join(g.REPO, "ROIs", f"{r}.nii"), ref, interpolation="nearest", force_resample=True, copy_header=True).get_fdata() > 0)
    U = np.zeros(ref.shape, bool)
    for m in M.values():
        U |= m
    mi = nib.Nifti1Image(U.astype(np.uint8), ref.affine, ref.header); lin = np.flatnonzero(U.ravel())
    ix = {r: np.flatnonzero(np.isin(lin, np.flatnonzero(m.ravel()))) for r, m in M.items()}
    print("runs", len(runs), {r: len(i) for r, i in ix.items()}, flush=True)
    res = Parallel(n_jobs=8, verbose=2)(delayed(E21.betas_one)(r.subject, r.bids_entity, int(r.n_vol), mi, ix) for r in runs.itertuples())
    T = pd.DataFrame([x for rr in res for x in rr]); T.to_csv(os.path.join(OD, "epoch_betas.csv"), index=False)
    old = pd.read_csv(os.path.join(g.OUT, "e23", "epoch_model_table.csv")); c = old.merge(T, on=EK, suffixes=("_old", ""))
    d = {r: float((c[r] - c[r + "_old"]).abs().max()) for r in H1 + SEC if r + "_old" in c}
    print("epochs matched to E21/E23:", len(c), "of", len(old), "max |difference|:", d)


if __name__ == "__main__":
    {"physio": physio, "betas": betas}[sys.argv[1]]()
