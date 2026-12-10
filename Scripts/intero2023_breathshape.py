#!/usr/bin/env python
"""
intero2023_breathshape.py -- EXPLORATORY LOC-AA / LOC-AB (Preregistration/localizer_deviations.md) and E28 / E29 / E30
(Preregistration/deviations.md), all 2026-12-10, logged before any value was computed.

  python Scripts/intero2023_breathshape.py counts      # label-free coverage (runs, participants, polarity, pulse match)
  python Scripts/intero2023_breathshape.py loc_phase   # LOC-AA: respiratory phase at localizer block onsets, ITC
  python Scripts/intero2023_breathshape.py brun_phase  # E28 (a): phase at breathing-run events, ITC; per-trial table
  python Scripts/intero2023_breathshape.py timing      # LOC-AB / E29: inhale / exhale timing, pacer compliance
  python Scripts/intero2023_breathshape.py hrv         # E30: breathing-run pulse, epoch RMSSD / RSA / HR
  Rscript Scripts/intero2023_breathshape_mixed.R       # E28 (b, c), LOC-AB / E29 models, E30 paths

Phase conventions. Cycle phase: 0 at inhale onset, pi at exhale onset (belt peak), 2 pi at the next inhale onset,
linear within each half. Localizer: stage-C1 breath table (intero2023_localizer_qc.breath_table, 0.05-1 Hz,
polarity-corrected). Hilbert (localizer sensitivity): 0.1-0.6 Hz Butterworth (order 2, zero phase) of the
polarity-corrected belt, angle + pi (0 = trough). Breathing runs: the breath cache (sourcedata/physio/cache/*_resp.rds,
exported to $OUT/loc_c3/breathshape/brun_breaths.csv) in the recorded orientation (theta: 0 at the start trough,
pi at the peak); true phase phi = theta + pi for participants whose localizer polarity is -1.
Per-run / per-block / per-epoch tables stay in $OUT/loc_c3/breathshape/. Group tables: Analysis/results/.
"""
import os, sys, glob, json, pickle, warnings
import numpy as np, pandas as pd
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import intero2023_loc_common as L
g = L.g
warnings.simplefilter("ignore")

RD = os.path.join(g.REPO, "Analysis", "results")
OD = os.path.join(g.OUT, "loc_c3", "breathshape")
SEED, NSHIFT, NPERM, NBOOT = 20261210, 1000, 10000, 5000
TAUS = np.round(np.arange(-6, 12.01, 0.5), 2)
LOC_CONDS = ["intero", "extero", "match", "self"]
BR_FS = 25.0
TWO_PI = 2 * np.pi


def glm():
    import intero2023_glm_common as G
    return G


# --------------------------------------------------------------------------- shared helpers
def cycle_phase_grid(n, fs, t_in, t_ex, t_end):
    """Phase series on a grid of n samples at fs (t = k / fs); NaN outside complete breaths."""
    ph = np.full(n, np.nan)
    t = np.arange(n) / fs
    for a, b, c in zip(t_in, t_ex, t_end):
        i0, i1, i2 = int(np.ceil(a * fs)), int(np.ceil(b * fs)), int(np.ceil(c * fs))
        i0, i1, i2 = max(i0, 0), min(max(i1, 0), n), min(max(i2, 0), n)
        if i1 > i0:
            ph[i0:i1] = np.pi * (t[i0:i1] - a) / (b - a)
        if i2 > i1:
            ph[i1:i2] = np.pi + np.pi * (t[i1:i2] - b) / (c - b)
    return ph


def lookup(ph, fs, t):
    i = np.round(np.asarray(t, float) * fs).astype(int)
    out = np.full(len(i), np.nan)
    ok = (i >= 0) & (i < len(ph))
    out[ok] = ph[i[ok]]
    return out


def itc(phi):
    phi = np.asarray(phi, float); phi = phi[np.isfinite(phi)]
    if len(phi) == 0:
        return np.nan, np.nan, 0
    z = np.exp(1j * phi).mean()
    return float(np.abs(z)), float(np.angle(z) % TWO_PI), len(phi)


def rayleigh(phi):
    phi = np.asarray(phi, float); phi = phi[np.isfinite(phi)]; n = len(phi)
    R = n * np.abs(np.exp(1j * phi).mean()); Z = R ** 2 / n
    p = np.exp(np.sqrt(1 + 4 * n + 4 * (n ** 2 - R ** 2)) - (1 + 2 * n))
    return Z, min(max(p, 0.0), 1.0)


def holm(ps):
    ps = np.asarray(ps, float); o = np.argsort(ps); m = len(ps); out = np.empty(m); run = 0.0
    for i, j in enumerate(o):
        run = max(run, min(1.0, (m - i) * ps[j])); out[j] = run
    return out


def signflip(d, rng, n=NPERM):
    d = np.asarray(d, float); d = d[np.isfinite(d)]
    if len(d) < 3:
        return np.nan
    obs = abs(d.mean())
    s = rng.choice([-1.0, 1.0], size=(n, len(d)))
    return (1 + int((np.abs((s * d).mean(1)) >= obs - 1e-15).sum())) / (n + 1)


def t_ci(x):
    x = np.asarray(x, float); x = x[np.isfinite(x)]; n = len(x)
    if n < 3:
        return dict(mean=np.nan, ci_lo=np.nan, ci_hi=np.nan, t=np.nan, p_t=np.nan, n=n)
    m, se = x.mean(), x.std(ddof=1) / np.sqrt(n); h = stats.t.ppf(.975, n - 1) * se
    return dict(mean=m, ci_lo=m - h, ci_hi=m + h, t=m / se, p_t=2 * stats.t.sf(abs(m / se), n - 1), n=n)


def spearman_boot(x, y, rng, nb=NBOOT):
    x = np.asarray(x, float); y = np.asarray(y, float); ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]; n = len(x)
    rho, p = stats.spearmanr(x, y)
    bs = []
    for _ in range(nb):
        i = rng.integers(0, n, n)
        if np.ptp(x[i]) > 0 and np.ptp(y[i]) > 0:
            bs.append(stats.spearmanr(x[i], y[i])[0])
    lo, hi = np.percentile(bs, [2.5, 97.5])
    return dict(n=n, rho=rho, p=p, ci_lo=lo, ci_hi=hi)


class Runs:
    """Per-run phase series + event times; shift null and label permutations shared by both data sets."""

    def __init__(self):
        self.R = []          # dict(subject, key, T, series={name: (ph, fs)}, events=DataFrame(time, kind, idx...))

    def add(self, subject, key, T, series, events):
        self.R.append(dict(subject=subject, key=key, T=T, series=series, events=events.reset_index(drop=True)))

    def observed(self, sname, tau=0.0):
        rows = []
        for r in self.R:
            ph, fs = r["series"][sname]
            e = r["events"].copy()
            e["phase"] = lookup(ph, fs, e.time.values + tau)
            e["subject"] = r["subject"]; e["runkey"] = str(r["key"])
            rows.append(e)
        return pd.concat(rows, ignore_index=True)

    def shifts(self, sname, kinds, rng, n=NSHIFT, tau=0.0):
        """Null phases: for each draw, one uniform offset per run, events wrapped within [0, T).
        Returns {kind: list over draws of (subjects array, phase array)}."""
        out = {k: [] for k in kinds}
        offs = rng.uniform(0, 1, size=(n, len(self.R)))
        for d in range(n):
            acc = {k: ([], []) for k in kinds}
            for j, r in enumerate(self.R):
                ph, fs = r["series"][sname]
                e = r["events"]
                t = np.mod(e.time.values + tau + offs[d, j] * r["T"], r["T"])
                v = lookup(ph, fs, t)
                for k in kinds:
                    m = (e.kind == k).values
                    acc[k][0].append(np.repeat(r["subject"], m.sum())); acc[k][1].append(v[m])
            for k in kinds:
                out[k].append((np.concatenate(acc[k][0]), np.concatenate(acc[k][1])))
        return out


def participant_itc(sub, phi):
    d = pd.DataFrame(dict(s=sub, p=phi)).dropna()
    return d.groupby("s").p.apply(lambda x: np.abs(np.exp(1j * x.values).mean()))


def itc_tables(RU, sname, kinds, rng, label, pooled_ok_subjects=None, min_part=2):
    """Pooled ITC with shift-null p; bias-corrected participant ITC; returns (summary rows, participant frame)."""
    O = RU.observed(sname)
    N = RU.shifts(sname, kinds, rng)
    rows, P = [], []
    for k in kinds:
        o = O[O.kind == k]
        po = o if pooled_ok_subjects is None else o[o.subject.isin(pooled_ok_subjects)]
        R_, ang, n = itc(po.phase.values)
        nullR = np.array([itc(ph[np.isin(s, list(po.subject.unique()))])[0] for s, ph in N[k]])
        Z, pr = rayleigh(po.phase.values)
        # participant level (all subjects with >= min_part phases), bias-corrected by the participant's own null mean
        pi = participant_itc(o.subject.values, o.phase.values)
        cnt = o.dropna(subset=["phase"]).groupby("subject").size()
        pi = pi[cnt.reindex(pi.index).values >= min_part]
        nm = pd.concat([participant_itc(s, ph) for s, ph in N[k]], axis=1).mean(axis=1)
        pc = (pi - nm.reindex(pi.index)).rename("itc_corr")
        P.append(pd.DataFrame(dict(subject=pi.index, kind=k, itc=pi.values, itc_null_mean=nm.reindex(pi.index).values,
                                   itc_corr=pc.values, n_events=cnt.reindex(pi.index).values)))
        tc = t_ci(pc.values)
        rows.append(dict(dataset=label, phase=sname, event=k, n_events=n, n_participants_pooled=po.subject.nunique(),
                         pooled_itc=R_, null_mean=nullR.mean(), null_p95=np.percentile(nullR, 95),
                         p_shift=(1 + int((nullR >= R_).sum())) / (len(nullR) + 1), mean_phase_rad=ang,
                         rayleigh_z=Z, rayleigh_p=pr, n_participants_itc=tc["n"], itc_corr_mean=tc["mean"],
                         itc_corr_ci_lo=tc["ci_lo"], itc_corr_ci_hi=tc["ci_hi"],
                         itc_corr_p_signflip=signflip(pc.values, rng)))
    return pd.DataFrame(rows), pd.concat(P, ignore_index=True), O


def label_perm(O, a, b, rng, subjects=None, n=NPERM):
    """Pooled ITC(a) - ITC(b); null by permuting the a / b labels within run."""
    d = O[O.kind.isin([a, b])].dropna(subset=["phase"])
    if subjects is not None:
        d = d[d.subject.isin(subjects)]
    obs = itc(d.phase[d.kind == a])[0] - itc(d.phase[d.kind == b])[0]
    z = np.exp(1j * d.phase.values); lab = (d.kind == a).values; grp = d.runkey.values
    gi = pd.factorize(grp)[0]
    groups = [np.flatnonzero(gi == gg) for gg in np.unique(gi)]
    null = np.empty(n)
    for k in range(n):
        perm = np.empty(len(lab), bool)
        for ix in groups:                          # permute labels within each run
            perm[ix] = rng.permutation(lab[ix])
        null[k] = np.abs(z[perm].mean()) - np.abs(z[~perm].mean())
    p = (1 + int((np.abs(null) >= abs(obs) - 1e-15).sum())) / (n + 1)
    return dict(contrast=f"{a} - {b}", pooled_diff=obs, p_perm=p, n_a=int(lab.sum()), n_b=int((~lab).sum()))


# --------------------------------------------------------------------------- run sets
def loc_runs():
    d = pickle.load(open(os.path.join(OD, "loc_belt_raw.pkl"), "rb"))
    U, seg, pol = d["U"], d["seg"], d["polarity"]
    U = U.merge(L.run_list()[["subject", "run"]], on=["subject", "run"])
    ok = (U.belt_grade.isin(["good", "degraded"]) & U.grade_time.isin(["exact", "good"]) & (U.pulse_delta == 0)
          & U.subject.map(pol).fillna(0).ne(0) & U.apply(lambda r: (r.subject, r.run) in seg, axis=1))
    return U[ok].reset_index(drop=True), seg, pol


def brun_runs():
    G = glm()
    pol = pickle.load(open(os.path.join(OD, "loc_belt_raw.pkl"), "rb"))["polarity"]
    rl = G.run_list()[["subject", "bids_entity", "n_vol"]]
    br = pd.read_csv(os.path.join(OD, "brun_breaths.csv"))
    rr = pd.read_csv(os.path.join(g.REPO, "Data", "resp_runs.csv"))
    x = rl.merge(br[["subject", "bids_entity"]].drop_duplicates()).merge(rr[["subject", "bids_entity", "belt_grade"]])
    x = x[x.belt_grade.isin(["good", "degraded"]) & (x.subject != "sub-070")].reset_index(drop=True)
    x["polarity"] = x.subject.map(pol).fillna(0).astype(int)
    return x, br, pol


def counts():
    U, seg, pol = loc_runs()
    print("LOC-AA runs", len(U), "participants", U.subject.nunique())
    x, br, _ = brun_runs()
    print("E28 runs", len(x), "participants", x.subject.nunique(), "polarity-resolved participants",
          x[x.polarity != 0].subject.nunique())


# --------------------------------------------------------------------------- LOC-AA
def loc_phase():
    import intero2023_localizer_qc as qc
    from scipy.signal import butter, sosfiltfilt, hilbert
    U, seg, pol = loc_runs()
    RU = Runs()
    for r in U.itertuples():
        sg = seg[(r.subject, r.run)]; fs = sg["fs"]; p = pol[r.subject]
        xf = qc.bandpass(sg["belt"], fs)
        bt = qc.breath_table(xf, fs, p)
        cyc = cycle_phase_grid(len(xf), fs, bt.t_in.values, bt.t_ex.values, bt.t_end.values)
        sos = butter(2, [0.1, 0.6], btype="band", fs=fs, output="sos")
        xh = sosfiltfilt(sos, sg["belt"] - np.median(sg["belt"])) * p
        hil = np.mod(np.angle(hilbert(xh)) + np.pi, TWO_PI)
        ev = pd.read_csv(L.events_path(r.subject, r.run), sep="\t")
        ev = ev[ev.trial_type.isin(LOC_CONDS)]
        E = pd.DataFrame(dict(time=ev.onset.values, kind=ev.trial_type.values, block_index=ev.block_index.values))
        T = float(r.n_vol) * L.TR
        RU.add(r.subject, (r.subject, int(r.run)), T, dict(cycle=(cyc, fs), hilbert=(hil, fs)), E)
    rng = np.random.default_rng(SEED)
    S1, P1, O1 = itc_tables(RU, "cycle", LOC_CONDS, rng, "localizer")
    S2, P2, O2 = itc_tables(RU, "hilbert", LOC_CONDS, rng, "localizer")
    S = pd.concat([S1, S2], ignore_index=True)
    S["p_holm4"] = np.nan
    for ph in ("cycle", "hilbert"):
        ix = S.phase == ph
        S.loc[ix, "p_holm4"] = holm(S.loc[ix, "p_shift"].values)
    S.to_csv(os.path.join(RD, "EXPLORATORY_LOC_AA_itc.csv"), index=False)
    O1.assign(phase_kind="cycle").to_csv(os.path.join(OD, "loc_block_phases.csv"), index=False)
    # contrasts
    rows = []
    for ph, O, P in (("cycle", O1, P1), ("hilbert", O2, P2)):
        W = P.pivot(index="subject", columns="kind", values="itc_corr")
        for a, b in (("intero", "extero"), ("match", "intero"), ("match", "extero"), ("self", "intero")):
            r = label_perm(O, a, b, np.random.default_rng(SEED))
            dd = (W[a] - W[b]).dropna()
            tc = t_ci(dd.values)
            r.update(phase=ph, participant_diff_mean=tc["mean"], participant_ci_lo=tc["ci_lo"],
                     participant_ci_hi=tc["ci_hi"], participant_n=tc["n"],
                     participant_p_signflip=signflip(dd.values, np.random.default_rng(SEED)))
            rows.append(r)
    C = pd.DataFrame(rows)
    C["p_holm3_secondary"] = np.nan
    for ph in ("cycle", "hilbert"):
        ix = (C.phase == ph) & (C.contrast != "intero - extero")
        C.loc[ix, "p_holm3_secondary"] = holm(C.loc[ix, "p_perm"].values)
    C.to_csv(os.path.join(RD, "EXPLORATORY_LOC_AA_contrasts.csv"), index=False)
    # time course (descriptive)
    tr = []
    rng2 = np.random.default_rng(SEED)
    for tau in TAUS:
        O = RU.observed("cycle", tau)
        N = RU.shifts("cycle", LOC_CONDS, rng2, n=200, tau=tau)
        for k in LOC_CONDS:
            R_, ang, n = itc(O.phase[O.kind == k].values)
            nullR = np.array([itc(ph)[0] for _, ph in N[k]])
            tr.append(dict(phase="cycle", event=k, tau_s=tau, pooled_itc=R_, mean_phase_rad=ang, n=n,
                           null_mean=nullR.mean(), null_p95=np.percentile(nullR, 95)))
    pd.DataFrame(tr).to_csv(os.path.join(RD, "EXPLORATORY_LOC_AA_timecourse.csv"), index=False)
    # convergent validity
    _, _, _, PR, _ = pickle.load(open(os.path.join(qc.CACHE, "physio_stage.pkl"), "rb"))
    trk = PR.groupby("subject").press_plv.mean().rename("block_tracking_plv")
    c1 = pd.read_csv(os.path.join(RD, "EXPLORATORY_LOC_C1_participants.csv"))[["subject", "trk_tracking_plv", "loc_match_plv"]]
    cv = []
    for ph, P in (("cycle", P1), ("hilbert", P2)):
        I = P[P.kind == "intero"].set_index("subject").itc_corr
        M = pd.concat([I, trk], axis=1).join(c1.set_index("subject"))
        for v in ("block_tracking_plv", "trk_tracking_plv", "loc_match_plv"):
            r = spearman_boot(M.itc_corr.values, M[v].values, np.random.default_rng(SEED))
            cv.append(dict(phase=ph, x="intero itc_corr", y=v, **r))
    pd.DataFrame(cv).to_csv(os.path.join(RD, "EXPLORATORY_LOC_AA_convergent.csv"), index=False)
    pd.concat([P1.assign(phase="cycle"), P2.assign(phase="hilbert")]).to_csv(
        os.path.join(OD, "loc_participant_itc.csv"), index=False)
    print(S.round(3).to_string()); print(C.round(3).to_string()); print(pd.DataFrame(cv).round(3).to_string())


# --------------------------------------------------------------------------- E28 (a)
def change_time(pt, epoch):
    p = pt[pt.epoch_index == epoch].sort_values("pulse_index")
    per = p.period_s.values; base = per[1]; rel = np.abs(per / base - 1)
    idx = [i for i in range(2, len(per)) if np.isfinite(per[i]) and rel[i] > 0.02]
    return float(p.onset.iloc[idx[0]]) if idx else np.nan


def brun_series(b, n):
    ok = b.has_peak.astype(bool) & ~b.implausible.astype(bool) & ~b.duration_outlier.astype(bool)
    b = b[ok]
    return cycle_phase_grid(n, BR_FS, b.t_start.values, b.t_peak.values, b.t_end.values)


def brun_phase():
    x, br, pol = brun_runs()
    RU = Runs(); trials = []
    for r in x.itertuples():
        T = float(r.n_vol) * L.TR
        b = br[(br.subject == r.subject) & (br.bids_entity == r.bids_entity)]
        th = brun_series(b, int(np.ceil(max(T, b.t_end.max()) * BR_FS)) + 1)
        ev = pd.read_csv(os.path.join(g.REPO, "Data", "events", f"{r.subject}_{r.bids_entity}_events.tsv"), sep="\t",
                         na_values="n/a")
        pt = pd.read_csv(os.path.join(g.REPO, "Data", "events", f"{r.subject}_{r.bids_entity}_pacertrace.tsv"), sep="\t",
                         na_values="n/a")
        E = []
        pe = ev[ev.trial_type == "paced_breathing"]
        for e in pe.itertuples():
            E.append(dict(time=e.onset, kind="paced_onset", epoch_index=e.epoch_index))
            if e.change_direction in ("Faster", "Slower"):
                ct = change_time(pt, e.epoch_index)
                if np.isfinite(ct):
                    E.append(dict(time=ct, kind="change", epoch_index=e.epoch_index))
        for e in ev[ev.trial_type == "free_breathing"].itertuples():
            E.append(dict(time=e.onset, kind="free_onset", epoch_index=e.epoch_index))
        for e in ev[(ev.trial_type == "rating") & (ev.rating_of == "paced_breathing")].itertuples():
            E.append(dict(time=e.onset, kind="rating_onset", epoch_index=e.epoch_index))
        E = pd.DataFrame(E)
        RU.add(r.subject, (r.subject, r.bids_entity), T, dict(theta=(th, BR_FS)), E)
        tv = lookup(th, BR_FS, E.time.values)
        W = E.assign(theta=tv).pivot_table(index="epoch_index", columns="kind", values=["theta", "time"], aggfunc="first")
        W.columns = [f"{a}_{b}" for a, b in W.columns]
        W = W.reset_index()
        tr = pe[["epoch_index", "change_direction", "change_amount", "salience", "response", "accuracy", "confidence",
                 "sdt_class", "onset", "duration"]].merge(W, on="epoch_index", how="left")
        tr.insert(0, "bids_entity", r.bids_entity); tr.insert(0, "subject", r.subject)
        tr["polarity"] = r.polarity
        trials.append(tr)
    Tr = pd.concat(trials, ignore_index=True)
    for c in [c for c in Tr.columns if c.startswith("theta_")]:
        Tr["phi_" + c[6:]] = np.where(Tr.polarity == -1, np.mod(Tr[c] + np.pi, TWO_PI),
                                      np.where(Tr.polarity == 1, Tr[c], np.nan))
    Tr.to_csv(os.path.join(OD, "brun_trial_phases.csv"), index=False)
    # ITC: participant (theta, all) and pooled (phi, resolved). Pooled uses phi: build a phi-series copy.
    RUphi = Runs()
    for r, rr in zip(RU.R, x.itertuples()):
        th, fs = r["series"]["theta"]
        if rr.polarity == 0:
            continue
        RUphi.add(r["subject"], r["key"], r["T"], dict(theta=(np.mod(th + (np.pi if rr.polarity == -1 else 0), TWO_PI), fs)),
                  r["events"])
    kinds = ["paced_onset", "free_onset", "change", "rating_onset"]
    rng = np.random.default_rng(SEED)
    Sp, _, Op = itc_tables(RUphi, "theta", kinds, rng, "breathing runs (phi, polarity-resolved)")
    St, Pt, Ot = itc_tables(RU, "theta", kinds, np.random.default_rng(SEED), "breathing runs (theta, all)")
    S = pd.concat([Sp.assign(measure="pooled (phi)"), St.assign(measure="participant (theta)")], ignore_index=True)
    S["p_holm3"] = np.nan
    ix = (S.measure == "pooled (phi)") & S.event.isin(kinds[:3])
    S.loc[ix, "p_holm3"] = holm(S.loc[ix, "p_shift"].values)
    ix = (S.measure == "participant (theta)") & S.event.isin(kinds[:3])
    S.loc[ix, "p_holm3"] = holm(S.loc[ix, "itc_corr_p_signflip"].values)
    S.to_csv(os.path.join(RD, "EXPLORATORY_E28_itc.csv"), index=False)
    r = label_perm(Op, "paced_onset", "free_onset", np.random.default_rng(SEED))
    Wt = Pt.pivot(index="subject", columns="kind", values="itc_corr")
    dd = (Wt["paced_onset"] - Wt["free_onset"]).dropna(); tc = t_ci(dd.values)
    r.update(participant_diff_mean=tc["mean"], participant_ci_lo=tc["ci_lo"], participant_ci_hi=tc["ci_hi"],
             participant_n=tc["n"], participant_p_signflip=signflip(dd.values, np.random.default_rng(SEED)))
    pd.DataFrame([r]).to_csv(os.path.join(RD, "EXPLORATORY_E28_contrasts.csv"), index=False)
    Pt.to_csv(os.path.join(OD, "brun_participant_itc.csv"), index=False)
    print(S.round(3).to_string()); print(pd.DataFrame([r]).round(3).to_string())


# --------------------------------------------------------------------------- LOC-AB / E29 timing
def timing():
    import intero2023_localizer_qc as qc
    import intero2023_loc_yz as YZ
    d = pickle.load(open(os.path.join(OD, "loc_belt_raw.pkl"), "rb"))
    seg, pol = d["seg"], d["polarity"]
    X = YZ.block_frame()
    _, _, BR, _, _ = pickle.load(open(os.path.join(qc.CACHE, "physio_stage.pkl"), "rb"))
    rows = []
    cache = {}
    for b in X.itertuples():
        p = pol.get(b.subject, 0)
        if p == 0:
            continue
        k = (b.subject, b.run)
        if k not in cache:
            sg = seg[k]; xf = qc.bandpass(sg["belt"], sg["fs"]); cache[k] = qc.breath_table(xf, sg["fs"], p)
        bt = cache[k]
        on, off = b.onset + qc.ENTRAIN_SKIP_S, b.onset + b.duration
        inb = bt[(bt.t_in >= on) & (bt.t_end <= off)]
        if len(inb) < 2:
            continue
        ti, te = inb.t_ex - inb.t_in, inb.t_end - inb.t_ex
        rows.append(dict(subject=b.subject, run=b.run, block_index=b.block_index, condition=b.condition,
                         n_breaths=len(inb), rate_brpm=60 / inb.period.median(), ti=ti.median(), te=te.median(),
                         log_ie=np.median(np.log(ti / te)), duty=np.median(ti / (ti + te))))
    T = pd.DataFrame(rows)
    M = T.merge(BR[["subject", "run", "block_index", "rate_brpm", "n_breaths"]], on=["subject", "run", "block_index"],
                suffixes=("", "_c1"))
    dr = np.abs(M.rate_brpm - M.rate_brpm_c1)
    print("localizer blocks", len(T), "participants", T.subject.nunique(), "rate vs cache max |diff|", dr.max(),
          "n_breaths equal", (M.n_breaths == M.n_breaths_c1).mean())
    assert dr.max() < 1e-6, "rate does not reproduce the LOC-G breath table"
    T.to_csv(os.path.join(OD, "loc_block_timing.csv"), index=False)
    # breathing runs: E21 epoch set
    x, br, _ = brun_runs()
    E = pd.read_csv(os.path.join(g.OUT, "e23", "epoch_model_table.csv"))
    E["polarity"] = E.subject.map(pol).fillna(0).astype(int)
    eb = pd.read_csv(os.path.join(g.OUT, "e20", "epoch_breath.csv"))[["subject", "bids_entity", "trial_type",
                                                                       "epoch_index", "onset", "duration"]]
    E = E.drop(columns=["onset", "duration"]).merge(eb, on=["subject", "bids_entity", "trial_type", "epoch_index"],
                                                    validate="1:1")   # exact (unrounded) epoch windows, as E16a / E20
    out = []
    for e in E[E.polarity != 0].itertuples():
        b = br[(br.subject == e.subject) & (br.bids_entity == e.bids_entity)]
        w = (b.t_start >= e.onset) & (b.t_end <= e.onset + e.duration) & b.keep.astype(bool)
        bb = b[w & np.isfinite(b.duration) & (b.duration > 0) & np.isfinite(b.amplitude) & (b.amplitude > 0)]
        if len(bb) < 3:
            continue
        up, down = bb.t_peak - bb.t_start, bb.t_end - bb.t_peak
        ti, te = (up, down) if e.polarity == 1 else (down, up)
        out.append(dict(subject=e.subject, bids_entity=e.bids_entity, epoch_index=e.epoch_index, type=e.type,
                        condition=e.condition, n_breaths=len(bb), log_rate_new=np.log(60 / bb.duration.median()),
                        log_rate=e.log_rate, ti=ti.median(), te=te.median(), log_ie=np.median(np.log(ti / te)),
                        duty=np.median(ti / (ti + te))))
    W = pd.DataFrame(out)
    print("E21 epochs", len(W), "participants", W.subject.nunique(), "log_rate max |diff|",
          np.abs(W.log_rate_new - W.log_rate).max())
    assert np.abs(W.log_rate_new - W.log_rate).max() < 1e-9
    W.to_csv(os.path.join(OD, "brun_epoch_timing.csv"), index=False)
    # compliance: every paced epoch in the usable-belt runs
    comp = []
    for r in x.itertuples():
        b = br[(br.subject == r.subject) & (br.bids_entity == r.bids_entity)]
        ev = pd.read_csv(os.path.join(g.REPO, "Data", "events", f"{r.subject}_{r.bids_entity}_events.tsv"), sep="\t",
                         na_values="n/a")
        pt = pd.read_csv(os.path.join(g.REPO, "Data", "events", f"{r.subject}_{r.bids_entity}_pacertrace.tsv"), sep="\t",
                         na_values="n/a")
        for e in ev[ev.trial_type == "paced_breathing"].itertuples():
            p = pt[pt.epoch_index == e.epoch_index].sort_values("pulse_index").reset_index(drop=True)
            full = (p.period_s + p.period_s.shift(-1)).values
            ons = p.onset.values
            valid = np.arange(len(p)) >= 1                      # first (truncated) half-cycle dropped
            valid &= np.isfinite(full)
            w = (b.t_start >= e.onset) & (b.t_end <= e.onset + e.duration) & b.keep.astype(bool)
            bb = b[w & np.isfinite(b.duration) & (b.duration > 0)]
            if len(bb) < 3 or not valid.any():
                comp.append(dict(subject=r.subject, bids_entity=r.bids_entity, epoch_index=e.epoch_index,
                                 n_breaths=len(bb), share60=np.nan, share20=np.nan))
                continue
            vi = np.flatnonzero(valid)
            tg = []
            for ts in bb.t_start.values:
                j = vi[ons[vi] <= ts]
                tg.append(full[j[-1]] if len(j) else full[vi[0]])
            ratio = bb.duration.values / np.array(tg)
            comp.append(dict(subject=r.subject, bids_entity=r.bids_entity, epoch_index=e.epoch_index,
                             change_direction=e.change_direction, n_breaths=len(bb), median_ratio=np.median(ratio),
                             share60=np.mean((ratio >= 0.4) & (ratio <= 1.6)),
                             share20=np.mean((ratio >= 0.8) & (ratio <= 1.2))))
    Cm = pd.DataFrame(comp)
    Cm.to_csv(os.path.join(OD, "brun_compliance_epochs.csv"), index=False)
    e21 = E[E.type == "paced"][["subject", "bids_entity", "epoch_index"]].assign(in_e21=True)
    Cm = Cm.merge(e21, on=["subject", "bids_entity", "epoch_index"], how="left").fillna({"in_e21": False})
    rows = []
    for lab, D in (("all paced epochs, usable-belt runs", Cm), ("E21 paced epochs", Cm[Cm.in_e21])):
        Dm = D.dropna(subset=["share60"])
        ep_pass = Dm.share60 >= 0.5
        ps = Dm.assign(p=ep_pass).groupby("subject").p.mean()
        ep20 = Dm.share20 >= 0.5
        rows.append(dict(set=lab, n_epochs=len(D), n_epochs_scored=len(Dm), n_participants=Dm.subject.nunique(),
                         share60_median=Dm.share60.median(), share60_q25=Dm.share60.quantile(.25),
                         share60_mean=Dm.share60.mean(), epochs_fail60=int((~ep_pass).sum()),
                         participants_fail60=int((ps < 0.5).sum()),
                         share20_median=Dm.share20.median(), epochs_fail20=int((~ep20).sum()),
                         participants_fail20=int((Dm.assign(p=ep20).groupby("subject").p.mean() < 0.5).sum()),
                         median_period_ratio=Dm.median_ratio.median(), period_ratio_q25=Dm.median_ratio.quantile(.25),
                         period_ratio_q75=Dm.median_ratio.quantile(.75)))
    R = pd.DataFrame(rows)
    R.to_csv(os.path.join(RD, "EXPLORATORY_E29_compliance.csv"), index=False)
    print(R.round(3).T.to_string())


# --------------------------------------------------------------------------- E30 HRV
def hrv():
    import intero2023_loc_pulse as P
    G = glm()
    files = sorted(glob.glob(os.path.join(P.PMU_DIR, "**", "*.puls"), recursive=True))
    F = pd.DataFrame([dict(path=f, pid=P.pid_of(f), **P.pmu_read(f, footer_only=True)) for f in files])
    E = pd.read_csv(os.path.join(g.OUT, "e23", "epoch_model_table.csv"))
    E = E[E.type == "paced"].copy()
    eb = pd.read_csv(os.path.join(g.OUT, "e20", "epoch_breath.csv"))[["subject", "bids_entity", "trial_type",
                                                                       "epoch_index", "onset", "duration"]]
    E = E.drop(columns=["onset", "duration"]).merge(eb, on=["subject", "bids_entity", "trial_type", "epoch_index"],
                                                    validate="1:1")   # exact (unrounded) epoch windows
    runs = E[["subject", "bids_entity", "n_vol"]].drop_duplicates()
    br = pd.read_csv(os.path.join(OD, "brun_breaths.csv"))
    rq, re_ = [], []
    for r in runs.itertuples():
        f = os.path.join(P.BIDS, r.subject, "func", f"{r.subject}_{r.bids_entity}_bold.json")
        t = json.load(open(f)).get("AcquisitionTime"); h, m, s = t.split(":"); acq = int(h) * 3600 + int(m) * 60 + float(s)
        pid = int(r.subject[4:])
        c = F[(F.pid == pid) & (F.mdh_start_ms / 1000 <= acq) & (F.mdh_stop_ms / 1000 >= acq)]
        if len(c) != 1:
            rq.append(dict(subject=r.subject, bids_entity=r.bids_entity, matched=False, usable=False)); continue
        c = c.iloc[0]
        off = acq - c.mdh_start_ms / 1000 + P.CAL
        cover = min(1.0, max(0.0, (c.mdh_stop_ms / 1000 - (acq + P.CAL)) / (r.n_vol * L.TR)))
        p = P.pmu_read(c.path)
        B, insc, sat = P.beats_run(p["signal"], off, int(r.n_vol))
        Bs = B[insc]
        span = Bs.ibi[Bs.valid].sum() / (r.n_vol * L.TR)
        hr = 60 / Bs.ibi[Bs.valid].median() if Bs.valid.any() else np.nan
        ok = (cover >= P.RUN_MIN_COVER) and (span >= P.RUN_MIN_VALID) and P.HR_RANGE[0] <= hr <= P.HR_RANGE[1]
        rq.append(dict(subject=r.subject, bids_entity=r.bids_entity, matched=True, cover=cover, sat_scan=sat,
                       valid_span=span, hr_median=hr, usable=bool(ok)))
        if not ok:
            continue
        B = B.reset_index(drop=True)
        bb = br[(br.subject == r.subject) & (br.bids_entity == r.bids_entity) & br.keep.astype(bool)]
        for e in E[(E.subject == r.subject) & (E.bids_entity == r.bids_entity)].itertuples():
            a, z = e.onset, e.onset + e.duration
            inw = (B.t >= a) & (B.t < z)
            v = B[inw & B.valid]
            pair = inw & B.valid & inw.shift(1, fill_value=False) & B.valid.shift(1, fill_value=False)
            dif = (B.ibi - B.ibi.shift(1))[pair] * 1000
            vspan = v.ibi.sum() / e.duration
            okb = (len(v) >= 12) and (pair.sum() >= 10) and (vspan >= 0.6)
            rsa = []
            for q in bb[(bb.t_start >= a) & (bb.t_end <= z)].itertuples():
                w = B[(B.t >= q.t_start) & (B.t < q.t_end) & B.valid]
                if len(w) >= 2:
                    rsa.append((w.ibi.max() - w.ibi.min()) * 1000)
            re_.append(dict(subject=e.subject, bids_entity=e.bids_entity, epoch_index=e.epoch_index, n_ibi=len(v),
                            n_pairs=int(pair.sum()), valid_span=vspan, usable=bool(okb),
                            rmssd_ms=float(np.sqrt(np.mean(dif ** 2))) if okb else np.nan,
                            hr_bpm=60 / v.ibi.median() if okb else np.nan,
                            rsa_ms=float(np.mean(rsa)) if (okb and len(rsa) >= 2) else np.nan, n_rsa_breaths=len(rsa)))
    Q = pd.DataFrame(rq); H = pd.DataFrame(re_)
    Q.to_csv(os.path.join(OD, "brun_pulse_runs.csv"), index=False)
    H.to_csv(os.path.join(OD, "hrv_epochs.csv"), index=False)
    s = dict(runs=len(Q), runs_matched=int(Q.matched.sum()), runs_usable=int(Q.usable.sum()),
             participants_usable=Q[Q.usable].subject.nunique(), valid_span_median=Q.valid_span.median(),
             hr_run_median=Q.hr_median.median(), paced_epochs=len(E), epochs_scored=len(H),
             epochs_usable=int(H.usable.sum()), participants_with_hrv=H[H.usable].subject.nunique(),
             epochs_with_rsa=int(H.rsa_ms.notna().sum()), n_ibi_median=H[H.usable].n_ibi.median(),
             rmssd_median_ms=H.rmssd_ms.median(), rsa_median_ms=H.rsa_ms.median())
    S = pd.DataFrame([s]).T.reset_index(); S.columns = ["quantity", "value"]
    S.to_csv(os.path.join(RD, "EXPLORATORY_E30_pulse_quality.csv"), index=False)
    print(S.to_string())


if __name__ == "__main__":
    {"counts": counts, "loc_phase": loc_phase, "brun_phase": brun_phase, "timing": timing, "hrv": hrv}[sys.argv[1]]()
