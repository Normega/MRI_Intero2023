#!/usr/bin/env python
"""
intero2023_loc_pulse.py -- EXPLORATORY LOC-J (Preregistration/localizer_deviations.md, 2026-11-30):
block-level heart rate, pulse amplitude and breathing regularity for the localizer (physiology only).

  python Scripts/intero2023_loc_pulse.py index        # match each localizer run to its Siemens PMU .puls log
  python Scripts/intero2023_loc_pulse.py beats        # beat detection, run quality, block HR / pulse amplitude
  python Scripts/intero2023_loc_pulse.py regularity   # block breath-period and breath-amplitude CV (belt)

PMU .puls (finger photoplethysmograph, 400 Hz, 12-bit). Parsed as R/intero_pmu.R pmu_read(): comment blocks
5002 ... 6002 removed wherever they occur, 4 header words dropped, flag words removed BY VALUE, samples kept
in 0..4095. Run match: the localizer BOLD sidecar's AcquisitionTime must fall inside the log's MDH window
(same participant). Alignment: scan start (s into the log) = AcquisitionTime - LogStartMDHTime + 0.62
(PMU_CAL_S, fixed 2026-11-24 on the scanner's respiratory logs; the .puls log is on the same MDH clock).
No time of day and no log filename is written to the repo; per-run / per-block tables stay in
$OUT/loc_c3/pulse/.

Beats (fixed before any pulse value was seen):
  band-pass 0.5-8 Hz (Butterworth order 2, zero phase) over the scan window +- 5 s;
  candidate peaks: scipy find_peaks, distance 0.33 s, prominence >= 5% of the window's 5-95% range;
  kept peaks: prominence >= 40% of the running median prominence (11 peaks);
  IBI valid if 0.33-1.5 s, within 25% of the running median IBI (11 beats), and both beats outside
  railed stretches (raw 0 or 4095 within +-0.25 s).
  Pulse amplitude per beat: peak minus the minimum since the previous kept peak (filtered units),
  relative to the run median (amplitude gain cancels within run, as depth_rel).
Run usable: log covers >= 95% of the scan, valid IBIs span >= 70% of the scan, median HR 40-120 bpm.
Block (window onset + 3 s to block end, as LOC-G): HR = 60 / median valid IBI ending in the window;
pulse amplitude = median over those beats; usable if >= 8 valid IBIs spanning >= 60% of the window.
"""
import os, sys, re, glob, json, warnings
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import intero2023_loc_common as L
g = L.g
warnings.simplefilter("ignore")

PMU_DIR = os.environ.get("INTERO_PMU_PULS", "/media/normega/FB_Cluster_Data/intero2024/sourcedata/physio/pmu_puls")
BIDS = os.environ.get("INTERO_BIDS", "/media/normega/FB_Cluster_Data/intero2024/bids")
OD = os.path.join(g.OUT, "loc_c3", "pulse")
CACHE = "/media/normega/FB_Cluster_Data/intero2024/derivatives/localizer_qc_cache"
FLAGS = {33554432, 98304, 67108864, 163840}
FS, PMU_MAX, CAL = 400.0, 4095, 0.62
SKIP = 3.0
BAND = (0.5, 8.0)
MIN_IBI, MAX_IBI, IBI_TOL = 0.33, 1.5, 0.25
RUN_MIN_COVER, RUN_MIN_VALID, HR_RANGE = 0.95, 0.70, (40, 120)
BLK_MIN_IBI, BLK_MIN_SPAN = 8, 0.60


def pmu_read(path, footer_only=False):
    raw = open(path, encoding="latin-1").read()
    i = raw.find("5003")
    if i < 0:
        return None
    body, foot = raw[:i], raw[i:]

    def gnum(pat):
        m = re.search(pat + r"[^\n]*", foot)
        if not m:
            return np.nan
        x = re.findall(r"-?\d+", m.group(0))
        return float(x[-1]) if x else np.nan
    out = dict(mdh_start_ms=gnum("LogStartMDHTime"), mdh_stop_ms=gnum("LogStopMDHTime"))
    if footer_only:
        return out
    tok = body.split()
    num = np.array([float(t) if t.lstrip("-").isdigit() else np.nan for t in tok])
    o, c = num == 5002, num == 6002
    depth = np.cumsum(o) - np.cumsum(c)
    v = num[(depth == 0) & ~c]
    v = v[np.isfinite(v)][4:]
    v = v[~np.isin(v, list(FLAGS))]
    v = v[(v >= 0) & (v <= PMU_MAX)]
    out.update(signal=v, n=len(v))
    return out


def acq_seconds(sub, run):
    f = os.path.join(BIDS, sub, "func", f"{sub}_{L.entity(run)}_bold.json")
    if not os.path.exists(f):
        return np.nan
    t = json.load(open(f)).get("AcquisitionTime")
    if not t:
        return np.nan
    h, m, s = t.split(":")
    return int(h) * 3600 + int(m) * 60 + float(s)


def pid_of(path):
    for part in reversed(path.split(os.sep)):
        m = re.match(r"^P(\d+)_", part) or re.match(r"^INTERO\w*?_[PS](\d+)_", part)
        if m:
            return int(m.group(1))
    return None


def index():
    os.makedirs(OD, exist_ok=True)
    files = sorted(glob.glob(os.path.join(PMU_DIR, "**", "*.puls"), recursive=True))
    F = []
    for f in files:
        h = pmu_read(f, footer_only=True)
        F.append(dict(path=os.path.relpath(f, PMU_DIR), pid=pid_of(f), **h))
    F = pd.DataFrame(F)
    runs = L.run_list()
    rows = []
    for r in runs.itertuples():
        pid = int(r.subject.split("-")[1]); acq = acq_seconds(r.subject, r.run)
        c = F[(F.pid == pid) & (F.mdh_start_ms / 1000 <= acq) & (F.mdh_stop_ms / 1000 >= acq)] if np.isfinite(acq) else F.iloc[:0]
        row = dict(subject=r.subject, run=int(r.run), n_vol=int(r.n_vol), n_candidates=len(c))
        if len(c) == 1:
            c = c.iloc[0]
            off = acq - c.mdh_start_ms / 1000 + CAL
            row.update(path=c.path, offset_s=off,
                       cover=min(1.0, max(0.0, (c.mdh_stop_ms / 1000 - (acq + CAL)) / (r.n_vol * g.TR))))
        rows.append(row)
    R = pd.DataFrame(rows)
    R.to_csv(os.path.join(OD, "pulse_runs_index.csv"), index=False)     # outside the repo (log paths)
    print("puls files", len(F), "participants with files", F.pid.nunique())
    print("localizer runs", len(R), "matched", int((R.n_candidates == 1).sum()),
          "ambiguous", int((R.n_candidates > 1).sum()), "unmatched", int((R.n_candidates == 0).sum()))


def running_median(x, k):
    s = pd.Series(x)
    return s.rolling(k, center=True, min_periods=1).median().values


def beats_run(sig, off, n_vol):
    from scipy.signal import butter, sosfiltfilt, find_peaks
    i0 = int(round((off - 5) * FS)); i1 = int(round((off + n_vol * g.TR + 5) * FS))
    lo = max(i0, 0); x = sig[lo:min(i1, len(sig))].astype(float)
    t = (np.arange(len(x)) + lo) / FS - off                  # scan clock (s)
    rail = (x <= 0) | (x >= PMU_MAX)
    railw = np.convolve(rail.astype(float), np.ones(int(0.5 * FS) + 1), "same") > 0
    sos = butter(2, BAND, btype="band", fs=FS, output="sos")
    xf = sosfiltfilt(sos, x - np.median(x))
    rng = np.percentile(xf, 95) - np.percentile(xf, 5)
    pk, pr = find_peaks(xf, distance=int(MIN_IBI * FS), prominence=0.05 * rng)
    prom = pr["prominences"]
    pk = pk[prom >= 0.4 * running_median(prom, 11)]
    amp = np.array([xf[p] - xf[(pk[j - 1] if j else max(0, p - int(MAX_IBI * FS))):p + 1].min() for j, p in enumerate(pk)])
    tb = t[pk]
    ibi = np.diff(tb)
    med = running_median(ibi, 11)
    ok = (ibi >= MIN_IBI) & (ibi <= MAX_IBI) & (np.abs(ibi / med - 1) <= IBI_TOL) & ~railw[pk[1:]] & ~railw[pk[:-1]]
    B = pd.DataFrame(dict(t=tb[1:], ibi=ibi, valid=ok, amp=amp[1:]))
    insc = (B.t >= 0) & (B.t < n_vol * g.TR)
    sat = float(rail[(t >= 0) & (t < n_vol * g.TR)].mean())
    return B, insc, sat


def beats():
    R = pd.read_csv(os.path.join(OD, "pulse_runs_index.csv"))
    blk = pd.read_csv(os.path.join(CACHE, "blocks.csv"))
    rq, rb = [], []
    for r in R[R.n_candidates == 1].itertuples():
        p = pmu_read(os.path.join(PMU_DIR, r.path))
        fs_est = p["n"] / ((p["mdh_stop_ms"] - p["mdh_start_ms"]) / 1000)
        B, insc, sat = beats_run(p["signal"], r.offset_s, r.n_vol)
        Bs = B[insc]
        valid_span = Bs.ibi[Bs.valid].sum() / (r.n_vol * g.TR)
        hr_med = 60 / Bs.ibi[Bs.valid].median() if Bs.valid.any() else np.nan
        usable = (r.cover >= RUN_MIN_COVER) and (valid_span >= RUN_MIN_VALID) and HR_RANGE[0] <= hr_med <= HR_RANGE[1]
        rq.append(dict(subject=r.subject, run=r.run, fs_est=fs_est, cover=r.cover, sat_scan=sat,
                       valid_span=valid_span, hr_median=hr_med, usable=bool(usable)))
        if not usable:
            continue
        amp_run = Bs.amp[Bs.valid].median()
        for b in blk[(blk.subject == r.subject) & (blk.run == r.run)].itertuples():
            on, off = b.onset + SKIP, b.onset + b.duration
            w = B[(B.t >= on) & (B.t < off) & B.valid]
            span = w.ibi.sum() / (off - on)
            ok = (len(w) >= BLK_MIN_IBI) and (span >= BLK_MIN_SPAN)
            rb.append(dict(subject=r.subject, run=r.run, block_index=b.block_index, condition=b.trial_type,
                           n_ibi=len(w), span=span, hr_bpm=60 / w.ibi.median() if ok else np.nan,
                           pulse_amp_rel=w.amp.median() / amp_run if ok else np.nan, usable=bool(ok)))
    Q = pd.DataFrame(rq); Bk = pd.DataFrame(rb)
    Q.to_csv(os.path.join(OD, "pulse_run_quality.csv"), index=False)
    Bk.to_csv(os.path.join(OD, "pulse_blocks.csv"), index=False)
    print("runs scored", len(Q), "usable", int(Q.usable.sum()), "participants usable", Q[Q.usable].subject.nunique())
    print(Q[["fs_est", "cover", "sat_scan", "valid_span", "hr_median"]].describe().round(3).to_string())
    print("blocks", len(Bk), "usable", int(Bk.usable.sum()))


def regularity():
    """Breath-period and breath-amplitude CV per block, from the localizer QC belt segments
    (intero2023_localizer_qc.physio_segments; reproduces the cached n_breaths / period_cv / depth_rel)."""
    import pickle
    import intero2023_localizer_qc as Qc
    x, blocks, presses, U, seg, POL, polarity = Qc.physio_segments()
    ok_belt = lambda k: k in seg and U.set_index(["subject", "run"]).loc[k, "belt_grade"] in ("good", "degraded")
    rows = []
    for (sub, run), sg in seg.items():
        if not ok_belt((sub, run)):
            continue
        fs = sg["fs"]; xf = Qc.bandpass(sg["belt"], fs); pol = polarity.get(sub, 0)
        bt = Qc.breath_table(xf, fs, pol if pol else 1)
        if bt.empty:
            continue
        amp_run = bt.amp.median()
        for b in blocks[(blocks.subject == sub) & (blocks.run == run)].itertuples():
            on, off = b.onset + Qc.ENTRAIN_SKIP_S, b.onset + b.duration
            inb = bt[(bt.t_in >= on) & (bt.t_end <= off)]
            rows.append(dict(subject=sub, run=run, block_index=b.block_index, n_breaths=len(inb),
                             period_cv=inb.period.std() / inb.period.mean() if len(inb) >= 3 else np.nan,
                             amp_cv=inb.amp.std() / inb.amp.mean() if len(inb) >= 3 else np.nan,
                             depth_rel=inb.amp.median() / amp_run if len(inb) >= 2 else np.nan))
    R = pd.DataFrame(rows)
    _, _, BR, _, _ = pickle.load(open(os.path.join(Qc.CACHE, "physio_stage.pkl"), "rb"))
    M = BR.merge(R, on=["subject", "run", "block_index"], suffixes=("", "_new"))
    for v in ("n_breaths", "period_cv", "depth_rel"):
        a, b = M[v], M[v + "_new"]; f = a.notna() & b.notna()
        assert len(M) == len(BR) and np.abs(a[f] - b[f]).max() < 1e-9 and (a.isna() == b.isna()).all(), v
    os.makedirs(OD, exist_ok=True)
    R.to_csv(os.path.join(OD, "block_breath_regularity.csv"), index=False)
    print("blocks", len(R), "with CVs", int(R.amp_cv.notna().sum()), "(reproduces the cached breathing table)")


if __name__ == "__main__":
    {"index": index, "beats": beats, "regularity": regularity}[sys.argv[1]]()
