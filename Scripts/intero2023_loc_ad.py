#!/usr/bin/env python
"""
intero2023_loc_ad.py -- EXPLORATORY LOC-AD (Preregistration/localizer_deviations.md, 2026-12-17):
belt direction check.
  (a) belt rise (Ti) and fall (Te) times in every localizer condition, polarity-corrected and raw,
      by Match-set polarity group;
  (b) belt polarity checked against the CO2100C waveform: expired CO2 starts after the exhale onset
      with a constant transport delay, so the correct belt extremum gives a sharp lag distribution.
Group-level tables only: Analysis/results/EXPLORATORY_LOC_AD_*.csv. No wallclock time is written.
  python Scripts/intero2023_loc_ad.py        # logged (a) and (b)
  python Scripts/intero2023_loc_ad.py b2     # post hoc variant (b2), logged 2026-12-17
"""
import os, sys, re, warnings
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import intero2023_localizer_qc as qc
warnings.simplefilter("ignore")

RD = os.path.join(qc.REPO, "Analysis", "results")
PFX = "EXPLORATORY_LOC_AD_"
CO2_LP = 2.0
HYST = 0.10
MIN_SEP = 0.8
MIN_RANGE = 0.5        # %CO2, p90 - p10
LOOK = 12.0
WIN = 0.6
CONDS = ["rest", "self", "intero", "extero", "match"]


# ---- carry the CO2 channel alongside the belt through the stage-C1 segmentation ----
class Belt(np.ndarray):
    pass


_orig_read = qc.read_acq


def read_acq_co2(path):
    a = _orig_read(path)
    if a is None:
        return None
    import bioread
    from scipy.signal import resample_poly
    d = bioread.read_file(path)
    ic = next((i for i, c in enumerate(d.channels) if re.search("CO2", c.name, re.I)), None)
    if ic is not None:
        fs = float(d.channels[ic].samples_per_second)
        q = int(round(fs / qc.FS_OUT))
        a["co2"] = resample_poly(np.asarray(d.channels[ic].data, float), 1, q)
    return a


def cut_segment_co2(b, n_vol):
    belt, fs = _orig_cut(b, n_vol)
    a = b["a"]
    out = np.asarray(belt).view(Belt)
    out.co2 = None
    if "co2" in a:
        i0 = int(round(b["onset_s"] * fs)); i1 = i0 + len(belt)
        out.co2 = a["co2"][i0:i1] if i1 <= len(a["co2"]) else None
    return out, fs


_orig_cut = qc.cut_segment
qc.read_acq = read_acq_co2
qc.cut_segment = cut_segment_co2


def gmean(x):
    x = np.asarray(x, float); x = x[np.isfinite(x) & (x > 0)]
    return float(np.exp(np.log(x).mean())) if len(x) else np.nan


# ---- (a) rise / fall times ----
def rise_fall(seg, blocks, U, polarity):
    ok = U.set_index(["subject", "run"])
    rows = []
    for (sub, run), sg in sorted(seg.items()):
        if ok.loc[(sub, run), "belt_grade"] not in ("good", "degraded"):
            continue
        pol = polarity.get(sub, 0)
        if not pol:
            continue
        fs = sg["fs"]; xf = qc.bandpass(np.asarray(sg["belt"]), fs)
        bt = qc.breath_table(xf, fs, pol)
        for b in blocks[(blocks.subject == sub) & (blocks.run == run)].itertuples():
            if b.trial_type not in CONDS:
                continue
            on, off = b.onset + qc.ENTRAIN_SKIP_S, b.onset + b.duration
            inb = bt[(bt.t_in >= on) & (bt.t_end <= off)]
            if len(inb) < 2:
                continue
            ti = (inb.t_ex - inb.t_in).values; te = (inb.t_end - inb.t_ex).values
            rise, fall = (ti, te) if pol == 1 else (te, ti)     # raw belt rise / fall
            rows.append(dict(subject=sub, run=run, condition=b.trial_type, polarity=pol,
                             ti=gmean(ti), te=gmean(te), raw_rise=gmean(rise), raw_fall=gmean(fall)))
    B = pd.DataFrame(rows)
    P = B.groupby(["subject", "polarity", "condition"])[["ti", "te", "raw_rise", "raw_fall"]] \
         .agg(lambda v: gmean(v)).reset_index()
    out = []
    for grp, d0 in [("all", P), ("polarity +1", P[P.polarity == 1]), ("polarity -1", P[P.polarity == -1])]:
        for c in CONDS:
            d = d0[d0.condition == c]
            if d.empty:
                continue
            out.append(dict(group=grp, condition=c, n_participants=len(d),
                            ti_s=gmean(d.ti), te_s=gmean(d.te), ie_ratio=gmean(d.ti / d.te),
                            n_ti_lt_te=int((d.ti < d.te).sum()),
                            raw_rise_s=gmean(d.raw_rise), raw_fall_s=gmean(d.raw_fall),
                            n_raw_rise_lt_fall=int((d.raw_rise < d.raw_fall).sum())))
    return pd.DataFrame(out)


# ---- (b) CO2 polarity ----
def crossings(y, fs):
    lo, hi = np.percentile(y, 10), np.percentile(y, 90)
    med = np.median(y); h = HYST * (hi - lo)
    ups, downs, state, last = [], [], None, -np.inf
    for i, v in enumerate(y):
        if state != "hi" and v > med + h:
            if state is not None and (i / fs - last) >= MIN_SEP:
                ups.append(i / fs); last = i / fs
            state = "hi"
        elif state != "lo" and v < med - h:
            if state is not None and (i / fs - last) >= MIN_SEP:
                downs.append(i / fs); last = i / fs
            state = "lo"
    return np.array(ups), np.array(downs), hi - lo


def concentration(events, anchors):
    """Largest share of events with a candidate lag (event - anchor, 0..LOOK s) inside a WIN window."""
    if len(events) < 5 or len(anchors) < 5:
        return np.nan, np.nan
    L = [ev - anchors[(anchors < ev) & (anchors >= ev - LOOK)] for ev in events]
    grid = np.arange(0, LOOK - WIN + 1e-9, 0.05)
    best, arg = 0.0, np.nan
    for g0 in grid:
        s = np.mean([np.any((l >= g0) & (l < g0 + WIN)) for l in L])
        if s > best:
            best, arg = s, g0 + WIN / 2
    return best, arg


def co2_polarity(seg, U, polarity):
    from scipy.signal import butter, sosfiltfilt
    ok = U.set_index(["subject", "run"])
    rows = []
    for (sub, run), sg in sorted(seg.items()):
        if ok.loc[(sub, run), "belt_grade"] not in ("good", "degraded"):
            continue
        co2 = getattr(sg["belt"], "co2", None)
        rec = dict(subject=sub, run=run, match_polarity=polarity.get(sub, 0))
        if co2 is None:
            rec["co2_status"] = "no_channel"; rows.append(rec); continue
        fs = sg["fs"]
        y = sosfiltfilt(butter(2, CO2_LP, btype="low", fs=fs, output="sos"), co2)
        ups, downs, rng = crossings(y, fs)
        rec["co2_range"] = rng
        if rng < MIN_RANGE or len(ups) < 10:
            rec["co2_status"] = "flat"; rows.append(rec); continue
        xf = qc.bandpass(np.asarray(sg["belt"]), fs)
        idx, kind = qc.detect_breaths(xf, fs)
        pk, tr = idx[kind == 1] / fs, idx[kind == -1] / fs
        cu_p, du_p = concentration(ups, pk); cd_t, dd_t = concentration(downs, tr)
        cu_t, du_t = concentration(ups, tr); cd_p, dd_p = concentration(downs, pk)
        s_plus, s_minus = cu_p + cd_t, cu_t + cd_p
        imp = 1 if s_plus > s_minus else (-1 if s_minus > s_plus else 0)
        # CO2-high duty vs belt exhale fraction under the implied sign
        duty = float(np.mean(y > np.median(y)))
        bt = qc.breath_table(xf, fs, imp if imp else 1)
        te_frac = float(((bt.t_end - bt.t_ex) / bt.period).median()) if len(bt) else np.nan
        rec.update(co2_status="ok", n_up=len(ups), n_down=len(downs),
                   score_plus=s_plus, score_minus=s_minus, co2_polarity=imp,
                   delay_up_s=du_p if imp == 1 else du_t, delay_down_s=dd_t if imp == 1 else dd_p,
                   co2_high_duty=duty, belt_exhale_frac=te_frac)
        rows.append(rec)
    return pd.DataFrame(rows)


def main():
    x, blocks, presses, U, seg, POL, polarity = qc.physio_segments()
    A = rise_fall(seg, blocks, U, polarity)
    A.to_csv(os.path.join(RD, PFX + "rise_fall.csv"), index=False)
    print(A.round(3).to_string(index=False))
    R = co2_polarity(seg, U, polarity)
    print(R.co2_status.value_counts().to_string())
    ok = R[R.co2_status == "ok"]
    part = ok.groupby("subject").agg(match_polarity=("match_polarity", "first"),
                                     co2_sum=("co2_polarity", "sum"), n_runs=("run", "size"),
                                     margin=("score_plus", "mean"), margin_m=("score_minus", "mean"),
                                     delay_up=("delay_up_s", "median"), delay_down=("delay_down_s", "median"),
                                     duty=("co2_high_duty", "median"), te_frac=("belt_exhale_frac", "median"))
    part["co2_polarity"] = np.sign(part.co2_sum)
    out = []
    for grp, d in [("all", part), ("match +1", part[part.match_polarity == 1]),
                   ("match -1", part[part.match_polarity == -1]), ("match unresolved", part[part.match_polarity == 0])]:
        if d.empty:
            continue
        res = d[d.co2_polarity != 0]
        out.append(dict(group=grp, n_participants=len(d), n_runs=int(d.n_runs.sum()),
                        n_co2_resolved=len(res),
                        n_agree=int((res.co2_polarity == res.match_polarity).sum()),
                        n_disagree=int(((res.co2_polarity != res.match_polarity) & (res.match_polarity != 0)).sum()),
                        n_co2_plus=int((res.co2_polarity == 1).sum()), n_co2_minus=int((res.co2_polarity == -1).sum()),
                        score_correct_median=float(np.median(np.where(d.co2_polarity == 1, d.margin, d.margin_m))),
                        score_other_median=float(np.median(np.where(d.co2_polarity == 1, d.margin_m, d.margin))),
                        delay_up_median_s=float(d.delay_up.median()), delay_down_median_s=float(d.delay_down.median()),
                        co2_high_duty_median=float(d.duty.median()), belt_exhale_frac_median=float(d.te_frac.median())))
    O = pd.DataFrame(out)
    O.to_csv(os.path.join(RD, PFX + "co2_polarity.csv"), index=False)
    st = R.co2_status.value_counts().rename_axis("co2_status").reset_index(name="n_runs")
    st.to_csv(os.path.join(RD, PFX + "co2_coverage.csv"), index=False)
    print(O.round(3).T.to_string())


# ---- (b2) post hoc variant: delay from breathing frequency (sign-free), then sign ----
def inst_freq(x, fs):
    from scipy.signal import hilbert
    from scipy.ndimage import median_filter
    ph = np.unwrap(np.angle(hilbert(x)))
    f = np.gradient(ph) * fs / (2 * np.pi)
    return median_filter(f, size=int(5 * fs) | 1)


def co2_polarity_b2(seg, U, polarity):
    from scipy.signal import decimate
    ok = U.set_index(["subject", "run"])
    rows = []
    for (sub, run), sg in sorted(seg.items()):
        if ok.loc[(sub, run), "belt_grade"] not in ("good", "degraded"):
            continue
        co2 = getattr(sg["belt"], "co2", None)
        rec = dict(subject=sub, run=run, match_polarity=polarity.get(sub, 0))
        if co2 is None:
            rec["status"] = "no_channel"; rows.append(rec); continue
        fs = sg["fs"]
        lo, hi = np.percentile(co2, 10), np.percentile(co2, 90)
        if hi - lo < MIN_RANGE:
            rec["status"] = "flat"; rows.append(rec); continue
        xb = qc.bandpass(np.asarray(sg["belt"]), fs); xc = qc.bandpass(co2, fs)
        q = 5; fsd = fs / q                                   # 10 Hz for the lag search
        fb = inst_freq(xb, fs)[::q]; fc = inst_freq(xc, fs)[::q]
        fb = (fb - fb.mean()) / fb.std(); fc = (fc - fc.mean()) / fc.std()
        lags = np.arange(0, int(20 * fsd) + 1)
        r = np.array([np.corrcoef(fc[l:], fb[:len(fb) - l])[0, 1] for l in lags])
        il = int(np.nanargmax(r)); d = lags[il] / fsd
        rec.update(delay_s=d, delay_r=float(r[il]))
        if r[il] < 0.3:
            rec["status"] = "delay_unresolved"; rows.append(rec); continue
        n = int(round(d * fs))
        db = np.gradient(xb)
        c = float(np.corrcoef(xc[n:], db[:len(db) - n])[0, 1])
        imp = 1 if c < 0 else -1
        bt = qc.breath_table(xb, fs, imp)
        rec.update(status="ok", r_co2_dbelt=c, co2_polarity=imp,
                   co2_high_duty=float(np.mean(co2 > 0.5 * (lo + hi))),
                   belt_exhale_frac=float(((bt.t_end - bt.t_ex) / bt.period).median()) if len(bt) else np.nan)
        rows.append(rec)
    return pd.DataFrame(rows)


def main_b2():
    x, blocks, presses, U, seg, POL, polarity = qc.physio_segments()
    R = co2_polarity_b2(seg, U, polarity)
    print(R.status.value_counts().to_string())
    ok = R[R.status == "ok"]
    part = ok.groupby("subject").agg(match_polarity=("match_polarity", "first"), n_runs=("run", "size"),
                                     r=("r_co2_dbelt", "mean"), delay=("delay_s", "median"),
                                     delay_r=("delay_r", "median"), duty=("co2_high_duty", "median"),
                                     te_frac=("belt_exhale_frac", "median"))
    part["co2_polarity"] = np.where(part.r < 0, 1, -1)
    out = []
    for grp, d in [("all", part), ("match +1", part[part.match_polarity == 1]),
                   ("match -1", part[part.match_polarity == -1]), ("match unresolved", part[part.match_polarity == 0])]:
        if d.empty:
            continue
        res = d[d.match_polarity != 0]
        out.append(dict(group=grp, n_participants=len(d), n_runs=int(d.n_runs.sum()),
                        n_agree=int((res.co2_polarity == res.match_polarity).sum()),
                        n_disagree=int((res.co2_polarity != res.match_polarity).sum()),
                        n_co2_plus=int((d.co2_polarity == 1).sum()), n_co2_minus=int((d.co2_polarity == -1).sum()),
                        abs_r_median=float(d.r.abs().median()), delay_median_s=float(d.delay.median()),
                        delay_q25_s=float(d.delay.quantile(.25)), delay_q75_s=float(d.delay.quantile(.75)),
                        delay_r_median=float(d.delay_r.median()),
                        co2_high_duty_median=float(d.duty.median()), belt_exhale_frac_median=float(d.te_frac.median())))
    O = pd.DataFrame(out)
    O.to_csv(os.path.join(RD, PFX + "co2_polarity_b2.csv"), index=False)
    st = R.status.value_counts().rename_axis("status").reset_index(name="n_runs")
    st.to_csv(os.path.join(RD, PFX + "co2_coverage_b2.csv"), index=False)
    print(O.round(3).T.to_string())


if __name__ == "__main__":
    main_b2() if sys.argv[1:] == ["b2"] else main()
