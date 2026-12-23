#!/usr/bin/env python
"""
intero2023_loc_ai.py -- EXPLORATORY LOC-AI (Preregistration/localizer_deviations.md, 2026-12-23): review of LOC-Q and a
corrected S2 set. (a) reproduces LOC-Q's stored measures; (b) S2c = S2 + gate-passing PMU runs with unresolved polarity,
with E36's crossing-interval rate.

  python Scripts/intero2023_loc_ai.py            # measures, block betas for added runs, review table
  Rscript Scripts/intero2023_loc_ai_mixed.R      # models

Per-block files stay outside the repo ($OUT/loc_c3/locai/).
"""
import os, sys, warnings
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import intero2023_loc_common as L
import intero2023_loc_q as Q
import intero2023_localizer_qc as qc
from intero2023_explore_e36 import window_measures, BELT_FLOOR
g = L.g
warnings.simplefilter("ignore")
OD = os.path.join(g.OUT, "loc_c3", "locai"); RD = os.path.join(g.REPO, "Analysis", "results")
K = ["subject", "run", "block_index"]


def finish(v):
    for n, cc in (("sd", "c_logdepth"), ("rate", "c_lograte"), ("cross_q", "c_q")):
        lv = np.log(v[n]); v[cc] = lv - lv.groupby([v.subject, v.run]).transform("mean")
    return v


def main():
    os.makedirs(OD, exist_ok=True); rows = []
    def say(item, n, note=""):
        rows.append(dict(item=item, value=n, note=note)); print(item, n, note, flush=True)
    S, _, _ = L.participant_sets()
    G = pd.read_csv(os.path.join(g.OUT, "loc_c3", "block_physio", "block_model_table.csv"))
    gruns = set(map(tuple, G[["subject", "run"]].drop_duplicates().values))
    runs = L.run_list(); runs = runs[runs.subject.isin(S["intero"])]
    cand = runs[[k not in gruns for k in zip(runs.subject, runs.run)]]
    blocks = pd.read_csv(os.path.join(qc.CACHE, "blocks.csv")); blocks = blocks[blocks.trial_type.isin(Q.CONDS)]
    say("runs in the Intero set", len(runs)); say("runs not in LOC-G", len(cand))
    idx, _ = Q.resp_index(cand)
    sig, src, nclip = {}, {}, 0
    for r in idx.itertuples():
        if r.n_candidates != 1:
            continue
        y, cover, sat = Q.pmu_segment(r.path, r.offset_s, r.n_vol)
        if cover >= Q.MIN_COVER and sat < Q.MAX_SAT:
            xf = qc.bandpass(y, Q.FS_OUT)
            if len(qc.breath_table(xf, Q.FS_OUT, 1)) >= Q.MIN_BREATHS:
                sig[(r.subject, r.run)] = xf; src[(r.subject, r.run)] = "pmu"
    say("PMU runs passing the gates", len(sig))
    x_, b_, pr, U, seg, POL, pol = qc.physio_segments()
    ug = U.set_index(["subject", "run"]).belt_grade
    ok_not_g = [k for k in zip(cand.subject, cand.run) if k in seg and ug.get(k) in ("good", "degraded")]
    say("runs with a usable belt that LOC-Q sent to the PMU", len(ok_not_g), "belt runs outside LOC-G")
    for k in gruns:
        sig[k] = qc.bandpass(seg[k]["belt"], seg[k]["fs"]); src[k] = "belt"
    nv = runs.set_index(["subject", "run"]).n_vol; out = []
    for (s, r), xf in sig.items():
        for b in blocks[(blocks.subject == s) & (blocks.run == r)].itertuples():
            if b.trial_type == "intero" and not (b.n_presses >= qc.MIN_PRESSES):
                continue
            nclip += (b.onset + b.duration) > nv[(s, r)] * g.TR
            m = window_measures(xf, Q.FS_OUT, b.onset + Q.SKIP, min(b.onset + b.duration, len(xf) / Q.FS_OUT))
            old = Q.block_measures(xf, qc.breath_table(xf, Q.FS_OUT, 1), b)
            out.append(dict(subject=s, run=int(r), block_index=int(b.block_index), condition=b.trial_type, source=src[(s, r)], sd=m["sd"], iqr=m["iqr"], rate=m["rate"],
                            n_cross=m["n_cross"], sd_q=old["sd_resp"], cross_q=old["cross_rate"]))
    D = pd.DataFrame(out); stored = pd.read_csv(os.path.join(Q.OD, "s2_physio.csv"))
    c = stored.merge(D, on=K, how="left")
    say("LOC-Q S2 blocks reproduced", int(c.sd_q.notna().sum()), f"of {len(stored)}; max |SD diff| {np.nanmax(abs(c.sd_resp - c.sd_q)):.1e}; max |rate diff| {np.nanmax(abs(c.cross_rate - c.cross_q)):.1e}")
    say("blocks running past the scan end", int(nclip))
    a = set(map(tuple, D[["subject", "run"]].drop_duplicates().values)); b0 = set(map(tuple, stored[["subject", "run"]].drop_duplicates().values))
    say("runs added by dropping the polarity rule", len(a - b0), f"{len({k[0] for k in a - b0} - {k[0] for k in b0})} new participants")
    low = (D.source == "belt") & (D.iqr < BELT_FLOOR)
    say("belt blocks below the signal floor", int(low.sum()), str(D[low].condition.value_counts().to_dict()))
    D[["subject", "run", "block_index"]].assign(low=low).to_csv(os.path.join(OD, "floor.csv"), index=False)
    cen = lambda x: finish(x[(x.n_cross >= 4) & np.isfinite(x.rate) & (x.sd > 0)].copy())
    cen(D).to_csv(os.path.join(OD, "s2c_nofloor.csv"), index=False)
    v = cen(D[~low])
    say("S2c blocks", len(v), f"{v.subject.nunique()} participants; Extero {int((v.condition == 'extero').sum())}")
    say("within-run r, corrected vs LOC-Q rate", round(float(np.corrcoef(v.c_lograte, v.c_q)[0, 1]), 3))
    m = G.merge(v, on=K, suffixes=("_g", ""))
    for z in ("c_logdepth", "c_lograte", "c_q", "c_logdepth_g", "c_lograte_g"):       # same blocks on both sides
        m[z] = m[z] - m.groupby(["subject", "run"])[z].transform("mean")
    for z, lab in (("c_logdepth", "depth"), ("c_lograte", "corrected rate"), ("c_q", "LOC-Q rate")):
        say(f"within-run r with LOC-G breath-based {lab}", round(float(np.corrcoef(m[z], m["c_lograte_g" if z != "c_logdepth" else "c_logdepth_g"])[0, 1]), 3), f"{len(m)} blocks")
    v.to_csv(os.path.join(OD, "s2c_physio.csv"), index=False)
    new = v[[k in (a - b0) for k in zip(v.subject, v.run)]]
    if len(new):
        betas(new[["subject", "run"]].drop_duplicates())
    pd.DataFrame(rows).to_csv(os.path.join(RD, "EXPLORATORY_LOC_AI_review.csv"), index=False)


def betas(new):
    """LOC-Q's betas() for the added runs (same masks, same model)."""
    import nibabel as nib
    from nilearn import image
    import intero2023_loc_block_physio as BP
    import intero2023_loc_l as LL
    M, ref = BP.masks(); bm = nib.load(g.GROUP_MASK).get_fdata() > 0
    for r in LL.MASKS:
        M[r] = bm & (image.resample_to_img(os.path.join(g.REPO, "ROIs", f"{r}.nii"), ref, interpolation="nearest", force_resample=True, copy_header=True).get_fdata() > 0)
    U = np.zeros(ref.shape, bool)
    for m in M.values():
        U |= m
    mi = nib.Nifti1Image(U.astype(np.uint8), ref.affine, ref.header); lin = np.flatnonzero(U.ravel())
    ix = {r: np.flatnonzero(np.isin(lin, np.flatnonzero(m.ravel()))) for r, m in M.items()}
    T = [x for r in new.merge(L.run_list(), on=["subject", "run"]).itertuples() for x in BP.betas_one(r.subject, int(r.run), int(r.n_vol), mi, ix)]
    pd.DataFrame(T).to_csv(os.path.join(OD, "added_block_betas.csv"), index=False)


if __name__ == "__main__":
    main()
