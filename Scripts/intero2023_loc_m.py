#!/usr/bin/env python
"""
intero2023_loc_m.py -- EXPLORATORY LOC-M (Preregistration/localizer_deviations.md, 2026-12-01):
(a) is breath attention a deactivated but more dynamic state? (block-level variability, Lempel-Ziv complexity,
eigenspectrum entropy, state-change rate over 394 Schaefer-400 parcels; ours and 2023);
(b) do quieter or more coupled Intero blocks track the breath better? (ours only)

  python Scripts/intero2023_loc_m.py dyn      # per-block dynamics measures, ours and 2023
  python Scripts/intero2023_loc_m.py track    # step-1 block tracking PLV for the LOC-G Intero blocks
  Rscript Scripts/intero2023_loc_m_mixed.R    # models -> Analysis/results/EXPLORATORY_LOC_M_*.csv

Signals and denoising are stage C2's (intero2023_loc_connectivity.denoise; H7 nuisance set), block windows are
LOC-L's, cut to the first N_FIX FD-passing volumes. Per-block tables stay outside the repo: $OUT/loc_c3/locm/.
"""
import os, sys, pickle, warnings
import numpy as np, pandas as pd, nibabel as nib
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import intero2023_loc_common as L
g = L.g
warnings.simplefilter("ignore")

OD = os.path.join(g.OUT, "loc_c3", "locm")
SHIFT, N_FIX, N_SHUF, SEED = 4.0, 12, 20, 20261201
MASKERS = None


def lz76(s):
    """Lempel-Ziv (1976) complexity of a '0'/'1' string (exhaustive-history phrase count)."""
    i, c, n = 0, 0, len(s)
    while i < n:
        l = 1
        while i + l <= n and s[i:i + l] in s[:i + l - 1]:
            l += 1
        c += 1; i += l
    return c


def block_measures(P, Pbin, S, k, fd, rng):
    """P: denoised parcel series (T x 394); Pbin: run-median binarisation; S: network medians + global (T x 6);
    k: the N_FIX kept volume indices."""
    import intero2023_h7_connectivity as H7
    X = P[k] - P[k].mean(axis=0)
    r = dict(n_vol_dyn=len(k), fd_mean=float(fd[k].mean()))
    r["mean_logsd"] = float(np.log(X.std(axis=0, ddof=1)).mean())
    bits = "".join("".join("1" if b else "0" for b in row) for row in Pbin[k])
    c = lz76(bits)
    arr = np.frombuffer(bits.encode(), dtype=np.uint8).copy()
    sh = []
    for _ in range(N_SHUF):
        rng.shuffle(arr); sh.append(lz76(arr.tobytes().decode()))
    r["lzc"] = c / np.mean(sh)
    lam = np.clip(np.linalg.eigvalsh(X @ X.T), 0, None)
    p = lam / lam.sum(); p = p[p > 0]
    r["eig_entropy"] = float(-(p * np.log(p)).sum() / np.log(N_FIX - 1))
    r["participation_ratio"] = float(lam.sum() ** 2 / (lam ** 2).sum())
    adj = [j for j in range(len(k) - 1) if k[j + 1] == k[j] + 1]
    r["state_change"] = float(np.mean([1 - np.corrcoef(X[j], X[j + 1])[0, 1] for j in adj])) if adj else np.nan
    r["n_adjacent"] = len(adj)
    seg = S[k] - S[k].mean(axis=0)
    cp, sd = H7.coupling(seg)
    r["n12_z_SAL-DMN"] = np.arctanh(cp["SAL-DMN"]["r"]); r["n12_zgs_SAL-DMN"] = np.arctanh(cp["SAL-DMN"]["r_gs"])
    for nn, s in sd.items():
        r[f"n12_logsd_{nn}"] = np.log(s)
    return r


def run_blocks(Yp, Yn, gs, Xs, wins, fd, n, rng):
    import intero2023_loc_connectivity as C
    import intero2023_h7_connectivity as H7
    _, nidx = MASKERS["net"]
    t = g.TR * (np.arange(n) + 0.5)
    out = []
    for an, X in Xs:
        Rp, _ = C.denoise(Yp, X, gs)
        Rn, Rg = C.denoise(Yn, X, gs)
        S = np.column_stack([C.summarise(Rn, nidx, H7.NETS, "median"), Rg])
        Pbin = Rp > np.median(Rp, axis=0)
        for key, on, dur in wins:
            kk = np.where((t >= on + SHIFT) & (t < on + dur + SHIFT) & (fd <= 0.5))[0]
            if len(kk) < N_FIX:
                continue
            out.append(dict(key, analysis=an, n_vol_window=len(kk), **block_measures(Rp, Pbin, S, kk[:N_FIX], fd, rng)))
    return out


def _signals(path):
    im = nib.load(path)
    im = nib.Nifti1Image(np.asarray(im.dataobj, dtype=np.float32), im.affine, im.header)
    pm, pidx = MASKERS["parc"]
    V = pm.transform(im).astype(np.float64)
    Yp = np.column_stack([V[:, ix].mean(axis=1) for ix in pidx.values()])
    Yn = MASKERS["net"][0].transform(im).astype(np.float64)
    return Yp, Yn


def _init():
    global MASKERS
    if MASKERS is None:
        import intero2023_loc_connectivity as C
        import intero2023_loc_matchj as MJm
        from nilearn.maskers import NiftiMasker
        img, pidx = MJm.parcel_index(nib.load(g.GROUP_MASK))
        MASKERS = dict(net=C.union_masker(C.net_masks()), parc=(NiftiMasker(mask_img=img).fit(), pidx))


def _ours(sub, run, n_vol, block_idx):
    _init()
    import intero2023_loc_connectivity as C
    import intero2023_h7_connectivity as H7
    from nilearn.glm.first_level import make_first_level_design_matrix
    rng = np.random.default_rng([SEED, int(sub.split("-")[1]), int(run)])
    Yp, Yn = _signals(g.bold_path(sub, L.entity(run)))
    assert Yp.shape[0] == n_vol
    gs = pd.read_csv(g.fmriprep_confounds_path(sub, L.entity(run)), sep="\t")["global_signal"].values[:, None]
    _, model = C.loc_events(sub, run, n_vol)
    raw = pd.read_csv(L.events_path(sub, run), sep="\t")
    cf = L.read_confounds(sub, run, n_vol, [])
    Cn = cf[H7.NUIS].values.astype(float); fd = cf["framewise_displacement"].values
    wins = []
    for b in block_idx:
        e = raw[(raw.block_index == b) & raw.trial_type.isin(["intero", "extero", "match"])].iloc[0]
        wins.append((dict(subject=sub, run=int(run), block_index=int(b)), float(e.onset),
                     min(float(e.duration), n_vol * g.TR - float(e.onset))))
    ft = g.TR * (np.arange(n_vol) + 0.5)
    dm = make_first_level_design_matrix(ft, events=model, hrf_model="spm + derivative", drift_model=None,
                                        add_regs=Cn, add_reg_names=list(H7.NUIS))
    return run_blocks(Yp, Yn, gs, [("total", Cn), ("background", dm.drop(columns=["constant"]).values.astype(float))],
                      wins, fd, n_vol, rng)


def _f2023(pid, ses, run, blocks):
    _init()
    import intero2023_loc_farb2023 as F
    import intero2023_loc_farb2023_block as FB
    import intero2023_h7_connectivity as H7
    from nilearn.glm.first_level import make_first_level_design_matrix
    rng = np.random.default_rng([SEED, 1000 + pid, ses, run])
    Yp, Yn = _signals(F.bold(pid, ses, run))
    n = Yp.shape[0]
    cf = pd.read_csv(F.conf(pid, ses, run), sep="\t", na_values="n/a")
    assert len(cf) == n
    Cn = cf[H7.NUIS].fillna(0.0).values.astype(float)
    gs = cf[["global_signal"]].fillna(0.0).values
    fd = cf["framewise_displacement"].fillna(0.0).values
    o = FB.runs(); row = o[(o.Pnum == pid) & (o.Session == ses) & (o.Run == run)].iloc[0]
    ev = pd.DataFrame([dict(onset=float(row[f"{c}_{k}"]), duration=30.0, trial_type=c) for c in F.CONDS for k in (1, 2)])
    wins = [(dict(subject=pid, ses=ses, run=run, cond2023=c, rep=int(k)), float(row[f"{c}_{k}"]),
             min(30.0, n * F.TR - float(row[f"{c}_{k}"]))) for c, k in blocks]
    ft = F.TR * (np.arange(n) + 0.5)
    dm = make_first_level_design_matrix(ft, events=ev, hrf_model="spm + derivative", drift_model=None,
                                        add_regs=Cn, add_reg_names=list(H7.NUIS))
    return run_blocks(Yp, Yn, gs, [("total", Cn), ("background", dm.drop(columns=["constant"]).values.astype(float))],
                      wins, fd, n, rng)


def dyn():
    from joblib import Parallel, delayed
    os.makedirs(OD, exist_ok=True)
    G = pd.read_csv(os.path.join(g.OUT, "loc_c3", "block_physio", "block_model_table.csv"))
    runs = G.groupby(["subject", "run"]).block_index.apply(list).reset_index().merge(L.run_list(), on=["subject", "run"])
    res = Parallel(n_jobs=8, verbose=2)(delayed(_ours)(r.subject, int(r.run), int(r.n_vol), r.block_index)
                                        for r in runs.itertuples())
    T = pd.DataFrame([x for rr in res for x in rr])
    T.to_csv(os.path.join(OD, "dyn_ours.csv"), index=False)
    print("ours", T.shape, T.groupby("analysis").size().to_dict(), "of", len(G), "blocks", flush=True)
    I = pd.read_csv(os.path.join(g.OUT, "farb2023", "block", "block_model_table.csv"))
    I = I[(I.variant == "base") & I.condition.isin(["intero", "extero", "match"]) & (I.n_vol >= 12)]
    rr = I.groupby(["subject", "ses", "run"]).apply(lambda d: list(zip(d.cond2023, d.rep))).reset_index(name="blocks")
    res = Parallel(n_jobs=8, verbose=2)(delayed(_f2023)(int(r.subject), int(r.ses), int(r.run), r.blocks)
                                        for r in rr.itertuples())
    T = pd.DataFrame([x for rr_ in res for x in rr_])
    T.to_csv(os.path.join(OD, "dyn_2023.csv"), index=False)
    print("2023", T.shape, T.groupby("analysis").size().to_dict(), "of", len(I), "blocks", flush=True)


def track():
    import intero2023_loc_depth_c1 as D
    os.makedirs(OD, exist_ok=True)
    _, _, _, TK, _ = pickle.load(open(os.path.join(D.CACHE, "physio_stage.pkl"), "rb"))
    G = pd.read_csv(os.path.join(g.OUT, "loc_c3", "block_physio", "block_model_table.csv"))
    T = G[G.condition == "intero"][["subject", "run", "block_index"]].merge(
        TK[["subject", "run", "block_index", "press_plv", "press_plv_chance"]], on=["subject", "run", "block_index"],
        how="left")
    assert T.press_plv.notna().all()
    T.to_csv(os.path.join(OD, "tracking_blocks.csv"), index=False)
    print("tracking blocks", len(T), "participants", T.subject.nunique())


if __name__ == "__main__":
    {"dyn": dyn, "track": track}[sys.argv[1]]()
