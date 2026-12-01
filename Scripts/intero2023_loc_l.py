#!/usr/bin/env python
"""
intero2023_loc_l.py -- EXPLORATORY LOC-L (Preregistration/localizer_deviations.md, 2026-12-01):
does breath attention activate interoceptive cortex, couple networks, or quiet them, at equal breathing?

  python Scripts/intero2023_loc_l.py betas     # (1) LSA block betas in CAREN PIns / COper / SM, ours and 2023
  python Scripts/intero2023_loc_l.py fc        # (2)+(3) per-block network coupling and SD, ours and 2023
  Rscript Scripts/intero2023_loc_l_mixed.R     # models -> Analysis/results/EXPLORATORY_LOC_L_*.csv

(1) reuses LOC-G's (intero2023_loc_block_physio.betas_one) and LOC-I's (intero2023_loc_farb2023_block.betas_one)
first-level fits unchanged, with new masks. (2)/(3) reuse stage C2's per-run denoising (intero2023_loc_connectivity
.denoise; H7 nuisance set and coupling, imported) with one window per block instead of concatenated windows.
Per-block tables stay outside the repo: $OUT/loc_c3/locl/.
"""
import os, sys, warnings
import numpy as np, pandas as pd, nibabel as nib
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import intero2023_loc_common as L
g = L.g
warnings.simplefilter("ignore")

OD = os.path.join(g.OUT, "loc_c3", "locl")
MASKS = ["caren_PIns", "caren_COper", "caren_SM"]
SHIFT, MIN_VOL_FC = 4.0, 10


def _masks(extra=None):
    from nilearn import image
    ref = nib.load(g.GROUP_MASK); bm = ref.get_fdata() > 0
    if extra is not None:
        bm = bm & extra
    M = {r: bm & (image.resample_to_img(os.path.join(g.REPO, "ROIs", f"{r}.nii"), ref, interpolation="nearest",
                                        force_resample=True, copy_header=True).get_fdata() > 0) for r in MASKS}
    U = np.zeros(ref.shape, bool)
    for m in M.values():
        U |= m
    lin = np.flatnonzero(U.ravel())
    idx = {r: np.flatnonzero(np.isin(lin, np.flatnonzero(m.ravel()))) for r, m in M.items()}
    return nib.Nifti1Image(U.astype(np.uint8), ref.affine, ref.header), idx


def betas():
    from joblib import Parallel, delayed
    import intero2023_loc_block_physio as BP
    import intero2023_loc_farb2023_block as FB
    import intero2023_loc_farb2023 as F
    os.makedirs(OD, exist_ok=True)
    # ours: LOC-G runs
    B = BP.block_set()
    runs = B[["subject", "run"]].drop_duplicates().merge(L.run_list(), on=["subject", "run"])
    mimg, idx = _masks()
    print("ours voxels", {r: len(i) for r, i in idx.items()}, "runs", len(runs), flush=True)
    res = Parallel(n_jobs=8, verbose=2)(delayed(BP.betas_one)(r.subject, int(r.run), int(r.n_vol), mimg, idx)
                                        for r in runs.itertuples())
    T = pd.DataFrame([x for rr in res for x in rr])
    T.to_csv(os.path.join(OD, "betas_ours.csv"), index=False)
    print("ours", T.shape, T.groupby("condition").size().to_dict(), flush=True)
    # 2023: LOC-I runs (both variants are fitted by FB.betas_one; base is used)
    mimg, idx = _masks(F.mask_img().get_fdata() > 0)
    o = FB.runs()
    print("2023 voxels", {r: len(i) for r, i in idx.items()}, "runs", len(o), flush=True)
    res = Parallel(n_jobs=8, verbose=2)(delayed(FB.betas_one)(int(r.Pnum), int(r.Session), int(r.Run), mimg, idx)
                                        for r in o.itertuples())
    T = pd.DataFrame([x for rr in res for x in rr])
    T = T[T.variant == "base"]
    T.to_csv(os.path.join(OD, "betas_2023.csv"), index=False)
    print("2023", T.shape, flush=True)


# --------------------------------------------------------------------------- (2)/(3) block-level FC and SD
def _blocks_fc(Y, gs, X, wins, fd, n):
    """wins: list of (key dict, onset, duration). Returns per-block rows for one analysis."""
    import intero2023_loc_connectivity as C
    import intero2023_h7_connectivity as H7
    _, idx = FCMASK
    Rv, Rg = C.denoise(Y, X, gs)
    S = np.column_stack([C.summarise(Rv, idx, H7.NETS, "median"), Rg])
    t = g.TR * (np.arange(n) + 0.5)
    rows = []
    for key, on, dur in wins:
        k = np.where((t >= on + SHIFT) & (t < on + dur + SHIFT) & (fd <= 0.5))[0]
        if len(k) < MIN_VOL_FC:
            continue
        seg = S[k] - S[k].mean(axis=0)
        cp, sd = H7.coupling(seg)
        r = dict(key, n_vol_fc=len(k))
        for pair, v in cp.items():
            r[f"z_{pair}"] = np.arctanh(v["r"]); r[f"zgs_{pair}"] = np.arctanh(v["r_gs"])
        for nn, s in sd.items():
            r[f"logsd_{nn}"] = np.log(s)
        rows.append(r)
    return rows


FCMASK = None


def _fc_ours(sub, run, n_vol, block_idx):
    import intero2023_loc_connectivity as C
    import intero2023_h7_connectivity as H7
    from nilearn.glm.first_level import make_first_level_design_matrix
    masker, _ = FCMASK
    Y = masker.transform(g.bold_path(sub, L.entity(run))).astype(np.float64)
    assert Y.shape[0] == n_vol
    gs = pd.read_csv(g.fmriprep_confounds_path(sub, L.entity(run)), sep="\t")["global_signal"].values[:, None]
    ev, model = C.loc_events(sub, run, n_vol)
    raw = pd.read_csv(L.events_path(sub, run), sep="\t")
    cf = L.read_confounds(sub, run, n_vol, [])
    Cn = cf[H7.NUIS].values.astype(float)
    fd = cf["framewise_displacement"].values
    wins = []
    for b in block_idx:
        e = raw[(raw.block_index == b) & raw.trial_type.isin(["intero", "extero", "match"])]
        assert len(e) == 1, (sub, run, b)
        e = e.iloc[0]
        dur = min(float(e.duration), n_vol * g.TR - float(e.onset))
        wins.append((dict(subject=sub, run=int(run), block_index=int(b)), float(e.onset), dur))
    ft = g.TR * (np.arange(n_vol) + 0.5)
    dm = make_first_level_design_matrix(ft, events=model, hrf_model="spm + derivative", drift_model=None,
                                        add_regs=Cn, add_reg_names=list(H7.NUIS))
    out = []
    for an, X in (("total", Cn), ("background", dm.drop(columns=["constant"]).values.astype(float))):
        out += [dict(r, analysis=an) for r in _blocks_fc(Y, gs, X, wins, fd, n_vol)]
    return out


def _fc_2023(pid, ses, run, blocks):
    import intero2023_loc_farb2023 as F
    import intero2023_h7_connectivity as H7
    from nilearn.glm.first_level import make_first_level_design_matrix
    masker, _ = FCMASK
    Y = masker.transform(F.bold(pid, ses, run)).astype(np.float64)
    n = Y.shape[0]
    cf = pd.read_csv(F.conf(pid, ses, run), sep="\t", na_values="n/a")
    assert len(cf) == n
    Cn = cf[H7.NUIS].fillna(0.0).values.astype(float)
    gs = cf[["global_signal"]].fillna(0.0).values
    fd = cf["framewise_displacement"].fillna(0.0).values
    import intero2023_loc_farb2023_block as FB
    o = FB.runs(); row = o[(o.Pnum == pid) & (o.Session == ses) & (o.Run == run)].iloc[0]
    ev = pd.DataFrame([dict(onset=float(row[f"{c}_{k}"]), duration=30.0, trial_type=c) for c in F.CONDS for k in (1, 2)])
    wins = [(dict(subject=pid, ses=ses, run=run, cond2023=c, rep=int(k)), float(row[f"{c}_{k}"]),
             min(30.0, n * F.TR - float(row[f"{c}_{k}"]))) for c, k in blocks]
    ft = F.TR * (np.arange(n) + 0.5)
    dm = make_first_level_design_matrix(ft, events=ev, hrf_model="spm + derivative", drift_model=None,
                                        add_regs=Cn, add_reg_names=list(H7.NUIS))
    out = []
    for an, X in (("total", Cn), ("background", dm.drop(columns=["constant"]).values.astype(float))):
        out += [dict(r, analysis=an) for r in _blocks_fc(Y, gs, X, wins, fd, n)]
    return out


def _init():
    global FCMASK
    import intero2023_loc_connectivity as C
    FCMASK = C.union_masker(C.net_masks())


def _run_ours(args):
    _init(); return _fc_ours(*args)


def _run_2023(args):
    _init(); return _fc_2023(*args)


def fc():
    from joblib import Parallel, delayed
    os.makedirs(OD, exist_ok=True)
    G = pd.read_csv(os.path.join(g.OUT, "loc_c3", "block_physio", "block_model_table.csv"))
    runs = G.groupby(["subject", "run"]).block_index.apply(list).reset_index().merge(L.run_list(), on=["subject", "run"])
    jobs = [(r.subject, int(r.run), int(r.n_vol), r.block_index) for r in runs.itertuples()]
    res = Parallel(n_jobs=8, verbose=2)(delayed(_run_ours)(j) for j in jobs)
    T = pd.DataFrame([x for rr in res for x in rr])
    T.to_csv(os.path.join(OD, "fc_ours.csv"), index=False)
    print("ours", T.shape, T.groupby("analysis").size().to_dict(), "of", len(G), "blocks", flush=True)
    I = pd.read_csv(os.path.join(g.OUT, "farb2023", "block", "block_model_table.csv"))
    I = I[(I.variant == "base") & I.condition.isin(["intero", "extero", "match"]) & (I.n_vol >= 12)]
    rr = I.groupby(["subject", "ses", "run"]).apply(lambda d: list(zip(d.cond2023, d.rep))).reset_index(name="blocks")
    jobs = [(int(r.subject), int(r.ses), int(r.run), r.blocks) for r in rr.itertuples()]
    res = Parallel(n_jobs=8, verbose=2)(delayed(_run_2023)(j) for j in jobs)
    T = pd.DataFrame([x for rr_ in res for x in rr_])
    T.to_csv(os.path.join(OD, "fc_2023.csv"), index=False)
    print("2023", T.shape, T.groupby("analysis").size().to_dict(), "of", len(I), "blocks", flush=True)


if __name__ == "__main__":
    {"betas": betas, "fc": fc}[sys.argv[1]]()
