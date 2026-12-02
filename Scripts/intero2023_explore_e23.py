#!/usr/bin/env python
"""
intero2023_explore_e23.py -- EXPLORATORY E23 (Preregistration/deviations.md, 2026-12-01): does MAIA x paced - free
(H6) survive epoch-level breathing depth and rate?

  python Scripts/intero2023_explore_e23.py betas    # E21's epoch model refitted in the IEAT sphere, dACC, AInsL, AInsR
  Rscript Scripts/intero2023_explore_e23_mixed.R    # (a) MAIA vs paced - free breathing; (b) type x MAIA models

Reuses intero2023_explore_e21 (epoch set, betas_one) unchanged. Per-epoch tables stay outside the repo ($OUT/e23/).
"""
import os, sys, warnings
import numpy as np, pandas as pd, nibabel as nib
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import intero2023_glm_common as g
import intero2023_explore_e21 as E
warnings.simplefilter("ignore")
OD = os.path.join(g.OUT, "e23")
MASKS = ["ieat_ACCsphere", "caren_dACC", "caren_AInsL", "caren_AInsR"]


def betas():
    from joblib import Parallel, delayed
    from nilearn import image
    os.makedirs(OD, exist_ok=True)
    S = pd.read_csv(os.path.join(E.OD, "epoch_set.csv"))
    runs = S[["subject", "bids_entity", "n_vol"]].drop_duplicates()
    ref = nib.load(g.GROUP_MASK); bm = ref.get_fdata() > 0
    M = {r: bm & (image.resample_to_img(os.path.join(g.REPO, "ROIs", f"{r}.nii"), ref, interpolation="nearest",
                                        force_resample=True, copy_header=True).get_fdata() > 0) for r in MASKS}
    U = np.zeros(ref.shape, bool)
    for m in M.values():
        U |= m
    mask_img = nib.Nifti1Image(U.astype(np.uint8), ref.affine, ref.header)
    lin = np.flatnonzero(U.ravel())
    roi_idx = {r: np.flatnonzero(np.isin(lin, np.flatnonzero(m.ravel()))) for r, m in M.items()}
    print("runs", len(runs), {r: len(i) for r, i in roi_idx.items()}, flush=True)
    res = Parallel(n_jobs=8, verbose=2)(delayed(E.betas_one)(r.subject, r.bids_entity, int(r.n_vol), mask_img, roi_idx)
                                        for r in runs.itertuples())
    T = pd.DataFrame([x for rr in res for x in rr])
    keep = ["subject", "bids_entity", "type", "epoch_index"] + MASKS
    B = pd.read_csv(os.path.join(E.OD, "epoch_model_table.csv")).merge(T[keep], on=keep[:4], how="left", validate="1:1")
    assert B[MASKS].notna().all().all()
    B.to_csv(os.path.join(OD, "epoch_model_table.csv"), index=False)
    print(B.shape, B.subject.nunique())


if __name__ == "__main__":
    {"betas": betas}[sys.argv[1]]()
