"""Small group-level tables that back manuscript Figure 2 (no new analysis).

FIGURE2_parcels394.csv      per-parcel mean t, ours (LOC_L1) and 2023 (Intero - Extero), 394 parcels;
                            reproduces the preregistered parcel comparison (intero2023_loc_farb2023.compare, part a).
FIGURE2_H1_subject_masks.csv per-participant paced - free effect (H1 contrast, base variant, set all) in each
                            H1 mask; the means reproduce roi_mean in H1_var-base_set-all_roi.csv.
Participant codes only; no dates, names or free text.
"""
import json
import os
import sys

import nibabel as nib
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import intero2023_group as G          # noqa: E402
import intero2023_loc_cortgrad as Q   # noqa: E402
import intero2023_loc_farb2023 as F   # noqa: E402

g = F.g
RD = os.path.join(g.REPO, "Analysis", "results")


def parcels():
    gm = nib.load(g.GROUP_MASK).get_fdata() > 0
    m23 = F.mask_img().get_fdata() > 0
    ours = nib.load(os.path.join(g.OUT, "group", "LOC_L1", "cope.nii.gz")).get_fdata(dtype=np.float32)
    t_ours = F.tmap(ours, gm)
    t23 = F.tmap(F.stack(6, "AImAE"), m23)
    both = gm & m23
    lab, _, _, _, _, keep = Q.vol_parcels()
    kid = np.flatnonzero(keep) + 1
    pa = np.array([t_ours[(lab == k) & both].mean() for k in kid])
    pb = np.array([t23[(lab == k) & both].mean() for k in kid])
    out = pd.DataFrame({"parcel": kid, "ours_t": pa, "t2023": pb})
    print(f"parcels: {len(out)}, r = {np.corrcoef(pa, pb)[0, 1]:.3f}")
    out.to_csv(os.path.join(RD, "FIGURE2_parcels394.csv"), index=False)


def h1_subjects():
    label = "H1_var-base_set-all"
    subs = json.load(open(os.path.join(RD, f"{label}_subjects.json")))["subjects"]
    imgs = [nib.load(G.fl(s, "base", G.CON["H1"], "effect")) for s in subs]
    ref = pd.read_csv(os.path.join(RD, f"{label}_roi.csv"))
    rows = []
    for roi in G.SETS["H1"]:
        v = G.roi_mean(imgs, G.ROI(roi))
        want = ref[(ref.roi == roi) & (ref.test == "predicted")].roi_mean.iloc[0]
        assert abs(v.mean() - want) < 1e-5, (roi, v.mean(), want)
        rows += [dict(subject=s, roi=roi, value=x) for s, x in zip(subs, v)]
    out = pd.DataFrame(rows)
    print(f"H1 subject masks: {out.subject.nunique()} participants x {out.roi.nunique()} masks")
    out.to_csv(os.path.join(RD, "FIGURE2_H1_subject_masks.csv"), index=False)


if __name__ == "__main__":
    parcels()
    h1_subjects()
