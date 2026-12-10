#!/usr/bin/env python
"""
intero2023_explore_e27.py -- EXPLORATORY E27 (Preregistration/deviations.md, 2026-12-10): does end-tidal CO2 rise
with a slower pacer while BOLD falls? Logged and committed (e702d06) before any value was computed.

  python Scripts/intero2023_loc_yz.py epochs    # (LOC-Y epoch arm) rating-window betas, variant 'rating'
  python Scripts/intero2023_explore_e27.py      # PetCO2 windows per paced epoch -> $OUT/loc_c3/locyz/e27_epochs.csv
  Rscript Scripts/intero2023_explore_e27.R      # models

E26's paced epochs (E21 / E23 epoch table). PetCO2 = petco2_raw per volume (volume-start times, TR 2 s):
  late = [onset + duration / 2, epoch end)   (primary)      post = [epoch end, end + 12 s)   (secondary)
usable if >= 2 finite values and >= 50% finite. Rating-window betas (cortical GM etc.): E21 base model with each
rating window that directly follows an epoch as its own regressor (intero2023_loc_yz.epochs_one).
"""
import os, sys
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import intero2023_glm_common as g
OD = os.path.join(g.OUT, "loc_c3", "locyz")
WINDOWS = {"late": lambda o, d: (o + d / 2, o + d), "post": lambda o, d: (o + d, o + d + 12.0)}


def main():
    S = pd.read_csv(os.path.join(g.OUT, "e23", "epoch_model_table.csv"))
    P = S[S.type == "paced"].copy()
    for w in WINDOWS:
        P[f"petco2_{w}"] = np.nan
    for (s, e), d in P.groupby(["subject", "bids_entity"]):
        f = os.path.join(g.REPO, "Data", "regressors", f"{s}_{e}_petco2.tsv")
        if not os.path.exists(f):
            continue
        p = pd.read_csv(f, sep="\t", na_values=["n/a", "NA"]).petco2_raw.values.astype(float)
        vt = np.arange(len(p)) * g.TR
        for i, x in zip(d.index, d.itertuples()):
            for w, fn in WINDOWS.items():
                a, b = fn(x.onset, x.duration)
                v = p[(vt >= a) & (vt < b)]
                if len(v) >= 2 and np.isfinite(v).sum() >= 2 and np.isfinite(v).mean() >= 0.5:
                    P.loc[i, f"petco2_{w}"] = np.nanmean(v)
    R = pd.read_csv(os.path.join(OD, "epoch_betas_long.csv"))
    R = R[(R.variant == "rating") & (R.type == "paced")].drop(columns=["variant"])
    rois = [c for c in R.columns if c.startswith(("caren_", "cortex_", "ieat_"))]
    R = R.rename(columns={c: "rating__" + c for c in rois})
    P = P.merge(R, on=["subject", "bids_entity", "type", "epoch_index"], how="left", validate="1:1")
    P.to_csv(os.path.join(OD, "e27_epochs.csv"), index=False)
    print(len(P), "paced epochs;", {w: int(P[f"petco2_{w}"].notna().sum()) for w in WINDOWS},
          "with a rating beta:", int(P["rating__cortex_gm"].notna().sum()))


if __name__ == "__main__":
    main()
