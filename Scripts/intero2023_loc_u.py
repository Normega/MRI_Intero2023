#!/usr/bin/env python
"""
intero2023_loc_u.py -- EXPLORATORY LOC-U (Preregistration/localizer_deviations.md, 2026-12-10): does the block
depth slope survive lagged PetCO2, the within-block PetCO2 change and heart rate? Logged and committed (df0c185)
before any value was computed.

  python Scripts/intero2023_loc_u.py       # block covariates -> $OUT/loc_c3/locu/block_table.csv
  Rscript Scripts/intero2023_loc_u_mixed.R # models

Per LOC-G block (onset, duration from intero2023_loc_block_physio.block_set; TR 2 s):
  lagged PetCO2  = mean petco2_raw over volumes in [onset + 3 + L, onset + duration + L), L = 12 s (10, 15 s)
                   usable if >= 10 volumes in the window and >= 50% finite
  dPetCO2        = OLS slope of petco2_raw on time in the same window x window length (%CO2 across the block)
  log HR         = log of LOC-J block heart rate (matchj_block_table.csv)
Each centred within run over the analysed blocks in the R script.
Output (group level): Analysis/results/EXPLORATORY_LOC_U_covariates.csv
"""
import os, sys, warnings
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import intero2023_loc_common as L
import intero2023_loc_block_physio as BP
g = L.g
warnings.simplefilter("ignore")
RD = os.path.join(g.REPO, "Analysis", "results")
OD = os.path.join(g.OUT, "loc_c3", "locu")
LAGS = (10, 12, 15)


def main():
    os.makedirs(OD, exist_ok=True)
    B = BP.block_set().reset_index(drop=True)
    X = pd.read_csv(os.path.join(BP.OD, "block_model_table.csv")).merge(
        B[["subject", "run", "block_index", "onset", "duration"]], on=["subject", "run", "block_index"], validate="1:1")
    man = L.run_list().set_index(["subject", "run"])
    for lag in LAGS:
        X[f"petco2_lag{lag}"] = np.nan; X[f"dpetco2_lag{lag}"] = np.nan
    for (s, r), d in X.groupby(["subject", "run"]):
        if not bool(man.loc[(s, r), "has_petco2"]):
            continue
        f = os.path.join(L.REGDIR, f"{s}_{L.entity(r)}_petco2.tsv")
        if not os.path.exists(f):
            continue
        p = pd.read_csv(f, sep="\t", na_values="n/a").petco2_raw.values
        vt = g.TR * np.arange(len(p))
        for i, b in zip(d.index, d.itertuples()):
            for lag in LAGS:
                m = (vt >= b.onset + 3 + lag) & (vt < b.onset + b.duration + lag)
                v, t = p[m], vt[m]
                ok = np.isfinite(v)
                if m.sum() >= 10 and ok.mean() >= 0.5:
                    X.loc[i, f"petco2_lag{lag}"] = np.nanmean(v)
                    X.loc[i, f"dpetco2_lag{lag}"] = np.polyfit(t[ok], v[ok], 1)[0] * (b.duration - 3)
    J = pd.read_csv(os.path.join(g.OUT, "loc_c3", "matchj", "matchj_block_table.csv"))[["subject", "run", "block_index", "hr_bpm"]]
    X = X.merge(J, on=["subject", "run", "block_index"], how="left", validate="1:1")
    X["loghr"] = np.log(X.hr_bpm)
    X.to_csv(os.path.join(OD, "block_table.csv"), index=False)
    rows = []
    for lag in LAGS:
        U = X[X[f"petco2_lag{lag}"].notna() & X[f"dpetco2_lag{lag}"].notna() & X.loghr.notna()].copy()
        cen = lambda c: U[c] - U.groupby(["subject", "run"])[c].transform("mean")
        C = pd.DataFrame({"depth": cen("c_logdepth"), "rate": cen("c_lograte"), "petco2_lag": cen(f"petco2_lag{lag}"),
                          "dpetco2": cen(f"dpetco2_lag{lag}"), "petco2_lag0": cen("petco2"), "loghr": cen("loghr")})
        R = C.corr()
        rows.append(dict(lag_s=lag, n_blocks=len(U), n_participants=U.subject.nunique(), n_runs=U.groupby(["subject", "run"]).ngroups,
                         sd_within_petco2_lag=C.petco2_lag.std(), sd_within_dpetco2=C.dpetco2.std(), sd_within_loghr=C.loghr.std(),
                         r_depth_petco2_lag=R.loc["depth", "petco2_lag"], r_depth_dpetco2=R.loc["depth", "dpetco2"],
                         r_depth_loghr=R.loc["depth", "loghr"], r_rate_petco2_lag=R.loc["rate", "petco2_lag"],
                         r_petco2_lag_lag0=R.loc["petco2_lag", "petco2_lag0"]))
    D = pd.DataFrame(rows); D.to_csv(os.path.join(RD, "EXPLORATORY_LOC_U_covariates.csv"), index=False)
    print(D.round(3).to_string())


if __name__ == "__main__":
    main()
