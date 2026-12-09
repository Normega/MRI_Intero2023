"""intero2023_loc_m_bayes.py -- post hoc Bayes factors for the LOC-M tracking slopes
(Preregistration/localizer_deviations.md, 2026-12-09).

Normal approximation (as for the LOC-K residuals): BF01 = N(b; 0, SE^2) / N(b; 0, SE^2 + tau^2),
tau = prior SD on the standardized slope (0.3 primary; 0.15, 0.5 robustness) x outcome SD.
Directional BF for P1 (predicted negative) and P2 (predicted positive) with a half-normal prior.
Input : Analysis/results/EXPLORATORY_LOC_M_tracking.csv   Output: Analysis/results/EXPLORATORY_LOC_M_bayes.csv
"""
import os
import numpy as np
import pandas as pd
from scipy.stats import norm

RD = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "Analysis", "results")
PRIORS = {"0.3": 0.3, "0.15": 0.15, "0.5": 0.5}
SIGN = {"P1": -1, "P2": 1}


def bf10(b, se, tau):
    return norm.pdf(b, 0, np.sqrt(se**2 + tau**2)) / norm.pdf(b, 0, se)


def bf_dir0(b, se, tau, sgn):
    # one-sided half-normal prior: BF = BF10 * P(posterior in predicted direction) / 0.5
    v = 1 / (1 / se**2 + 1 / tau**2); m = v * b / se**2
    return bf10(b, se, tau) * norm.sf(0, loc=sgn * m, scale=np.sqrt(v)) / 0.5


def main():
    t = pd.read_csv(os.path.join(RD, "EXPLORATORY_LOC_M_tracking.csv"))
    rows = []
    for rw in t.itertuples():
        d = dict(outcome=rw.outcome, predictor=rw.predictor, role=rw.role, n_participants=rw.n_participants,
                 n_blocks=rw.n_blocks, slope_per_sd_within=rw.slope_per_sd_within, se=rw.se, p=rw.p,
                 std_slope=rw.slope_per_sd_within / rw.sd_outcome)
        for k, s in PRIORS.items():
            d[f"BF01_prior{k}"] = 1 / bf10(rw.slope_per_sd_within, rw.se, s * rw.sd_outcome)
        if rw.role in SIGN:
            d["direction"] = "negative" if SIGN[rw.role] < 0 else "positive"
            d["BF0dir_prior0.3"] = 1 / bf_dir0(rw.slope_per_sd_within, rw.se, 0.3 * rw.sd_outcome, SIGN[rw.role])
        rows.append(d)
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(RD, "EXPLORATORY_LOC_M_bayes.csv"), index=False)
    print(out[["outcome", "predictor", "role", "n_participants", "std_slope", "p", "BF01_prior0.3",
               "BF01_prior0.15", "BF01_prior0.5", "BF0dir_prior0.3"]].round(3).to_string())


if __name__ == "__main__":
    main()
