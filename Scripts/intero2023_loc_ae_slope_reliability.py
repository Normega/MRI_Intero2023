"""intero2023_loc_ae_slope_reliability.py -- EXPLORATORY post hoc diagnostic for LOC-AE / E31
(Preregistration/localizer_deviations.md, 2026-12-21; run before it was logged, disclosed there).

How precisely can each participant's own depth slope be estimated in the LOC-AE equal-breathing (A) fits?
Per participant and region: OLS y ~ condition + run intercepts + c_logdepth + c_lograte (the LOC-AE A model).
Group summaries only: blocks and residual df per participant, R^2 of c_logdepth on condition + run (collinearity),
SD of the per-participant depth slopes, mean sampling variance (participants with >= 3 residual df),
method-of-moments true-slope SD and reliability = max(var(b) - mean(se^2), 0) / var(b), and the median
ratio of the condition-coefficient SE with vs without the breathing terms.

  ~/miniforge3/envs/neuro/bin/python Scripts/intero2023_loc_ae_slope_reliability.py
Input : $OUT/loc_c3/loct/input_{ours,2023,e21}.csv
Output: Analysis/results/EXPLORATORY_LOC_AE_slope_reliability.csv
"""
import os
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf

warnings.filterwarnings("ignore")
OUT = Path(os.environ.get("INTERO_GLM_OUT", "/media/normega/FB_Cluster_Data/intero2024/derivatives/intero2023_glm"))
RD = Path(__file__).resolve().parents[1] / "Analysis" / "results"
REF = {"ours": "extero", "2023": "extero", "e21": "free"}

rows = []
for ds, ref in REF.items():
    d = pd.read_csv(OUT / "loc_c3" / "loct" / f"input_{ds}.csv")
    rois = [c for c in d.columns if c.startswith(("caren", "cortex", "ieat"))]
    per = []
    for pid, g in d.groupby("pid"):
        g = g.dropna(subset=["c_logdepth", "c_lograte"])
        fU = f"~ C(condition, Treatment(reference='{ref}'))" + (" + C(run_id)" if g.run_id.nunique() > 1 else "")
        fA = fU + " + c_logdepth + c_lograte"
        try:
            r2 = smf.ols("c_logdepth " + fU, g).fit().rsquared
        except Exception:
            r2 = np.nan
        for roi in rois:
            try:
                mU, mA = smf.ols(roi + fU, g).fit(), smf.ols(roi + fA, g).fit()
            except Exception:
                continue
            if mA.df_resid < 1:
                continue
            cU = [v for k, v in mU.bse.items() if "condition" in k][0]
            cA = [v for k, v in mA.bse.items() if "condition" in k][0]
            per.append(dict(pid=pid, roi=roi, n=len(g), dfA=mA.df_resid, r2=r2, b=mA.params["c_logdepth"],
                            se=mA.bse["c_logdepth"], se_ratio=cA / cU))
    P = pd.DataFrame(per)
    pp = P.groupby("pid").first()
    for roi, g in P.groupby("roi"):
        g3 = g[np.isfinite(g.se) & (g.dfA >= 3)]
        vb, vs = g3.b.var(ddof=1), (g3.se ** 2).mean()
        true = max(vb - vs, 0.0)
        rows.append(dict(dataset=ds, outcome=roi, n_participants=g.pid.nunique(), n_participants_df3=len(g3),
                         blocks_median=pp.n.median(), blocks_min=pp.n.min(), blocks_max=pp.n.max(),
                         resid_df_median=pp.dfA.median(), r2_depth_on_condition_run=pp.r2.median(),
                         slope_mean=g3.b.mean(), slope_sd=np.sqrt(vb), se_rms=np.sqrt(vs),
                         true_sd=np.sqrt(true), reliability=true / vb if vb > 0 else 0.0,
                         condition_se_ratio_median=g.se_ratio.median()))
R = pd.DataFrame(rows)
R.to_csv(RD / "EXPLORATORY_LOC_AE_slope_reliability.csv", index=False)
print(R.round(3).to_string(index=False))
