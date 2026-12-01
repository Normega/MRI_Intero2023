#!/usr/bin/env python
"""
intero2023_loc_k.py -- EXPLORATORY LOC-K (Preregistration/localizer_deviations.md, 2026-12-01):
(a) conjunction Match < Intero AND Match < Extero (mask and parcel level, both data sets);
(b) lateralisation of the condition effects (block-level RH - LH cortex, both data sets);
(c) pooled two-data-set bounds on the breathing-adjusted Intero - Extero (models in intero2023_loc_k_mixed.R).

  python Scripts/intero2023_loc_k.py hemis   # per-block RH / LH cortical means from the LOC-J parcel betas
  Rscript Scripts/intero2023_loc_k_mixed.R   # (b) lateralisation models and (c) pooled bounds
  python Scripts/intero2023_loc_k.py conj    # (a) conjunction tables + spin test of cross-data-set overlap

Hemisphere mean = voxel-weighted mean of the Schaefer-400 parcel means (LOC-J's 394 parcels: keep parcels in our
group mask and the 2023 mask). Per-block tables stay outside the repo ($OUT/loc_c3/lock/).
"""
import os, sys, warnings
import numpy as np, pandas as pd, nibabel as nib
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import intero2023_loc_common as L
g = L.g
warnings.simplefilter("ignore")

OD = os.path.join(g.OUT, "loc_c3", "lock")
MJ = os.path.join(g.OUT, "loc_c3", "matchj")
RD = os.path.join(g.REPO, "Analysis", "results")
PFX = "EXPLORATORY_LOC_K_"
CAREN = ["caren_AInsL", "caren_AInsR", "caren_dACC"]


def parcel_meta():
    import intero2023_loc_cortgrad as Q
    import intero2023_loc_matchj as MJm
    lab, gm, n_all, n_in, names, keep = Q.vol_parcels()
    names = [n.decode() if isinstance(n, bytes) else n for n in names]
    _, roi_idx = MJm.parcel_index(nib.load(g.GROUP_MASK))
    P = pd.DataFrame([dict(parcel=p, n_vox=len(ix), name=names[int(p[1:]) - 1]) for p, ix in roi_idx.items()])
    P["hemi"] = P.name.str.split("_").str[1]
    P["net"] = P.name.str.split("_").str[2]
    return P


def hemis():
    P = parcel_meta()
    os.makedirs(OD, exist_ok=True)
    for tag in ("ours", "2023"):
        T = pd.read_csv(os.path.join(MJ, f"parcel_betas_{tag}.csv"))
        for h in ("LH", "RH"):
            pp = P[P.hemi == h]
            w = pp.n_vox.values / pp.n_vox.sum()
            T[f"cortex_{h}"] = T[pp.parcel.values].values @ w
        T["lat_RHmLH"] = T.cortex_RH - T.cortex_LH
        keep = [c for c in T.columns if not (c.startswith("p") and c[1:].isdigit())]
        T[keep].to_csv(os.path.join(OD, f"hemis_{tag}.csv"), index=False)
        print(tag, T.shape, {h: int((P.hemi == h).sum()) for h in ("LH", "RH")})


def conj():
    import intero2023_loc_cortgrad as Q
    rows = []
    # mask level, from the logged LOC-J (ours M4) and LOC-I (2023 M1, base, active) tables
    J = pd.read_csv(os.path.join(RD, "EXPLORATORY_LOC_matchj_models.csv"))
    I = pd.read_csv(os.path.join(RD, "EXPLORATORY_LOC_farb2023_block_models.csv"))
    I = I[(I.variant == "base") & (I.set == "active") & (I.model == "M1")]
    for tag, D in (("ours M4", J[J.model == "M4"]), ("2023 M1", I)):
        rr = []
        for roi in CAREN:
            a = D[(D.roi == roi) & (D.term == "contrast: match - intero")].iloc[0]
            b = D[(D.roi == roi) & (D.term == "conditionmatch")].iloc[0]
            both_neg = a.estimate < 0 and b.estimate < 0
            rr.append(dict(level="mask", model=tag, roi=roi, est_match_intero=a.estimate, p_match_intero=a.p,
                           est_match_extero=b.estimate, p_match_extero=b.p,
                           p_conj=max(a.p, b.p) if both_neg else 1.0))
        pc = np.array([r["p_conj"] for r in rr])
        o = np.argsort(pc); adj = np.minimum(1, np.maximum.accumulate(pc[o] * np.arange(3, 0, -1)))
        for k, i in enumerate(o):
            rr[i]["p_conj_holm3"] = adj[k]
        rows += rr
    # parcel level, from the logged LOC-J parcel table
    T = pd.read_csv(os.path.join(RD, "EXPLORATORY_LOC_matchj_parcels.csv"))
    P = parcel_meta().set_index("parcel")
    from statsmodels.stats.multitest import multipletests
    sig = {}
    for m in ("ours M4", "ours M1", "2023 M1"):
        a = T[(T.model == m) & (T.contrast == "match - intero")].set_index("parcel")
        b = T[(T.model == m) & (T.contrast == "match - extero")].set_index("parcel")
        pc = np.where((a.estimate < 0) & (b.estimate.reindex(a.index) < 0), np.maximum(a.p, b.p.reindex(a.index)), 1.0)
        fdr = multipletests(pc, method="fdr_bh")[1]
        s = pd.Series(fdr < .05, index=a.index)
        sig[m] = s
        H = P.loc[s.index]
        rows.append(dict(level="parcel", model=m, roi="all", n_parcels=len(s), n_conj_fdr=int(s.sum()),
                         n_conj_fdr_RH=int((s & (H.hemi == "RH")).sum()), n_conj_fdr_LH=int((s & (H.hemi == "LH")).sum())))
        for net, hh in H.groupby("net"):
            rows.append(dict(level="parcel by network", model=m, roi=net, n_parcels=len(hh),
                             n_conj_fdr=int(s.loc[hh.index].sum())))
    # cross-data-set overlap of conjunction parcels, spin test (rotate our map)
    lab, gm, n_all, n_in, names, keep = Q.vol_parcels()
    kid = [f"p{k:03d}" for k in np.flatnonzero(keep) + 1]
    spins = np.load(os.path.join(Q.QD, f"spins_vasa_{Q.N_PERM}_seed{Q.SEED}.npy"))
    for a_, b_ in (("ours M4", "2023 M1"), ("ours M1", "2023 M1")):
        va = sig[a_].reindex(kid).fillna(False).values.astype(bool)
        vb = sig[b_].reindex(kid).fillna(False).values.astype(bool)
        obs = int((va & vb).sum())
        null = np.array([(va[spins[:, i]] & vb).sum() for i in range(spins.shape[1])])
        rows.append(dict(level="cross-data-set overlap", model=f"{a_} x {b_}", roi="conjunction parcels",
                         n_parcels=len(kid), n_conj_fdr=obs, null_mean=null.mean(),
                         p_spin=float((null >= obs).mean())))
    D = pd.DataFrame(rows)
    D.to_csv(os.path.join(RD, PFX + "conjunction.csv"), index=False)
    print(D.round(4).to_string())


if __name__ == "__main__":
    {"hemis": hemis, "conj": conj}[sys.argv[1]]()
