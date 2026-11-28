#!/usr/bin/env python
"""
intero2023_loc_crosstask_identity.py -- EXPLORATORY (localizer, OSF p5ztc; breathing runs, OSF swc7p).
Logged in Preregistration/localizer_deviations.md (row "cross-task identity") before any own / other
correlation was computed.

Question: is a participant's breathing-run paced - free map (swc7p C1) more similar to their own
localizer Match - Intero map (C5) than to other participants' C5 maps? Control: the same statistic
for paced - free vs Self - Rest (C6). Descriptive: vs C1 (Intero - Extero) and C4 (Match - Extero).

  python Scripts/intero2023_loc_crosstask_identity.py check    # label-free: N, map availability, run counts,
                                                              # mask voxels, mask overlap (no map values)
  python Scripts/intero2023_loc_crosstask_identity.py run      # correlation matrices, identification,
                                                              # permutation null, C5 vs C6 control
  python Scripts/intero2023_loc_crosstask_identity.py figure   # Figures/localizer/loc_crosstask_identity.png

Maps (6 mm, PSC effect maps, both tasks):
  breathing: <sub>_var-base_con-C1_effect  (registered swc7p first level: Model A per run, paced - free,
             precision-weighted FFX over the participant's runs; the H1 input)
  localizer: <sub>_task-localizer_loc-joint_sm-6_var-<base|notissue>_con-<C5|C6|C1|C4>_effect
             (joint two-run model; `notissue` = the existing refit without csf / white_matter)
Tables: Analysis/results/EXPLORATORY_LOC_crosstask_{checks,identity,control,subjects}.csv.
Correlation matrices (outside the repo): $OUT/group/EXPLORATORY_LOC_crosstask/R_<variant>.npz.
"""
import os, sys, json, warnings
import numpy as np, pandas as pd, nibabel as nib
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import intero2023_loc_common as L
import intero2023_group as G
g = L.g
warnings.simplefilter("ignore")

RD = os.path.join(g.REPO, "Analysis", "results")
QD = os.path.join(g.OUT, "group", "EXPLORATORY_LOC_crosstask")
FIG = os.path.join(g.REPO, "Figures", "localizer", "loc_crosstask_identity.png")
HO = os.path.join(os.environ.get("FSLDIR", "/home/normega/fsl"), "data", "atlases", "HarvardOxford",
                  "HarvardOxford-sub-maxprob-thr25-2mm.nii.gz")
# Harvard-Oxford sub-cortical maxprob thr25: cerebral cortex (2, 13) + sub-cortical grey nuclei
# (thalamus, caudate, putamen, pallidum, hippocampus, amygdala, accumbens; L 4-7, 9-11; R 15-21).
HO_GM = [2, 4, 5, 6, 7, 9, 10, 11, 13, 15, 16, 17, 18, 19, 20, 21]
NETS = ["net_SAL", "net_SMN", "net_DMN", "net_ECN", "net_VIS"]
MASKS = ["gm"] + NETS
PAIRS = ["C5", "C6", "C1", "C4"]          # localizer contrast paired with breathing paced - free
VARIANTS = ["base", "notissue"]           # localizer model; breathing map is always the registered base
N_PERM, N_BOOT = 10000, 10000
SEED_PERM, SEED_FLIP, SEED_BOOT = 20261140, 20261141, 20261142


# =========================================================================== inputs
def subjects():
    """Intersection of the localizer Intero set (C5 / C1 participants, p5ztc inclusion) and the
    registered swc7p H1 set (participants with a paced - free map)."""
    s, _, u = L.participant_sets()
    h1 = json.load(open(os.path.join(RD, "H1_var-base_set-all_subjects.json")))["subjects"]
    return sorted(set(s["intero"]) & set(h1)), s, h1, u


def breath_file(sub):
    return G.fl(sub, "base", "C1", "effect")


def loc_file(sub, con, var):
    return L.fl_name(sub, "joint", 6, var, con, "effect")


def all_files(sub):
    f = {("breath", "C1", "base"): breath_file(sub)}
    for v in VARIANTS:
        for c in PAIRS:
            f[("loc", c, v)] = loc_file(sub, c, v)
    return f


def masks():
    from nilearn import image
    ref = nib.load(g.GROUP_MASK); bm = ref.get_fdata() > 0
    ho = image.resample_to_img(HO, ref, interpolation="nearest", force_resample=True,
                               copy_header=True).get_fdata()
    M = {"gm": bm & np.isin(ho, HO_GM)}
    for n in NETS:
        M[n] = bm & (nib.load(os.path.join(g.REPO, "ROIs", f"{n}.nii")).get_fdata() > 0)
    return M, bm


def coverage(subs):
    """Voxels finite and non-zero in every participant's every map (label-free: a support mask)."""
    _, bm = masks()
    ok = bm.copy()
    for s_ in subs:
        for f in all_files(s_).values():
            a = np.asarray(nib.load(f).dataobj, dtype=np.float32)
            ok &= np.isfinite(a) & (a != 0)
    return ok


# =========================================================================== check (label-free)
def check():
    subs, s, h1, u = subjects()
    rows = []
    add = lambda k, v, note="": rows.append(dict(check=k, value=v, note=note))
    add("localizer_intero_set", len(s["intero"]), "p5ztc Intero set (C1 / C5 participants)")
    add("breathing_H1_set", len(h1), "swc7p H1 base set")
    add("N_intersection", len(subs), "used for every pair, mask and variant")
    add("lost_from_localizer", ";".join(sorted(set(s["intero"]) - set(h1))), "in localizer Intero set, no H1 map")
    add("lost_from_H1", ";".join(sorted(set(h1) - set(s["intero"]))), "in H1, not in localizer Intero set")
    miss = [(s_, k) for s_ in subs for k, f in all_files(s_).items() if not os.path.exists(f)]
    add("missing_maps", len(miss), ";".join(f"{a}:{'/'.join(b)}" for a, b in miss))
    nloc = u[u.subject.isin(subs)].groupby("subject").size()
    add("localizer_one_run_participants", int((nloc == 1).sum()))
    man = g.run_list(); nbr = man[man.subject.isin(subs)].groupby("subject").size()
    add("breathing_one_run_participants", int((nbr == 1).sum()))
    M, bm = masks()
    ok = coverage(subs)
    add("group_mask_voxels", int(bm.sum()))
    add("support_voxels_in_group_mask", int(ok.sum()), "finite and non-zero in all maps of all N")
    for k, m in M.items():
        add(f"mask_voxels_{k}", int(m.sum()), "in group mask")
        add(f"mask_voxels_used_{k}", int((m & ok).sum()), "in group mask and support")
    for i, a in enumerate(NETS):
        for b in NETS[i + 1:]:
            add(f"overlap_{a}_{b}", int((M[a] & M[b]).sum()), "voxels in both")
        add(f"overlap_{a}_gm_share", round(float((M[a] & M["gm"]).sum() / M[a].sum()), 3),
            "share of network voxels inside the GM mask")
    R = pd.DataFrame(rows)
    R.to_csv(os.path.join(RD, "EXPLORATORY_LOC_crosstask_checks.csv"), index=False)
    print(R.to_string())


# =========================================================================== run
def holm(p):
    p = np.asarray(p, float); o = np.argsort(p); m = len(p)
    adj = np.maximum.accumulate((m - np.arange(m)) * p[o]); out = np.empty(m)
    out[o] = np.minimum(adj, 1.0)
    return out


def corrmat(A, B):
    """Pearson r between rows of A (breathing, N x V) and rows of B (localizer, N x V)."""
    A = A - A.mean(1, keepdims=True); B = B - B.mean(1, keepdims=True)
    A /= np.linalg.norm(A, axis=1, keepdims=True); B /= np.linalg.norm(B, axis=1, keepdims=True)
    return A @ B.T


def identify(R, P, rng_boot):
    """R: N x N (row = participant's breathing map, column = participant's localizer map).
    d_i = z(own) - mean over j != i of z(R_ij); D = mean d_i. Null: localizer labels permuted (P)."""
    N = R.shape[0]; Z = np.arctanh(np.clip(R, -0.999999, 0.999999))
    rs = Z.sum(1); own = np.diag(Z)
    d = own - (rs - own) / (N - 1)
    D = d.mean()
    Dn = Z[np.arange(N)[None, :], P].mean(1) * N / (N - 1) - rs.mean() / (N - 1)
    top = R.argmax(1); acc = float((top == np.arange(N)).mean())
    accn = (top[None, :] == P).mean(1)
    acc_col = float((R.argmax(0) == np.arange(N)).mean())
    bi = rng_boot.integers(0, N, (N_BOOT, N)); bd = d[bi].mean(1)
    r_other = (R.sum(1) - np.diag(R)) / (N - 1)
    rank = (R > np.diag(R)[:, None]).sum(1) + 1          # rank of own among N (1 = top)
    return dict(
        stats=dict(N=N, r_own_mean=np.diag(R).mean(), r_own_median=np.median(np.diag(R)),
                   r_other_mean=r_other.mean(), D=D, D_ci_lo=np.percentile(bd, 2.5),
                   D_ci_hi=np.percentile(bd, 97.5), dz=d.mean() / d.std(ddof=1),
                   share_d_pos=float((d > 0).mean()),
                   p_perm=(1 + (Dn >= D).sum()) / (N_PERM + 1),
                   null_mean=Dn.mean(), null_sd=Dn.std(),
                   acc=acc, acc_chance=1.0 / N, p_acc=(1 + (accn >= acc).sum()) / (N_PERM + 1),
                   acc_col=acc_col, median_rank_own=float(np.median(rank))),
        d=d, r_own=np.diag(R), r_other=r_other, rank=rank, null=Dn)


def signflip(x, rng):
    s = rng.choice([-1.0, 1.0], (N_PERM, len(x)))
    nul = (s * x[None, :]).mean(1); o = x.mean()
    return (1 + (nul >= o).sum()) / (N_PERM + 1), (1 + (np.abs(nul) >= abs(o)).sum()) / (N_PERM + 1)


def boot_ci(x, rng):
    m = x[rng.integers(0, len(x), (N_BOOT, len(x)))].mean(1)
    return np.percentile(m, 2.5), np.percentile(m, 97.5)


def load(subs, ok):
    M, _ = masks()
    data = {}
    for s_ in subs:
        for k, f in all_files(s_).items():
            data[(s_,) + k] = np.asarray(nib.load(f).dataobj, dtype=np.float32)
    X = {}
    for mk, m in M.items():
        sel = m & ok
        X[mk] = {k: np.stack([data[(s_,) + k][sel] for s_ in subs]).astype(np.float64)
                 for k in all_files(subs[0])}
    return X


def run():
    subs, *_ = subjects()
    N = len(subs)
    ok = coverage(subs)
    X = load(subs, ok)
    rng_p = np.random.default_rng(SEED_PERM)
    P = np.stack([rng_p.permutation(N) for _ in range(N_PERM)])     # one permutation set for every test
    rng_b = np.random.default_rng(SEED_BOOT); rng_f = np.random.default_rng(SEED_FLIP)
    os.makedirs(QD, exist_ok=True)
    ident, subj, ctrl, nulls = [], [], [], {}
    for v in VARIANTS:
        Rs = {}
        for mk in MASKS:
            B = X[mk][("breath", "C1", "base")]
            res = {}
            for c in PAIRS:
                R = corrmat(B, X[mk][("loc", c, v)]); Rs[f"{mk}|{c}"] = R
                r = identify(R, P, rng_b); res[c] = r
                ident.append(dict(variant=v, pair=f"paced-free vs {c}", con=c, mask=mk,
                                  n_vox=B.shape[1], **r["stats"]))
                nulls[f"{v}|{mk}|{c}"] = r["null"]
                for i, s_ in enumerate(subs):
                    subj.append(dict(variant=v, con=c, mask=mk, subject=s_, r_own=r["r_own"][i],
                                     r_other_mean=r["r_other"][i], d_z=r["d"][i], rank_own=int(r["rank"][i])))
            delta = res["C5"]["d"] - res["C6"]["d"]
            p1, p2 = signflip(delta, rng_f); lo, hi = boot_ci(delta, rng_b)
            ctrl.append(dict(variant=v, mask=mk, N=N, D_C5=res["C5"]["d"].mean(), D_C6=res["C6"]["d"].mean(),
                             delta=delta.mean(), delta_ci_lo=lo, delta_ci_hi=hi,
                             dz=delta.mean() / delta.std(ddof=1), share_delta_pos=float((delta > 0).mean()),
                             p_one_sided=p1, p_two_sided=p2))
        np.savez_compressed(os.path.join(QD, f"R_{v}.npz"), subjects=np.array(subs), **Rs)
    I = pd.DataFrame(ident); C = pd.DataFrame(ctrl)
    I["p_holm_nets"] = np.nan; C["p_holm_nets"] = np.nan
    for v in VARIANTS:
        for c in PAIRS:
            k = (I.variant == v) & (I.con == c) & I["mask"].isin(NETS)
            I.loc[k, "p_holm_nets"] = holm(I.loc[k, "p_perm"].values)
        k = (C.variant == v) & C["mask"].isin(NETS)
        C.loc[k, "p_holm_nets"] = holm(C.loc[k, "p_one_sided"].values)
    I.to_csv(os.path.join(RD, "EXPLORATORY_LOC_crosstask_identity.csv"), index=False, float_format="%.5g")
    C.to_csv(os.path.join(RD, "EXPLORATORY_LOC_crosstask_control.csv"), index=False, float_format="%.5g")
    pd.DataFrame(subj).to_csv(os.path.join(RD, "EXPLORATORY_LOC_crosstask_subjects.csv"), index=False,
                              float_format="%.5g")
    np.savez_compressed(os.path.join(QD, "nulls.npz"), **nulls)
    pd.set_option("display.width", 250)
    print(I.drop(columns=["null_mean", "null_sd"]).to_string())
    print(C.to_string())


# =========================================================================== figure
def figure():
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    I = pd.read_csv(os.path.join(RD, "EXPLORATORY_LOC_crosstask_identity.csv"))
    S = pd.read_csv(os.path.join(RD, "EXPLORATORY_LOC_crosstask_subjects.csv"))
    nul = np.load(os.path.join(QD, "nulls.npz"))
    col = {"C5": "#2a6f97", "C6": "#b5651d", "C1": "#6a994e", "C4": "#7b5ea7"}
    lab = {"C5": "C5 Match − Intero", "C6": "C6 Self − Rest (control)", "C1": "C1 Intero − Extero",
           "C4": "C4 Match − Extero"}
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.6), gridspec_kw=dict(width_ratios=[1, 1.1, 1.5]))
    # A: per-participant own advantage, C5 vs C6, GM, base
    a = ax[0]; b = S[(S.variant == "base") & (S["mask"] == "gm")]
    w = b.pivot(index="subject", columns="con", values="d_z")
    for _, r in w.iterrows():
        a.plot([0, 1], [r.C5, r.C6], color="0.75", lw=0.7, zorder=1)
    for x, c in ((0, "C5"), (1, "C6")):
        a.scatter(np.full(len(w), x) + np.random.default_rng(0).uniform(-.06, .06, len(w)), w[c], s=14,
                  color=col[c], zorder=2)
        a.plot([x - .2, x + .2], [w[c].mean()] * 2, color="k", lw=2, zorder=3)
    a.axhline(0, color="k", lw=0.6, ls=":")
    a.set_xticks([0, 1]); a.set_xticklabels(["vs C5", "vs C6"])
    a.set_ylabel("own advantage, z(own) − mean z(other)")
    a.set_title(f"A  Grey matter, N {len(w)}", loc="left", fontsize=10)
    # B: permutation null vs observed, GM, base
    a = ax[1]
    for c in ("C5", "C6"):
        n_ = nul[f"base|gm|{c}"]; o = I[(I.variant == "base") & (I["mask"] == "gm") & (I.con == c)].iloc[0]
        a.hist(n_, bins=60, color=col[c], alpha=.35, density=True)
        a.axvline(o.D, color=col[c], lw=2, label=f"{lab[c]}: D {o.D:.3f}, p {o.p_perm:.4f}")
    a.set_xlabel("mean own advantage D (label-permutation null)"); a.set_yticks([])
    a.legend(fontsize=7.5, frameon=False, loc="upper left")
    a.set_title("B  Observed D against 10,000 label shuffles", loc="left", fontsize=10)
    # C: D per mask and pair, base
    a = ax[2]; ms = MASKS; xs = np.arange(len(ms)); wdt = 0.2
    for k, c in enumerate(PAIRS):
        r = I[(I.variant == "base") & (I.con == c)].set_index("mask").loc[ms]
        a.bar(xs + (k - 1.5) * wdt, r.D, wdt, color=col[c], label=lab[c])
        a.errorbar(xs + (k - 1.5) * wdt, r.D, yerr=[r.D - r.D_ci_lo, r.D_ci_hi - r.D], fmt="none",
                   ecolor="k", lw=0.7)
    a.axhline(0, color="k", lw=0.6)
    a.set_xticks(xs); a.set_xticklabels(["GM"] + [m.replace("net_", "") for m in NETS])
    a.set_ylabel("D [95% CI]"); a.set_ylim(top=0.31); a.legend(fontsize=7.5, frameon=False, ncol=2, loc="upper right")
    a.set_title("C  Own advantage by mask (paced − free vs each localizer map)", loc="left", fontsize=10)
    for x in ax:
        x.spines[["top", "right"]].set_visible(False)
    fig.tight_layout(); fig.savefig(FIG, dpi=150); print(FIG)


if __name__ == "__main__":
    {"check": check, "run": run, "figure": figure}[sys.argv[1]]()
