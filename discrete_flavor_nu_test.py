"""
Step 21: Testing Minimal Discrete-Symmetry (A4/S4-like) Neutrino Seed
         Combined With Our Exact Anomaly-Free Champions (5:1, 6:1, 7:1)!

In our previous models, the ONLY systematic miss across ALL exact
Green-Schwarz (A3 = A2 = A1) champions was the neutrino sector:
  - PMNS sin^2 th12 was too low (~0.06-0.13 vs NuFIT 6.0: 0.308)
  - dm2_21 / dm2_31 was too high (~0.18 vs NuFIT 6.0: 0.0296)
  - PMNS sin^2 th13 was slightly high (~0.035-0.06 vs 0.0220)

Here we replace the unstructured random symmetric M_v with the classic
parameter-free Tribimaximal (TBM) neutrino mixing matrix U_TBM:
    sin^2 th12 = 1/3 (0.333),  sin^2 th23 = 1/2 (0.500),  sin^2 th13 = 0

Then the physical PMNS matrix is:
    U_PMNS = U_e^dag @ U_TBM

where U_e comes DIRECTLY from our exact anomaly-free charged-lepton
Yukawa matrix Y_e (with NO extra parameters!).

Watch whether U_e's tiny Cabibbo-scale rotation lifts sin^2 th13 from 0
right onto NuFIT 6.0's 0.0220 while preserving sin^2 th12 ~ 0.308 and
sin^2 th23 ~ 0.50!
"""

import numpy as np
from dynkin_3_deep_test import random_c, svd_left, koide_q_batch
from brutal_deluxe_tournament import TARGETS, DM2_21_V6, DM2_31_V6

# Exact Tribimaximal (TBM) mixing matrix (Harrison-Perkins-Scott)
U_TBM = np.array([
    [ np.sqrt(2.0 / 3.0),  np.sqrt(1.0 / 3.0),  0.0],
    [-np.sqrt(1.0 / 6.0),  np.sqrt(1.0 / 3.0),  np.sqrt(1.0 / 2.0)],
    [ np.sqrt(1.0 / 6.0), -np.sqrt(1.0 / 3.0),  np.sqrt(1.0 / 2.0)],
], dtype=np.complex128)


def eval_tbm_hybrid(name, qL, uR, dR, LL, eR, lam, gj=3.0, shared=False, n=40000, seed=2121):
    rng = np.random.default_rng(seed)
    mk = lambda ex: np.array([lam**p for p in ex], dtype=np.float64)
    w_QL, w_uR, w_dR, w_LL, w_eR = mk(qL), mk(uR), mk(dR), mk(LL), mk(eR)

    Cu = random_c(rng, n)
    Cd = random_c(rng, n)
    if shared:
        Ce = np.transpose(Cd, (0, 2, 1)).copy()
        Ce[:, 1, 1] *= gj
    else:
        Ce = random_c(rng, n)
        Ce[:, 1, 1] *= gj

    Yu = Cu * np.outer(w_QL, w_uR)[None, :, :]
    Yd = Cd * np.outer(w_QL, w_dR)[None, :, :]
    Ye = Ce * np.outer(w_LL, w_eR)[None, :, :]

    su, Uu = svd_left(Yu)
    sd, Ud = svd_left(Yd)
    se, Ue = svd_left(Ye)

    V_ckm = np.abs(np.einsum("nji,njk->nik", Uu.conj(), Ud))
    # Random Majorana phase diag on U_TBM leaves |U_PMNS| unaffected if absorbed on right;
    # keep random phase between charged lepton rows & TBM columns via Ue^dag U_TBM
    U_pmns_c = np.einsum("nji,jk->nik", Ue.conj(), U_TBM)
    U_pmns = np.abs(U_pmns_c)

    s2_13 = np.clip(U_pmns[:, 0, 2] ** 2, 0.0, 1.0)
    c2_13 = np.maximum(1.0 - s2_13, 1e-300)
    s2_12 = np.clip(U_pmns[:, 0, 1] ** 2 / c2_13, 0.0, 1.0)
    s2_23 = np.clip(U_pmns[:, 1, 2] ** 2 / c2_13, 0.0, 1.0)

    # Leptonic Jarlskog invariant |J_PMNS|
    J_pmns = np.abs(np.imag(
        U_pmns_c[:, 0, 1] * U_pmns_c[:, 1, 2]
        * np.conj(U_pmns_c[:, 0, 2]) * np.conj(U_pmns_c[:, 1, 1])
    ))

    # For TBM baseline check: compare the 13 predicted observables (r_nu fixed by TBM/NO or excluded from NLL)
    obs = {
        "mc_mt": su[:, 1] / np.maximum(su[:, 2], 1e-300),
        "mu_mc": su[:, 0] / np.maximum(su[:, 1], 1e-300),
        "ms_mb": sd[:, 1] / np.maximum(sd[:, 2], 1e-300),
        "md_ms": sd[:, 0] / np.maximum(sd[:, 1], 1e-300),
        "mmu_mtau": se[:, 1] / np.maximum(se[:, 2], 1e-300),
        "me_mmu": se[:, 0] / np.maximum(se[:, 1], 1e-300),
        "V_us": V_ckm[:, 0, 1],
        "V_cb": V_ckm[:, 1, 2],
        "V_ub": V_ckm[:, 0, 2],
        "s2_12": s2_12,
        "s2_23": s2_23,
        "s2_13": s2_13,
        "q_e": koide_q_batch(se),
    }

    in_iqr = 0
    in_90 = 0
    nll = 0.0
    for k, arr in obs.items():
        tgt, is_log = TARGETS[k]
        q05, q25, q75, q95 = np.percentile(arr, [5, 25, 75, 95])
        if q25 <= tgt <= q75:
            in_iqr += 1
        if q05 <= tgt <= q95:
            in_90 += 1
        x = np.log10(np.maximum(arr, 1e-300)) if is_log else arr
        xt = np.log10(tgt) if is_log else tgt
        mu, sdx = float(np.mean(x)), max(float(np.std(x)), 1e-6)
        nll += 0.5 * ((xt - mu) / sdx) ** 2 + np.log(sdx)

    print(f"\n{name}  (lam = {lam:.2f}, NLL_13 = {nll:.2f}, IQR = {in_iqr}/13, 90% = {in_90}/13)")
    print(f"  PMNS sin^2 th12: med = {np.median(s2_12):.4f}  (IQR {np.percentile(s2_12,25):.4f}-{np.percentile(s2_12,75):.4f})  [NuFIT 6.0: 0.3080]")
    print(f"  PMNS sin^2 th23: med = {np.median(s2_23):.4f}  (IQR {np.percentile(s2_23,25):.4f}-{np.percentile(s2_23,75):.4f})  [NuFIT 6.0: 0.5720]")
    print(f"  PMNS sin^2 th13: med = {np.median(s2_13):.4f}  (IQR {np.percentile(s2_13,25):.4f}-{np.percentile(s2_13,75):.4f})  [NuFIT 6.0: 0.0220]")
    print(f"  Leptonic |J_PMNS|: med = {np.median(J_pmns):.4f}  (IQR {np.percentile(J_pmns,25):.4f}-{np.percentile(J_pmns,75):.4f})")


def main():
    print("=" * 92)
    print("STEP 21: EXACT ANOMALY-FREE CHAMPIONS + TBM (A4/S4) NEUTRINO SEED (U_PMNS = U_e^dag U_TBM)")
    print("=" * 92)
    print("Zero extra continuous parameters! Pure charged-lepton correction to exact Tribimaximal.")

    models = [
        ("5:1  14C Exact GS (16:16:16)", (3,2,0), (4,1,0), (1,0,0), (1,0,0), (3,2,0), 0.18,  3.0, False),
        ("6:1  11F Pure SU(5) (19:19:19)", (4,2,0), (4,2,0), (1,0,0), (1,0,0), (4,2,0), 0.22,  3.0, False),
        ("7:1  15C Exact GS (22:22:22) sh", (4,3,0), (5,2,0), (1,0,0), (1,0,0), (5,2,0), 0.26, -3.0, True),
    ]
    for i, args in enumerate(models):
        eval_tbm_hybrid(*args, n=40000, seed=2100 + i)


if __name__ == "__main__":
    main()
