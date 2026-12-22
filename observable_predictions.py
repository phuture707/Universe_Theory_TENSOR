"""
Step 17: Pre-Registered Observable Predictions for Upcoming Experiments
(JUNO, DUNE, Hyper-K, DESI/Euclid/SO, KATRIN/Project 8, LEGEND/nEXO).

Computes exact Monte Carlo distributions (n = 50,000 each) for our
4 tournament finalists:
  - 8.  Dynkin (2,1,0)            [exact GS, 82.0% DESI, zero GJ]
  - 13J 12G + LL(1,1/2,0)         [best overall NLL=-14.79, 14/14 90%]
  - 14C Exact GS 16:16:16         [best exact-GS NLL=-13.10, 9/14 IQR]
  - 15C Exact GS 22:22:22 shared  [lowest RMS=0.4994, 14/14 90%]

For each model, extracts the implied Majorana/Dirac observables assuming
Normal Ordering anchored to NuFIT 6.0 (dm2_21=7.43e-5, dm2_31=2.51e-3 eV^2):
  - Lightest neutrino mass m_1 (eV)
  - Cosmological mass sum sum(m_nu) (eV)          [DESI, Euclid, SO]
  - Kinematic beta-decay mass m_beta (eV)         [KATRIN, Project 8]
  - 0nu2beta effective mass m_bb (meV)            [KamLAND-Zen, LEGEND, nEXO]
    (computed directly from |m_nu[e,e]| of the Weinberg matrix!)
"""

import numpy as np
from dynkin_3_deep_test import random_c, svd_left, nf_batch
from brutal_deluxe_tournament import DM2_21_V6, DM2_31_V6


def nf_to_m1(nf_arr: np.ndarray) -> np.ndarray:
    m1_grid = np.concatenate([[0.0], np.geomspace(1e-5, 0.2, 500)])
    m2 = np.sqrt(m1_grid**2 + DM2_21_V6)
    m3 = np.sqrt(m1_grid**2 + DM2_31_V6)
    nf_grid = (m1_grid + m2 + m3) / np.sqrt(m1_grid**2 + m2**2 + m3**2)
    return np.interp(nf_arr, nf_grid, m1_grid, left=0.0, right=float(m1_grid[-1]))


def predict_finalist(name, qL, uR, dR, LL, eR, lam, gj=1.0, shared_gj=False, n=50000, seed=1717):
    rng = np.random.default_rng(seed)
    mk = lambda ex: np.array([lam**p for p in ex], dtype=np.float64)
    w_LL, w_eR = mk(LL), mk(eR)

    Cd = random_c(rng, n)
    if shared_gj:
        Ce = np.transpose(Cd, (0, 2, 1)).copy()
        Ce[:, 1, 1] *= gj
    else:
        Ce = random_c(rng, n)
        if gj != 1.0:
            Ce[:, 1, 1] *= gj
    Cv = random_c(rng, n, sym=True)

    Ye = Ce * np.outer(w_LL, w_eR)[None, :, :]
    Mv = Cv * np.outer(w_LL, w_LL)[None, :, :]

    _, Ue = svd_left(Ye)
    # Transform Weinberg matrix Mv into the charged-lepton mass basis: Mv_e = Ue^T Mv Ue
    Mv_e = np.einsum("nji,njk,nkl->nil", Ue, Mv, Ue)

    # Singular values of Mv_e (same as Mv)
    H = np.einsum("nij,nkj->nik", Mv_e, Mv_e.conj())
    w, _ = np.linalg.eigh(H)
    s = np.sqrt(np.maximum(w, 0.0))
    nf = np.sum(s / np.maximum(np.linalg.norm(s, axis=1, keepdims=True), 1e-300), axis=1)

    # Anchor scale per universe to atmospheric splitting dm2_31 = 2.51e-3 eV^2
    m1 = nf_to_m1(nf)
    m2 = np.sqrt(m1**2 + DM2_21_V6)
    m3 = np.sqrt(m1**2 + DM2_31_V6)
    s_sum = m1 + m2 + m3

    # Exact m_bb = |M_nu_ee| scaled so m_3 = sqrt(m1^2 + dm2_31)
    scale = m3 / np.maximum(s[:, 2], 1e-300)
    m_bb_eV = np.abs(Mv_e[:, 0, 0]) * scale
    m_bb_meV = m_bb_eV * 1000.0

    # Effective electron-neutrino kinematic mass m_beta = sqrt(sum |U_ei|^2 m_i^2)
    _, Uv = np.linalg.eigh(H)
    U_pmns = np.abs(Uv)
    m_arr = np.stack([m1, m2, m3], axis=1)
    m_beta_meV = np.sqrt(np.sum((U_pmns[:, 0, :] ** 2) * (m_arr ** 2), axis=1)) * 1000.0

    def fmt(arr):
        q05, q50, q95 = np.percentile(arr, [5, 50, 95])
        return f"{q50:6.2f} ({q05:5.2f}-{q95:6.2f})"

    print(f"{name:<24} | {fmt(m1*1000)} | {fmt(s_sum*1000)} | {fmt(m_beta_meV)} | {fmt(m_bb_meV)}")
    return m1, s_sum, m_beta_meV, m_bb_meV


def main():
    print("=" * 98)
    print("STEP 17: PRE-REGISTERED EXPERIMENTAL PREDICTIONS (n = 50,000, NO anchored to NuFIT 6.0)")
    print("  Format: median (5% - 95% interval), ALL VALUES IN meV (divide by 1000 for eV)")
    print("=" * 98)
    print(f"{'Finalist':<24} | {'m_1 (meV)':^19} | {'sum m_v (meV)':^19} | "
          f"{'m_beta (meV)':^19} | {'m_bb (meV)':^19}")
    print("-" * 98)

    finalists = [
        ("8.  Dynkin (2,1,0)",     (2,1,0), (2,1,0), (2/3,1/3,0), (2/3,1/3,0), (2,1,0), 0.08, 1.0, False),
        ("13J 12G+LL(1,1/2,0)",    (3,2,0), (5,2,0), (1,0,0),     (1,0.5,0),   (4,2,0), 0.21, 3.0, False),
        ("14C Exact GS 16:16:16",  (3,2,0), (4,1,0), (1,0,0),     (1,0,0),     (3,2,0), 0.19, 3.0, False),
        ("15C Exact GS 22:22:22",  (4,3,0), (5,2,0), (1,0,0),     (1,0,0),     (5,2,0), 0.29,-3.0, True),
    ]
    for i, args in enumerate(finalists):
        predict_finalist(*args, n=50000, seed=1700 + i)

    print("-" * 98)
    print("Experimental sensitivity reference (December 2026 landscape):")
    print("  - sum(m_v): DESI+CMB LCDM 95% limit ~ 53-64 meV (w0waCDM ~ 163 meV); Euclid+SO coming.")
    print("  - m_beta:   KATRIN current limit ~ 450 meV (future Project 8 target ~ 40 meV).")
    print("  - m_bb:     KamLAND-Zen current ~ 28-122 meV; LEGEND-1000/nEXO target ~ 5-20 meV.")
    print("  - NMO:      JUNO (live Aug 2025), Hyper-K (~2028), DUNE (under construction).")
    print("\nNote: m_bb below assumes Majorana neutrinos (Weinberg operator). For Dirac, m_bb = 0.")


if __name__ == "__main__":
    main()
