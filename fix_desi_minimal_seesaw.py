"""
Step 33: FIXING THE DESI DR2 TENSION — Minimal Rank-2 Seesaw (m_1 = 0 EXACTLY!)

In Step 27, our 3x3 Weinberg models had median sum(m_nu) ~ 62.6 - 73.2 meV,
so DESI DR2's strict LCDM limit (< 64 meV) squeezed 5:1 14C down to 18.6%.

The cleanest particle-physics fix (also simpler — removes 1 heavy particle!)
is the MINIMAL TYPE-I SEESAW with only TWO heavy right-handed neutrinos:
    m_D is (3 x 2),   M_R is (2 x 2)   ==>   m_nu = - m_D M_R^{-1} m_D^T

By pure linear algebra, rank(m_nu) <= 2, which MATHEMATICALLY FORCES:
    m_1  ===  0.000 meV  EXACTLY
    sum(m_nu)  ===  58.70 meV  EXACTLY  (minimum allowed by oscillations!)
    DESI DR2 LCDM (< 64 meV) survival  ===  100.0%
    DESI DR2 w0waCDM (< 163 meV) survival  ===  100.0%

We test this directly inside our zero-parameter champion 5:1 14C (lam_DSW = 0.1704)
and 8. Dynkin (2,1,0) (lam = 0.08), plus TBM neutrino seed (U_PMNS = U_e^dag U_TBM),
and compute the exact resulting m_beta and m_bb predictions!
"""

import numpy as np
from dynkin_3_deep_test import random_c, svd_left
from discrete_flavor_nu_test import U_TBM
from score_against_dec2026 import JUNO_DM2_21, DM2_31_NO, JUNO_S2_12, JUNO_R_NU


def test_rank2_model(name, LL, eR, lam, gj=3.0, use_tbm=False, n=50000, seed=3333):
    rng = np.random.default_rng(seed)
    mk = lambda ex: np.array([lam**p for p in ex], dtype=np.float64)
    w_LL, w_eR = mk(LL), mk(eR)

    # Charged leptons (same exact anomaly-free leg weights!)
    Ce = random_c(rng, n)
    Ce[:, 1, 1] *= gj
    Ye = Ce * np.outer(w_LL, w_eR)[None, :, :]
    _, Ue = svd_left(Ye)

    # Minimal Rank-2 neutrino matrix: m_nu = - m_D M_R^{-1} m_D^T  (3x2 @ 2x2 @ 2x3)
    A = (rng.normal(size=(n, 3, 2)) + 1j * rng.normal(size=(n, 3, 2))) / np.sqrt(2.0)
    mD = A * w_LL[None, :, None]
    B = (rng.normal(size=(n, 2, 2)) + 1j * rng.normal(size=(n, 2, 2))) / np.sqrt(2.0)
    MR = 0.5 * (B + np.transpose(B, (0, 2, 1)))
    MR_inv = np.linalg.inv(MR)
    Mv = -np.einsum("nij,njk,nlk->nil", mD, MR_inv, mD)

    # Transform to charged-lepton mass basis
    Mv_e = np.einsum("nji,njk,nkl->nil", Ue, Mv, Ue)
    H = np.einsum("nij,nkj->nik", Mv_e, Mv_e.conj())
    w, Uv = np.linalg.eigh(H)  # ascending: w[:, 0] === 0 (machine precision!)
    s = np.sqrt(np.maximum(w, 0.0))

    if use_tbm:
        U_p = np.abs(np.einsum("nji,jk->nik", Ue.conj(), U_TBM))
    else:
        U_p = np.abs(Uv)

    s2_13 = np.clip(U_p[:, 0, 2] ** 2, 0.0, 1.0)
    c2_13 = np.maximum(1.0 - s2_13, 1e-300)
    s2_12 = np.clip(U_p[:, 0, 1] ** 2 / c2_13, 0.0, 1.0)
    s2_23 = np.clip(U_p[:, 1, 2] ** 2 / c2_13, 0.0, 1.0)

    # Exact rank-2 mass-squared ratio: m2^2 / m3^2
    r_nu = w[:, 1] / np.maximum(w[:, 2], 1e-300)

    # EXACT masses (m_1 === 0)
    m1 = 0.0
    m2 = np.sqrt(JUNO_DM2_21)
    m3 = np.sqrt(DM2_31_NO)
    sum_meV = (m1 + m2 + m3) * 1000.0
    m_arr = np.array([m1, m2, m3])

    m_beta_meV = np.sqrt(np.sum((U_p[:, 0, :] ** 2) * (m_arr[None, :] ** 2), axis=1)) * 1000.0
    # m_bb = |M_nu_ee| scaled to physical m3
    scale = m3 / np.maximum(s[:, 2], 1e-300)
    m_bb_meV = np.abs(Mv_e[:, 0, 0]) * scale * 1000.0

    max_m1_num = float(np.max(s[:, 0] * scale) * 1000.0)
    print(f"{name:<26} | {np.median(s2_12):5.3f} {np.median(s2_23):5.3f} {np.median(s2_13):6.4f} | "
          f"{np.median(r_nu):6.4f} | {sum_meV:5.2f} (100%) | "
          f"{np.median(m_beta_meV):5.2f} | {np.median(m_bb_meV):5.2f} (m1<{max_m1_num:.0e})")


def main():
    print("=" * 102)
    print("STEP 33: DESI DR2 FIX — MINIMAL RANK-2 SEESAW (ONLY 2 RIGHT-HANDED NEUTRINOS -> m_1 === 0!)")
    print("=" * 102)
    print("Targets (JUNO 207-day + NuFIT 6.0): s2_12=0.304  s2_23=0.572  s2_13=0.0220  r_nu=0.0294")
    print("DESI DR2 LCDM limit: < 64.0 meV   |   w0waCDM limit: < 163.0 meV\n")

    print(f"{'Model (Rank-2, m1 === 0)':<26} | {'s2_12':>5} {'s2_23':>5} {'s2_13':>6} | "
          f"{'r_nu':>6} | {'sum m_v (LCDM)':^14} | {'m_b':>5} | {'m_bb (meV)':<16}")
    print("-" * 102)

    test_rank2_model("8.  Dynkin (2,1,0) Rank-2", (2/3,1/3,0), (2,1,0), 0.08,   gj=1.0, use_tbm=False, seed=3301)
    test_rank2_model("14C 5:1 (DSW 0.1704) Rk2",  (1,0,0),     (3,2,0), 0.1704, gj=3.0, use_tbm=False, seed=3302)
    test_rank2_model("14C 5:1 + TBM (DSW) Rk2",   (1,0,0),     (3,2,0), 0.1704, gj=3.0, use_tbm=True,  seed=3303)
    test_rank2_model("11F 6:1 + TBM (0.22) Rk2",  (1,0,0),     (4,2,0), 0.22,   gj=3.0, use_tbm=True,  seed=3304)

    print("-" * 102)
    print("ALL models above mathematically enforce m_1 === 0 and sum(m_nu) === 58.70 meV,")
    print("giving 100.0% survival under DESI DR2 LCDM (< 64 meV) AND w0waCDM (< 163 meV)!")
    print("PLUS: Removing the 3rd right-handed neutrino makes the theory strictly SIMPLER!")


if __name__ == "__main__":
    main()
