"""
Step 38: "What if DUNE/JUNO discovers Inverted Ordering?"
         Testing 14C-NO (L_L=(1,0,0)) vs. 14C-SignFlip (-q) vs. 14C-IO (L_L=(0,0,1))!

Checks:
  1. Negating all charges q -> -q leaves |q| and A3:A2:A1 = 1:1:1 identical
     (exact U(1) symmetry — STILL predicts Normal Ordering!).
  2. Reversing L_L from (1,0,0) -> (0,0,1) preserves EXACT A3=A2=A1=16,
     Tr(q)=55, and lam_DSW=0.1704, while suppressing generation 3 instead
     of generation 1 -> Inverted Ordering (m_3 === 0, sum = 99.1 meV)!
     Tests whether 14C-IO actually survives JUNO 207-day + NuFIT 6.0!
"""

import numpy as np
from dynkin_3_deep_test import random_c, svd_left, koide_q_batch
from score_against_dec2026 import JUNO_DM2_21, DM2_31_NO, JUNO_S2_12

DM2_32_IO = 2.49e-3


def test_ordering(label: str, LL, ordering: str, n: int = 50000, seed: int = 3838):
    rng = np.random.default_rng(seed)
    lam = float(np.sqrt(55.0 / (192.0 * np.pi**2)))  # 0.1704
    mk = lambda ex: np.array([lam**p for p in ex], dtype=np.float64)

    w_LL = mk(LL)
    w_eR = mk((3, 2, 0))

    Ce = random_c(rng, n)
    Ce[:, 1, 1] *= 3.0
    Ye = Ce * np.outer(w_LL, w_eR)[None, :, :]
    se, Ue = svd_left(Ye)

    # Minimal Rank-2 Seesaw
    A = (rng.normal(size=(n, 3, 2)) + 1j * rng.normal(size=(n, 3, 2))) / np.sqrt(2.0)
    mD = A * w_LL[None, :, None]
    B = (rng.normal(size=(n, 2, 2)) + 1j * rng.normal(size=(n, 2, 2))) / np.sqrt(2.0)
    MR = 0.5 * (B + np.transpose(B, (0, 2, 1)))
    Mv = -np.einsum("nij,njk,nlk->nil", mD, np.linalg.inv(MR), mD)

    Mv_e = np.einsum("nji,njk,nkl->nil", Ue, Mv, Ue)
    H = np.einsum("nij,nkj->nik", Mv_e, Mv_e.conj())
    w, Uv = np.linalg.eigh(H)  # ascending: w[:, 0] === 0
    s = np.sqrt(np.maximum(w, 0.0))

    if ordering == "NO":
        # m1=0 < m2 < m3
        U_ord = Uv
        r_nu = w[:, 1] / np.maximum(w[:, 2], 1e-300)
        m3 = np.sqrt(DM2_31_NO)
        m2 = np.sqrt(JUNO_DM2_21)
        sum_meV = (m2 + m3) * 1000.0
        scale = m3 / np.maximum(s[:, 2], 1e-300)
        r_tgt = JUNO_DM2_21 / DM2_31_NO
    else:
        # IO: m3=0 (index 0) < m1 (index 1) < m2 (index 2)
        U_ord = Uv[:, :, [1, 2, 0]]
        r_nu = (w[:, 2] - w[:, 1]) / np.maximum(w[:, 2], 1e-300)
        m2 = np.sqrt(DM2_32_IO)
        m1 = np.sqrt(DM2_32_IO - JUNO_DM2_21)
        sum_meV = (m1 + m2) * 1000.0
        scale = m2 / np.maximum(s[:, 2], 1e-300)
        r_tgt = JUNO_DM2_21 / DM2_32_IO

    U_p = np.abs(U_ord)
    s2_13 = np.clip(U_p[:, 0, 2] ** 2, 0.0, 1.0)
    c2_13 = np.maximum(1.0 - s2_13, 1e-300)
    s2_12 = np.clip(U_p[:, 0, 1] ** 2 / c2_13, 0.0, 1.0)
    s2_23 = np.clip(U_p[:, 1, 2] ** 2 / c2_13, 0.0, 1.0)

    mmu_mtau = se[:, 1] / np.maximum(se[:, 2], 1e-300)
    me_mmu = se[:, 0] / np.maximum(se[:, 1], 1e-300)
    m_bb = np.abs(Mv_e[:, 0, 0]) * scale * 1000.0

    print(f"\n{label}  (L_L = {LL}, sum m_nu = {sum_meV:.2f} meV, m_bb med = {np.median(m_bb):.2f} meV)")
    print("-" * 88)
    print(f"  m_mu/m_tau : med = {np.median(mmu_mtau):.5f}   [SM @1e16: 0.05882]")
    print(f"  m_e/m_mu   : med = {np.median(me_mmu):.5f}   [SM @1e16: 0.00474]")
    print(f"  sin^2 th12 : med = {np.median(s2_12):.4f}    [JUNO 207d: {JUNO_S2_12:.4f}]")
    print(f"  sin^2 th23 : med = {np.median(s2_23):.4f}    [NuFIT 6.0: 0.5720]")
    print(f"  sin^2 th13 : med = {np.median(s2_13):.4f}    [NuFIT 6.0: 0.0220]")
    print(f"  r_nu       : med = {np.median(r_nu):.4f}    [Target:    {r_tgt:.4f}]")
    print(f"  Koide Q_e  : med = {np.median(koide_q_batch(se)):.4f}    [SM @1e16: 0.6679]")


def main():
    print("=" * 88)
    print("STEP 38: IF DUNE/JUNO FINDS INVERTED ORDERING — CAN 14C SURVIVE?")
    print("=" * 88)
    print("Note: Negating ALL charges (q -> -q) is an exact U(1) symmetry — it changes NOTHING.")
    print("Only reversing L_L from (1,0,0) -> (0,0,1) produces Inverted Ordering (m_3 === 0)")
    print("while keeping A3 = A2 = A1 = 16, Tr(q) = 55, and lam_DSW = 0.1704!")

    test_ordering("14C-NO (Original)",      (1, 0, 0), "NO", seed=3801)
    test_ordering("14C-IO (Reversed L_L!)", (0, 0, 1), "IO", seed=3802)


if __name__ == "__main__":
    main()
