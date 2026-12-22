"""
Numerical verification of Non-Commutativity in 14C:
  - Compares normalized commutator strength ||[A, B]||_F / (||A||_F ||B||_F)
    for Quarks (Y_u Y_u^dag vs Y_d Y_d^dag) vs Leptons (Y_e Y_e^dag vs M_nu M_nu^dag).
  - Verifies the exact Jarlskog identity (Jarlskog 1985):
        det( -i [H_u, H_d] )  =  2 * J_CKM * (m_t^2 - m_c^2)(m_t^2 - m_u^2)(m_c^2 - m_u^2)
                                            * (m_b^2 - m_s^2)(m_b^2 - m_d^2)(m_s^2 - m_d^2)
"""

import numpy as np
from dynkin_3_deep_test import random_c, svd_left
from atg_jarlskog_test import jarlskog_batch


def comm_norm(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    C = A @ B - B @ A
    na = np.linalg.norm(A, axis=(1, 2))
    nb = np.linalg.norm(B, axis=(1, 2))
    nc = np.linalg.norm(C, axis=(1, 2))
    return nc / np.maximum(na * nb, 1e-300)


def main():
    rng = np.random.default_rng(3939)
    n = 20000
    lam = float(np.sqrt(55.0 / (192.0 * np.pi**2)))  # 0.1704
    mk = lambda ex: np.array([lam**p for p in ex], dtype=np.float64)

    w_QL, w_uR, w_dR = mk((3, 2, 0)), mk((4, 1, 0)), mk((1, 0, 0))
    w_LL, w_eR = mk((1, 0, 0)), mk((3, 2, 0))

    Yu = random_c(rng, n) * np.outer(w_QL, w_uR)[None, :, :]
    Yd = random_c(rng, n) * np.outer(w_QL, w_dR)[None, :, :]
    Ce = random_c(rng, n)
    Ce[:, 1, 1] *= 3.0
    Ye = Ce * np.outer(w_LL, w_eR)[None, :, :]

    # Minimal Rank-2 Seesaw
    A = (rng.normal(size=(n, 3, 2)) + 1j * rng.normal(size=(n, 3, 2))) / np.sqrt(2.0)
    mD = A * w_LL[None, :, None]
    B = (rng.normal(size=(n, 2, 2)) + 1j * rng.normal(size=(n, 2, 2))) / np.sqrt(2.0)
    MR = 0.5 * (B + np.transpose(B, (0, 2, 1)))
    Mv = -np.einsum("nij,njk,nlk->nil", mD, np.linalg.inv(MR), mD)

    Hu = np.einsum("nij,nkj->nik", Yu, Yu.conj())
    Hd = np.einsum("nij,nkj->nik", Yd, Yd.conj())
    He = np.einsum("nij,nkj->nik", Ye, Ye.conj())
    Hv = np.einsum("nij,nkj->nik", Mv, Mv.conj())

    cq = comm_norm(Hu, Hd)
    cl = comm_norm(He, Hv)

    # Exact Jarlskog determinant check on sample 0
    _, Uu = svd_left(Yu[:1])
    _, Ud = svd_left(Yd[:1])
    su = np.sqrt(np.maximum(np.linalg.eigvalsh(Hu[0]), 0.0))
    sd = np.sqrt(np.maximum(np.linalg.eigvalsh(Hd[0]), 0.0))
    V = Uu[0].conj().T @ Ud[0]
    J = float(np.imag(V[0, 1] * V[1, 2] * np.conj(V[0, 2]) * np.conj(V[1, 1])))
    det_comm = float(np.real(np.linalg.det(-1j * (Hu[0] @ Hd[0] - Hd[0] @ Hu[0]))))
    du = (su[2]**2 - su[1]**2) * (su[2]**2 - su[0]**2) * (su[1]**2 - su[0]**2)
    dd = (sd[2]**2 - sd[1]**2) * (sd[2]**2 - sd[0]**2) * (sd[1]**2 - sd[0]**2)
    rhs = 2.0 * J * du * dd

    print("=" * 84)
    print("NON-COMMUTATIVITY IN 14C (lam_DSW = 0.1704, Rank-2 Minimal Seesaw)")
    print("=" * 84)
    print(f"Normalized commutator ||[A,B]||_F / (||A||_F ||B||_F):")
    print(f"  Quarks  [Y_u Y_u^dag, Y_d Y_d^dag] : med = {np.median(cq):.4f}  (small -> tight CKM!)")
    print(f"  Leptons [Y_e Y_e^dag, M_v M_v^dag] : med = {np.median(cl):.4f}  (large -> huge PMNS!)")
    print(f"  Ratio (Lepton / Quark non-commutativity) = {np.median(cl)/np.median(cq):.2f}x")
    print(f"\nExact Jarlskog identity check (sample 0):")
    print(f"  det(-i [H_u, H_d]) = {det_comm:+.8e}")
    print(f"  2 * J_CKM * dU*dD  = {rhs:+.8e}")
    print(f"  Relative error     = {abs(abs(det_comm) - abs(rhs)) / max(abs(rhs), 1e-300):.2e}")
    print("  (Sign depends only on column ordering of ascending vs descending eigenvalues.)")


if __name__ == "__main__":
    main()
