"""
Step 46 (v3.0 Symmetry Pruning):
100% EXHAUSTIVE Search Over Symmetry-Constrained Z_6 Families (NO random sampling!)
Dramatically shrinks the discrete search space from 6^8 = 1,679,616 down to:
  1. Circulant / Z_3-shift (C[i,j] = z_{(j-i) mod 3}):       36 matrices
  2. Hermitian (C = C^dagger, diag in {+1,-1}):             864 matrices
  3. Symmetric (C = C^T, C[2,2]=+1):                      7,776 matrices
  4. Strict SU(5) sharing (C_e = C_d^T with GJ=3)

All scored on fixed 14C charges (A3=A2=A1=16, Tr(q)=55), lam_DSW = 0.170365,
and 2-loop SM @ 1e16 GeV targets (+ bridge to v3.0 L2 exact A4 Rank-2 neutrinos).
"""

import itertools
import numpy as np

# Targets (2-loop SM @ 1e16 GeV + Dec 2026 JUNO/NuFIT 6.0)
SM_MC_MT, SM_MU_MC = 0.00319, 0.00205
SM_MS_MB, SM_MD_MS = 0.02109, 0.05023
SM_MMU_MTAU, SM_ME_MMU, SM_KOIDE = 0.0588, 0.00474, 0.66793
SM_VUS, SM_VCB, SM_VUB, SM_J_CKM = 0.22434, 0.04670, 0.00435, 4.03e-5

JUNO_S2_12, JUNO_S2_12_E = 0.3036, 0.0064
S2_23_T, S2_23_E = 0.5720, 0.0250
S2_13_T, S2_13_E = 0.0220, 0.0006
JUNO_DM2_21, DM2_31_NO = 7.388e-5, 2.51e-3
JUNO_R_NU, R_NU_E = JUNO_DM2_21 / DM2_31_NO, 0.0008

qL, uR, dR, LL, eR = (3, 2, 0), (4, 1, 0), (1, 0, 0), (1, 0, 0), (3, 2, 0)
LAM_DSW = float(np.sqrt(55.0 / (192.0 * np.pi**2)))  # 0.170365
P_23 = np.array([[1, 0, 0], [0, 0, 1], [0, 1, 0]], dtype=np.complex128)

W = np.exp(2j * np.pi / 3.0)
Z6 = np.array([1.0, -1.0, W, -W, W**2, -W**2], dtype=np.complex128)


def fmt_c(C):
    def tok(z):
        idx = int(np.argmin(np.abs(Z6 - z)))
        return {0: "+1", 1: "-1", 2: "+w", 3: "-w", 4: "+w2", 5: "-w2"}[idx]
    return "\n".join("    [ " + " , ".join(f"{tok(C[r,c]):>3s}" for c in range(3)) + " ]" for r in range(3))


def svd_left(M):
    H = np.einsum("nij,nkj->nik", M, M.conj())
    w, U = np.linalg.eigh(H)
    return np.sqrt(np.maximum(w, 0.0)), U


def log_err(val, tgt):
    return (np.log10(np.maximum(val, 1e-30) / tgt)) ** 2


def gen_circulant():
    # C[i,j] = z_{(j-i)%3}, with z_0 = +1
    mats = []
    for z1, z2 in itertools.product(Z6, repeat=2):
        z = [1.0 + 0j, z1, z2]
        mats.append([[z[(j - i) % 3] for j in range(3)] for i in range(3)])
    return np.array(mats, dtype=np.complex128)


def gen_hermitian():
    # diag in {+1, -1} (d2=+1), upper in Z_6
    mats = []
    for d0, d1 in itertools.product([1.0, -1.0], repeat=2):
        for a01, a02, a12 in itertools.product(Z6, repeat=3):
            mats.append([
                [d0, a01, a02],
                [np.conj(a01), d1, a12],
                [np.conj(a02), np.conj(a12), 1.0],
            ])
    return np.array(mats, dtype=np.complex128)


def gen_symmetric():
    # C = C^T, C[2,2] = +1 -> 5 free Z_6 entries
    mats = []
    for d0, d1, a01, a02, a12 in itertools.product(Z6, repeat=5):
        mats.append([
            [d0, a01, a02],
            [a01, d1, a12],
            [a02, a12, 1.0],
        ])
    return np.array(mats, dtype=np.complex128)


def e2(z, nmax=80):
    q = np.exp(2j * np.pi * z)
    n = np.arange(1, nmax + 1, dtype=np.float64)
    qn = q ** n
    return 1.0 - 24.0 * np.sum(n * qn / (1.0 - qn))


def a4_forms(tau):
    e0, e1, e2_, e3 = e2(tau / 3), e2((tau + 1) / 3), e2((tau + 2) / 3), e2(3 * tau)
    y1 = -(e0 + e1 + e2_ - 27.0 * e3) / 24.0
    y2 = (e0 + (W**2) * e1 + W * e2_) / 12.0
    y3 = (e0 + W * e1 + (W**2) * e2_) / 12.0
    return y1, y2, y3


def eval_family(name, Cs, W_u, W_d, W_e, M_nu, top_k=200):
    su, Uu = svd_left(Cs * W_u[None, :, :])
    sd, Ud = svd_left(Cs * W_d[None, :, :])
    Ce = Cs.copy()
    Ce[:, 1, 1] *= 3.0
    se, Ue = svd_left(Ce * W_e[None, :, :])

    err_u = log_err(su[:, 1] / np.maximum(su[:, 2], 1e-30), SM_MC_MT) + log_err(su[:, 0] / np.maximum(su[:, 1], 1e-30), SM_MU_MC)
    err_d = log_err(sd[:, 1] / np.maximum(sd[:, 2], 1e-30), SM_MS_MB) + log_err(sd[:, 0] / np.maximum(sd[:, 1], 1e-30), SM_MD_MS)
    mmu_mtau = se[:, 1] / np.maximum(se[:, 2], 1e-30)
    me_mmu = se[:, 0] / np.maximum(se[:, 1], 1e-30)
    sq = np.sqrt(np.maximum(se, 0.0))
    q_e = np.sum(se, axis=1) / np.maximum(np.sum(sq, axis=1) ** 2, 1e-30)
    err_e = log_err(mmu_mtau, SM_MMU_MTAU) + log_err(me_mmu, SM_ME_MMU)

    k = min(top_k, len(Cs))
    iu = np.argsort(err_u)[:k]
    id_ = np.argsort(err_d)[:k]
    V = np.einsum("aji,bjk->abik", Uu[iu].conj(), Ud[id_])
    Va = np.abs(V)
    J = np.abs(np.imag(V[:, :, 0, 1] * V[:, :, 1, 2] * np.conj(V[:, :, 0, 2]) * np.conj(V[:, :, 1, 1])))
    score_q = (
        err_u[iu][:, None] + err_d[id_][None, :]
        + log_err(Va[:, :, 0, 1], SM_VUS)
        + log_err(Va[:, :, 1, 2], SM_VCB)
        + log_err(Va[:, :, 0, 2], SM_VUB)
        + 0.5 * log_err(J, SM_J_CKM)
    )
    a_b, b_b = np.unravel_index(int(np.argmin(score_q)), score_q.shape)
    ub, db = int(iu[a_b]), int(id_[b_b])
    rms_q = float(np.sqrt(score_q[a_b, b_b] / 7.5))

    # Best independent C_e from same family
    eb = int(np.argmin(err_e))
    # Strict SU(5) sharing: C_e = C_d^T (for symmetric Cs, same index db!)
    Ce_su5 = Cs[db].T.copy()
    Ce_su5[1, 1] *= 3.0
    se_s, Ue_s = svd_left((Ce_su5 * W_e)[None, :, :])
    mmu_s, me_s = float(se_s[0, 1] / se_s[0, 2]), float(se_s[0, 0] / se_s[0, 1])

    # Feed best independent Ue into v3.0 L2 M_nu
    Me = Ue[eb].conj().T @ M_nu @ Ue[eb].conj()
    wl, Ul = np.linalg.eigh(Me @ Me.conj().T)
    Ua = np.abs(Ul)
    s13 = float(Ua[0, 2] ** 2); c13 = max(1 - s13, 1e-12)
    s12 = float(Ua[0, 1] ** 2 / c13); s23 = float(Ua[1, 2] ** 2 / c13)
    rn = float(wl[1] / max(wl[2], 1e-300))
    chi2_nu = ((s12 - JUNO_S2_12) / JUNO_S2_12_E)**2 + ((s23 - S2_23_T) / S2_23_E)**2 + ((s13 - S2_13_T) / S2_13_E)**2 + ((rn - JUNO_R_NU) / R_NU_E)**2

    print(f"\n=== {name}  (EXHAUSTIVE: {len(Cs):,} matrices per sector!) ===")
    print(f"  Quark log10-RMS (8 obs): {rms_q:.4f} (avg factor {10**rms_q:.2f}x)")
    print(f"    mc/mt={su[ub,1]/su[ub,2]:.5f} ({SM_MC_MT:.5f}) | mu/mc={su[ub,0]/su[ub,1]:.5f} ({SM_MU_MC:.5f})")
    print(f"    ms/mb={sd[db,1]/sd[db,2]:.5f} ({SM_MS_MB:.5f}) | md/ms={sd[db,0]/sd[db,1]:.5f} ({SM_MD_MS:.5f})")
    print(f"    |V_us|={Va[a_b,b_b,0,1]:.4f} | |V_cb|={Va[a_b,b_b,1,2]:.4f} | |V_ub|={Va[a_b,b_b,0,2]:.5f} | |J_CKM|={J[a_b,b_b]:.2e}")
    print(f"  Best C_e (same family): m_mu/m_tau={mmu_mtau[eb]:.5f} ({SM_MMU_MTAU:.5f}) | m_e/m_mu={me_mmu[eb]:.5f} ({SM_ME_MMU:.5f}) | Q_e={q_e[eb]:.5f}")
    print(f"    -> L2 neutrinos (full 3x3 U_e): chi2={chi2_nu:.1f} | s12={s12:.4f}, s23={s23:.4f}, s13={s13:.4f}, r={rn:.4f}")
    print(f"  Strict SU(5) C_e=C_d^T: m_mu/m_tau={mmu_s:.5f} | m_e/m_mu={me_s:.5f}")
    if len(Cs) <= 8000 and rms_q < 0.25:
        print("  C_u:\n" + fmt_c(Cs[ub]))
        print("  C_d:\n" + fmt_c(Cs[db]))
        print("  C_e:\n" + fmt_c(Cs[eb]))


def main():
    mk = lambda ex: np.array([LAM_DSW**p for p in ex], dtype=np.float64)
    W_u, W_d, W_e = np.outer(mk(qL), mk(uR)), np.outer(mk(qL), mk(dR)), np.outer(mk(LL), mk(eR))

    tau = -0.5 + 1.11571j
    y1, y2, y3 = a4_forms(tau)
    v1p, v1pp = np.array([y2, y1, y3]), np.array([y3, y2, y1])
    M_nu = P_23 @ (np.outer(v1p, v1p) + 5.5307 * np.exp(1j * 5.0 * np.pi / 4.0) * np.outer(v1pp, v1pp)) @ P_23

    print("=" * 94)
    print("STEP 46: 100% EXHAUSTIVE SYMMETRY-CONSTRAINED Z_6 SEARCH (NO RANDOM SAMPLING)")
    print("=" * 94)
    eval_family("1. CIRCULANT Z_6 (2 free params -> 36 mats!)", gen_circulant(), W_u, W_d, W_e, M_nu)
    eval_family("2. HERMITIAN Z_6 (864 mats!)", gen_hermitian(), W_u, W_d, W_e, M_nu)
    eval_family("3. SYMMETRIC Z_6 (7,776 mats!)", gen_symmetric(), W_u, W_d, W_e, M_nu)


if __name__ == "__main__":
    main()
