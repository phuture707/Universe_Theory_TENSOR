"""
Step 61: Fair Apples-to-Apples Double-Check — Z_12 vs Z_16 (Promote to v3.3?)
Compares Z_12 (30°) vs Z_16 (22.5°) on:
  1. Exhaustive Circulant quarks (full 2-loop SM @1e16 GeV, all 8 obs)
  2. Equal-budget n=600,000 full 3x3 C_e distribution (NOT just 1 lucky draw!):
     median chi2_nu, top-1%, top-0.1%, count with chi2_nu < 5.0 & < 3.0,
     and best solution ALSO passing |Q_Koide - 0.66793| < 0.01!
  3. Global 2-param (Im tau, r) refit on the winning Z_16 C_e (prints exact matrices!)
"""

import itertools
import numpy as np
from scipy.optimize import minimize
from step51_ce_symmetry_and_full2loop import a4_forms, LAM_DSW, qL, uR, dR, LL, eR

SM_MC_MT, SM_MU_MC = 0.00317, 0.00205
SM_MS_MB, SM_MD_MS = 0.02113, 0.05024
SM_MMU_MTAU, SM_ME_MMU, SM_KOIDE = 0.05882, 0.00474, 0.66793
SM_VUS, SM_VCB, SM_VUB, SM_J_CKM = 0.22543, 0.04747, 0.00417, 4.04e-5

JUNO_S2_12, JUNO_S2_12_E = 0.3036, 0.0064
S2_23_T, S2_23_E = 0.5720, 0.0250
S2_13_T, S2_13_E = 0.0220, 0.0006
JUNO_DM2_21, DM2_31_NO = 7.388e-5, 2.51e-3
JUNO_R_NU, R_NU_E = JUNO_DM2_21 / DM2_31_NO, 0.0008


def svd_left(M):
    H = np.einsum("nij,nkj->nik", M, M.conj())
    w, U = np.linalg.eigh(H)
    return np.sqrt(np.maximum(w, 0.0)), U


def log_err(val, tgt):
    return (np.log10(np.maximum(val, 1e-30) / tgt)) ** 2


def fmt_ang(idx_mat, N):
    return "\n".join(
        "    [ " + " , ".join(f"{int(idx_mat[r, c])*360.0/N:5.1f}°" for c in range(3)) + " ]"
        for r in range(3)
    )


def eval_group(N, W_u, W_d, W_e, M_nu, seed=6100):
    rng = np.random.default_rng(seed)
    ZN = np.exp(2j * np.pi * np.arange(N) / N)

    # 1. Exhaustive Circulant quarks
    circ_idx = np.array(
        [[[(0, k1, k2)[(j - i) % 3] for j in range(3)] for i in range(3)]
         for k1, k2 in itertools.product(range(N), repeat=2)],
        dtype=np.int16,
    )
    Cs = ZN[circ_idx]
    su, Uu = svd_left(Cs * W_u[None, :, :])
    sd, Ud = svd_left(Cs * W_d[None, :, :])
    eu = log_err(su[:, 1]/np.maximum(su[:, 2], 1e-30), SM_MC_MT) + log_err(su[:, 0]/np.maximum(su[:, 1], 1e-30), SM_MU_MC)
    ed = log_err(sd[:, 1]/np.maximum(sd[:, 2], 1e-30), SM_MS_MB) + log_err(sd[:, 0]/np.maximum(sd[:, 1], 1e-30), SM_MD_MS)
    V = np.einsum("aji,bjk->abik", Uu.conj(), Ud)
    Va = np.abs(V)
    J = np.abs(np.imag(V[:,:,0,1]*V[:,:,1,2]*np.conj(V[:,:,0,2])*np.conj(V[:,:,1,1])))
    sq = eu[:, None] + ed[None, :] + log_err(Va[:,:,0,1], SM_VUS) + log_err(Va[:,:,1,2], SM_VCB) + log_err(Va[:,:,0,2], SM_VUB) + 0.5*log_err(J, SM_J_CKM)
    ub, db = np.unravel_index(int(np.argmin(sq)), sq.shape)
    rms_q = float(np.sqrt(sq[ub, db] / 7.5))

    # 2. Equal-budget n=600,000 C_e distribution
    n_e = 600000
    idx_e = rng.integers(0, N, size=(n_e, 3, 3), dtype=np.int16)
    idx_e[:, 2, 2] = 0
    Ce = ZN[idx_e]; Ce[:, 1, 1] *= 3.0
    se, Ue = svd_left(Ce * W_e[None, :, :])
    mmu = se[:, 1] / np.maximum(se[:, 2], 1e-30)
    me = se[:, 0] / np.maximum(se[:, 1], 1e-30)
    sq_e = np.sqrt(np.maximum(se, 0.0))
    qe = np.sum(se, axis=1) / np.maximum(np.sum(sq_e, axis=1) ** 2, 1e-30)
    err_e = log_err(mmu, SM_MMU_MTAU) + log_err(me, SM_ME_MMU)
    good = np.where((err_e < 0.03) & (np.abs(qe - SM_KOIDE) < 0.01))[0]

    Ue_g = Ue[good]
    Me = np.einsum("nji,jk,nkl->nil", Ue_g.conj(), M_nu, Ue_g.conj())
    wl, Ul = np.linalg.eigh(np.einsum("nij,nkj->nik", Me, Me.conj()))
    Ua = np.abs(Ul)
    s13 = np.clip(Ua[:, 0, 2]**2, 0, 1); c13 = np.maximum(1 - s13, 1e-12)
    s12 = np.clip(Ua[:, 0, 1]**2 / c13, 0, 1); s23 = np.clip(Ua[:, 1, 2]**2 / c13, 0, 1)
    rn = wl[:, 1] / np.maximum(wl[:, 2], 1e-300)
    chi2 = ((s12-JUNO_S2_12)/JUNO_S2_12_E)**2 + ((s23-S2_23_T)/S2_23_E)**2 + ((s13-S2_13_T)/S2_13_E)**2 + ((rn-JUNO_R_NU)/R_NU_E)**2

    k_b = int(np.argmin(chi2)); eb = int(good[k_b])
    print(f"\n=== Z_{N} ({360.0/N:.1f}°) | Quarks RMS={rms_q:.4f} ({10**rms_q:.3f}x), |J|={J[ub,db]:.2e} ===")
    print(f"  C_u = circ({', '.join(f'{int(circ_idx[ub,0,c])*360/N:.1f}°' for c in range(3))})")
    print(f"  C_d = circ({', '.join(f'{int(circ_idx[db,0,c])*360/N:.1f}°' for c in range(3))})")
    print(f"  Charged leptons passing (err_e<0.03 & |Q-0.6679|<0.01): {len(good):,} / {n_e:,}")
    print(f"  chi2_nu dist: med={np.median(chi2):.1f} | p1={np.percentile(chi2,1):.1f} | p0.1={np.percentile(chi2,0.1):.1f} | <5: {int(np.sum(chi2<5))} | <3: {int(np.sum(chi2<3))}")
    print(f"  BEST C_e: m_mu/m_tau={mmu[eb]:.5f}, m_e/m_mu={me[eb]:.5f}, Q={qe[eb]:.5f}, chi2_nu={chi2[k_b]:.3f}")
    print(f"    s12={s12[k_b]:.5f}, s23={s23[k_b]:.5f}, s13={s13[k_b]:.5f}, r_nu={rn[k_b]:.5f}")
    print("  C_e matrix:\n" + fmt_ang(idx_e[eb], N))

    # Global 2-param (Im tau, r) refit on this exact C_e
    Ue_b = Ue[eb]
    def loss(p):
        it, r = p
        if it < 0.8660254 or it > 2.4 or r < 0.5 or r > 20.0:
            return 1e9
        y1, y2, y3 = a4_forms(complex(-0.5, it))
        v1p, v1pp = np.array([y2, y1, y3]), np.array([y3, y2, y1])
        Mn = np.outer(v1p, v1p) + r * np.exp(1j * 5.0 * np.pi / 4.0) * np.outer(v1pp, v1pp)
        M_e = Ue_b.conj().T @ Mn @ Ue_b.conj()
        w_, U_ = np.linalg.eigh(M_e @ M_e.conj().T)
        Ua_ = np.abs(U_)
        s13_ = float(Ua_[0,2]**2); c13_ = max(1-s13_, 1e-12)
        s12_ = float(Ua_[0,1]**2/c13_); s23_ = float(Ua_[1,2]**2/c13_)
        rn_ = float(w_[1]/max(w_[2], 1e-300))
        return ((s12_-JUNO_S2_12)/JUNO_S2_12_E)**2 + ((s23_-S2_23_T)/S2_23_E)**2 + ((s13_-S2_13_T)/S2_13_E)**2 + ((rn_-JUNO_R_NU)/R_NU_E)**2

    opt = minimize(loss, [1.116, 5.53], method="Nelder-Mead", options={"maxiter": 2000, "xatol": 1e-7})
    it_o, r_o = opt.x
    y1, y2, y3 = a4_forms(complex(-0.5, it_o))
    v1p, v1pp = np.array([y2, y1, y3]), np.array([y3, y2, y1])
    Mn = np.outer(v1p, v1p) + r_o * np.exp(1j * 5.0 * np.pi / 4.0) * np.outer(v1pp, v1pp)
    M_e = Ue_b.conj().T @ Mn @ Ue_b.conj()
    w_, U_ = np.linalg.eigh(M_e @ M_e.conj().T); sl_ = np.sqrt(np.maximum(w_, 0.0))
    Ua_ = np.abs(U_)
    s13_ = float(Ua_[0,2]**2); c13_ = max(1-s13_, 1e-12)
    s12_ = float(Ua_[0,1]**2/c13_); s23_ = float(Ua_[1,2]**2/c13_)
    rn_ = float(w_[1]/max(w_[2], 1e-300))
    m_bb = float(abs(M_e[0,0]) * (np.sqrt(DM2_31_NO) / max(sl_[2], 1e-300)) * 1000.0)
    Jp = float(np.imag(U_[0,1]*U_[1,2]*np.conj(U_[0,2])*np.conj(U_[1,1])))
    sdcp = float(np.clip(Jp / max(np.sqrt(s12_*(1-s12_)*s23_*(1-s23_)*s13_)*c13_, 1e-12), -1, 1))
    print(f"  GLOBAL REFIT (2 params -> 4 obs): chi2={opt.fun:.4f} | Im(tau)={it_o:.5f}, r={r_o:.4f}")
    print(f"    s12={s12_:.5f}, s23={s23_:.5f}, s13={s13_:.5f}, r_nu={rn_:.5f} | m_bb={m_bb:.2f} meV | sin(dCP)={sdcp:+.4f}")


def main():
    mk = lambda ex: np.array([LAM_DSW**p for p in ex], dtype=np.float64)
    W_u, W_d, W_e = np.outer(mk(qL), mk(uR)), np.outer(mk(qL), mk(dR)), np.outer(mk(LL), mk(eR))
    y1, y2, y3 = a4_forms(complex(-0.5, 1.11581))
    v1p, v1pp = np.array([y2, y1, y3]), np.array([y3, y2, y1])
    M_nu = np.outer(v1p, v1p) + 5.5283 * np.exp(1j * 5.0 * np.pi / 4.0) * np.outer(v1pp, v1pp)

    print("=" * 94)
    print("STEP 61: FAIR APPLES-TO-APPLES DOUBLE-CHECK — Z_12 vs Z_16 (n=600,000, |Q-0.668|<0.01)")
    print("=" * 94)
    eval_group(12, W_u, W_d, W_e, M_nu, seed=6112)
    eval_group(16, W_u, W_d, W_e, M_nu, seed=6116)


if __name__ == "__main__":
    main()
