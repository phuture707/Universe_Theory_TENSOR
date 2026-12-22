"""
Step 59: Testing Z_9 (every 40°, since 9 = 3x3!) Head-to-Head Against Z_6, Z_8, Z_12
Tests both:
  1. 100% EXHAUSTIVE Circulant Z_N quarks (N^2 mats/sector -> all 8 quark obs + |J_CKM|)
  2. Full 3x3 Z_N C_e (250k samples each) -> unswapped v3.1 A4 Rank-2 M_nu
     (checking m_mu/m_tau, m_e/m_mu, Q_Koide, chi2_nu, and sin(delta_CP)!)
"""

import itertools
import numpy as np
from step51_ce_symmetry_and_full2loop import a4_forms, LAM_DSW, qL, uR, dR, LL, eR

# Full 2-loop SM @ 1e16 GeV (Step 51) + Dec 2026 JUNO 207-day / NuFIT 6.0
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


def test_zn(N, W_u, W_d, W_e, M_nu, rng):
    ZN = np.exp(2j * np.pi * np.arange(N) / N)

    # 1. Exhaustive Circulant Z_N quarks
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
    cu_ang = tuple(round(int(circ_idx[ub, 0, c]) * 360.0 / N, 1) for c in range(3))
    cd_ang = tuple(round(int(circ_idx[db, 0, c]) * 360.0 / N, 1) for c in range(3))

    # 2. Full 3x3 Z_N C_e (250k samples) -> unswapped v3.1 M_nu
    n_e = 250000
    idx_e = rng.integers(0, N, size=(n_e, 3, 3), dtype=np.int16)
    idx_e[:, 2, 2] = 0
    Ce = ZN[idx_e]
    Ce[:, 1, 1] *= 3.0
    se, Ue = svd_left(Ce * W_e[None, :, :])
    mmu = se[:, 1] / np.maximum(se[:, 2], 1e-30)
    me = se[:, 0] / np.maximum(se[:, 1], 1e-30)
    sq_e = np.sqrt(np.maximum(se, 0.0))
    qe = np.sum(se, axis=1) / np.maximum(np.sum(sq_e, axis=1) ** 2, 1e-30)
    err_e = log_err(mmu, SM_MMU_MTAU) + log_err(me, SM_ME_MMU)
    good = np.where(err_e < 0.03)[0]

    Ue_g = Ue[good]
    Me = np.einsum("nji,jk,nkl->nil", Ue_g.conj(), M_nu, Ue_g.conj())
    wl, Ul = np.linalg.eigh(np.einsum("nij,nkj->nik", Me, Me.conj()))
    Ua = np.abs(Ul)
    s13 = np.clip(Ua[:, 0, 2]**2, 0, 1); c13 = np.maximum(1 - s13, 1e-12)
    s12 = np.clip(Ua[:, 0, 1]**2 / c13, 0, 1); s23 = np.clip(Ua[:, 1, 2]**2 / c13, 0, 1)
    rn = wl[:, 1] / np.maximum(wl[:, 2], 1e-300)
    chi2 = ((s12-JUNO_S2_12)/JUNO_S2_12_E)**2 + ((s23-S2_23_T)/S2_23_E)**2 + ((s13-S2_13_T)/S2_13_E)**2 + ((rn-JUNO_R_NU)/R_NU_E)**2
    k = int(np.argmin(chi2)); eb = int(good[k])
    J_p = float(np.imag(Ul[k,0,1]*Ul[k,1,2]*np.conj(Ul[k,0,2])*np.conj(Ul[k,1,1])))
    sin_dcp = float(np.clip(J_p / max(np.sqrt(s12[k]*(1-s12[k])*s23[k]*(1-s23[k])*s13[k])*c13[k], 1e-12), -1, 1))

    print(
        f"  Z_{N:<2d} ({360/N:4.1f}°) | Q_mats={N*N:3d} RMS={rms_q:.4f} ({10**rms_q:.2f}x) |J|={J[ub,db]:.2e} "
        f"| good_Ye={len(good):5d} | chi2_nu={chi2[k]:6.2f} sin(dCP)={sin_dcp:+.3f} "
        f"| s12={s12[k]:.3f}, s23={s23[k]:.3f}, s13={s13[k]:.4f}"
    )
    print(f"       C_u={cu_ang}  C_d={cd_ang}  |  Ye: m_mu/m_tau={mmu[eb]:.4f}, m_e/m_mu={me[eb]:.5f}, Q={qe[eb]:.4f}")


def main():
    rng = np.random.default_rng(5900)
    mk = lambda ex: np.array([LAM_DSW**p for p in ex], dtype=np.float64)
    W_u, W_d, W_e = np.outer(mk(qL), mk(uR)), np.outer(mk(qL), mk(dR)), np.outer(mk(LL), mk(eR))
    y1, y2, y3 = a4_forms(complex(-0.5, 1.11581))
    v1p, v1pp = np.array([y2, y1, y3]), np.array([y3, y2, y1])
    M_nu = np.outer(v1p, v1p) + 5.5283 * np.exp(1j * 5.0 * np.pi / 4.0) * np.outer(v1pp, v1pp)

    print("=" * 102)
    print("STEP 59: Z_6 vs Z_8 vs Z_9 (3x3!) vs Z_12 HEAD-TO-HEAD (FULL 2-LOOP SM + v3.1 M_nu)")
    print("=" * 102)
    for N in (6, 8, 9, 12):
        test_zn(N, W_u, W_d, W_e, M_nu, rng)


if __name__ == "__main__":
    main()
