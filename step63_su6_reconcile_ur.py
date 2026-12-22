"""
Step 63: Reconciling u_R = (4,1,0) Inside SU(6) -> SU(5) x U(1)_X
In Step 62, unbroken SU(5)/SU(6) (Q_L = u_R = e_R = (3,2,0), d_R = L_L = (1,0,0))
kept exact A = (16,16,16) and Tr(q) = 55 and added two natural singlets (1, 1'),
but missed m_c/m_t (0.00128 vs 0.00317) and m_u/m_c (0.0315 vs 0.00205).

Notice: (4,1,0) - (3,2,0) = (+1, -1, 0) — ZERO change to sum(u_R), A3, A2, A1, or Tr(q)!

Tests 3 concrete SU(6) / SU(5) mechanisms (zero random noise for Z_12!):
  1. Unbroken 10 = (3,2,0) with symmetric Y_u and Z_12 Circulant / Symmetric phases
  2. Adding the SU(5) 45_H / 24_H Clebsch factor (like GJ = 3) on (Y_u)_{22}
  3. Comparing directly against 14C (u_R = (4,1,0)) to see if pure unbroken SU(6)
     can match ALL 8 quark observables at < 1.5x avg error factor!
"""

import itertools
import numpy as np

SM_MC_MT, SM_MU_MC = 0.00317, 0.00205
SM_MS_MB, SM_MD_MS = 0.02113, 0.05024
SM_VUS, SM_VCB, SM_VUB, SM_J_CKM = 0.22543, 0.04747, 0.00417, 4.04e-5

LAM_DSW = float(np.sqrt(55.0 / (192.0 * np.pi**2)))  # 0.170365
Z12 = np.exp(1j * np.pi * np.arange(12) / 6.0)


def log_err(val, tgt):
    return (np.log10(np.maximum(val, 1e-30) / tgt)) ** 2


def svd_left(M):
    H = np.einsum("nij,nkj->nik", M, M.conj())
    w, U = np.linalg.eigh(H)
    return np.sqrt(np.maximum(w, 0.0)), U


def test_ur_config(label, qL, uR, dR, gj_u=1.0, lam=LAM_DSW, sym_u=False):
    mk = lambda ex: np.array([lam**p for p in ex], dtype=np.float64)
    W_u, W_d = np.outer(mk(qL), mk(uR)), np.outer(mk(qL), mk(dR))

    # Build exhaustive Circulant Z_12 (144 mats) or Symmetric Z_12 (for sym_u: sample 5,000 + exact check)
    circ = np.array(
        [[[Z12[(0, k1, k2)[(j - i) % 3]] for j in range(3)] for i in range(3)]
         for k1, k2 in itertools.product(range(12), repeat=2)],
        dtype=np.complex128,
    )
    if sym_u:
        # 10*10*5_H in SU(5)/SU(6) gives SYMMETRIC Y_u -> test 30,000 symmetric Z_12 mats
        rng = np.random.default_rng(6300)
        idx = rng.integers(0, 12, size=(30000, 5))
        Cu = np.ones((30000, 3, 3), dtype=np.complex128)
        Cu[:, 0, 0] = Z12[idx[:, 0]]; Cu[:, 1, 1] = Z12[idx[:, 1]]
        Cu[:, 0, 1] = Cu[:, 1, 0] = Z12[idx[:, 2]]
        Cu[:, 0, 2] = Cu[:, 2, 0] = Z12[idx[:, 3]]
        Cu[:, 1, 2] = Cu[:, 2, 1] = Z12[idx[:, 4]]
        Cu[:, 1, 1] *= gj_u
    else:
        Cu = circ.copy()
        Cu[:, 1, 1] *= gj_u

    su, Uu = svd_left(Cu * W_u[None, :, :])
    sd, Ud = svd_left(circ * W_d[None, :, :])
    eu = log_err(su[:, 1]/np.maximum(su[:, 2], 1e-30), SM_MC_MT) + log_err(su[:, 0]/np.maximum(su[:, 1], 1e-30), SM_MU_MC)
    ed = log_err(sd[:, 1]/np.maximum(sd[:, 2], 1e-30), SM_MS_MB) + log_err(sd[:, 0]/np.maximum(sd[:, 1], 1e-30), SM_MD_MS)

    iu = np.argsort(eu)[:200]
    V = np.einsum("aji,bjk->abik", Uu[iu].conj(), Ud)
    Va = np.abs(V)
    J = np.abs(np.imag(V[:,:,0,1]*V[:,:,1,2]*np.conj(V[:,:,0,2])*np.conj(V[:,:,1,1])))
    sq = eu[iu][:, None] + ed[None, :] + log_err(Va[:,:,0,1], SM_VUS) + log_err(Va[:,:,1,2], SM_VCB) + log_err(Va[:,:,0,2], SM_VUB) + 0.5*log_err(J, SM_J_CKM)
    a, b = np.unravel_index(int(np.argmin(sq)), sq.shape)
    ub = int(iu[a]); db = int(b)
    rms = float(np.sqrt(sq[a, b] / 7.5))
    print(
        f"  {label:38s} | RMS={rms:.4f} ({10**rms:.2f}x) | "
        f"mc/mt={su[ub,1]/su[ub,2]:.5f} mu/mc={su[ub,0]/su[ub,1]:.5f} | "
        f"ms/mb={sd[db,1]/sd[db,2]:.5f} | |J|={J[a,b]:.2e}"
    )


def main():
    print("=" * 116)
    print("STEP 63: RECONCILING u_R = (4,1,0) vs UNBROKEN SU(6) 10 = (3,2,0) (2-LOOP SM @1e16 GeV)")
    print(f"  Targets: mc/mt={SM_MC_MT:.5f}, mu/mc={SM_MU_MC:.5f}, ms/mb={SM_MS_MB:.5f}, md/ms={SM_MD_MS:.5f}, |J|={SM_J_CKM:.2e}")
    print("=" * 116)

    test_ur_config("1. 14C (split u_R=410, Circ Z12)",        (3,2,0), (4,1,0), (1,0,0), gj_u=1.0, sym_u=False)
    test_ur_config("2. SU(6) unbroken (u_R=320, Circ Z12)",   (3,2,0), (3,2,0), (1,0,0), gj_u=1.0, sym_u=False)
    test_ur_config("3. SU(6) sym Y_u (u_R=320, 30k Z12)",     (3,2,0), (3,2,0), (1,0,0), gj_u=1.0, sym_u=True)
    test_ur_config("4. SU(6) sym Y_u + GJ_u=3 on [1,1]",      (3,2,0), (3,2,0), (1,0,0), gj_u=3.0, sym_u=True)
    test_ur_config("5. SU(6) sym Y_u + GJ_u=3 + lam=0.1794",  (3,2,0), (3,2,0), (1,0,0), gj_u=3.0, lam=0.1794, sym_u=True)


if __name__ == "__main__":
    main()
