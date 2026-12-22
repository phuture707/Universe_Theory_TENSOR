"""
Step 47 (v3.0 Breakthrough Test — Breaking the 45° Lock!):
In Step 46, we diagnosed WHY every Z_6 C_e missed v3.0 L2:
  14C has L_L=(1,0,0), e_R=(3,2,0), so |Y_e[1,2]| = |Y_e[2,2]| = 1 * lam^0 = 1!
  That MATHEMATICALLY LOCKS |theta_23^e| == 45° (pi/4 = 0.7854 rad)!
  v3.0 L2 was optimized at th23_e = -19.5° (-2*lam_DSW), NOT +-45°!

Two clean, first-principles tests:
  1. Keep 14C's EXACT natural th23_e = +45° or -45° (from Z_6, NO extra ansatz!)
     and optimize exact zero-noise A_4 Rank-2 M_nu(tau, r, phi) across ALL 3 pairs
     (1,1p), (1,1pp), (1p,1pp) x {I, P_23}. Also check exact Re(tau)=-1/2 CP line!
  2. Feed Step 45's EXACT full 3x3 Z_6 C_e (already nails m_mu/m_tau, m_e/m_mu,
     and Koide!) directly into the winning A_4 Rank-2 M_nu!
  3. Test 1-step texture zero (C_e[1,2] = 0) in Z_6 U {0} bridged to v3.0 L2.
"""

import numpy as np
from scipy.optimize import minimize

# Dec 2026 targets (JUNO 207-day + NuFIT 6.0)
JUNO_S2_12, JUNO_S2_12_E = 0.3036, 0.0064
S2_23_T, S2_23_E = 0.5720, 0.0250
S2_13_T, S2_13_E = 0.0220, 0.0006
JUNO_DM2_21, DM2_31_NO = 7.388e-5, 2.51e-3
JUNO_R_NU, R_NU_E = JUNO_DM2_21 / DM2_31_NO, 0.0008

SM_MMU_MTAU, SM_ME_MMU, SM_KOIDE = 0.0588, 0.00474, 0.66793
qL, uR, dR, LL, eR = (3, 2, 0), (4, 1, 0), (1, 0, 0), (1, 0, 0), (3, 2, 0)
LAM_DSW = float(np.sqrt(55.0 / (192.0 * np.pi**2)))  # 0.170365
W = np.exp(2j * np.pi / 3.0)
Z6 = np.array([1.0, -1.0, W, -W, W**2, -W**2], dtype=np.complex128)
P_23 = np.array([[1, 0, 0], [0, 0, 1], [0, 1, 0]], dtype=np.complex128)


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


def rank2_M(tau, pair, r, phi, swap=False):
    y1, y2, y3 = a4_forms(tau)
    vecs = {
        "1":   np.array([y1, y3, y2], dtype=np.complex128),
        "1p":  np.array([y2, y1, y3], dtype=np.complex128),
        "1pp": np.array([y3, y2, y1], dtype=np.complex128),
    }
    va, vb = vecs[pair[0]], vecs[pair[1]]
    M = np.outer(va, va) + r * np.exp(1j * phi) * np.outer(vb, vb)
    return (P_23 @ M @ P_23) if swap else M


def obs_from_Me(Me):
    wl, Ul = np.linalg.eigh(Me @ Me.conj().T)
    sl = np.sqrt(np.maximum(wl, 0.0))
    Ua = np.abs(Ul)
    s13 = float(Ua[0, 2] ** 2); c13 = max(1.0 - s13, 1e-12)
    s12 = float(Ua[0, 1] ** 2 / c13); s23 = float(Ua[1, 2] ** 2 / c13)
    rn = float(wl[1] / max(wl[2], 1e-300))
    chi2 = (
        ((s12 - JUNO_S2_12) / JUNO_S2_12_E) ** 2
        + ((s23 - S2_23_T) / S2_23_E) ** 2
        + ((s13 - S2_13_T) / S2_13_E) ** 2
        + ((rn - JUNO_R_NU) / R_NU_E) ** 2
    )
    m_bb = float(abs(Me[0, 0]) * (np.sqrt(DM2_31_NO) / max(sl[2], 1e-300)) * 1000.0)
    J = float(np.imag(Ul[0, 1] * Ul[1, 2] * np.conj(Ul[0, 2]) * np.conj(Ul[1, 1])))
    denom = max(np.sqrt(s12 * (1 - s12) * s23 * (1 - s23) * s13) * c13, 1e-12)
    sin_dcp = float(np.clip(J / denom, -1.0, 1.0))
    return chi2, dict(s12=s12, s23=s23, s13=s13, r_nu=rn, m_bb=m_bb, sin_dcp=sin_dcp)


def fit_with_Ue(Ue, pair, swap, re_fixed=None):
    # Optimize (re, im, r, phi) or (im, r, phi) if re_fixed is not None
    best = (1e9, None, None)
    r_inits = (0.5, 2.0, 5.5, 10.0)
    it_inits = (1.0, 1.2, 1.6)
    phi_inits = (0.0, np.pi / 2, np.pi, 3 * np.pi / 2)
    if re_fixed is not None:
        def loss(p):
            it, r, phi = p
            if it < 0.8660254 or it > 2.6 or r < 0.05 or r > 30.0:
                return 1e9
            M = rank2_M(complex(re_fixed, it), pair, r, phi, swap)
            return obs_from_Me(Ue.conj().T @ M @ Ue.conj())[0]
        # quick grid pre-screen
        cands = []
        for it in (0.95, 1.15, 1.45, 1.85):
            for r in (0.5, 2.0, 5.5, 12.0):
                for phi in np.linspace(0, 2 * np.pi, 8, endpoint=False):
                    cands.append((loss((it, r, phi)), (it, r, phi)))
        cands.sort(key=lambda x: x[0])
        for _, p0 in cands[:4]:
            res = minimize(loss, p0, method="Nelder-Mead", options={"maxiter": 1500, "xatol": 1e-6})
            if res.fun < best[0]:
                it, r, phi = res.x
                M = rank2_M(complex(re_fixed, it), pair, r, phi, swap)
                best = (float(res.fun), (re_fixed, it, r, phi), obs_from_Me(Ue.conj().T @ M @ Ue.conj())[1])
    else:
        def loss(p):
            rt, it, r, phi = p
            if abs(rt) > 0.5 or it < 0.8660254 or it > 2.6 or r < 0.05 or r > 30.0:
                return 1e9
            M = rank2_M(complex(rt, it), pair, r, phi, swap)
            return obs_from_Me(Ue.conj().T @ M @ Ue.conj())[0]
        cands = []
        for rt in (-0.5, -0.25, 0.0, 0.25, 0.5):
            for it in (1.0, 1.3, 1.7):
                for r in (0.5, 3.0, 6.0):
                    for phi in (0.0, np.pi / 2, np.pi, 3 * np.pi / 2):
                        cands.append((loss((rt, it, r, phi)), (rt, it, r, phi)))
        cands.sort(key=lambda x: x[0])
        for _, p0 in cands[:4]:
            res = minimize(loss, p0, method="Nelder-Mead", options={"maxiter": 2000, "xatol": 1e-6})
            if res.fun < best[0]:
                rt, it, r, phi = res.x
                M = rank2_M(complex(rt, it), pair, r, phi, swap)
                best = (float(res.fun), (rt, it, r, phi), obs_from_Me(Ue.conj().T @ M @ Ue.conj())[1])
    return best


def main():
    print("=" * 94)
    print("STEP 47: BREAKING THE 45° LOCK — NATURAL 14C U_e (|th23_e|=45°) + EXACT A4 RANK-2")
    print("=" * 94)

    # 1. Pure +-45° rotation (the EXACT geometric consequence of 14C L_L=(1,0,0) + Z_6!)
    print("\n--- 1. EXACT +-45° (14C L_L=(1,0,0) + Z_6) ACROSS ALL A4 RANK-2 PAIRS (Re(tau)=-1/2 CP line!) ---")
    c45, s45 = np.cos(np.pi / 4.0), np.sin(np.pi / 4.0)
    for label, th in [("+45°", +np.pi / 4.0), ("-45°", -np.pi / 4.0)]:
        c, s = np.cos(th), np.sin(th)
        Ue = np.array([[1, 0, 0], [0, c, s], [0, -s, c]], dtype=np.complex128)
        for pair in [("1", "1p"), ("1", "1pp"), ("1p", "1pp")]:
            for swap in (False, True):
                chi2, (rt, it, r, phi), info = fit_with_Ue(Ue, pair, swap, re_fixed=-0.5)
                if chi2 < 50.0:
                    print(f"  {label} | {str(pair):12s} | swap={str(swap):5s} | chi2={chi2:6.3f} | tau=-0.5+{it:.4f}i | r={r:.3f}, phi={np.degrees(phi)%360:5.1f}° | s12={info['s12']:.4f}, s23={info['s23']:.4f}, s13={info['s13']:.4f}, r_nu={info['r_nu']:.5f}, m_bb={info['m_bb']:.2f}, sin(dCP)={info['sin_dcp']:+.3f}")

    # 2. Step 45's EXACT full 3x3 Z_6 C_e (already nails charged leptons + Koide!)
    print("\n--- 2. FULL 3x3 Z_6 C_e FROM STEP 45 (m_mu/m_tau=0.0581, m_e/m_mu=0.00501, Q=0.6687) ---")
    # C_e blind from Step 45: [[+1, -1, -w2], [-w, -w2, -1], [-w, -w2, +1]]
    Ce_45 = np.array([
        [1.0, -1.0, -W**2],
        [-W, -W**2, -1.0],
        [-W, -W**2, 1.0],
    ], dtype=np.complex128)
    Ce_45[1, 1] *= 3.0
    mk = lambda ex: np.array([LAM_DSW**p for p in ex], dtype=np.float64)
    Ye_45 = Ce_45 * np.outer(mk(LL), mk(eR))
    w_e, Ue_45 = np.linalg.eigh(Ye_45 @ Ye_45.conj().T)
    se_45 = np.sqrt(np.maximum(w_e, 0.0))
    print(f"  Verified Ye_45: m_mu/m_tau={se_45[1]/se_45[2]:.5f} | m_e/m_mu={se_45[0]/se_45[1]:.5f} | |th23_e|={np.degrees(np.arcsin(abs(Ue_45[1,2]))):.1f}°")

    print("  Scanning ALL A4 Rank-2 pairs on CP line Re(tau)=-1/2 with EXACT full 3x3 Ue_45:")
    best_all = (1e9, None)
    for pair in [("1", "1p"), ("1", "1pp"), ("1p", "1pp")]:
        for swap in (False, True):
            chi2, (rt, it, r, phi), info = fit_with_Ue(Ue_45, pair, swap, re_fixed=-0.5)
            print(f"    {str(pair):12s} | swap={str(swap):5s} | chi2={chi2:8.3f} | tau=-0.5+{it:.4f}i | r={r:.3f}, phi={np.degrees(phi)%360:5.1f}° | s12={info['s12']:.4f}, s23={info['s23']:.4f}, s13={info['s13']:.4f}, r={info['r_nu']:.5f}")
            if chi2 < best_all[0]:
                best_all = (chi2, (pair, swap, rt, it, r, phi, info))

    # Free Re(tau) check on the winner
    if best_all[1] is not None:
        pair, swap = best_all[1][0], best_all[1][1]
        chi2, (rt, it, r, phi), info = fit_with_Ue(Ue_45, pair, swap, re_fixed=None)
        print(f"  Best pair {pair} (swap={swap}) with free Re(tau): chi2={chi2:.4f} | tau={rt:+.4f}+{it:.4f}i | r={r:.3f}, phi={np.degrees(phi)%360:.1f}° | s12={info['s12']:.4f}, s23={info['s23']:.4f}, s13={info['s13']:.4f}, r={info['r_nu']:.5f}, m_bb={info['m_bb']:.2f}, sin(dCP)={info['sin_dcp']:+.3f}")

    # 3. Also test Step 45's EXACT C_e + C_e[1,2]=0 (1 texture zero!) fed into v3.0 L2
    print("\n--- 3. SINGLE TEXTURE ZERO C_e[1,2] = 0 IN Z_6 (breaks 45° lock!) + v3.0 L2 ---")
    tau_l2 = -0.5 + 1.11571j
    M_l2 = rank2_M(tau_l2, ("1p", "1pp"), 5.5307, 5.0 * np.pi / 4.0, swap=True)
    rng = np.random.default_rng(4700)
    idx_e = rng.integers(0, 6, size=(200000, 3, 3), dtype=np.int8)
    idx_e[:, 2, 2] = 0
    Ce0 = Z6[idx_e]
    Ce0[:, 1, 2] = 0.0  # SINGLE texture zero breaks the 45° lock!
    Ce0[:, 1, 1] *= 3.0
    We = np.outer(mk(LL), mk(eR))
    H = np.einsum("nij,nkj->nik", Ce0 * We[None, :, :], (Ce0 * We[None, :, :]).conj())
    we, Ue_z = np.linalg.eigh(H)
    se = np.sqrt(np.maximum(we, 0.0))
    mmu = se[:, 1] / np.maximum(se[:, 2], 1e-30)
    me = se[:, 0] / np.maximum(se[:, 1], 1e-30)
    sq = np.sqrt(np.maximum(se, 0.0))
    qe = np.sum(se, axis=1) / np.maximum(np.sum(sq, axis=1) ** 2, 1e-30)
    err_e = (np.log10(np.maximum(mmu, 1e-30) / SM_MMU_MTAU))**2 + (np.log10(np.maximum(me, 1e-30) / SM_ME_MMU))**2
    top = np.argsort(err_e)[:3000]
    Ue_t = Ue_z[top]
    Me = np.einsum("nji,jk,nkl->nil", Ue_t.conj(), M_l2, Ue_t.conj())
    wl, Ul = np.linalg.eigh(np.einsum("nij,nkj->nik", Me, Me.conj()))
    Ua = np.abs(Ul)
    s13 = np.clip(Ua[:, 0, 2]**2, 0, 1); c13 = np.maximum(1 - s13, 1e-12)
    s12 = np.clip(Ua[:, 0, 1]**2 / c13, 0, 1); s23 = np.clip(Ua[:, 1, 2]**2 / c13, 0, 1)
    rn = wl[:, 1] / np.maximum(wl[:, 2], 1e-300)
    chi2_z = ((s12 - JUNO_S2_12)/JUNO_S2_12_E)**2 + ((s23 - S2_23_T)/S2_23_E)**2 + ((s13 - S2_13_T)/S2_13_E)**2 + ((rn - JUNO_R_NU)/R_NU_E)**2
    joint = 200.0 * err_e[top] + chi2_z
    kb = int(np.argmin(joint)); eb = int(top[kb])
    sl = np.sqrt(np.maximum(wl[kb], 0.0))
    m_bb = float(abs(Me[kb, 0, 0]) * (np.sqrt(DM2_31_NO) / max(sl[2], 1e-300)) * 1000.0)
    print(f"  Best (C_e[1,2]=0 + Z_6) -> m_mu/m_tau={mmu[eb]:.5f}, m_e/m_mu={me[eb]:.5f}, Q_e={qe[eb]:.5f}")
    print(f"    |th23_e| = {np.degrees(np.arcsin(abs(Ue_z[eb,1,2]))):.2f}°  |  L2 neutrino chi2 = {chi2_z[kb]:.2f}")
    print(f"    s12={s12[kb]:.4f}, s23={s23[kb]:.4f}, s13={s13[kb]:.4f}, r={rn[kb]:.5f}, m_bb={m_bb:.2f} meV")


if __name__ == "__main__":
    main()
