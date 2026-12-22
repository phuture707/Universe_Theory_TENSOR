"""
Step 62: Investigating SU(6) -> SU(5) x U(1)_X in the Context of 14C
One anomaly-free SU(6) generation is:  15  +  6bar  +  6bar'
  Under SU(5) x U(1)_X:
    15    -> 10_(+2)  +  5_(-4)
    6bar  -> 5bar_(-1) +  1_(+5)
    6bar' -> 5bar'_(-1) + 1'_(+5)

Checks quantitatively:
  1. Unbroken SU(5)/SU(6) sibling of 14C (shifting u_R: (4,1,0) -> (3,2,0)):
     exact A3, A2, A1, Tr(q), lam_DSW, and full 15-observable Rank-2+TBM score!
  2. SU(6) cubic & mixed anomalies with U(1)_FN:
     A(SU(6)^3) = 0 check, plus how decoupling the extra vector-like (5 + 5bar')
     pair shifts Tr(q) and lam_DSW (remember Step 28 noted Tr(q)=55+6 -> 0.1794!).
  3. Compare SU(6)'s built-in U(1)_X ratio (|10/5bar| = 2:1) vs 14C's exact 5:1 ratio!
"""

import numpy as np

# Dec 2026 targets + full 2-loop SM @ 1e16 GeV
JUNO_S2_12, S2_23_T, S2_13_T, JUNO_R_NU = 0.3036, 0.5720, 0.0220, 7.388e-5 / 2.51e-3
T_SM = dict(
    mc_mt=0.00317, mu_mc=0.00205, ms_mb=0.02113, md_ms=0.05024,
    mmu_mtau=0.05882, me_mmu=0.00474, V_us=0.22543, V_cb=0.04747,
    V_ub=0.00417, J_ckm=4.04e-5, q_e=0.66793,
)
U_TBM = np.array([
    [ np.sqrt(2/3),  np.sqrt(1/3),  0.0],
    [-np.sqrt(1/6),  np.sqrt(1/3),  np.sqrt(1/2)],
    [ np.sqrt(1/6), -np.sqrt(1/3),  np.sqrt(1/2)],
], dtype=np.complex128)


def random_c(rng, n):
    return (rng.normal(size=(n, 3, 3)) + 1j * rng.normal(size=(n, 3, 3))) / np.sqrt(2.0)


def svd_left(M):
    H = np.einsum("nij,nkj->nik", M, M.conj())
    w, U = np.linalg.eigh(H)
    return np.sqrt(np.maximum(w, 0.0)), U


def eval_model(label, qL, uR, dR, LL, eR, lam_override=None, n=50000, seed=6200):
    rng = np.random.default_rng(seed)
    sQL, suR, sdR, sLL, seR = map(sum, (qL, uR, dR, LL, eR))
    A3 = 2 * sQL + suR + sdR
    A2 = 3 * sQL + sLL
    A1 = (sQL + 8 * suR + 2 * sdR + 3 * sLL + 6 * seR) / 5.0
    tr_q = 6 * sQL + 3 * suR + 3 * sdR + 2 * sLL + seR
    lam = float(np.sqrt(tr_q / (192.0 * np.pi**2))) if lam_override is None else lam_override

    mk = lambda ex: np.array([lam**p for p in ex], dtype=np.float64)
    Yu = random_c(rng, n) * np.outer(mk(qL), mk(uR))[None, :, :]
    Yd = random_c(rng, n) * np.outer(mk(qL), mk(dR))[None, :, :]
    Ce = random_c(rng, n); Ce[:, 1, 1] *= 3.0
    Ye = Ce * np.outer(mk(LL), mk(eR))[None, :, :]
    A = (rng.normal(size=(n, 3, 2)) + 1j * rng.normal(size=(n, 3, 2))) / np.sqrt(2.0)
    mD = A * mk(LL)[None, :, None]
    B = (rng.normal(size=(n, 2, 2)) + 1j * rng.normal(size=(n, 2, 2))) / np.sqrt(2.0)
    Mv = -np.einsum("nij,njk,nlk->nil", mD, np.linalg.inv(0.5*(B + np.transpose(B,(0,2,1)))), mD)

    su, Uu = svd_left(Yu); sd, Ud = svd_left(Yd); se, Ue = svd_left(Ye)
    Mv_e = np.einsum("nji,njk,nkl->nil", Ue, Mv, Ue)
    w_v, _ = np.linalg.eigh(np.einsum("nij,nkj->nik", Mv_e, Mv_e.conj()))
    Vc = np.einsum("nji,njk->nik", Uu.conj(), Ud); Va = np.abs(Vc)
    Jc = np.abs(np.imag(Vc[:,0,1]*Vc[:,1,2]*np.conj(Vc[:,0,2])*np.conj(Vc[:,1,1])))
    Up = np.abs(np.einsum("nji,jk->nik", Ue.conj(), U_TBM))
    s13 = np.clip(Up[:,0,2]**2, 0, 1); c13 = np.maximum(1-s13, 1e-300)
    s12 = np.clip(Up[:,0,1]**2/c13, 0, 1); s23 = np.clip(Up[:,1,2]**2/c13, 0, 1)
    r_nu = w_v[:,1] / np.maximum(w_v[:,2], 1e-300)
    sq = np.sqrt(np.maximum(se, 0)); q_e = np.sum(se, axis=1) / np.maximum(np.sum(sq, axis=1)**2, 1e-300)

    obs = {
        "mc_mt": (su[:,1]/su[:,2], T_SM["mc_mt"], True),
        "mu_mc": (su[:,0]/su[:,1], T_SM["mu_mc"], True),
        "ms_mb": (sd[:,1]/sd[:,2], T_SM["ms_mb"], True),
        "md_ms": (sd[:,0]/sd[:,1], T_SM["md_ms"], True),
        "mmu_mtau": (se[:,1]/se[:,2], T_SM["mmu_mtau"], True),
        "me_mmu": (se[:,0]/se[:,1], T_SM["me_mmu"], True),
        "V_us": (Va[:,0,1], T_SM["V_us"], True),
        "V_cb": (Va[:,1,2], T_SM["V_cb"], True),
        "V_ub": (Va[:,0,2], T_SM["V_ub"], True),
        "J_ckm": (Jc, T_SM["J_ckm"], True),
        "s2_12": (s12, JUNO_S2_12, False),
        "s2_23": (s23, S2_23_T, False),
        "s2_13": (s13, S2_13_T, False),
        "r_nu": (r_nu, JUNO_R_NU, True),
        "q_e": (q_e, T_SM["q_e"], False),
    }
    iqr = sum(np.percentile(a, 25) <= t <= np.percentile(a, 75) for a, t, _ in obs.values())
    c90 = sum(np.percentile(a, 5) <= t <= np.percentile(a, 95) for a, t, _ in obs.values())
    errs = [np.log10(max(float(np.median(a)), 1e-30)/t) if is_log else (float(np.median(a))-t)/max(t,0.05) for a,t,is_log in obs.values()]
    rms = float(np.sqrt(np.mean(np.square(errs))))
    print(f"  {label:30s} | A=({A3},{A2},{A1:.1f}) Tr={tr_q:2d} lam={lam:.4f} | IQR={iqr:2d}/15 90%={c90:2d}/15 RMS={rms:.3f} | mc/mt={np.median(obs['mc_mt'][0]):.5f} mu/mc={np.median(obs['mu_mc'][0]):.5f} |J|={np.median(Jc):.2e}")


def main():
    print("=" * 112)
    print("STEP 62: SU(6) -> SU(5) x U(1)_X EMBEDDING CHECK vs 14C")
    print("=" * 112)

    print("\n--- 1. EXACT SU(6) ANOMALY & REPRESENTATION CHECK ---")
    # Per generation: 15 + 6bar + 6bar'
    A_su6_cubic = 2 + (-1) + (-1)  # SU(6) cubic anomaly coefficients
    print(f"  One gen (15 + 6bar + 6bar'): SU(6)^3 anomaly = +2 - 1 - 1 = {A_su6_cubic} (EXACTLY anomaly-free!)")
    print("  Under SU(5) x U(1)_X: 15 = 10_(+2) + 5_(-4),  6bar = 5bar_(-1) + 1_(+5),  6bar' = 5bar'_(-1) + 1'_(+5)")
    tr_ux = 10*(+2) + 5*(-4) + 2*(5*(-1) + 1*(+5))
    tr_ux3 = 10*(+2)**3 + 5*(-4)**3 + 2*(5*(-1)**3 + 1*(+5)**3)
    print(f"  Tr(U(1)_X) = {tr_ux}  |  U(1)_X^3 = {tr_ux3}  (BOTH EXACT 0!)")
    print(f"  Note: each gen's 15 + 6bar + 6bar' has 5_(-4) + 5bar'_(-1) heavy pair + TWO singlets (1, 1') -> natural Rank-2!")

    print("\n--- 2. HEAD-TO-HEAD: 14C vs UNBROKEN SU(5)/SU(6) SIBLING (15 obs, Rank-2+TBM, n=50k) ---")
    eval_model("14C (split u_R=410)",           (3,2,0), (4,1,0), (1,0,0), (1,0,0), (3,2,0))
    eval_model("SU(5)/SU(6) (u_R=320, exact!)", (3,2,0), (3,2,0), (1,0,0), (1,0,0), (3,2,0))
    # What if SU(6)'s extra heavy (5 + 5bar') shifts Tr(q) up by +6 (+10)?
    lam_p6 = float(np.sqrt((55 + 6) / (192.0 * np.pi**2)))  # 0.1795
    eval_model("SU(5)/SU(6) + Tr+6 (0.1795)",   (3,2,0), (3,2,0), (1,0,0), (1,0,0), (3,2,0), lam_override=lam_p6)
    eval_model("14C + Tr+6 (0.1795)",           (3,2,0), (4,1,0), (1,0,0), (1,0,0), (3,2,0), lam_override=lam_p6)

    print("\n--- 3. SU(6) AS PURE FLAVOR U(1)_X? (No extra U(1)_FN!) ---")
    print("  In SU(6): |q(10) / q(5bar)| = 2 : 1  (vs 14C's exact 5 : 1!)")
    print("  With only 2:1 charges, all 3 generations share the SAME U(1)_X charge -> NO mass hierarchy!")
    print("  -> So SU(6) CAN host 14C's exact A3=A2=A1=16 + TWO right-handed singlets,")
    print("     AND unbroken SU(5)/SU(6) (u_R=320) stays IDENTICAL in A=(16,16,16) and Tr(q)=55!")


if __name__ == "__main__":
    main()
