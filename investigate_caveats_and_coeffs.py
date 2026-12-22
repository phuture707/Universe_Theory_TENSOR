"""
Step 44: First-Principles Caveat Audit & Discrete Coefficient Investigation
Universe_Theory_TENSOR (v3.0 follow-up)

Honestly audits the 3 biggest caveats flagged after verify_all.py:
  A. DSW scale lambda_DSW: M_s (g_s cancels -> 0.1704) vs M_P (g_s=0.53 SM -> 0.0903,
     g_s=0.70 MSSM -> 0.120) — and where 14C actually peaks.
  B. v3.0 L2 post-hoc locks:
       - Unbiased scan over simple rational phases phi = k*pi/n (n=1,2,3,4,6,8,12)
       - Unbiased scan over simple first-principles theta23_e values
       - Actual 14C distribution of theta23_e (does L_L=(1,0,0) really predict -2*lam?)
       - True 2D Monte Carlo look-elsewhere rate for chi2 < 0.05 / 1.0 / 5.0
  C. O(1) Coefficients in quarks & charged leptons:
       - Compare Gaussian random C_ij vs discrete sets:
           {1}, {+1,-1}, {+1,-1,+i,-i}, {1,w,w^2}, {+-1,+-w,+-w^2}
       - Check the exact A4 modular forms (Y1, Y2, Y3) at L2's tau* = -0.5 + 1.11571i
"""

import numpy as np
from scipy.optimize import minimize

# --- Targets (Dec 2026) ---
JUNO_S2_12, JUNO_S2_12_E = 0.3036, 0.0064
S2_23_T, S2_23_E = 0.5720, 0.0250
S2_13_T, S2_13_E = 0.0220, 0.0006
JUNO_DM2_21, DM2_31_NO = 7.388e-5, 2.51e-3
JUNO_R_NU, R_NU_E = JUNO_DM2_21 / DM2_31_NO, 0.0008

# 2-loop SM @ 1e16 GeV targets (from verify_all.py)
SM_MC_MT, SM_MU_MC = 0.00319, 0.00205
SM_MS_MB, SM_MD_MS = 0.02109, 0.05023
SM_MMU_MTAU, SM_ME_MMU = 0.0588, 0.00474
SM_VUS, SM_VCB, SM_VUB = 0.22434, 0.04670, 0.00435
SM_J_CKM = 4.03e-5

qL, uR, dR, LL, eR = (3, 2, 0), (4, 1, 0), (1, 0, 0), (1, 0, 0), (3, 2, 0)
TR_Q = 6 * sum(qL) + 3 * sum(uR) + 3 * sum(dR) + 2 * sum(LL) + sum(eR)  # 55
LAM_DSW = float(np.sqrt(TR_Q / (192.0 * np.pi**2)))  # 0.170365

P_23 = np.array([[1, 0, 0], [0, 0, 1], [0, 1, 0]], dtype=np.complex128)
U_TBM = np.array([
    [ np.sqrt(2.0 / 3.0),  np.sqrt(1.0 / 3.0),  0.0],
    [-np.sqrt(1.0 / 6.0),  np.sqrt(1.0 / 3.0),  np.sqrt(1.0 / 2.0)],
    [ np.sqrt(1.0 / 6.0), -np.sqrt(1.0 / 3.0),  np.sqrt(1.0 / 2.0)],
], dtype=np.complex128)


def e2(z, nmax=80):
    q = np.exp(2j * np.pi * z)
    n = np.arange(1, nmax + 1, dtype=np.float64)
    qn = q ** n
    return 1.0 - 24.0 * np.sum(n * qn / (1.0 - qn))


def a4_forms(tau):
    w = np.exp(2j * np.pi / 3.0)
    e0, e1, e2_, e3 = e2(tau / 3), e2((tau + 1) / 3), e2((tau + 2) / 3), e2(3 * tau)
    y1 = -(e0 + e1 + e2_ - 27.0 * e3) / 24.0
    y2 = (e0 + (w**2) * e1 + w * e2_) / 12.0
    y3 = (e0 + w * e1 + (w**2) * e2_) / 12.0
    return np.array([y1, y2, y3], dtype=np.complex128)


def l2_chi2(it, r, phi, th23_e, re_tau=-0.5):
    if it < 0.8660254 or it > 3.0 or r < 0.05 or r > 50.0:
        return 1e9, None
    y1, y2, y3 = a4_forms(complex(re_tau, it))
    v1p, v1pp = np.array([y2, y1, y3]), np.array([y3, y2, y1])
    M = P_23 @ (np.outer(v1p, v1p) + r * np.exp(1j * phi) * np.outer(v1pp, v1pp)) @ P_23
    c, s = np.cos(th23_e), np.sin(th23_e)
    Ue = np.array([[1, 0, 0], [0, c, s], [0, -s, c]], dtype=np.complex128)
    Me = Ue.T @ M @ Ue
    wl, Ul = np.linalg.eigh(Me @ Me.conj().T)
    sl = np.sqrt(np.maximum(wl, 0.0))
    Ua = np.abs(Ul)
    s2_13 = float(Ua[0, 2] ** 2)
    c2_13 = max(1.0 - s2_13, 1e-12)
    s2_12 = float(Ua[0, 1] ** 2 / c2_13)
    s2_23 = float(Ua[1, 2] ** 2 / c2_13)
    rn = float(wl[1] / max(wl[2], 1e-300))
    chi2 = (
        ((s2_12 - JUNO_S2_12) / JUNO_S2_12_E) ** 2
        + ((s2_23 - S2_23_T) / S2_23_E) ** 2
        + ((s2_13 - S2_13_T) / S2_13_E) ** 2
        + ((rn - JUNO_R_NU) / R_NU_E) ** 2
    )
    m_bb = float(abs(Me[0, 0]) * (np.sqrt(DM2_31_NO) / max(sl[2], 1e-300)) * 1000.0)
    # Jarlskog / sin(delta_CP)
    J = float(np.imag(Ul[0, 1] * Ul[1, 2] * np.conj(Ul[0, 2]) * np.conj(Ul[1, 1])))
    denom = max(np.sqrt(s2_12 * (1 - s2_12) * s2_23 * (1 - s2_23) * s2_13) * c2_13, 1e-12)
    sin_dcp = float(np.clip(J / denom, -1.0, 1.0))
    return chi2, dict(s12=s2_12, s23=s2_23, s13=s2_13, r_nu=rn, m_bb=m_bb, sin_dcp=sin_dcp)


def opt_l2(phi, th23_e, re_tau=-0.5):
    best = (1e9, None, None)
    for it0 in (1.0, 1.15, 1.4, 1.8):
        for r0 in (0.5, 2.0, 5.5, 12.0):
            res = minimize(lambda p: l2_chi2(p[0], p[1], phi, th23_e, re_tau)[0],
                           [it0, r0], method="Nelder-Mead", options={"maxiter": 600, "xatol": 1e-5})
            if res.fun < best[0]:
                _, info = l2_chi2(res.x[0], res.x[1], phi, th23_e, re_tau)
                best = (float(res.fun), tuple(res.x), info)
    return best


def svd_left(M):
    H = np.einsum("nij,nkj->nik", M, M.conj())
    w, U = np.linalg.eigh(H)
    return np.sqrt(np.maximum(w, 0.0)), U


def eval_14c_coeffs(lam, coeff_mode, rng, n=25000):
    if coeff_mode == "gaussian":
        gen = lambda: (rng.normal(size=(n, 3, 3)) + 1j * rng.normal(size=(n, 3, 3))) / np.sqrt(2.0)
    elif coeff_mode == "ones":
        gen = lambda: np.ones((n, 3, 3), dtype=np.complex128)
    elif coeff_mode == "signs":
        vals = np.array([-1.0, 1.0], dtype=np.complex128)
        gen = lambda: rng.choice(vals, size=(n, 3, 3))
    elif coeff_mode == "Z4_pm1_pmi":
        vals = np.array([1.0, -1.0, 1j, -1j], dtype=np.complex128)
        gen = lambda: rng.choice(vals, size=(n, 3, 3))
    elif coeff_mode == "Z3_roots":
        w = np.exp(2j * np.pi / 3.0)
        vals = np.array([1.0, w, w**2], dtype=np.complex128)
        gen = lambda: rng.choice(vals, size=(n, 3, 3))
    elif coeff_mode == "Z6_eisenstein":
        w = np.exp(2j * np.pi / 3.0)
        vals = np.array([1.0, -1.0, w, -w, w**2, -w**2], dtype=np.complex128)
        gen = lambda: rng.choice(vals, size=(n, 3, 3))
    elif coeff_mode == "Z8_roots":
        vals = np.exp(1j * np.pi * np.arange(8) / 4.0)
        gen = lambda: rng.choice(vals, size=(n, 3, 3))
    else:
        raise ValueError(coeff_mode)

    mk = lambda ex: np.array([lam**p for p in ex], dtype=np.float64)
    Yu = gen() * np.outer(mk(qL), mk(uR))[None, :, :]
    Yd = gen() * np.outer(mk(qL), mk(dR))[None, :, :]
    Ce = gen(); Ce[:, 1, 1] *= 3.0
    Ye = Ce * np.outer(mk(LL), mk(eR))[None, :, :]

    su, Uu = svd_left(Yu); sd, Ud = svd_left(Yd); se, Ue = svd_left(Ye)
    Vc = np.einsum("nji,njk->nik", Uu.conj(), Ud); Va = np.abs(Vc)
    J_c = np.abs(np.imag(Vc[:, 0, 1] * Vc[:, 1, 2] * np.conj(Vc[:, 0, 2]) * np.conj(Vc[:, 1, 1])))
    Up = np.abs(np.einsum("nji,jk->nik", Ue.conj(), U_TBM))
    s13 = np.clip(Up[:, 0, 2]**2, 0, 1); c13 = np.maximum(1 - s13, 1e-300)
    s12 = np.clip(Up[:, 0, 1]**2 / c13, 0, 1); s23 = np.clip(Up[:, 1, 2]**2 / c13, 0, 1)

    tgts = {
        "mc_mt": (su[:, 1] / np.maximum(su[:, 2], 1e-300), SM_MC_MT, True),
        "mu_mc": (su[:, 0] / np.maximum(su[:, 1], 1e-300), SM_MU_MC, True),
        "ms_mb": (sd[:, 1] / np.maximum(sd[:, 2], 1e-300), SM_MS_MB, True),
        "md_ms": (sd[:, 0] / np.maximum(sd[:, 1], 1e-300), SM_MD_MS, True),
        "mmu_mtau": (se[:, 1] / np.maximum(se[:, 2], 1e-300), SM_MMU_MTAU, True),
        "me_mmu": (se[:, 0] / np.maximum(se[:, 1], 1e-300), SM_ME_MMU, True),
        "V_us": (Va[:, 0, 1], SM_VUS, True),
        "V_cb": (Va[:, 1, 2], SM_VCB, True),
        "V_ub": (Va[:, 0, 2], SM_VUB, True),
        "J_ckm": (J_c, SM_J_CKM, True),
        "s2_12": (s12, JUNO_S2_12, False),
        "s2_23": (s23, S2_23_T, False),
        "s2_13": (s13, S2_13_T, False),
    }
    iqr = sum(np.percentile(a, 25) <= t <= np.percentile(a, 75) for a, t, _ in tgts.values())
    c90 = sum(np.percentile(a, 5) <= t <= np.percentile(a, 95) for a, t, _ in tgts.values())
    rms_list = []
    for a, t, is_log in tgts.values():
        med = float(np.median(a))
        if is_log:
            rms_list.append(np.log10(max(med, 1e-30) / t))
        else:
            rms_list.append((med - t) / max(t, 0.05))
    rms = float(np.sqrt(np.mean(np.square(rms_list))))
    # Also return |U_e[1,2]| angle distribution
    th23_e_dist = np.arcsin(np.clip(np.abs(Ue[:, 1, 2]), 0.0, 1.0))
    return iqr, c90, rms, np.percentile(th23_e_dist, [5, 25, 50, 75, 95]), tgts


def main():
    rng = np.random.default_rng(20261222)

    print("=" * 94)
    print("STEP 44: FIRST-PRINCIPLES CAVEAT AUDIT & DISCRETE COEFFICIENT INVESTIGATION")
    print("=" * 94)

    # ------------------------------------------------------------------
    # PART A: DSW scale lambda_DSW (M_s vs M_P)
    # ------------------------------------------------------------------
    print("\n--- PART A: DSW Scale — Cutoff M_s (g_s cancels) vs M_P (g_s-dependent) ---")
    print("Formula: xi_FI / M_P^2 = g_s^2 * Tr(q) / (192*pi^2)")
    print("  • If cutoff = M_P:       lam = g_s * sqrt(55/(192*pi^2))")
    print("  • If cutoff = M_s=g_s*M_P: lam = sqrt(55/(192*pi^2)) = 0.17037  (g_s cancels!)")
    for label, lam in [
        ("SM M_P (g=0.53)", 0.53 * LAM_DSW),
        ("MSSM M_P (g=0.70)", 0.70 * LAM_DSW),
        ("M_s / g=1.0 (DSW)", LAM_DSW),
        ("lam = 0.200", 0.200),
        ("Cabibbo 0.224", 0.2243),
    ]:
        iqr, c90, rms, th_p, _ = eval_14c_coeffs(lam, "gaussian", rng, n=25000)
        print(f"  {label:20s} | lam={lam:.4f} | IQR={iqr:2d}/13 | 90%={c90:2d}/13 | RMS={rms:.3f} | |th23_e| med={th_p[2]:.3f} rad (IQR {th_p[1]:.2f}-{th_p[3]:.2f})")

    # ------------------------------------------------------------------
    # PART B: Unbiased Audit of v3.0 L2 Post-Hoc Locks
    # ------------------------------------------------------------------
    print("\n--- PART B1: Unbiased Scan of Discrete Phases phi = k*pi/n (at Re(tau)=-1/2, th23_e=-2*lam) ---")
    print("Note: Re(tau)=-1/2 IS a first-principles CP-invariant boundary of SL(2,Z) (tau -> -tau*).")
    results_phi = []
    seen = set()
    for n in (1, 2, 3, 4, 6, 8):
        for k in range(2 * n):
            from math import gcd
            g = gcd(k, 2 * n)
            key = (k // g, n // g) if g % 1 == 0 else (k, n)
            # canonical fraction of pi in [0, 2)
            frac = round(k / n, 8)
            if frac in seen:
                continue
            seen.add(frac)
            phi = k * np.pi / n
            chi2, (it, r), info = opt_l2(phi, -2.0 * LAM_DSW)
            results_phi.append((chi2, k, n, np.degrees(phi), it, r, info))
    results_phi.sort(key=lambda x: x[0])
    print(f"Tested {len(results_phi)} distinct rational phases k*pi/n (n<=8). Top 8:")
    for rank, (chi2, k, n, deg, it, r, info) in enumerate(results_phi[:8], 1):
        print(f"  #{rank:2d}  phi={k:2d}pi/{n:<2d} ({deg:6.1f}°) | chi2={chi2:7.3f} | Im(tau)={it:.4f}, r={r:.3f} | sin(dCP)={info['sin_dcp']:+.3f}")

    print("\n--- PART B2: Unbiased Scan of Simple First-Principles th23_e (at Re(tau)=-1/2, phi=5pi/4) ---")
    for label, th in [
        ("0 (pure A4)", 0.0),
        ("-lam_DSW", -LAM_DSW),
        ("+lam_DSW", +LAM_DSW),
        ("-2*lam_DSW", -2.0 * LAM_DSW),
        ("+2*lam_DSW", +2.0 * LAM_DSW),
        ("-pi/12", -np.pi / 12.0),
        ("-pi/8", -np.pi / 8.0),
        ("-V_us (Cabibbo)", -0.2243),
        ("-14C med (0.785)", -0.785),
    ]:
        chi2, (it, r), info = opt_l2(5.0 * np.pi / 4.0, th)
        print(f"  {label:18s} ({th:+.4f} rad) | chi2={chi2:9.3f} | Im(tau)={it:.4f}, r={r:.3f} | s12={info['s12']:.4f}, s23={info['s23']:.4f}, s13={info['s13']:.4f}")

    print("\n--- PART B3: True 2D Look-Elsewhere Test for L2 (random phi in [0,2pi), th23_e in [-0.6,0.6]) ---")
    n_mc = 120
    chi2s = []
    for _ in range(n_mc):
        phi_r = float(rng.uniform(0.0, 2.0 * np.pi))
        th_r = float(rng.uniform(-0.6, 0.6))
        c2, _, _ = opt_l2(phi_r, th_r)
        chi2s.append(c2)
    chi2s = np.array(chi2s)
    print(f"  Trials={n_mc}: chi2<0.05: {np.mean(chi2s<0.05)*100:.1f}% | chi2<1: {np.mean(chi2s<1)*100:.1f}% | chi2<5: {np.mean(chi2s<5)*100:.1f}% | median={np.median(chi2s):.2f}")

    # ------------------------------------------------------------------
    # PART C: Discrete / Algebraic O(1) Coefficients in 14C
    # ------------------------------------------------------------------
    print("\n--- PART C1: 14C Performance with Discrete/Root-of-Unity Coefficients (lam=0.1704) ---")
    for mode in ("gaussian", "ones", "signs", "Z4_pm1_pmi", "Z3_roots", "Z6_eisenstein", "Z8_roots"):
        iqr, c90, rms, _, _ = eval_14c_coeffs(LAM_DSW, mode, rng, n=25000)
        print(f"  {mode:15s} | IQR={iqr:2d}/13 | 90%={c90:2d}/13 | RMS={rms:.3f}")

    print("\n--- PART C2: Exact A4 Modular Forms Evaluated at L2's tau* = -0.5 + 1.11571i ---")
    tau_star = -0.5 + 1.11571j
    Y = a4_forms(tau_star)
    Y_abs = np.abs(Y)
    Y_ang = np.degrees(np.angle(Y))
    print(f"  Y1 = {Y[0]:.4f}  (|Y1|={Y_abs[0]:.4f}, arg={Y_ang[0]:+.1f}°)")
    print(f"  Y2 = {Y[1]:.4f}  (|Y2|={Y_abs[1]:.4f}, arg={Y_ang[1]:+.1f}°)")
    print(f"  Y3 = {Y[2]:.4f}  (|Y3|={Y_abs[2]:.4f}, arg={Y_ang[2]:+.1f}°)")
    print(f"  Magnitudes ratio: 1 : {Y_abs[1]/Y_abs[0]:.4f} : {Y_abs[2]/Y_abs[0]:.4f}")
    print(f"  Notice: |Y2/Y1| = {Y_abs[1]/Y_abs[0]:.4f}  vs  lam_DSW = {LAM_DSW:.4f}  (ratio = {(Y_abs[1]/Y_abs[0])/LAM_DSW:.2f}x)")
    print(f"  Notice: |Y3/Y1| = {Y_abs[2]/Y_abs[0]:.4f}  vs  lam_DSW^2 = {LAM_DSW**2:.4f}  (ratio = {(Y_abs[2]/Y_abs[0])/(LAM_DSW**2):.2f}x)")


if __name__ == "__main__":
    main()
