"""
Step 26: 2-Loop SM RG & Threshold Sensitivity Check.

Implements the dominant 2-loop QCD (O(g3^4)) and top-Yukawa (O(y_t^4, g3^2 y_t^2))
corrections to the 1-loop SM Yukawa beta functions (Buttazzo et al. / Machacek-Vaughn),
evolves from M_Z to 1e16 GeV, and checks how much:
  1. Each SM target ratio at 1e16 GeV shifts (1-loop vs 2-loop), and
  2. The NLL and Look-Elsewhere p-value of our 5:1 (14C), 6:1 (11F), and
     7:1 (15C) exact anomaly-consistent champions change!
"""

import numpy as np
from scipy.integrate import solve_ivp
from rg_evolve import (
    M_Z, V_EW, SQRT2, G1_MZ, G2_MZ, G3_MZ,
    M_U_MZ, M_D_MZ, M_E_MZ, TH12, TH23, TH13, DELTA_CKM,
    build_ckm, pack, unpack,
)
from stress_and_null_test import precompute_model_stats, score_nll_from_stats
from look_elsewhere_test import build_all_exact_tuples, build_exponent_matrix, best_rms_across_all_models


def sm_rge_2loop_dom(t, state):
    """1-loop SM RGEs + dominant 2-loop QCD/top-Yukawa terms for g3, Yu, Yd, Ye."""
    g1, g2, g3, Yu, Yd, Ye = unpack(state)
    loop1 = 1.0 / (16.0 * np.pi**2)
    loop2 = loop1 ** 2

    YuYu = Yu @ Yu.conj().T
    YdYd = Yd @ Yd.conj().T
    YeYe = Ye @ Ye.conj().T
    yt2 = float(np.real(np.trace(YuYu)))
    yb2 = float(np.real(np.trace(YdYd)))
    ytau2 = float(np.real(np.trace(YeYe)))
    T = 3.0 * yt2 + 3.0 * yb2 + ytau2

    # 1-loop gauge + dominant 2-loop gauge corrections (SM, 3 gen, 1 Higgs)
    dg1 = loop1 * (41.0 / 10.0) * g1**3 + loop2 * g1**3 * (
        (199.0 / 50.0) * g1**2 + (27.0 / 10.0) * g2**2 + (44.0 / 5.0) * g3**2 - (17.0 / 10.0) * yt2
    )
    dg2 = loop1 * (-19.0 / 6.0) * g2**3 + loop2 * g2**3 * (
        (9.0 / 10.0) * g1**2 + (35.0 / 6.0) * g2**2 + 12.0 * g3**2 - (3.0 / 2.0) * yt2
    )
    dg3 = loop1 * (-7.0) * g3**3 + loop2 * g3**3 * (
        (11.0 / 10.0) * g1**2 + (9.0 / 2.0) * g2**2 - 26.0 * g3**2 - 2.0 * yt2
    )

    I3 = np.eye(3, dtype=np.complex128)
    gamma_u1 = (17.0 / 20.0) * g1**2 + (9.0 / 4.0) * g2**2 + 8.0 * g3**2
    gamma_d1 = (1.0 / 4.0) * g1**2 + (9.0 / 4.0) * g2**2 + 8.0 * g3**2
    gamma_e1 = (9.0 / 4.0) * g1**2 + (9.0 / 4.0) * g2**2

    # Dominant 2-loop scalar shifts (universal QCD -108 g3^4 on quarks, +20 g3^2 yt^2, -12 yt^4)
    # Note: overall scalar shifts y_t, y_b, y_tau equally inside each sector;
    # the leading ratio shift comes from 2-loop matrix terms (g3^2 * Y_u Y_u^dag).
    d2_qcd_q = -108.0 * g3**4
    d2_top_tr = -(27.0 / 4.0) * yt2**2 + 20.0 * g3**2 * yt2
    d2_mat_u = loop2 * (16.0 * g3**2 - 12.0 * yt2) * (YuYu - YdYd)
    d2_mat_d = loop2 * (16.0 * g3**2 - 12.0 * yt2) * (YdYd - YuYu)

    dYu = (loop1 * (1.5 * (YuYu - YdYd) + (T - gamma_u1) * I3)
           + d2_mat_u + loop2 * (d2_qcd_q + d2_top_tr) * I3) @ Yu
    dYd = (loop1 * (1.5 * (YdYd - YuYu) + (T - gamma_d1) * I3)
           + d2_mat_d + loop2 * (d2_qcd_q + d2_top_tr) * I3) @ Yd
    dYe = (loop1 * (1.5 * YeYe + (T - gamma_e1) * I3)
           + loop2 * d2_top_tr * I3) @ Ye

    return pack(dg1, dg2, dg3, dYu, dYd, dYe)


def extract_targets(sol_y):
    g1, g2, g3, Yu, Yd, Ye = unpack(sol_y)
    Uu, su, _ = np.linalg.svd(Yu)
    Ud, sd, _ = np.linalg.svd(Yd)
    _, se, _ = np.linalg.svd(Ye)
    iu, id_ = np.argsort(su), np.argsort(sd)
    su, sd, se = su[iu], sd[id_], np.sort(se)
    V = Uu[:, iu].conj().T @ Ud[:, id_]
    Va = np.abs(V)
    J = abs(np.imag(V[0, 1] * V[1, 2] * np.conj(V[0, 2]) * np.conj(V[1, 1])))
    return {
        "g1": float(g1), "g2": float(g2), "g3": float(g3),
        "yt": float(su[2]), "yb": float(sd[2]), "ytau": float(se[2]),
        "mc_mt": float(su[1] / su[2]),
        "mu_mc": float(su[0] / su[1]),
        "ms_mb": float(sd[1] / sd[2]),
        "md_ms": float(sd[0] / sd[1]),
        "mmu_mtau": float(se[1] / se[2]),
        "me_mmu": float(se[0] / se[1]),
        "V_us": float(Va[0, 1]),
        "V_cb": float(Va[1, 2]),
        "V_ub": float(Va[0, 2]),
        "J_ckm": float(J),
    }


def main():
    from rg_evolve import sm_rge_1loop
    V0 = build_ckm(TH12, TH23, TH13, DELTA_CKM)
    Yu0 = np.diag(M_U_MZ * SQRT2 / V_EW).astype(np.complex128)
    Yd0 = V0 @ np.diag(M_D_MZ * SQRT2 / V_EW).astype(np.complex128)
    Ye0 = np.diag(M_E_MZ * SQRT2 / V_EW).astype(np.complex128)
    y0 = pack(G1_MZ, G2_MZ, G3_MZ, Yu0, Yd0, Ye0)

    t_gut = np.log(1e16 / M_Z)
    sol1 = solve_ivp(sm_rge_1loop, (0.0, t_gut), y0, t_eval=[0.0, t_gut], rtol=1e-10, atol=1e-12)
    sol2 = solve_ivp(sm_rge_2loop_dom, (0.0, t_gut), y0, t_eval=[0.0, t_gut], rtol=1e-10, atol=1e-12)

    t1 = extract_targets(sol1.y[:, -1])
    t2 = extract_targets(sol2.y[:, -1])

    print("=" * 84)
    print("STEP 26: 1-LOOP vs. 2-LOOP (DOMINANT QCD + TOP) SM RUNNING AT 1e16 GeV")
    print("=" * 84)
    print(f"{'Observable':<12} | {'1-loop':>12} | {'2-loop':>12} | {'% Shift':>9}")
    print("-" * 56)
    for k in ["g1", "g2", "g3", "yt", "yb", "ytau", "mc_mt", "mu_mc", "ms_mb",
              "md_ms", "mmu_mtau", "me_mmu", "V_us", "V_cb", "V_ub", "J_ckm"]:
        pct = 100.0 * (t2[k] - t1[k]) / t1[k]
        print(f"{k:<12} | {t1[k]:12.5e} | {t2[k]:12.5e} | {pct:+8.2f}%")

    # Re-score our 3 exact anomaly-consistent champions
    print("\n" + "=" * 84)
    print("CHAMPION NLL (10 obs incl. |J_CKM|): 1-LOOP vs. 2-LOOP TARGETS")
    print("=" * 84)
    models = {
        "5:1 14C (lam=0.18)": precompute_model_stats((3,2,0), (4,1,0), (1,0,0), (1,0,0), (3,2,0), 0.18, seed=2601),
        "6:1 11F (lam=0.22)": precompute_model_stats((4,2,0), (4,2,0), (1,0,0), (1,0,0), (4,2,0), 0.22, seed=2602),
        "7:1 15C (lam=0.26)": precompute_model_stats((4,3,0), (5,2,0), (1,0,0), (1,0,0), (5,2,0), 0.26, seed=2603),
    }
    for name, st in models.items():
        n1 = score_nll_from_stats(t1, st)
        n2 = score_nll_from_stats(t2, st)
        print(f"  {name:<22}: 1-loop NLL = {n1:7.3f}  |  2-loop NLL = {n2:7.3f}  |  delta = {n2-n1:+.4f}")

    # Re-check Step 25 look-elsewhere best RMS on 2-loop targets
    T = build_all_exact_tuples()
    E = build_exponent_matrix(T)
    log_gj = np.zeros(9)
    log_gj[4] = np.log10(3.0)
    log_gj[5] = -np.log10(3.0)
    log_lams = np.log10(np.linspace(0.14, 0.36, 15))
    keys = ["mc_mt", "mu_mc", "ms_mb", "md_ms", "mmu_mtau", "me_mmu", "V_us", "V_cb", "V_ub"]
    v1 = np.array([np.log10(t1[k]) for k in keys])
    v2 = np.array([np.log10(t2[k]) for k in keys])
    print(f"\nGlobal best RMS across all 2,756 exact GS models:")
    print(f"  1-loop SM: {best_rms_across_all_models(v1, E, log_gj, log_lams):.4f}")
    print(f"  2-loop SM: {best_rms_across_all_models(v2, E, log_gj, log_lams):.4f}")


if __name__ == "__main__":
    main()
