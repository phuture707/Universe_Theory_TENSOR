"""
Step 5: Test the "gauge-charge strength -> tensor cost" hypothesis directly.

Fits simple 2-parameter curves (no tuning to neutrinos!) on ONLY the three
charged sectors (Up quarks, Down quarks, Charged leptons) at 1e16 GeV, using
exact Standard Model 1-loop gauge anomalous dimension strengths gamma_f:

  gamma_u  = (17/20) g1^2 + (9/4) g2^2 + 8 g3^2   (Up quarks,   Y_u)
  gamma_d  = ( 1/4 ) g1^2 + (9/4) g2^2 + 8 g3^2   (Down quarks, Y_d)
  gamma_e  = ( 9/4 ) g1^2 + (9/4) g2^2            (Charged lep, Y_e)

Then extrapolates out-of-sample to neutrinos using BOTH:
  - Dirac neutrino coupling Y_nu:   gamma_nu_D = (9/20) g1^2 + (9/4) g2^2
  - Weinberg operator kappa:        gamma_nu_W = 3 g2^2

And checks what lightest neutrino mass m_1 (NO) or m_3 (IO) matches the
predicted tensor cost ||Y||*/||Y||F and von Neumann entropy S_vN.
"""

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from rg_evolve import (
    M_Z, V_EW, SQRT2, G1_MZ, G2_MZ, G3_MZ,
    M_U_MZ, M_D_MZ, M_E_MZ, TH12, TH23, TH13, DELTA_CKM,
    build_ckm, pack, unpack, sm_rge_1loop,
)
from tensor_cost_probe import shape_metrics
from neutrino_probe import DM2_21, DM2_31_NO, DM2_32_IO


def gauge_strengths(g1: float, g2: float, g3: float) -> dict:
    """Exact 1-loop SM gauge anomalous-dimension factors gamma_f."""
    return {
        "Up":       (17.0 / 20.0) * g1**2 + (9.0 / 4.0) * g2**2 + 8.0 * g3**2,
        "Down":     (1.0 / 4.0) * g1**2   + (9.0 / 4.0) * g2**2 + 8.0 * g3**2,
        "Lepton":   (9.0 / 4.0) * g1**2   + (9.0 / 4.0) * g2**2,
        "Nu_Dirac": (9.0 / 20.0) * g1**2  + (9.0 / 4.0) * g2**2,
        "Nu_Wein":  3.0 * g2**2,
    }


def casimir_sums() -> dict:
    """Pure group-theory sum C_2(f_L) + C_2(f_R) with GUT-normalized C1 = (3/5)Y^2."""
    # Q_L: C3=4/3, C2=3/4, Y=1/6 -> C1=1/60
    # u_R: C3=4/3, C2=0,   Y=2/3 -> C1=4/15
    # d_R: C3=4/3, C2=0,   Y=-1/3 -> C1=1/15
    # L_L: C3=0,   C2=3/4, Y=-1/2 -> C1=3/20
    # e_R: C3=0,   C2=0,   Y=-1   -> C1=3/5
    # nu_R: 0
    C_QL = 4.0 / 3.0 + 3.0 / 4.0 + 1.0 / 60.0
    C_uR = 4.0 / 3.0 + 4.0 / 15.0
    C_dR = 4.0 / 3.0 + 1.0 / 15.0
    C_LL = 3.0 / 4.0 + 3.0 / 20.0
    C_eR = 3.0 / 5.0
    return {
        "Up":       C_QL + C_uR,
        "Down":     C_QL + C_dR,
        "Lepton":   C_LL + C_eR,
        "Nu_Dirac": C_LL + 0.0,
        "Nu_Wein":  2.0 * C_LL,
    }


def nu_metric_no(m1_eV: float, key: str) -> float:
    m = np.array([m1_eV, np.sqrt(m1_eV**2 + DM2_21), np.sqrt(m1_eV**2 + DM2_31_NO)])
    return shape_metrics(m)[key]


def nu_metric_io(m3_eV: float, key: str) -> float:
    m2 = np.sqrt(m3_eV**2 + abs(DM2_32_IO))
    m1 = np.sqrt(m2**2 - DM2_21)
    m = np.array([m1, m2, m3_eV])
    return shape_metrics(m)[key]


def fit_exp_cost(x: np.ndarray, y: np.ndarray):
    """Fit ln(y) = a + b * x; return (a, b, r2)."""
    logy = np.log(y)
    b, a = np.polyfit(x, logy, 1)
    pred = a + b * x
    ss_res = np.sum((logy - pred) ** 2)
    ss_tot = np.sum((logy - np.mean(logy)) ** 2)
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 1.0
    return a, b, r2


def invert_to_m_nu(target: float, key: str):
    """Try inverting target cost metric to lightest neutrino mass in NO and IO."""
    out = {}
    for label, fn in [("NO m1", nu_metric_no), ("IO m3", nu_metric_io)]:
        f0 = fn(0.0, key)
        fmax = fn(0.5, key)
        if min(f0, fmax) <= target <= max(f0, fmax):
            root = brentq(lambda m: fn(m, key) - target, 0.0, 0.5)
            if label.startswith("NO"):
                s = root + np.sqrt(root**2 + DM2_21) + np.sqrt(root**2 + DM2_31_NO)
            else:
                m2 = np.sqrt(root**2 + abs(DM2_32_IO))
                m1 = np.sqrt(m2**2 - DM2_21)
                s = m1 + m2 + root
            out[label] = (root, s)
        else:
            out[label] = None
    return out


def main():
    V0 = build_ckm(TH12, TH23, TH13, DELTA_CKM)
    Yu0 = np.diag(M_U_MZ * SQRT2 / V_EW).astype(np.complex128)
    Yd0 = V0 @ np.diag(M_D_MZ * SQRT2 / V_EW).astype(np.complex128)
    Ye0 = np.diag(M_E_MZ * SQRT2 / V_EW).astype(np.complex128)
    y0 = pack(G1_MZ, G2_MZ, G3_MZ, Yu0, Yd0, Ye0)

    t_gut = np.log(1e16 / M_Z)
    sol = solve_ivp(sm_rge_1loop, (0.0, t_gut), y0, t_eval=[0.0, t_gut], rtol=1e-10, atol=1e-12)
    g1, g2, g3, Yu, Yd, Ye = unpack(sol.y[:, -1])

    gam = gauge_strengths(g1, g2, g3)
    cas = casimir_sums()

    sectors = ["Up", "Down", "Lepton"]
    mats = {"Up": Yu, "Down": Yd, "Lepton": Ye}
    metrics = {s: shape_metrics(np.linalg.svd(mats[s], compute_uv=False)) for s in sectors}

    print("=" * 84)
    print("STEP 5: GAUGE-CHARGE STRENGTH vs. TENSOR COST AT 1e16 GeV")
    print("=" * 84)
    print(f"Gauge couplings @1e16 GeV: g1={g1:.4f}, g2={g2:.4f}, g3={g3:.4f}\n")

    print(f"{'Sector':<10} | {'gamma_f':>8} {'C2(L+R)':>8} | "
          f"{'||Y||*/||Y||F - 1':>17} {'S_vN':>8} {'Theta(°)':>9}")
    print("-" * 74)
    for s in sectors:
        m = metrics[s]
        print(f"{s:<10} | {gam[s]:8.4f} {cas[s]:8.4f} | "
              f"{m['nuc_frob']-1.0:17.5f} {m['s_vn_norm']:8.5f} {m['theta_deg']:9.3f}")
    print("-" * 74)
    for s in ["Nu_Dirac", "Nu_Wein"]:
        print(f"{s:<10} | {gam[s]:8.4f} {cas[s]:8.4f} | {'(predicted below)':>36}")

    # Test exponential fits on the 3 charged sectors only
    for x_name, x_dict in [("gamma_f (1-loop gauge strength)", gam), ("C2(f_L + f_R) (pure group theory)", cas)]:
        print("\n" + "=" * 84)
        print(f"OUT-OF-SAMPLE FIT USING x = {x_name}")
        print("=" * 84)
        x_ch = np.array([x_dict[s] for s in sectors])

        for label, key, shift in [
            ("||Y||*/||Y||F - 1", "nuc_frob", 1.0),
            ("S_vN (norm)",       "s_vn_norm", 0.0),
        ]:
            y_ch = np.array([metrics[s][key] - shift for s in sectors])
            a, b, r2 = fit_exp_cost(x_ch, y_ch)
            print(f"\nMetric: ln({label}) = {a:.4f} + ({b:.4f}) * x   [R^2 = {r2:.5f} on 3 points!]")
            print(f"  Check fit residuals:")
            for s in sectors:
                pred = np.exp(a + b * x_dict[s]) + shift
                actual = metrics[s][key]
                print(f"    {s:<8}: actual={actual:.5f}, fit={pred:.5f}")

            for nu_lbl in ["Nu_Dirac", "Nu_Wein"]:
                pred_nu = float(np.exp(a + b * x_dict[nu_lbl]) + shift)
                print(f"  --> Extrapolation to {nu_lbl:<8} (x={x_dict[nu_lbl]:.4f}): "
                      f"predicted {key} = {pred_nu:.5f}")
                inv = invert_to_m_nu(pred_nu, key)
                for ord_lbl, res in inv.items():
                    if res is None:
                        print(f"      {ord_lbl}: no solution in allowed range "
                              f"(NO m1=0 gives {nu_metric_no(0.0, key):.5f}, "
                              f"IO m3=0 gives {nu_metric_io(0.0, key):.5f})")
                    else:
                        m_light, m_sum = res
                        print(f"      {ord_lbl} = {m_light:.5f} eV  (sum m_nu = {m_sum:.4f} eV)")

    print("\n" + "=" * 84)
    print("SCIENTIFIC SANITY CHECK:")
    print("  With only 3 charged sectors and 2 fit parameters (a, b), a high R^2 is")
    print("  easy to get by chance! Treat these extrapolated m_1 values strictly as")
    print("  toy falsifiable hypotheses — NOT proven predictions.")
    print("=" * 84)


if __name__ == "__main__":
    main()
