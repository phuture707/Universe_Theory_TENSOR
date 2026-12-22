"""
Step 3: Arithmetic factor-of-3 (color / Georgi-Jarlskog) and CKM-mass
relation check using 1-loop SM RG evolution (NO neutrinos yet).

Tests classic GUT/arithmetic relations across scales from M_Z to 1e16 GeV:
  - Down-quark vs charged-lepton ratios: m_b/m_tau, m_s/m_mu, m_d/m_e
  - Georgi-Jarlskog benchmark: (m_b/m_tau, m_s/m_mu, m_d/m_e) ~ (1, 1/3, 3)
  - Determinant ratio: (m_d m_s m_b) / (m_e m_mu m_tau) ~ 1
  - Double ratio (twist): (m_d/m_s) / (m_e/m_mu) ~ 9
  - Gatto-Sartori-Tonin (GST): |V_us| vs sqrt(m_d/m_s)
  - Up-to-down/lepton comparison of the 3-generation hierarchy
"""

import numpy as np
from scipy.integrate import solve_ivp
from rg_evolve import (
    M_Z, V_EW, SQRT2, G1_MZ, G2_MZ, G3_MZ,
    M_U_MZ, M_D_MZ, M_E_MZ, TH12, TH23, TH13, DELTA_CKM,
    build_ckm, pack, unpack, sm_rge_1loop, extract_ckm,
)


def masses_sorted(Y: np.ndarray) -> np.ndarray:
    return np.sort(np.linalg.svd(Y, compute_uv=False)) * V_EW / SQRT2


def main():
    V0 = build_ckm(TH12, TH23, TH13, DELTA_CKM)
    Yu0 = np.diag(M_U_MZ * SQRT2 / V_EW).astype(np.complex128)
    Yd0 = V0 @ np.diag(M_D_MZ * SQRT2 / V_EW).astype(np.complex128)
    Ye0 = np.diag(M_E_MZ * SQRT2 / V_EW).astype(np.complex128)
    y0 = pack(G1_MZ, G2_MZ, G3_MZ, Yu0, Yd0, Ye0)

    scales = np.array([M_Z, 1e3, 1e6, 1e10, 1e14, 1e16])
    t_eval = np.log(scales / M_Z)
    sol = solve_ivp(sm_rge_1loop, (0.0, t_eval[-1]), y0, t_eval=t_eval, rtol=1e-10, atol=1e-12)

    print("=" * 84)
    print("STEP 3: COLOR FACTOR-OF-3 (GEORGI-JARLSKOG) & GST RELATIONS (NO NEUTRINOS)")
    print("=" * 84)
    print(f"{'Scale (GeV)':>11} | {'m_b/m_tau':>9} {'m_s/m_mu':>9} {'m_d/m_e':>8} | "
          f"{'det(Yd/Ye)':>10} {'(d/s)/(e/u)':>11}")
    print("-" * 84)
    print(f"{'GJ target':>11} | {'1.000':>9} {'0.333':>9} {'3.000':>8} | "
          f"{'1.000':>10} {'9.000':>11}")
    print("-" * 84)

    for i, mu in enumerate(scales):
        _, _, _, Yu, Yd, Ye = unpack(sol.y[:, i])
        md = masses_sorted(Yd)
        me = masses_sorted(Ye)
        rb = md[2] / me[2]
        rs = md[1] / me[1]
        rd = md[0] / me[0]
        det_r = rb * rs * rd
        twist = (md[0] / md[1]) / (me[0] / me[1])
        print(f"{mu:11.2e} | {rb:9.3f} {rs:9.3f} {rd:8.3f} | {det_r:10.3f} {twist:11.3f}")

    # Log-distance to Georgi-Jarlskog factors (1, 1/3, 3) at each scale
    print("\nCLOSENESS TO GEORGI-JARLSKOG (1, 1/3, 3) AT 1e16 GeV:")
    _, _, _, Yu, Yd, Ye = unpack(sol.y[:, -1])
    mu_u = masses_sorted(Yu)
    mu_d = masses_sorted(Yd)
    mu_e = masses_sorted(Ye)
    for label, ratio, target in [
        ("m_b / m_tau", mu_d[2] / mu_e[2], 1.0),
        ("m_s / m_mu ", mu_d[1] / mu_e[1], 1.0 / 3.0),
        ("m_d / m_e  ", mu_d[0] / mu_e[0], 3.0),
    ]:
        print(f"  {label}: {ratio:.4f}  vs  {target:.4f}  (factor {ratio/target:.3f}x)")

    print("\nRESCALED BY m_tau / m_b (pure relative shape comparison at 1e16 GeV):")
    norm = mu_e[2] / mu_d[2]
    print(f"  3rd gen: (m_b/m_tau) * norm = {(mu_d[2]/mu_e[2])*norm:.4f}  (target 1.000)")
    print(f"  2nd gen: (m_s/m_mu ) * norm = {(mu_d[1]/mu_e[1])*norm:.4f}  (target 0.333 = 1/3)")
    print(f"  1st gen: (m_d/m_e  ) * norm = {(mu_d[0]/mu_e[0])*norm:.4f}  (target 3.000 = 3)")

    # Gatto-Sartori-Tonin (GST) relation: |V_us| vs sqrt(m_d/m_s)
    print("\nGATTO-SARTORI-TONIN (GST) MIXING-FROM-MASS CHECK:")
    for label, idx in [("M_Z", 0), ("1e16 GeV", -1)]:
        _, _, _, Yu_i, Yd_i, _ = unpack(sol.y[:, idx])
        md_i = masses_sorted(Yd_i)
        mu_i = masses_sorted(Yu_i)
        V_i = extract_ckm(Yu_i, Yd_i)
        gst = np.sqrt(md_i[0] / md_i[1])
        gst_diff = abs(np.sqrt(md_i[0] / md_i[1]) - np.sqrt(mu_i[0] / mu_i[1]))
        print(f"  {label:<8}: |V_us| = {V_i[0,1]:.5f}  |  sqrt(m_d/m_s) = {gst:.5f}  "
              f"|  |sqrt(m_d/m_s)-sqrt(m_u/m_c)| = {gst_diff:.5f}")


if __name__ == "__main__":
    main()
