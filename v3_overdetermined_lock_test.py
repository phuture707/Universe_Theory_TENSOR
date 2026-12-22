"""
Step 43 (v3.0 Overdetermined Lock Test): Can we drop Variant B's
5-param chi^2 = 0.0000 down to ONLY 3 (or 2!) real parameters by locking
exact symmetry values + 14C's DSW scale?

Locks tested (ALL ZERO random noise, m_1 === 0, sum === 58.70 meV [100% DESI!]):
  - L1 (3 params: Im(tau), r, phi):
      Re(tau) = -1/2          [exact SL(2, Z) boundary]
      th23_e  = -2 * lam_DSW  [= -0.3408 rad, straight from 14C Tr(q)=55!]
  - L2 (2 params: Im(tau), r):
      Re(tau) = -1/2          [exact SL(2, Z) boundary]
      th23_e  = -2 * lam_DSW  [= -0.3408 rad]
      phi     = 5 pi / 4      [= 225.0 deg, exact discrete phase!]
  - L3 (3 params: Im(tau), r, th23_e):
      Re(tau) = -1/2
      phi     = 5 pi / 4
"""

import numpy as np
from scipy.optimize import minimize
from v3_exact_rank2_a4_modular import rank2_a4_M
from v3_rank2_14c_bridge import P_23, rot_23, print_result
from modular_a4_seesaw_exact import obs_from_M, chi2_obs

LAM_DSW = float(np.sqrt(55.0 / (192.0 * np.pi**2)))  # 0.17037


def main():
    print("=" * 92)
    print("STEP 43 (v3.0): OVERDETERMINED LOCK TEST (2-3 REAL PARAMS -> 4 ULTRA-PRECISE OBS!)")
    print("=" * 92)
    print(f"14C exact DSW anchor: lam_DSW = {LAM_DSW:.5f}  |  -2*lam_DSW = {-2*LAM_DSW:.5f} rad ({np.degrees(-2*LAM_DSW):.2f}°)")

    # --- L1: Re(tau) = -1/2, th23_e = -2*lam_DSW  (3 real params: Im(tau), r, phi) ---
    def loss_l1(p):
        it, r, phi = p
        if it < 0.87 or it > 2.4 or r < 0.1 or r > 20.0:
            return 1e9
        M = P_23 @ rank2_a4_M(complex(-0.5, it), ("1p", "1pp"), r, phi) @ P_23
        Ue = rot_23(-2.0 * LAM_DSW, 0.0)
        return chi2_obs(obs_from_M(Ue.T @ M @ Ue, "NO"), "NO")

    opt_l1 = minimize(loss_l1, [1.116, 5.53, np.radians(223.0)], method="Nelder-Mead",
                      options={"maxiter": 6000, "xatol": 1e-8})
    it, r, phi = opt_l1.x
    M1 = P_23 @ rank2_a4_M(complex(-0.5, it), ("1p", "1pp"), r, phi) @ P_23
    Ue1 = rot_23(-2.0 * LAM_DSW, 0.0)
    print_result(
        "L1. LOCKED Re(tau)=-1/2, th23_e=-2*lam_DSW  (3 real params -> 4 obs!):",
        obs_from_M(Ue1.T @ M1 @ Ue1, "NO"), opt_l1.fun,
        f"tau*=-0.50000+{it:.5f}i | r*={r:.4f} | phi*={np.degrees(phi)%360:.2f}° | th23_e={-2*LAM_DSW:.5f} rad",
    )

    # --- L2: Re(tau) = -1/2, th23_e = -2*lam_DSW, phi = 225 deg  (ONLY 2 REAL PARAMS -> 4 obs!) ---
    def loss_l2(p):
        it, r = p
        if it < 0.87 or it > 2.4 or r < 0.1 or r > 20.0:
            return 1e9
        M = P_23 @ rank2_a4_M(complex(-0.5, it), ("1p", "1pp"), r, 5.0 * np.pi / 4.0) @ P_23
        Ue = rot_23(-2.0 * LAM_DSW, 0.0)
        return chi2_obs(obs_from_M(Ue.T @ M @ Ue, "NO"), "NO")

    opt_l2 = minimize(loss_l2, [1.116, 5.53], method="Nelder-Mead",
                      options={"maxiter": 6000, "xatol": 1e-8})
    it, r = opt_l2.x
    M2 = P_23 @ rank2_a4_M(complex(-0.5, it), ("1p", "1pp"), r, 5.0 * np.pi / 4.0) @ P_23
    Ue2 = rot_23(-2.0 * LAM_DSW, 0.0)
    print_result(
        "L2. LOCKED Re(tau)=-1/2, phi=225°, th23_e=-2*lam_DSW  (ONLY 2 PARAMS -> 4 obs!):",
        obs_from_M(Ue2.T @ M2 @ Ue2, "NO"), opt_l2.fun,
        f"tau*=-0.50000+{it:.5f}i | r*={r:.4f} | phi=225.00° (5pi/4) | th23_e={-2*LAM_DSW:.5f} rad",
    )

    # --- L3: Re(tau) = -1/2, phi = 225 deg  (3 real params: Im(tau), r, th23_e) ---
    def loss_l3(p):
        it, r, th = p
        if it < 0.87 or it > 2.4 or r < 0.1 or r > 20.0 or abs(th) > 0.6:
            return 1e9
        M = P_23 @ rank2_a4_M(complex(-0.5, it), ("1p", "1pp"), r, 5.0 * np.pi / 4.0) @ P_23
        Ue = rot_23(th, 0.0)
        return chi2_obs(obs_from_M(Ue.T @ M @ Ue, "NO"), "NO")

    opt_l3 = minimize(loss_l3, [1.116, 5.53, -0.34], method="Nelder-Mead",
                      options={"maxiter": 6000, "xatol": 1e-8})
    it, r, th = opt_l3.x
    M3 = P_23 @ rank2_a4_M(complex(-0.5, it), ("1p", "1pp"), r, 5.0 * np.pi / 4.0) @ P_23
    Ue3 = rot_23(th, 0.0)
    print_result(
        "L3. LOCKED Re(tau)=-1/2, phi=225°  (3 real params -> 4 obs!):",
        obs_from_M(Ue3.T @ M3 @ Ue3, "NO"), opt_l3.fun,
        f"tau*=-0.50000+{it:.5f}i | r*={r:.4f} | phi=225.00° | th23_e={th:.5f} rad ({np.degrees(th):.2f}°)",
    )


if __name__ == "__main__":
    main()
