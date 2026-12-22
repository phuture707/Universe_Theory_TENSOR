"""
Step 31: COMPLETE Weight-2 A4 Modular Type-I Seesaw (ZERO Random Noise!)

Extends Step 30 (chi^2 = 690.65) in the two exact textbook directions:
  1. Adding the A4 1' singlet contraction (g1 * S1 + g2 * S2) to M_R(tau):
       M_R = M_triplet(tau) + g1 * S1 + g2 * S2   (with g1, g2 complex)
     Still ZERO random O(1) noise!
  2. Testing Step 30's minimal 4-param seesaw (g2 = 0) + a SINGLE tiny
     charged-lepton rotation angle (theta_23^e or theta_12^e) to check
     if a clean ~1-5% charged-lepton/loop correction collapses chi^2 -> ~0!

All scored against the ULTRA-PRECISE December 2026 targets:
  JUNO 207-day + NuFIT 6.0 (NO):
    sin^2 th12 = 0.3036 +/- 0.0064
    sin^2 th23 = 0.5720 +/- 0.0250
    sin^2 th13 = 0.0220 +/- 0.0006
    r_nu       = 0.02943 +/- 0.00080
"""

import numpy as np
from scipy.optimize import minimize
from modular_a4_seesaw_exact import (
    build_M_triplet, obs_from_M, chi2_obs, S_A4,
    S2_12_T, S2_12_E, S2_23_T, S2_23_E, S2_13_T, S2_13_E, R_NU_T, R_NU_E,
)

# Exact A4 1' symmetric contraction matrix (the 2nd singlet basis matrix)
S_A4_P = np.array([
    [0.0, 0.0, 1.0],
    [0.0, 1.0, 0.0],
    [1.0, 0.0, 0.0],
], dtype=np.complex128)


def rot_23(theta: float, phi: float) -> np.ndarray:
    c, s = np.cos(theta), np.sin(theta)
    return np.array([
        [1.0, 0.0, 0.0],
        [0.0, c, s * np.exp(1j * phi)],
        [0.0, -s * np.exp(-1j * phi), c],
    ], dtype=np.complex128)


def print_fit(title: str, o: dict, chi2: float, extra: str = ""):
    print(f"\n{title}")
    if extra:
        print(f"  {extra}")
    print(f"  TOTAL chi^2 = {chi2:.6f}")
    print("-" * 92)
    print(f"  sin^2 th12 : {o['s2_12']:.5f}  vs  {S2_12_T:.4f} +/- {S2_12_E:.4f}  ({(o['s2_12']-S2_12_T)/S2_12_E:+.2f} sigma)")
    print(f"  sin^2 th23 : {o['s2_23']:.5f}  vs  {S2_23_T:.4f} +/- {S2_23_E:.4f}  ({(o['s2_23']-S2_23_T)/S2_23_E:+.2f} sigma)")
    print(f"  sin^2 th13 : {o['s2_13']:.5f}  vs  {S2_13_T:.4f} +/- {S2_13_E:.4f}  ({(o['s2_13']-S2_13_T)/S2_13_E:+.2f} sigma)")
    print(f"  dm2_21/31  : {o['r_nu']:.5f}  vs  {R_NU_T:.5f} +/- {R_NU_E:.5f}  ({(o['r_nu']-R_NU_T)/R_NU_E:+.2f} sigma)")
    print(f"  EXACT m1,m2,m3 = {o['m_eV'][0]*1000:.2f}, {o['m_eV'][1]*1000:.2f}, {o['m_eV'][2]*1000:.2f} meV")
    print(f"  EXACT sum(m_v) = {o['sum_meV']:.2f} meV  |  m_bb = {o['m_bb_meV']:.2f} meV  |  sin(d_CP) = {o['sin_d']:+.4f}")


def main():
    print("=" * 92)
    print("STEP 31: FULL ZERO-NOISE A4 MODULAR TYPE-I SEESAW (NO, JUNO 207-DAY + NuFIT 6.0)")
    print("=" * 92)

    rng = np.random.default_rng(3131)

    # --- 1. Complete M_R = M_triplet(tau) + g1 * S1 + g2 * S2 (NO random noise!) ---
    def loss_full(p):
        rt, it, g1m, g1p, g2m, g2p = p
        if abs(rt) > 0.52 or it < 0.86 or it > 2.2 or g1m < 0 or g2m < 0 or g1m > 6 or g2m > 6:
            return 1e9
        g1 = g1m * np.exp(1j * g1p)
        g2 = g2m * np.exp(1j * g2p)
        MR = build_M_triplet(complex(rt, it)) + g1 * S_A4 + g2 * S_A4_P
        if abs(np.linalg.det(MR)) < 1e-10:
            return 1e9
        Mnu = -np.linalg.inv(MR)
        return chi2_obs(obs_from_M(Mnu, "NO"), "NO")

    # Multi-start search
    starts = []
    for _ in range(4000):
        rt = float(rng.uniform(-0.5, 0.5))
        it = float(rng.uniform(0.87, 1.85))
        if rt**2 + it**2 < 0.99:
            continue
        p = (rt, it, float(rng.uniform(0.05, 3.0)), float(rng.uniform(-np.pi, np.pi)),
             float(rng.uniform(0.05, 3.0)), float(rng.uniform(-np.pi, np.pi)))
        starts.append((loss_full(p), p))
    starts.sort(key=lambda x: x[0])

    best_opt = None
    for _, p0 in starts[:8]:
        opt = minimize(loss_full, p0, method="Nelder-Mead", options={"maxiter": 6000, "xatol": 1e-7})
        if best_opt is None or opt.fun < best_opt.fun:
            best_opt = opt

    rt, it, g1m, g1p, g2m, g2p = best_opt.x
    MR = build_M_triplet(complex(rt, it)) + (g1m * np.exp(1j * g1p)) * S_A4 + (g2m * np.exp(1j * g2p)) * S_A4_P
    o_full = obs_from_M(-np.linalg.inv(MR), "NO")
    print_fit(
        "1. FULL ZERO-NOISE A4 SEESAW (M_triplet + g1*S1 + g2*S2, NO):",
        o_full, best_opt.fun,
        f"tau*={rt:+.5f}+{it:.5f}i | g1*={g1m:.4f}e^({np.degrees(g1p):+.1f}°i) | g2*={g2m:.4f}e^({np.degrees(g2p):+.1f}°i)",
    )

    # --- 2. Minimal 4-param seesaw (g2 = 0) + ONE single 2-3 charged-lepton rotation ---
    def loss_rot23(p):
        rt, it, gm, gp, th, ph = p
        if abs(rt) > 0.52 or it < 0.86 or it > 2.2 or gm < 0 or gm > 6 or abs(th) > 0.6:
            return 1e9
        MR = build_M_triplet(complex(rt, it)) + (gm * np.exp(1j * gp)) * S_A4
        if abs(np.linalg.det(MR)) < 1e-10:
            return 1e9
        Mnu = -np.linalg.inv(MR)
        Ue = rot_23(th, ph)
        Mnu_e = Ue.T @ Mnu @ Ue
        return chi2_obs(obs_from_M(Mnu_e, "NO"), "NO")

    p_seed = [0.08597, 0.86, 0.3247, np.radians(12.5), 0.25, 0.0]
    best_r = minimize(loss_rot23, p_seed, method="Nelder-Mead", options={"maxiter": 6000})
    for _ in range(15):
        trial = [
            float(rng.uniform(-0.4, 0.4)),
            float(rng.uniform(0.87, 1.5)),
            float(rng.uniform(0.1, 2.5)),
            float(rng.uniform(-np.pi, np.pi)),
            float(rng.uniform(-0.5, 0.5)),
            float(rng.uniform(-np.pi, np.pi)),
        ]
        o_t = minimize(loss_rot23, trial, method="Nelder-Mead", options={"maxiter": 5000})
        if o_t.fun < best_r.fun:
            best_r = o_t

    rt, it, gm, gp, th, ph = best_r.x
    MR = build_M_triplet(complex(rt, it)) + (gm * np.exp(1j * gp)) * S_A4
    Ue = rot_23(th, ph)
    o_r23 = obs_from_M(Ue.T @ (-np.linalg.inv(MR)) @ Ue, "NO")
    print_fit(
        "2. MINIMAL A4 SEESAW (g2=0) + 1 CHARGED-LEPTON 2-3 ANGLE:",
        o_r23, best_r.fun,
        f"tau*={rt:+.5f}+{it:.5f}i | g*={gm:.4f}e^({np.degrees(gp):+.1f}°i) | th23_e={np.degrees(th):.2f}°, phi={np.degrees(ph):.1f}°",
    )


if __name__ == "__main__":
    main()
