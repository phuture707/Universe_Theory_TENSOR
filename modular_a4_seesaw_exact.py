"""
Step 30: Exact Zero-Noise A4 Modular Flavor Symmetry — Type-I Seesaw & IO Check
         (Feruglio 2017, arXiv:1706.08749, ZERO random O(1) noise!).

Tests BOTH:
  1. Minimal weight-2 A4 Weinberg operator for INVERTED ORDERING (IO)
     (only 2 real params: Re(tau), Im(tau)).
  2. Minimal weight-2 A4 Type-I SEESAW (m_nu ~ - M_R^{-1}):
       M_R(tau, g) = [[ 2 Y1, -Y3, -Y2 ],
                      [ -Y3,  2 Y2, -Y1 ],
                      [ -Y2, -Y1,  2 Y3 ]]  +  g * [[1, 0, 0],
                                                    [0, 0, 1],
                                                    [0, 1, 0]]
     ONLY 4 real parameters (Re(tau), Im(tau), |g|, arg(g)), ZERO random noise!
     Tested against the 4 ultra-precise JUNO 207-day + NuFIT 6.0 measurements:
       sin^2 th12 = 0.3036 +/- 0.0064
       sin^2 th23 = 0.5720 +/- 0.0250
       sin^2 th13 = 0.0220 +/- 0.0006
       r_nu       = 0.02943 +/- 0.00080  (NO)  [or 0.02967 for IO]
"""

import numpy as np
from scipy.optimize import minimize
from modular_a4_exact import (
    a4_modular_forms,
    S2_12_T, S2_12_E, S2_23_T, S2_23_E, S2_13_T, S2_13_E,
    DM2_21_T, DM2_31_NO, R_NU_T, R_NU_E,
)

# Exact A4 singlet-contraction matrix
S_A4 = np.array([
    [1.0, 0.0, 0.0],
    [0.0, 0.0, 1.0],
    [0.0, 1.0, 0.0],
], dtype=np.complex128)


def obs_from_M(M: np.ndarray, ordering: str = "NO"):
    """Extract PMNS observables and exact masses from complex symmetric M."""
    H = M @ M.conj().T
    evals, U = np.linalg.eigh(H)  # ascending
    s = np.sqrt(np.maximum(evals, 0.0))
    s2 = s ** 2

    if ordering == "NO":
        # ascending: m1 <= m2 <= m3
        idx = [0, 1, 2]
        r_nu = (s2[1] - s2[0]) / max(s2[2] - s2[0], 1e-300)
        scale = np.sqrt(DM2_31_NO / max(s2[2] - s2[0], 1e-300))
    else:
        # IO: m3 < m1 < m2 => lightest is index 0 -> relabel (m1=1, m2=2, m3=0)
        idx = [1, 2, 0]
        r_nu = (s2[2] - s2[1]) / max(s2[2] - s2[0], 1e-300)
        scale = np.sqrt(2.49e-3 / max(s2[2] - s2[0], 1e-300))

    U_ord = U[:, idx]
    m_eV = s[idx] * scale
    Ua = np.abs(U_ord)
    s2_13 = float(Ua[0, 2] ** 2)
    c2_13 = max(1.0 - s2_13, 1e-300)
    s2_12 = float(Ua[0, 1] ** 2 / c2_13)
    s2_23 = float(Ua[1, 2] ** 2 / c2_13)

    J = np.imag(U_ord[0, 1] * U_ord[1, 2] * np.conj(U_ord[0, 2]) * np.conj(U_ord[1, 1]))
    s12, c12 = np.sqrt(s2_12), np.sqrt(max(1.0 - s2_12, 0.0))
    s23, c23 = np.sqrt(s2_23), np.sqrt(max(1.0 - s2_23, 0.0))
    s13, c13 = np.sqrt(s2_13), np.sqrt(c2_13)
    sin_d = float(np.clip(J / max(s12 * c12 * s23 * c23 * s13 * c13**2, 1e-300), -1.0, 1.0))

    return {
        "s2_12": s2_12, "s2_23": s2_23, "s2_13": s2_13,
        "r_nu": float(r_nu), "sin_d": sin_d,
        "m_eV": m_eV, "sum_meV": float(np.sum(m_eV) * 1000.0),
        "m_bb_meV": float(abs(M[0, 0]) * scale * 1000.0),
    }


def chi2_obs(o: dict, ordering: str = "NO") -> float:
    r_tgt = R_NU_T if ordering == "NO" else (DM2_21_T / 2.49e-3)
    return float(
        ((o["s2_12"] - S2_12_T) / S2_12_E) ** 2
        + ((o["s2_23"] - S2_23_T) / S2_23_E) ** 2
        + ((o["s2_13"] - S2_13_T) / S2_13_E) ** 2
        + ((o["r_nu"] - r_tgt) / R_NU_E) ** 2
    )


def build_M_triplet(tau: complex) -> np.ndarray:
    y1, y2, y3 = a4_modular_forms(tau)
    return np.array([
        [2.0 * y1, -y3,      -y2],
        [-y3,       2.0 * y2, -y1],
        [-y2,      -y1,       2.0 * y3],
    ], dtype=np.complex128)


def main():
    print("=" * 94)
    print("STEP 30: EXACT ZERO-NOISE A4 MODULAR SEESAW & INVERTED ORDERING TEST")
    print("=" * 94)

    # --- 1. Minimal Weinberg (g=0) Inverted Ordering ---
    def loss_io(p):
        rt, it = p
        if abs(rt) > 0.52 or it < 0.86 or it > 2.2:
            return 1e9
        return chi2_obs(obs_from_M(build_M_triplet(complex(rt, it)), "IO"), "IO")

    best_io = (1e18, None)
    for rt in np.linspace(-0.5, 0.5, 41):
        for it in np.linspace(0.87, 1.80, 35):
            if rt**2 + it**2 < 0.99:
                continue
            c = loss_io((rt, it))
            if c < best_io[0]:
                best_io = (c, (rt, it))
    opt_io = minimize(loss_io, best_io[1], method="Nelder-Mead")
    o_io = obs_from_M(build_M_triplet(complex(*opt_io.x)), "IO")
    print(f"\n1. Minimal A4 Weinberg (IO, 2 real params): tau*={opt_io.x[0]:+.4f}+{opt_io.x[1]:.4f}i | chi^2 = {opt_io.fun:.2f}")
    print(f"   s2_12={o_io['s2_12']:.4f}  s2_23={o_io['s2_23']:.4f}  s2_13={o_io['s2_13']:.4f}  r_nu={o_io['r_nu']:.5f}  sum={o_io['sum_meV']:.1f} meV")

    # --- 2. Minimal A4 Type-I Seesaw: M_nu = -(M_triplet(tau) + g S_A4)^{-1} ---
    for ordering in ["NO", "IO"]:
        def loss_ss(p):
            rt, it, gm, gp = p
            if abs(rt) > 0.52 or it < 0.86 or it > 2.2 or gm < 0.0 or gm > 6.0:
                return 1e9
            MR = build_M_triplet(complex(rt, it)) + (gm * np.exp(1j * gp)) * S_A4
            if abs(np.linalg.det(MR)) < 1e-10:
                return 1e9
            Mnu = -np.linalg.inv(MR)
            return chi2_obs(obs_from_M(Mnu, ordering), ordering)

        # Quick random multi-start + grid seeding inside fundamental domain
        rng = np.random.default_rng(3000 + (0 if ordering == "NO" else 1))
        best = (1e18, None)
        for _ in range(2500):
            rt = float(rng.uniform(-0.5, 0.5))
            it = float(rng.uniform(0.87, 1.85))
            if rt**2 + it**2 < 0.99:
                continue
            gm = float(rng.uniform(0.05, 4.0))
            gp = float(rng.uniform(-np.pi, np.pi))
            c = loss_ss((rt, it, gm, gp))
            if c < best[0]:
                best = (c, (rt, it, gm, gp))

        opt = minimize(loss_ss, best[1], method="Nelder-Mead", options={"maxiter": 4000, "xatol": 1e-6})
        rt, it, gm, gp = opt.x
        MR = build_M_triplet(complex(rt, it)) + (gm * np.exp(1j * gp)) * S_A4
        o = obs_from_M(-np.linalg.inv(MR), ordering)
        print(f"\n2. EXACT A4 Type-I SEESAW ({ordering}, 4 real params, ZERO random noise!):")
        print(f"   tau* = {rt:+.5f} + {it:.5f} i  |  g* = {gm:.4f} * exp({np.degrees(gp):+.1f}° i)")
        print(f"   TOTAL chi^2 = {opt.fun:.4f}  (down from 478,364!)")
        print("-" * 94)
        r_tgt = R_NU_T if ordering == "NO" else (DM2_21_T / 2.49e-3)
        print(f"   sin^2 th12 : {o['s2_12']:.5f}  vs  {S2_12_T:.4f} +/- {S2_12_E:.4f}  ({(o['s2_12']-S2_12_T)/S2_12_E:+.2f} sigma)")
        print(f"   sin^2 th23 : {o['s2_23']:.5f}  vs  {S2_23_T:.4f} +/- {S2_23_E:.4f}  ({(o['s2_23']-S2_23_T)/S2_23_E:+.2f} sigma)")
        print(f"   sin^2 th13 : {o['s2_13']:.5f}  vs  {S2_13_T:.4f} +/- {S2_13_E:.4f}  ({(o['s2_13']-S2_13_T)/S2_13_E:+.2f} sigma)")
        print(f"   dm2_21/31  : {o['r_nu']:.5f}  vs  {r_tgt:.5f} +/- {R_NU_E:.5f}  ({(o['r_nu']-r_tgt)/R_NU_E:+.2f} sigma)")
        print(f"   EXACT m1,m2,m3 = {o['m_eV'][0]*1000:.2f}, {o['m_eV'][1]*1000:.2f}, {o['m_eV'][2]*1000:.2f} meV")
        print(f"   EXACT sum(m_v) = {o['sum_meV']:.2f} meV  |  m_bb = {o['m_bb_meV']:.2f} meV  |  sin(d_CP) = {o['sin_d']:+.4f}")


if __name__ == "__main__":
    main()
