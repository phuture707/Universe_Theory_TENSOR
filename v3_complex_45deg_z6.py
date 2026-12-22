"""
Step 48 (v3.0 Breakthrough Check):
Complex 45° Rotation U_e^(23)(pi/4, alpha) With Discrete Phase alpha!

In Step 47, real rot_23(+45°) eliminated the ad-hoc P_23 swap matrix and hit:
  s12 = 0.3016 (-0.31s), s13 = 0.0220 (0.00s), r_nu = 0.02950 (+0.09s),
  sin(dCP) = -0.914, m_bb = 2.16 meV — ONLY missing s23 = 0.6862 (+4.6s).

In 14C with Z_6 coefficients, the 2-3 lepton rotation is NOT forced to be real!
Its amplitude is locked at |sin(theta)| = 1/sqrt(2) (45°), AND its relative phase
alpha is a discrete phase in Z_6 (or Z_8 / Z_12):
    U_e^(23)(pi/4, alpha) = [[1, 0, 0], [0, c, s*e^{i*alpha}], [0, -s*e^{-i*alpha}, c]]

Tests whether a discrete phase alpha in {k*pi/6} U {k*pi/4} drops chi2 from 20.99 -> ~0
WITH:
  - NO ad-hoc P_23 swap matrix!
  - NO ad-hoc -2*lam_DSW angle!
  - Re(tau) = -1/2 (exact SL(2,Z) CP boundary)!
  - phi = 5*pi/4 (exact discrete phase)!
  - m_1 === 0, sum(m_v) === 58.70 meV (100% DESI DR2 < 64 meV)!
"""

import numpy as np
from scipy.optimize import minimize

JUNO_S2_12, JUNO_S2_12_E = 0.3036, 0.0064
S2_23_T, S2_23_E = 0.5720, 0.0250
S2_13_T, S2_13_E = 0.0220, 0.0006
JUNO_DM2_21, DM2_31_NO = 7.388e-5, 2.51e-3
JUNO_R_NU, R_NU_E = JUNO_DM2_21 / DM2_31_NO, 0.0008

W = np.exp(2j * np.pi / 3.0)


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


def rank2_M_1p1pp(tau, r, phi):
    y1, y2, y3 = a4_forms(tau)
    v1p, v1pp = np.array([y2, y1, y3]), np.array([y3, y2, y1])
    return np.outer(v1p, v1p) + r * np.exp(1j * phi) * np.outer(v1pp, v1pp)


def rot23_complex(th, alpha):
    c, s = np.cos(th), np.sin(th)
    ea = np.exp(1j * alpha)
    return np.array([
        [1.0, 0.0, 0.0],
        [0.0, c, s * ea],
        [0.0, -s * np.conj(ea), c],
    ], dtype=np.complex128)


def eval_point(it, r, phi, alpha, th=np.pi / 4.0):
    if it < 0.8660254 or it > 2.6 or r < 0.05 or r > 30.0:
        return 1e9, None
    M = rank2_M_1p1pp(complex(-0.5, it), r, phi)
    Ue = rot23_complex(th, alpha)
    Me = Ue.conj().T @ M @ Ue.conj()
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


def opt_alpha(alpha, phi=5.0 * np.pi / 4.0):
    best = (1e9, None, None)
    for it0 in (1.0, 1.15, 1.4):
        for r0 in (2.0, 5.5, 9.0):
            res = minimize(lambda p: eval_point(p[0], p[1], phi, alpha)[0],
                           [it0, r0], method="Nelder-Mead", options={"maxiter": 800, "xatol": 1e-6})
            if res.fun < best[0]:
                _, info = eval_point(res.x[0], res.x[1], phi, alpha)
                best = (float(res.fun), tuple(res.x), info)
    return best


def main():
    print("=" * 94)
    print("STEP 48: COMPLEX 45° ROTATION U_e^(23)(pi/4, alpha) — NO P_23, NO -2*lam_DSW!")
    print("Fixed: Re(tau)=-1/2 (CP line), phi=5pi/4 (225°), |theta_23^e|=45° (14C L_L=(1,0,0)!)")
    print("=" * 94)

    # Scan discrete phases k*pi/6 (Z_6 / Z_12) and k*pi/4 (Z_8)
    fracs = sorted(set([k / 6.0 for k in range(12)] + [k / 4.0 for k in range(8)]))
    rows = []
    for f in fracs:
        alpha = f * np.pi
        chi2, (it, r), info = opt_alpha(alpha, phi=5.0 * np.pi / 4.0)
        rows.append((chi2, f * 180.0, it, r, info))
    rows.sort(key=lambda x: x[0])

    print(f"\n--- 1. TOP 10 DISCRETE PHASES alpha (from {len(fracs)} in Z_6/Z_8/Z_12) -> ONLY 2 FREE PARAMS! ---")
    for rank, (chi2, deg, it, r, info) in enumerate(rows[:10], 1):
        print(
            f"  #{rank:2d}  alpha={deg:5.1f}° | chi2={chi2:7.4f} | Im(tau)={it:.5f}, r={r:.4f} "
            f"| s12={info['s12']:.5f}, s23={info['s23']:.5f}, s13={info['s13']:.5f}, r_nu={info['r_nu']:.5f} "
            f"| m_bb={info['m_bb']:.2f} | sin(dCP)={info['sin_dcp']:+.4f}"
        )

    # Also test freeing alpha slightly around the best to check if an exact Z_6/Z_8 hits chi2~0
    print("\n--- 2. PURE Z_6 ONLY (alpha in {0°, 60°, 120°, 180°, 240°, 300°}) ---")
    for deg in (0, 60, 120, 180, 240, 300):
        chi2, (it, r), info = opt_alpha(np.radians(deg), phi=5.0 * np.pi / 4.0)
        print(
            f"  alpha={deg:3d}° | chi2={chi2:7.3f} | Im(tau)={it:.5f}, r={r:.4f} "
            f"| s12={info['s12']:.5f}, s23={info['s23']:.5f}, s13={info['s13']:.5f}, r_nu={info['r_nu']:.5f} "
            f"| m_bb={info['m_bb']:.2f} | sin(dCP)={info['sin_dcp']:+.4f}"
        )


if __name__ == "__main__":
    main()
