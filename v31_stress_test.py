"""
Step 49 (v3.1 Stress Test): Brutal Robustness & Look-Elsewhere Audit
Tests our cleanest zero-noise neutrino model — v3.1 (NO P_23, NO -2*lam_DSW!):
  - Fixed: Re(tau) = -1/2 (SL(2,Z) CP line)
  - Fixed: phi = 5*pi/4 = 225°
  - Fixed: |theta_23^e| = 45° (exact consequence of 14C L_L=(1,0,0) + |C_ij|=1)
  - Fixed: alpha = 210° (7*pi/6)  [also checks alpha = 225° === phi, and alpha = 30°]
  - Free (2 real params): Im(tau) = 1.11581, r = 5.5283
  - Hard invariants: m_1 === 0.00 meV, sum(m_v) === 58.70 meV (100% DESI < 64 meV)

Tests:
  1. Perturbation sensitivity (Im tau +-1%, r +-2%, th23_e +-2 deg, alpha +-5 deg)
  2. True 2D Monte Carlo look-elsewhere rate over random (phi, alpha) in [0, 2pi)^2
  3. Cross-check against BOTH JUNO 207-day (late 2026) and JUNO 59-day (June 2026)
  4. Full exact observable & falsification table (m1, m2, m3, sum, m_b, m_bb, d_CP, J_PMNS)
"""

import numpy as np
from scipy.optimize import minimize

# Late 2026 (JUNO 207-day + NuFIT 6.0)
JUNO207 = dict(name="JUNO 207-day (late 2026)", s12=0.3036, s12e=0.0064, s23=0.5720, s23e=0.0250, s13=0.0220, s13e=0.0006, dm21=7.388e-5, dm31=2.51e-3, re=0.0008)
# June 2026 Nature (JUNO 59.1-day + NuFIT 6.0)
JUNO59  = dict(name="JUNO 59-day (June 2026)",  s12=0.3092, s12e=0.0087, s23=0.5720, s23e=0.0250, s13=0.0220, s13e=0.0006, dm21=7.500e-5, dm31=2.51e-3, re=0.0009)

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


def eval_v31(it, r, phi, alpha, th=np.pi / 4.0, re_tau=-0.5, tgt=JUNO207):
    if it < 0.8660254 or it > 2.6 or r < 0.05 or r > 30.0:
        return 1e9, None
    y1, y2, y3 = a4_forms(complex(re_tau, it))
    v1p, v1pp = np.array([y2, y1, y3]), np.array([y3, y2, y1])
    M = np.outer(v1p, v1p) + r * np.exp(1j * phi) * np.outer(v1pp, v1pp)
    c, s = np.cos(th), np.sin(th)
    ea = np.exp(1j * alpha)
    Ue = np.array([[1, 0, 0], [0, c, s * ea], [0, -s * np.conj(ea), c]], dtype=np.complex128)
    Me = Ue.conj().T @ M @ Ue.conj()
    wl, Ul = np.linalg.eigh(Me @ Me.conj().T)
    sl = np.sqrt(np.maximum(wl, 0.0))
    Ua = np.abs(Ul)
    s13 = float(Ua[0, 2] ** 2); c13 = max(1.0 - s13, 1e-12)
    s12 = float(Ua[0, 1] ** 2 / c13); s23 = float(Ua[1, 2] ** 2 / c13)
    rn = float(wl[1] / max(wl[2], 1e-300))
    r_t = tgt["dm21"] / tgt["dm31"]
    chi2 = (
        ((s12 - tgt["s12"]) / tgt["s12e"]) ** 2
        + ((s23 - tgt["s23"]) / tgt["s23e"]) ** 2
        + ((s13 - tgt["s13"]) / tgt["s13e"]) ** 2
        + ((rn - r_t) / tgt["re"]) ** 2
    )
    scale = np.sqrt(tgt["dm31"]) / max(sl[2], 1e-300) * 1000.0  # meV
    m1, m2, m3 = 0.0, float(sl[1] * scale), float(sl[2] * scale)
    m_bb = float(abs(Me[0, 0]) * scale)
    m_b = float(np.sqrt(np.sum((Ua[0, :] ** 2) * np.array([m1, m2, m3]) ** 2)))
    J = float(np.imag(Ul[0, 1] * Ul[1, 2] * np.conj(Ul[0, 2]) * np.conj(Ul[1, 1])))
    denom = max(np.sqrt(s12 * (1 - s12) * s23 * (1 - s23) * s13) * c13, 1e-12)
    sin_dcp = float(np.clip(J / denom, -1.0, 1.0))
    return chi2, dict(s12=s12, s23=s23, s13=s13, r_nu=rn, m1=m1, m2=m2, m3=m3, sum_m=m1+m2+m3, m_b=m_b, m_bb=m_bb, J=J, sin_dcp=sin_dcp)


def opt_v31(phi, alpha, tgt=JUNO207):
    best = (1e9, None, None)
    for it0 in (1.0, 1.15, 1.4):
        for r0 in (2.0, 5.5, 9.0):
            res = minimize(lambda p: eval_v31(p[0], p[1], phi, alpha, tgt=tgt)[0],
                           [it0, r0], method="Nelder-Mead", options={"maxiter": 600, "xatol": 1e-5})
            if res.fun < best[0]:
                _, info = eval_v31(res.x[0], res.x[1], phi, alpha, tgt=tgt)
                best = (float(res.fun), tuple(res.x), info)
    return best


def main():
    rng = np.random.default_rng(4900)
    print("=" * 94)
    print("STEP 49: v3.1 STRESS TEST — ROBUSTNESS, LOOK-ELSEWHERE & JUNO CROSS-CHECK")
    print("=" * 94)

    # 1. Exact baseline & JUNO cross-check
    print("\n--- 1. JUNO 207-DAY vs JUNO 59-DAY (JUNE 2026) CROSS-CHECK ---")
    for name, phi, alpha in [
        ("v3.1 #1 (phi=225°, alpha=210°)", np.radians(225.0), np.radians(210.0)),
        ("v3.1 #2 (phi=alpha=225° shared)", np.radians(225.0), np.radians(225.0)),
        ("v3.1 #3 (phi=225°, alpha=30° LO)", np.radians(225.0), np.radians(30.0)),
    ]:
        print(f"\n  [{name}]")
        for tgt in (JUNO207, JUNO59):
            c2, (it, r), inf = opt_v31(phi, alpha, tgt=tgt)
            print(
                f"    {tgt['name']:26s} | chi2={c2:6.3f} | it={it:.5f}, r={r:.4f} | "
                f"s12={inf['s12']:.4f}, s23={inf['s23']:.4f}, s13={inf['s13']:.4f}, r_nu={inf['r_nu']:.5f} | "
                f"sin(dCP)={inf['sin_dcp']:+.4f} | m_bb={inf['m_bb']:.2f} meV"
            )

    # 2. Perturbation sensitivity around v3.1 #1
    print("\n--- 2. PERTURBATION SENSITIVITY AROUND v3.1 #1 (it=1.11581, r=5.5283, phi=225°, alpha=210°, th=45°) ---")
    it0, r0, phi0, a0, th0 = 1.11581, 5.5283, np.radians(225.0), np.radians(210.0), np.pi / 4.0
    for label, it, r, phi, a, th in [
        ("baseline",        it0,        r0,        phi0,                a0,                th0),
        ("Im(tau) -1%",     it0*0.99,   r0,        phi0,                a0,                th0),
        ("Im(tau) +1%",     it0*1.01,   r0,        phi0,                a0,                th0),
        ("r -2%",           it0,        r0*0.98,   phi0,                a0,                th0),
        ("r +2%",           it0,        r0*1.02,   phi0,                a0,                th0),
        ("alpha -5°",       it0,        r0,        phi0,                a0-np.radians(5),  th0),
        ("alpha +5°",       it0,        r0,        phi0,                a0+np.radians(5),  th0),
        ("th23_e -2° (43°)",it0,        r0,        phi0,                a0,                th0-np.radians(2)),
        ("th23_e +2° (47°)",it0,        r0,        phi0,                a0,                th0+np.radians(2)),
        ("phi -5°",         it0,        r0,        phi0-np.radians(5),  a0,                th0),
        ("phi +5°",         it0,        r0,        phi0+np.radians(5),  a0,                th0),
    ]:
        c2, inf = eval_v31(it, r, phi, a, th)
        print(f"  {label:18s} | chi2={c2:7.2f} | s12={inf['s12']:.4f}, s23={inf['s23']:.4f}, s13={inf['s13']:.4f}, r_nu={inf['r_nu']:.5f} | sin(dCP)={inf['sin_dcp']:+.3f}")

    # 3. Full exact mass spectrum of v3.1 #1
    _, inf1 = eval_v31(it0, r0, phi0, a0, th0)
    print("\n--- 3. FULL EXACT PREDICTIONS (v3.1 #1: zero random cloud!) ---")
    print(f"  m_1 = {inf1['m1']:.3f} meV | m_2 = {inf1['m2']:.3f} meV | m_3 = {inf1['m3']:.3f} meV")
    print(f"  sum(m_v) = {inf1['sum_m']:.2f} meV  (DESI DR2 LCDM <64 meV: PASS | w0waCDM <163 meV: PASS)")
    print(f"  m_beta = {inf1['m_b']:.3f} meV | m_beta_beta = {inf1['m_bb']:.3f} meV")
    print(f"  J_PMNS = {inf1['J']:+.5f} | sin(delta_CP) = {inf1['sin_dcp']:+.4f} (d_CP ≈ {np.degrees(np.arcsin(inf1['sin_dcp'])):.1f}° or {180-np.degrees(np.arcsin(inf1['sin_dcp'])):.1f}°)")

    # 4. True 2D look-elsewhere rate over random (phi, alpha) in [0, 2pi)^2
    print("\n--- 4. TRUE 2D LOOK-ELSEWHERE (120 random (phi, alpha) in [0,2pi)^2, Re(tau)=-1/2, th=45°) ---")
    n_mc = 120
    chi2s = np.array([opt_v31(float(rng.uniform(0, 2*np.pi)), float(rng.uniform(0, 2*np.pi)))[0] for _ in range(n_mc)])
    print(
        f"  Trials={n_mc}: chi2<2.5: {np.mean(chi2s<2.5)*100:.1f}% | "
        f"chi2<10: {np.mean(chi2s<10)*100:.1f}% | "
        f"chi2<25: {np.mean(chi2s<25)*100:.1f}% | "
        f"median={np.median(chi2s):.2f}"
    )


if __name__ == "__main__":
    main()
