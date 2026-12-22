"""
Step 71: Blind ATG-Inspired 3-Legged Tensor Optimization (NO Prebaked 14C!)
Starts from continuous, unconstrained leg charges (q_i in [0, 6], q_3 = 0)
and a FREE expansion scale lam in [0.05, 0.45] — ZERO 14C charges baked in!

Tests whether minimizing an ATG-inspired cost functional:
    Cost = SM_Fit_Error
         + alpha_wire  * L1_Wiring_Cost(Tr(q))        [continuous Steiner cost]
         + alpha_anom  * |A3-A2| + |A2-A1|            [anomaly balance]
         + alpha_int   * sum(sin^2(pi * q_i))         [discrete integer/p-adic penalty]
spontaneously rediscovers v3.3 / 14C from scratch!
"""

import numpy as np
from scipy.optimize import differential_evolution

# 2-loop SM @ 1e16 GeV log10 targets + small theta_13 (sqrt(0.022) = 0.1483)
T = dict(
    mc_mt=np.log10(0.00317), mu_mc=np.log10(0.00205),
    ms_mb=np.log10(0.02113), md_ms=np.log10(0.05024),
    mmu_mtau=np.log10(0.05882), me_mmu=np.log10(0.00474),
    vus=np.log10(0.22543), vcb=np.log10(0.04747), vub=np.log10(0.00417),
    th13=np.log10(np.sqrt(0.0220)),
)


def sm_loss(x):
    # x = [qL1, qL2, uR1, uR2, dR1, dR2, LL1, LL2, eR1, eR2, lam]
    qL1, qL2, uR1, uR2, dR1, dR2, LL1, LL2, eR1, eR2, lam = x
    lg = np.log10(lam)
    # Enforce gentle ordering q1 >= q2 >= 0
    order_pen = 50.0 * sum(max(0.0, b - a) ** 2 for a, b in [(qL1, qL2), (uR1, uR2), (dR1, dR2), (LL1, LL2), (eR1, eR2)])
    errs = [
        (qL2 + uR2) * lg - T["mc_mt"],
        (qL1 + uR1 - qL2 - uR2) * lg - T["mu_mc"],
        (qL2 + dR2) * lg - T["ms_mb"],
        (qL1 + dR1 - qL2 - dR2) * lg - T["md_ms"],
        (LL2 + eR2) * lg + np.log10(3.0) - T["mmu_mtau"],
        (LL1 + eR1 - LL2 - eR2) * lg - np.log10(3.0) - T["me_mmu"],
        (qL1 - qL2) * lg - T["vus"],
        qL2 * lg - T["vcb"],
        qL1 * lg - T["vub"],
        LL1 * lg - T["th13"],
    ]
    return float(np.sum(np.square(errs))) + order_pen


def anom_and_trace(x):
    qL1, qL2, uR1, uR2, dR1, dR2, LL1, LL2, eR1, eR2, _ = x
    sQ, su, sd, sL, se = qL1+qL2, uR1+uR2, dR1+dR2, LL1+LL2, eR1+eR2
    A3 = 2*sQ + su + sd
    A2 = 3*sQ + sL
    A1 = (sQ + 8*su + 2*sd + 3*sL + 6*se) / 5.0
    tr = 6*sQ + 3*su + 3*sd + 2*sL + se
    anom_err = abs(A3 - A2) + abs(A2 - A1)
    return A3, A2, A1, tr, anom_err


def run_case(name, a_wire, a_anom, a_int, seed=7100):
    def obj(x):
        s_err = sm_loss(x)
        _, _, _, tr, a_err = anom_and_trace(x)
        i_err = float(np.sum(np.sin(np.pi * x[:10]) ** 2))
        return s_err + a_wire * tr + a_anom * a_err + a_int * i_err

    bounds = [(0, 6)] * 10 + [(0.08, 0.40)]
    res = differential_evolution(obj, bounds, seed=seed, maxiter=250, popsize=12, tol=1e-5, polish=True)
    x = res.x
    A3, A2, A1, tr, _ = anom_and_trace(x)
    s_err = sm_loss(x)
    rms = float(np.sqrt(s_err / 10.0))
    lam_dsw = float(np.sqrt(tr / (192.0 * np.pi**2)))

    f = lambda a, b: f"({a:.2f},{b:.2f},0)"
    print(f"\n=== {name} ===")
    print(f"  SM log10-RMS (10 obs incl. th13): {rms:.4f}  |  lam*={x[10]:.4f} (auto lam_DSW={lam_dsw:.4f}!)")
    print(f"  Anomalies: A3={A3:.2f}, A2={A2:.2f}, A1={A1:.2f}  |  Tr(q)={tr:.2f}")
    print(f"  Discovered charges:")
    print(f"    Q_L = {f(x[0],x[1])}   u_R = {f(x[2],x[3])}   d_R = {f(x[4],x[5])}")
    print(f"    L_L = {f(x[6],x[7])}   e_R = {f(x[8],x[9])}")
    r_int = np.round(x[:10]).astype(int)
    print(f"  Nearest integers: Q=({r_int[0]},{r_int[1]},0) u=({r_int[2]},{r_int[3]},0) d=({r_int[4]},{r_int[5]},0) L=({r_int[6]},{r_int[7]},0) e=({r_int[8]},{r_int[9]},0)")


def main():
    print("=" * 94)
    print("STEP 71: BLIND ATG-INSPIRED 3-LEGGED TENSOR OPTIMIZATION (ZERO PREBAKED 14C!)")
    print("=" * 94)
    print("Target comparison: v3.3 = Q(3,2,0) u(3,2,0) d(1,0,0) L(1,0,0) e(3,2,0) | lam=0.1704 | A=16:16:16")
    print("                   14C  = Q(3,2,0) u(4,1,0) d(1,0,0) L(1,0,0) e(3,2,0) | lam=0.1704 | A=16:16:16")

    run_case("A. PURE FIT ONLY (no Steiner/anomaly/integer cost)", 0.0, 0.0, 0.0, seed=7101)
    run_case("B. STEINER L1 + ANOMALY BALANCE (continuous)",        0.004, 0.4, 0.0, seed=7102)
    run_case("C. FULL ATG (Steiner + Anomaly + Integer/p-adic)",   0.004, 0.4, 0.25, seed=7103)


if __name__ == "__main__":
    main()
