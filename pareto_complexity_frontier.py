"""
Step 35 (v2.0 Kickoff): THE PARETO COMPLEXITY FRONTIER OF ALL 2,756
         EXACT ANOMALY-CONSISTENT UNIVERSES!

Ask the "thousand Einsteins" question directly:
  If Nature minimizes DESCRIPTION COMPLEXITY (gravitational anomaly trace
  Tr(q)) while fitting ALL charged masses + CKM angles, WHERE does our
  v1.0 Crown Champion (5:1 14C, Tr(q) = 55, A = 16:16:16) sit?

If it sits RIGHT ON THE PARETO KNEE — nothing simpler fits nearly as well,
and nothing more complex improves fast enough to justify the extra cost —
then exact anomaly-consistent complexity minimization naturally selects it!

Also tests the ZERO-CONTINUOUS-PARAMETER Dine-Seiberg-Witten scale
    lam = sqrt(Tr(q) / (192 pi^2))
on ALL 2,756 exact models simultaneously (not just 14C, 11F, 15C!).
"""

import time
import numpy as np
from look_elsewhere_test import build_all_exact_tuples, build_exponent_matrix
from stress_and_null_test import sm_targets_at_scale


def main():
    t0 = time.perf_counter()
    T = build_all_exact_tuples()
    E = build_exponent_matrix(T)

    # Exact gravitational anomaly trace Tr(q) for every one of the 2,756 models!
    q1, q2 = T[:, 0], T[:, 1]
    u1, u2 = T[:, 2], T[:, 3]
    d1, d2 = T[:, 4], T[:, 5]
    l1, l2 = T[:, 6], T[:, 7]
    e1, e2 = T[:, 8], T[:, 9]
    tr_q = 6 * (q1 + q2) + 3 * (u1 + u2) + 3 * (d1 + d2) + 2 * (l1 + l2) + 1 * (e1 + e2)
    A_val = 3 * (q1 + q2) + (l1 + l2)

    # Exact ZERO-PARAMETER Dine-Seiberg-Witten scale for every single model!
    lam_dsw = np.sqrt(tr_q / (192.0 * np.pi**2))
    log_lam_dsw = np.log10(lam_dsw)

    # Targets: 2-loop/1-loop SM @1e16 GeV (9 observables: 6 mass ratios + 3 CKM)
    keys = ["mc_mt", "mu_mc", "ms_mb", "md_ms", "mmu_mtau", "me_mmu", "V_us", "V_cb", "V_ub"]
    real_d = sm_targets_at_scale(1e16)
    target_vec = np.array([np.log10(real_d[k]) for k in keys], dtype=np.float64)

    # With zero-param Georgi-Jarlskog factor of 3
    log_gj = np.zeros(9, dtype=np.float64)
    log_gj[4] = np.log10(3.0)
    log_gj[5] = -np.log10(3.0)
    shifted = target_vec - log_gj

    # Vectorized exact ZERO-CONTINUOUS-PARAMETER RMS across ALL 2,756 models!
    pred_dsw = E * log_lam_dsw[:, None]
    rms_dsw = np.sqrt(np.mean((pred_dsw - shifted[None, :]) ** 2, axis=1))

    # Also compute optimal-lambda RMS for comparison
    log_lams = np.log10(np.linspace(0.12, 0.36, 25))
    rms_opt = np.full(len(T), np.inf)
    for ll in log_lams:
        r = np.sqrt(np.mean((E * ll - shifted[None, :]) ** 2, axis=1))
        rms_opt = np.minimum(rms_opt, r)

    # Compute Pareto frontier on (Tr(q), RMS_DSW) — strictly decreasing RMS as Tr(q) grows!
    order = np.argsort(tr_q)
    pareto = []
    best_so_far = np.inf
    for idx in order:
        if rms_dsw[idx] < best_so_far - 1e-6:
            best_so_far = float(rms_dsw[idx])
            pareto.append(idx)

    # Also print global top-10 ZERO-CONTINUOUS-PARAMETER models out of ALL 2,756!
    top10 = np.argsort(rms_dsw)[:10]
    elapsed_ms = (time.perf_counter() - t0) * 1000.0

    print("=" * 98)
    print(f"STEP 35 (v2.0): ZERO-CONTINUOUS-PARAM DSW SCAN & PARETO FRONTIER ({len(T):,} MODELS, {elapsed_ms:.1f} ms)")
    print("=" * 98)
    print("Rule: lam = sqrt(Tr(q) / 192 pi^2) — ZERO fitted continuous parameters!\n")

    print("TOP 10 ZERO-CONTINUOUS-PARAMETER MODELS (OUT OF ALL 2,756 EXACT A3=A2=A1 MODELS):")
    print(f"{'Rank':>4} | {'Tr(q)':>5} {'A':>3} {'lam_DSW':>7} | {'Q_L':<7} {'u_R':<7} {'d_R':<7} {'L_L':<7} {'e_R':<7} | {'RMS_DSW':>7} {'RMS_opt':>7}")
    print("-" * 98)
    for r, i in enumerate(top10, 1):
        t = T[i].astype(int)
        tag = " <-- 14C!" if (t[0]==3 and t[1]==2 and t[2]==4 and t[3]==1 and t[4]==1 and t[5]==0 and t[6]==1 and t[7]==0 and t[8]==3 and t[9]==2) else ""
        print(f"{r:4d} | {int(tr_q[i]):5d} {int(A_val[i]):3d} {lam_dsw[i]:7.4f} | "
              f"({t[0]},{t[1]},0) ({t[2]},{t[3]},0) ({t[4]},{t[5]},0) ({t[6]},{t[7]},0) ({t[8]},{t[9]},0) | "
              f"{rms_dsw[i]:7.4f} {rms_opt[i]:7.4f}{tag}")

    print("\nEXACT PARETO FRONTIER — Minimum Complexity Tr(q) vs. Zero-Param RMS_DSW:")
    print(f"{'Tr(q)':>5} {'A':>3} {'lam_DSW':>7} | {'Q_L':<7} {'u_R':<7} {'d_R':<7} {'L_L':<7} {'e_R':<7} | {'RMS_DSW':>7}")
    print("-" * 86)
    for i in pareto:
        t = T[i].astype(int)
        tag = "  <== v1.0 CHAMPION 14C!" if (t[0]==3 and t[1]==2 and t[2]==4 and t[3]==1 and t[4]==1 and t[5]==0 and t[6]==1 and t[7]==0 and t[8]==3 and t[9]==2) else ""
        print(f"{int(tr_q[i]):5d} {int(A_val[i]):3d} {lam_dsw[i]:7.4f} | "
              f"({t[0]},{t[1]},0) ({t[2]},{t[3]},0) ({t[4]},{t[5]},0) ({t[6]},{t[7]},0) ({t[8]},{t[9]},0) | "
              f"{rms_dsw[i]:7.4f}{tag}")


if __name__ == "__main__":
    main()
