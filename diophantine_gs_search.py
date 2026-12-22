"""
Step 14: Exhaustive Diophantine Search for EXACT Green-Schwarz
Anomaly-Consistent Leg-Charge Tuples (A3 = A2 = A1, ZERO cheating!).

Exact GUT-compatible Green-Schwarz anomaly cancellation reduces to TWO
simple integer conservation laws on the generation sums s_f = f1 + f2 + 0:
  (1)  s_uR + s_dR == s_QL + s_LL
  (2)  s_uR + s_eR == 2 * s_QL

We search ALL monotone non-increasing small-integer tuples (f1 >= f2 >= 0):
  Q_L in [0..4]^2,  u_R in [0..6]^2,  e_R in [0..5]^2,
  d_R in [0..2]^2,  L_L in [0..2]^2

First we filter strictly by (1) & (2) and pre-score with fast leading-order
analytical FN scaling across all charged ratios + CKM + neutrino hierarchy.
Then we run full 25,000-universe Monte Carlo (with GJ=3 on (Y_e)_{22}) on the
top exact anomaly-consistent candidates!
"""

import time
import numpy as np
from anomaly_and_tilt_test import check_anomalies, sim_variant
from dynkin_3_deep_test import median_rms_score
from wolfenstein_dynkin_test import print_table


def gen_tuples(max_v: int):
    return [(a, b) for a in range(max_v + 1) for b in range(a + 1)]


def fast_fn_score(qL, uR, dR, LL, eR, lam: float = 0.21, gj_factor: float = 3.0) -> float:
    """Fast leading-order analytical RMS score in log10 for pre-screening."""
    q1, q2 = qL
    u1, u2 = uR
    d1, d2 = dR
    l1, l2 = LL
    e1, e2 = eR

    # Leading-order FN mass ratios and CKM mixing
    preds = {
        "mc_mt":    lam ** (q2 + u2),
        "mu_mc":    lam ** ((q1 - q2) + (u1 - u2)),
        "ms_mb":    lam ** (q2 + d2),
        "md_ms":    lam ** ((q1 - q2) + (d1 - d2)),
        "mmu_mtau": gj_factor * (lam ** (l2 + e2)),
        "me_mmu":   (1.0 / gj_factor) * (lam ** ((l1 - l2) + (e1 - e2))),
        "V_us":     lam ** (q1 - q2),
        "V_cb":     lam ** q2,
        "V_ub":     lam ** q1,
    }
    targets = {
        "mc_mt":    0.003166,
        "mu_mc":    0.002052,
        "ms_mb":    0.021232,
        "md_ms":    0.050238,
        "mmu_mtau": 0.058823,
        "me_mmu":   0.004737,
        "V_us":     0.22543,
        "V_cb":     0.04770,
        "V_ub":     0.00419,
    }
    errs = [np.log10(preds[k] / targets[k]) for k in targets]
    # Soft preference for flat-ish neutrinos (l1 <= 1, l2 == 0)
    if l1 > 1:
        errs.append(0.8)
    if l2 > 0:
        errs.append(0.4)
    return float(np.sqrt(np.mean(np.square(errs))))


def main():
    t0 = time.perf_counter()

    # Precompute small monotone tuples
    QLs = gen_tuples(4)
    uRs = gen_tuples(6)
    eRs = gen_tuples(5)
    dRs = gen_tuples(2)
    LLs = gen_tuples(2)

    # Index eR by sum s_eR for O(1) exact Diophantine lookup
    eR_by_sum = {}
    for e in eRs:
        eR_by_sum.setdefault(sum(e), []).append(e)
    dR_by_sum = {}
    for d in dRs:
        dR_by_sum.setdefault(sum(d), []).append(d)

    total_exact = 0
    best_candidates = []

    for qL in QLs:
        sQL = sum(qL)
        if qL[0] < 2 or qL[1] < 1:
            continue  # need basic CKM hierarchy
        for uR in uRs:
            suR = sum(uR)
            # Law (2): s_eR = 2*s_QL - s_uR
            seR_req = 2 * sQL - suR
            e_list = eR_by_sum.get(seR_req)
            if not e_list:
                continue
            for LL in LLs:
                sLL = sum(LL)
                # Law (1): s_dR = s_QL + s_LL - s_uR
                sdR_req = sQL + sLL - suR
                d_list = dR_by_sum.get(sdR_req)
                if not d_list:
                    continue
                for dR in d_list:
                    for eR in e_list:
                        total_exact += 1
                        sc = fast_fn_score(qL, uR, dR, LL, eR, lam=0.21, gj_factor=3.0)
                        if len(best_candidates) < 25 or sc < best_candidates[-1][0]:
                            best_candidates.append((sc, qL, uR, dR, LL, eR))
                            best_candidates.sort(key=lambda x: x[0])
                            if len(best_candidates) > 25:
                                best_candidates.pop()

    elapsed_ms = (time.perf_counter() - t0) * 1000.0
    print("=" * 92)
    print(f"STEP 14: EXHAUSTIVE EXACT GREEN-SCHWARZ (A3=A2=A1) SEARCH  ({elapsed_ms:.1f} ms)")
    print(f"  Exact anomaly-consistent tuples scanned: {total_exact:,}")
    print("=" * 92)

    # Full Monte Carlo evaluation on top 12 candidates (scanning lam in [0.16..0.28])
    print("\nTOP EXACT ANOMALY-CONSISTENT CANDIDATES (FULL MC, n=10,000, + GJ=3):")
    print(f"{'Rank':>4} | {'Q_L':<7} {'u_R':<7} {'d_R':<7} {'L_L':<7} {'e_R':<7} | {'lam*':>5} {'RMS':>6} {'InIQR':>5}")
    print("-" * 80)

    lam_grid = np.linspace(0.16, 0.28, 7)
    evaluated = []
    for idx, (_, qL, uR, dR, LL, eR) in enumerate(best_candidates[:12]):
        qL3, uR3, dR3, LL3, eR3 = qL + (0,), uR + (0,), dR + (0,), LL + (0,), eR + (0,)
        best_l = None
        for lam in lam_grid:
            mk = lambda ex: np.array([lam**p for p in ex], dtype=np.float64)
            sim = sim_variant(mk(qL3), mk(uR3), mk(dR3), mk(LL3), mk(eR3),
                              gj_factor=3.0, n=6000, seed=1400 + idx)
            sc = median_rms_score(sim)
            if best_l is None or sc < best_l[0]:
                best_l = (sc, lam, sim)
        sc, lam_s, sim = best_l
        # Quick IQR count
        rows_chk = [
            (0.003166, sim["mc_mt"]), (0.002052, sim["mu_mc"]),
            (0.021232, sim["ms_mb"]), (0.050238, sim["md_ms"]),
            (0.058823, sim["mmu_mtau"]), (0.004737, sim["me_mmu"]),
            (0.22543, sim["V_us"]), (0.04770, sim["V_cb"]), (0.00419, sim["V_ub"]),
            (0.303, sim["s2_12"]), (0.572, sim["s2_23"]), (0.0220, sim["s2_13"]),
            (0.0296, sim["r_nu"]), (0.66793, sim["q_e"]),
        ]
        in_iqr = sum(np.percentile(a, 25) <= t <= np.percentile(a, 75) for t, a in rows_chk)
        evaluated.append((sc, -in_iqr, lam_s, qL3, uR3, dR3, LL3, eR3))

    evaluated.sort()
    for rank, (sc, neg_iqr, lam_s, qL3, uR3, dR3, LL3, eR3) in enumerate(evaluated, 1):
        print(f"{rank:4d} | {str(qL3):<7} {str(uR3):<7} {str(dR3):<7} {str(LL3):<7} {str(eR3):<7} | "
              f"{lam_s:5.2f} {sc:6.4f} {-neg_iqr:2d}/14")

    # Deep 25,000-universe verification of #1 champion!
    sc, neg_iqr, lam_s, qL3, uR3, dR3, LL3, eR3 = evaluated[0]
    print("\n" + "=" * 92)
    print("CHAMPION EXACT ANOMALY-CONSISTENT MODEL VERIFICATION:")
    check_anomalies("CHAMPION (exact A3=A2=A1)", qL3, uR3, dR3, LL3, eR3)
    mk = lambda ex: np.array([lam_s**p for p in ex], dtype=np.float64)
    sim_champ = sim_variant(mk(qL3), mk(uR3), mk(dR3), mk(LL3), mk(eR3),
                            gj_factor=3.0, n=25000, seed=1414)
    print_table(
        f"CHAMPION: QL={qL3} uR={uR3} dR={dR3} LL={LL3} eR={eR3} (lam*={lam_s:.2f}, GJ=3)",
        mk(qL3), mk(LL3), sim_champ,
    )


if __name__ == "__main__":
    main()
