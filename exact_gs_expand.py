"""
Step 15: Deeper exact Green-Schwarz (A3 = A2 = A1) search + REAL
SU(5) Georgi-Jarlskog coupling (Y_e = Y_d^T with (2,2) -> -3 * (2,2)).

Two major upgrades over Step 14:
  1. Expanded exact Diophantine search (u_R <= 7, e_R <= 6, Q_L <= 4,
     d_R <= 2, L_L <= 2) + testing the exact shift e_R = (4, 1, 0)
     (same sum=5 symmetry as u_R = (4, 1, 0)!), evaluating the top 30
     candidates with full Monte Carlo + per-model optimal lam*.
  2. Testing strict SU(5) coefficient sharing: C_e = C_d^T with
     C_e[1,1] = -3 * C_d[1,1] (eliminates 9 complex random entries
     compared to independent C_e and C_d!).
"""

import time
import numpy as np
from anomaly_and_tilt_test import check_anomalies, sim_variant
from dynkin_3_deep_test import (
    random_c, svd_left, koide_q_batch, nf_batch,
    median_rms_score,
)
from wolfenstein_dynkin_test import print_table
from diophantine_gs_search import gen_tuples, fast_fn_score


def sim_shared_gj(w_QL, w_uR, w_dR, w_LL, w_eR, gj_factor: float = -3.0,
                  n: int = 25000, seed: int = 1515):
    """Exact SU(5)-style shared coefficient matrix: C_e = C_d^T with (2,2) *= gj_factor."""
    rng = np.random.default_rng(seed)
    Cu = random_c(rng, n)
    Cd = random_c(rng, n)
    Ce = np.transpose(Cd, (0, 2, 1)).copy()
    Ce[:, 1, 1] *= gj_factor
    Cv = random_c(rng, n, sym=True)

    Yu = Cu * np.outer(w_QL, w_uR)[None, :, :]
    Yd = Cd * np.outer(w_QL, w_dR)[None, :, :]
    Ye = Ce * np.outer(w_LL, w_eR)[None, :, :]
    Mv = Cv * np.outer(w_LL, w_LL)[None, :, :]

    su, Uu = svd_left(Yu)
    sd, Ud = svd_left(Yd)
    se, Ue = svd_left(Ye)
    sv, Uv = svd_left(Mv)

    V_ckm = np.abs(np.einsum("nji,njk->nik", Uu.conj(), Ud))
    U_pmns = np.abs(np.einsum("nji,njk->nik", Ue.conj(), Uv))

    s2_13 = np.clip(U_pmns[:, 0, 2] ** 2, 0.0, 1.0)
    c2_13 = np.maximum(1.0 - s2_13, 1e-300)
    s2_12 = np.clip(U_pmns[:, 0, 1] ** 2 / c2_13, 0.0, 1.0)
    s2_23 = np.clip(U_pmns[:, 1, 2] ** 2 / c2_13, 0.0, 1.0)

    sv2 = sv ** 2
    r_nu = (sv2[:, 1] - sv2[:, 0]) / np.maximum(sv2[:, 2] - sv2[:, 0], 1e-300)

    return {
        "mc_mt": su[:, 1] / np.maximum(su[:, 2], 1e-300),
        "mu_mc": su[:, 0] / np.maximum(su[:, 1], 1e-300),
        "ms_mb": sd[:, 1] / np.maximum(sd[:, 2], 1e-300),
        "md_ms": sd[:, 0] / np.maximum(sd[:, 1], 1e-300),
        "mmu_mtau": se[:, 1] / np.maximum(se[:, 2], 1e-300),
        "me_mmu": se[:, 0] / np.maximum(se[:, 1], 1e-300),
        "V_us": V_ckm[:, 0, 1],
        "V_cb": V_ckm[:, 1, 2],
        "V_ub": V_ckm[:, 0, 2],
        "s2_12": s2_12,
        "s2_23": s2_23,
        "s2_13": s2_13,
        "r_nu": r_nu,
        "nf_v": nf_batch(sv),
        "q_e": koide_q_batch(se),
    }


def count_iqr(sim: dict) -> int:
    rows_chk = [
        (0.003166, sim["mc_mt"]), (0.002052, sim["mu_mc"]),
        (0.021232, sim["ms_mb"]), (0.050238, sim["md_ms"]),
        (0.058823, sim["mmu_mtau"]), (0.004737, sim["me_mmu"]),
        (0.22543, sim["V_us"]), (0.04770, sim["V_cb"]), (0.00419, sim["V_ub"]),
        (0.303, sim["s2_12"]), (0.572, sim["s2_23"]), (0.0220, sim["s2_13"]),
        (0.0296, sim["r_nu"]), (0.66793, sim["q_e"]),
    ]
    return sum(np.percentile(a, 25) <= t <= np.percentile(a, 75) for t, a in rows_chk)


def main():
    t0 = time.perf_counter()
    QLs = gen_tuples(4)
    uRs = gen_tuples(7)
    eRs = gen_tuples(6)
    dRs = gen_tuples(2)
    LLs = gen_tuples(2)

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
            continue
        for uR in uRs:
            suR = sum(uR)
            seR_req = 2 * sQL - suR
            e_list = eR_by_sum.get(seR_req)
            if not e_list:
                continue
            for LL in LLs:
                sLL = sum(LL)
                sdR_req = sQL + sLL - suR
                d_list = dR_by_sum.get(sdR_req)
                if not d_list:
                    continue
                for dR in d_list:
                    for eR in e_list:
                        total_exact += 1
                        # Pre-score at best of lam = 0.17, 0.21, 0.25
                        sc = min(fast_fn_score(qL, uR, dR, LL, eR, lam=l, gj_factor=3.0)
                                 for l in (0.17, 0.21, 0.25))
                        if len(best_candidates) < 40 or sc < best_candidates[-1][0]:
                            best_candidates.append((sc, qL, uR, dR, LL, eR))
                            best_candidates.sort(key=lambda x: x[0])
                            if len(best_candidates) > 40:
                                best_candidates.pop()

    # Always include the symmetric e_R=(4,1,0) partner of our Step 14 champion!
    must_test = [
        ((3, 2), (4, 1), (1, 0), (1, 0), (4, 1)),
        ((3, 2), (5, 1), (0, 0), (1, 0), (4, 1)),
        ((3, 2), (4, 2), (0, 0), (1, 0), (3, 1)),
    ]
    seen = {(c[1], c[2], c[3], c[4], c[5]) for c in best_candidates}
    for t in must_test:
        if t not in seen:
            best_candidates.append((0.99, *t))

    elapsed_ms = (time.perf_counter() - t0) * 1000.0
    print("=" * 94)
    print(f"STEP 15A: EXPANDED EXACT GREEN-SCHWARZ (A3=A2=A1) SEARCH ({elapsed_ms:.1f} ms)")
    print(f"  Exact anomaly-consistent tuples scanned: {total_exact:,}")
    print("=" * 94)

    lam_grid = np.linspace(0.15, 0.29, 8)
    evaluated = []
    for idx, (_, qL, uR, dR, LL, eR) in enumerate(best_candidates[:30] + best_candidates[40:]):
        qL3, uR3, dR3, LL3, eR3 = qL + (0,), uR + (0,), dR + (0,), LL + (0,), eR + (0,)
        mk = lambda ex, l: np.array([l**p for p in ex], dtype=np.float64)
        best_l = min(
            ((median_rms_score(sim_variant(mk(qL3, l), mk(uR3, l), mk(dR3, l),
                                           mk(LL3, l), mk(eR3, l), gj_factor=3.0,
                                           n=6000, seed=1500 + idx)), l)
             for l in lam_grid),
            key=lambda x: x[0],
        )
        sc, lam_s = best_l
        sim = sim_variant(mk(qL3, lam_s), mk(uR3, lam_s), mk(dR3, lam_s),
                          mk(LL3, lam_s), mk(eR3, lam_s), gj_factor=3.0,
                          n=6000, seed=1500 + idx)
        iqr = count_iqr(sim)
        evaluated.append((sc, -iqr, lam_s, qL3, uR3, dR3, LL3, eR3))

    evaluated.sort()
    print(f"\n{'Rank':>4} | {'Q_L':<10}{'u_R':<10}{'d_R':<10}{'L_L':<10}{'e_R':<10}| {'lam*':>5} {'RMS':>6} {'IQR':>5}")
    print("-" * 86)
    for rank, (sc, ni, ls, qL3, uR3, dR3, LL3, eR3) in enumerate(evaluated[:10], 1):
        print(f"{rank:4d} | {str(qL3):<10}{str(uR3):<10}{str(dR3):<10}{str(LL3):<10}{str(eR3):<10}| "
              f"{ls:5.2f} {sc:6.4f} {-ni:2d}/14")

    # Deep 25,000-universe verification of #1 champion — BOTH independent AND shared C_e = C_d^T!
    sc, ni, ls, qL3, uR3, dR3, LL3, eR3 = evaluated[0]
    mk = lambda ex: np.array([ls**p for p in ex], dtype=np.float64)
    print("\n" + "=" * 94)
    check_anomalies("STEP 15 CHAMPION (exact)", qL3, uR3, dR3, LL3, eR3)
    sim_ind = sim_variant(mk(qL3), mk(uR3), mk(dR3), mk(LL3), mk(eR3),
                          gj_factor=3.0, n=25000, seed=1555)
    print_table(
        f"STEP 15 CHAMPION (indep C_e): QL={qL3} uR={uR3} dR={dR3} LL={LL3} eR={eR3} (lam*={ls:.2f})",
        mk(qL3), mk(LL3), sim_ind,
    )

    sim_sh = sim_shared_gj(mk(qL3), mk(uR3), mk(dR3), mk(LL3), mk(eR3),
                           gj_factor=-3.0, n=25000, seed=1556)
    print_table(
        f"STEP 15B CHAMPION (SHARED C_e = C_d^T, (2,2)->-3): lam*={ls:.2f} (-9 free complex coeffs!)",
        mk(qL3), mk(LL3), sim_sh,
    )


if __name__ == "__main__":
    main()
