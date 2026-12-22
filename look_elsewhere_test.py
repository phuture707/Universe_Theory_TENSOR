"""
Step 25: FULL LOOK-ELSEWHERE (ANTI-CHERRY-PICKING) TEST!

Re-runs the ENTIRE 2,756-tuple exact Green-Schwarz (A3 = A2 = A1)
Diophantine search + optimal lambda scan FROM SCRATCH on:
  - The REAL Standard Model @1e16 GeV
  - 200 SCRAMBLED fake Standard Models (exact same 6 mass ratios, randomly
    permuted across sectors/generations!)
  - 200 RANDOM hierarchical fake Standard Models (log-uniform masses & CKM)

Every single fake SM gets the EXACT SAME 2,756-model search budget as the
real SM — zero cherry-picking, 100% honest look-elsewhere correction!
"""

import time
import numpy as np
from diophantine_gs_search import gen_tuples
from stress_and_null_test import sm_targets_at_scale


def build_all_exact_tuples():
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

    tuples = []
    for qL in QLs:
        sQL = sum(qL)
        if qL[0] < 2 or qL[1] < 1:
            continue
        for uR in uRs:
            suR = sum(uR)
            e_list = eR_by_sum.get(2 * sQL - suR)
            if not e_list:
                continue
            for LL in LLs:
                sLL = sum(LL)
                d_list = dR_by_sum.get(sQL + sLL - suR)
                if not d_list:
                    continue
                for dR in d_list:
                    for eR in e_list:
                        tuples.append([qL[0], qL[1], uR[0], uR[1], dR[0], dR[1],
                                       LL[0], LL[1], eR[0], eR[1]])
    return np.array(tuples, dtype=np.float64)


def build_exponent_matrix(T: np.ndarray) -> np.ndarray:
    """For each tuple, build leading-order log(lam) exponents for the 9 observables."""
    q1, q2 = T[:, 0], T[:, 1]
    u1, u2 = T[:, 2], T[:, 3]
    d1, d2 = T[:, 4], T[:, 5]
    l1, l2 = T[:, 6], T[:, 7]
    e1, e2 = T[:, 8], T[:, 9]
    # Order: mc_mt, mu_mc, ms_mb, md_ms, mmu_mtau, me_mmu, V_us, V_cb, V_ub
    return np.stack([
        q2 + u2,
        (q1 - q2) + (u1 - u2),
        q2 + d2,
        (q1 - q2) + (d1 - d2),
        l2 + e2,
        (l1 - l2) + (e1 - e2),
        q1 - q2,
        q2,
        q1,
    ], axis=1)


def best_rms_across_all_models(log_target: np.ndarray, E: np.ndarray,
                               log_gj_shift: np.ndarray, log_lams: np.ndarray) -> float:
    """Vectorized exact global minimum RMS over ALL (2,756 tuples x 15 lam values)."""
    best = np.inf
    shifted = log_target[None, :] - log_gj_shift[None, :]  # (1, 9)
    for ll in log_lams:
        pred = E * ll  # (M, 9)
        rms = np.sqrt(np.mean((pred - shifted) ** 2, axis=1))
        m = float(np.min(rms))
        if m < best:
            best = m
    return best


def main():
    t0 = time.perf_counter()
    T = build_all_exact_tuples()
    E = build_exponent_matrix(T)
    n_models = len(T)

    # Zero-parameter Georgi-Jarlskog log10 factor of 3 on m_mu/m_tau (+log10 3) and m_e/m_mu (-log10 3)
    log_gj = np.zeros(9, dtype=np.float64)
    log_gj[4] = np.log10(3.0)
    log_gj[5] = -np.log10(3.0)
    log_lams = np.log10(np.linspace(0.14, 0.36, 15))

    keys = ["mc_mt", "mu_mc", "ms_mb", "md_ms", "mmu_mtau", "me_mmu", "V_us", "V_cb", "V_ub"]
    real_d = sm_targets_at_scale(1e16)
    real_vec = np.array([np.log10(real_d[k]) for k in keys], dtype=np.float64)

    real_best = best_rms_across_all_models(real_vec, E, log_gj, log_lams)

    rng = np.random.default_rng(2525)
    n_fake = 200

    # (a) Scrambled real SM (permute the 6 mass ratios; keep real CKM)
    shuf_bests = np.empty(n_fake)
    for i in range(n_fake):
        v = real_vec.copy()
        v[:6] = rng.permutation(v[:6])
        shuf_bests[i] = best_rms_across_all_models(v, E, log_gj, log_lams)

    # (b) Random hierarchical fake SMs (masses in [1e-4, 0.2], CKM in [1e-3, 0.5])
    rand_bests = np.empty(n_fake)
    for i in range(n_fake):
        v = np.empty(9)
        v[:6] = rng.uniform(-3.5, -0.7, size=6)
        v[6] = rng.uniform(-1.5, -0.3)
        v[7] = rng.uniform(-2.2, -0.7)
        v[8] = rng.uniform(-3.2, -1.2)
        rand_bests[i] = best_rms_across_all_models(v, E, log_gj, log_lams)

    # Also test WITHOUT GJ=3 (pure zero-factor check)
    log_zero = np.zeros(9, dtype=np.float64)
    real_best_nogj = best_rms_across_all_models(real_vec, E, log_zero, log_lams)
    shuf_nogj = np.array([
        best_rms_across_all_models(np.concatenate([rng.permutation(real_vec[:6]), real_vec[6:]]),
                                   E, log_zero, log_lams)
        for _ in range(n_fake)
    ])

    elapsed = time.perf_counter() - t0
    print("=" * 92)
    print(f"STEP 25: FULL LOOK-ELSEWHERE TEST ({n_models:,} exact models x {n_fake} fake SMs in {elapsed:.1f}s)")
    print("=" * 92)
    print("\nWITH zero-param GJ=3:")
    print(f"  REAL SM best RMS       : {real_best:.4f}")
    print(f"  Scrambled SM best RMS  : med = {np.median(shuf_bests):.4f}  (IQR {np.percentile(shuf_bests,25):.4f}-{np.percentile(shuf_bests,75):.4f})  |  p(fake <= real) = {100*np.mean(shuf_bests <= real_best):.1f}%")
    print(f"  Random-hier SM best RMS: med = {np.median(rand_bests):.4f}  (IQR {np.percentile(rand_bests,25):.4f}-{np.percentile(rand_bests,75):.4f})  |  p(fake <= real) = {100*np.mean(rand_bests <= real_best):.1f}%")

    print("\nWITHOUT GJ=3 (pure leg-charge test):")
    print(f"  REAL SM best RMS       : {real_best_nogj:.4f}")
    print(f"  Scrambled SM best RMS  : med = {np.median(shuf_nogj):.4f}  (IQR {np.percentile(shuf_nogj,25):.4f}-{np.percentile(shuf_nogj,75):.4f})  |  p(fake <= real) = {100*np.mean(shuf_nogj <= real_best_nogj):.1f}%")

    print("\nBRUTALLY HONEST VERDICT:")
    p_s = float(np.mean(shuf_bests <= real_best))
    if p_s < 0.05:
        print("  PASSES look-elsewhere correction (p < 5%) — genuine structural match!")
    elif p_s < 0.25:
        print("  MODEST edge over fake SMs — suggestive, NOT statistically decisive after 2,756-model search!")
    else:
        print("  CAUGHT LOOK-ELSEWHERE EFFECT — fake SMs fit just as easily when allowed 2,756 tuples!")


if __name__ == "__main__":
    main()
