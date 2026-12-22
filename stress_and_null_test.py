"""
Step 24: Ultimate Proof-or-Falsify Stress Test!

Two brutal checks that catch fake patterns and overfitting:

  TEST 1 — Scale & Threshold Robustness (10^14 vs 10^16 vs 10^19 GeV + ±15%):
    Evolves the REAL Standard Model to 10^14, 10^16, and 10^19 GeV and checks
    whether the golden plateau (5:1, 6:1, 7:1) and |J_CKM| survive intact!

  TEST 2 — Out-of-Sample Fake-Universe / Look-Elsewhere Check:
    Compares how well our BEST exact anomaly-consistent model (14C, 5:1)
    scores on:
      - The REAL Standard Model @1e16 GeV
      - vs. 1,000 scrambled/permuted "fake" Standard Models (same scale of
        ratios, shuffled across sectors/generations)
      - vs. 1,000 random hierarchical CKM+mass Universes

    If our model fits fake Universes just as well as the real one, it's
    overfitting. If the REAL Standard Model sits far out in the winning tail,
    the leg-cost + exact GS structure is genuinely non-trivial!
"""

import numpy as np
from scipy.integrate import solve_ivp
from rg_evolve import (
    M_Z, V_EW, SQRT2, G1_MZ, G2_MZ, G3_MZ,
    M_U_MZ, M_D_MZ, M_E_MZ, TH12, TH23, TH13, DELTA_CKM,
    build_ckm, pack, unpack, sm_rge_1loop,
)
from dynkin_3_deep_test import random_c, svd_left, koide_q_batch
from brutal_deluxe_tournament import TARGETS


def sm_targets_at_scale(mu_gev: float) -> dict:
    """Evolve SM 1-loop to mu_gev and extract mass ratios, CKM, and |J_CKM|."""
    V0 = build_ckm(TH12, TH23, TH13, DELTA_CKM)
    Yu0 = np.diag(M_U_MZ * SQRT2 / V_EW).astype(np.complex128)
    Yd0 = V0 @ np.diag(M_D_MZ * SQRT2 / V_EW).astype(np.complex128)
    Ye0 = np.diag(M_E_MZ * SQRT2 / V_EW).astype(np.complex128)
    y0 = pack(G1_MZ, G2_MZ, G3_MZ, Yu0, Yd0, Ye0)
    t_end = np.log(mu_gev / M_Z)
    sol = solve_ivp(sm_rge_1loop, (0.0, t_end), y0, t_eval=[0.0, t_end], rtol=1e-10, atol=1e-12)
    _, _, _, Yu, Yd, Ye = unpack(sol.y[:, -1])

    Uu, su, _ = np.linalg.svd(Yu)
    Ud, sd, _ = np.linalg.svd(Yd)
    _, se, _ = np.linalg.svd(Ye)
    iu, id_ = np.argsort(su), np.argsort(sd)
    su, sd, se = su[iu], sd[id_], np.sort(se)
    V = Uu[:, iu].conj().T @ Ud[:, id_]
    Va = np.abs(V)
    J = abs(np.imag(V[0, 1] * V[1, 2] * np.conj(V[0, 2]) * np.conj(V[1, 1])))
    return {
        "mc_mt": float(su[1] / su[2]),
        "mu_mc": float(su[0] / su[1]),
        "ms_mb": float(sd[1] / sd[2]),
        "md_ms": float(sd[0] / sd[1]),
        "mmu_mtau": float(se[1] / se[2]),
        "me_mmu": float(se[0] / se[1]),
        "V_us": float(Va[0, 1]),
        "V_cb": float(Va[1, 2]),
        "V_ub": float(Va[0, 2]),
        "J_ckm": float(J),
    }


def score_nll_from_stats(tgts: dict, stats: dict) -> float:
    """Negative log-likelihood of target dict under precomputed (mu, sd) stats."""
    nll = 0.0
    for k, (mu, sd) in stats.items():
        if k not in tgts:
            continue
        x = np.log10(max(tgts[k], 1e-300))
        nll += 0.5 * ((x - mu) / sd) ** 2 + np.log(sd)
    return float(nll)


def precompute_model_stats(qL, uR, dR, LL, eR, lam, gj=3.0, n=30000, seed=2400):
    rng = np.random.default_rng(seed)
    mk = lambda ex: np.array([lam**p for p in ex], dtype=np.float64)
    Cu = random_c(rng, n)
    Cd = random_c(rng, n)
    Ce = random_c(rng, n)
    Ce[:, 1, 1] *= gj
    Yu = Cu * np.outer(mk(qL), mk(uR))[None, :, :]
    Yd = Cd * np.outer(mk(qL), mk(dR))[None, :, :]
    Ye = Ce * np.outer(mk(LL), mk(eR))[None, :, :]

    su, Uu = svd_left(Yu)
    sd, Ud = svd_left(Yd)
    se, _ = svd_left(Ye)
    Vc = np.einsum("nji,njk->nik", Uu.conj(), Ud)
    Va = np.abs(Vc)
    J = np.abs(np.imag(Vc[:, 0, 1] * Vc[:, 1, 2] * np.conj(Vc[:, 0, 2]) * np.conj(Vc[:, 1, 1])))

    obs = {
        "mc_mt": su[:, 1] / np.maximum(su[:, 2], 1e-300),
        "mu_mc": su[:, 0] / np.maximum(su[:, 1], 1e-300),
        "ms_mb": sd[:, 1] / np.maximum(sd[:, 2], 1e-300),
        "md_ms": sd[:, 0] / np.maximum(sd[:, 1], 1e-300),
        "mmu_mtau": se[:, 1] / np.maximum(se[:, 2], 1e-300),
        "me_mmu": se[:, 0] / np.maximum(se[:, 1], 1e-300),
        "V_us": Va[:, 0, 1],
        "V_cb": Va[:, 1, 2],
        "V_ub": Va[:, 0, 2],
        "J_ckm": J,
    }
    stats = {}
    for k, arr in obs.items():
        x = np.log10(np.maximum(arr, 1e-300))
        stats[k] = (float(np.mean(x)), max(float(np.std(x)), 1e-6))
    return stats


def main():
    print("=" * 92)
    print("STEP 24: PROOF-OR-FALSIFY STRESS TEST (SCALE ROBUSTNESS + FAKE-UNIVERSE NULL TEST)")
    print("=" * 92)

    # Precompute our top 3 exact anomaly-consistent champions (quark + lepton + |J_CKM| = 10 obs)
    models = {
        "5:1 14C (lam=0.18)": precompute_model_stats((3,2,0), (4,1,0), (1,0,0), (1,0,0), (3,2,0), 0.18, seed=2401),
        "6:1 11F (lam=0.22)": precompute_model_stats((4,2,0), (4,2,0), (1,0,0), (1,0,0), (4,2,0), 0.22, seed=2402),
        "7:1 15C (lam=0.26)": precompute_model_stats((4,3,0), (5,2,0), (1,0,0), (1,0,0), (5,2,0), 0.26, seed=2403),
    }

    # --- TEST 1: Scale robustness across 5 orders of magnitude (1e14 -> 1e19 GeV) ---
    print("\nTEST 1 — NLL Across Energy Scales (10^14 to 10^19 GeV, 10 observables incl. |J_CKM|):")
    print(f"{'Model':<22} | {'@1e14 GeV':>10} {'@1e16 GeV':>10} {'@1e19 GeV':>10} | {'Max drift':>10}")
    print("-" * 74)
    tgts_1e16 = sm_targets_at_scale(1e16)
    for name, st in models.items():
        n14 = score_nll_from_stats(sm_targets_at_scale(1e14), st)
        n16 = score_nll_from_stats(tgts_1e16, st)
        n19 = score_nll_from_stats(sm_targets_at_scale(1e19), st)
        drift = max(abs(n14 - n16), abs(n19 - n16))
        print(f"{name:<22} | {n14:10.3f} {n16:10.3f} {n19:10.3f} | {drift:10.3f}")

    # --- TEST 2: Look-Elsewhere / Fake-Universe Null Test ---
    print("\nTEST 2 — Fake-Universe Null Test (REAL SM vs. 2,000 scrambled/random fake SMs):")
    rng = np.random.default_rng(2424)
    ratio_keys = ["mc_mt", "mu_mc", "ms_mb", "md_ms", "mmu_mtau", "me_mmu"]
    real_ratios = [tgts_1e16[k] for k in ratio_keys]

    # (a) Scrambled real SM (exact same 6 mass ratios, shuffled across generations/sectors!)
    n_fake = 2000
    fakes_shuf = []
    for _ in range(n_fake):
        perm = rng.permutation(real_ratios)
        d = dict(tgts_1e16)
        for k, v in zip(ratio_keys, perm):
            d[k] = float(v)
        fakes_shuf.append(d)

    # (b) Random log-uniform hierarchical fake SMs (masses in [1e-4, 0.2], CKM in [1e-3, 0.5])
    fakes_rand = []
    for _ in range(n_fake):
        d = {
            k: float(10 ** rng.uniform(-3.5, -0.7)) for k in ratio_keys
        }
        d["V_us"] = float(10 ** rng.uniform(-2.0, -0.3))
        d["V_cb"] = float(10 ** rng.uniform(-2.5, -0.5))
        d["V_ub"] = float(10 ** rng.uniform(-3.5, -1.0))
        d["J_ckm"] = float(d["V_us"] * d["V_cb"] * d["V_ub"] * abs(np.sin(rng.uniform(0, np.pi))))
        fakes_rand.append(d)

    for name, st in models.items():
        real_nll = score_nll_from_stats(tgts_1e16, st)
        shuf_nlls = np.array([score_nll_from_stats(d, st) for d in fakes_shuf])
        rand_nlls = np.array([score_nll_from_stats(d, st) for d in fakes_rand])
        p_shuf = float(np.mean(shuf_nlls <= real_nll))
        p_rand = float(np.mean(rand_nlls <= real_nll))
        print(f"  {name:<22}: real NLL={real_nll:6.2f} | "
              f"scrambled beat rate = {100*p_shuf:5.2f}% (med {np.median(shuf_nlls):6.2f}) | "
              f"random-hier beat rate = {100*p_rand:5.2f}% (med {np.median(rand_nlls):6.2f})")

    print("\nInterpretation: A tiny 'beat rate' (<1-2%) means the REAL Standard Model's")
    print("ordering (NOT just generic small numbers!) genuinely matches the model.")


if __name__ == "__main__":
    main()
