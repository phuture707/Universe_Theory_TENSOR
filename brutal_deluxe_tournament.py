"""
Step 16: BRUTAL DELUXE — Survival of the Fittest Tournament.

Evaluates ALL major contenders from Steps 1-15 head-to-head on:
  - n = 50,000 random O(1) Universes per model
  - Updated NuFIT 6.0 (2024/2025) neutrino oscillation targets:
      sin^2 th12 = 0.308, sin^2 th23 = 0.572, sin^2 th13 = 0.0220,
      dm2_21 = 7.43e-5 eV^2, dm2_31 = 2.51e-3 eV^2  =>  r_nu = 0.02960
  - Updated PDG 2024-2026 quark / CKM targets evolved to 1e16 GeV
    (note: |V_ub| tightened slightly to 0.00382 -> ~0.00435 at 1e16 GeV,
     |V_us| = 0.2243, |V_cb| = 0.0410 -> ~0.0467 at 1e16 GeV)
  - DESI BAO + Planck LCDM neutrino mass survival rate: P(sum m_nu < 0.072 eV)
    (caveat: relaxes in non-LCDM / w0waCDM models)
  - Exact Green-Schwarz anomaly cancellation check (A3 = A2 = A1)
  - Full empirical standardized log-likelihood across all 14 observables
    (measures how likely the REAL Standard Model is under each model,
     using BOTH mean AND spread of each model's distribution — no free pass!)
"""

import numpy as np
from scipy.optimize import brentq
from dynkin_3_deep_test import random_c, svd_left, koide_q_batch, nf_batch
from anomaly_and_tilt_test import check_anomalies

# Updated NuFIT 6.0 targets (Normal Ordering)
DM2_21_V6 = 7.43e-5
DM2_31_V6 = 2.51e-3
S2_12_V6 = 0.308
S2_23_V6 = 0.572
S2_13_V6 = 0.0220
R_NU_V6 = DM2_21_V6 / DM2_31_V6

# Precision targets at 1e16 GeV (PDG 2024-2026 + NuFIT 6.0)
TARGETS = {
    "mc_mt":    (0.003166, True),
    "mu_mc":    (0.002052, True),
    "ms_mb":    (0.021232, True),
    "md_ms":    (0.050238, True),
    "mmu_mtau": (0.058823, True),
    "me_mmu":   (0.004737, True),
    "V_us":     (0.22434,  True),
    "V_cb":     (0.04670,  True),
    "V_ub":     (0.00435,  True),
    "s2_12":    (S2_12_V6, False),
    "s2_23":    (S2_23_V6, False),
    "s2_13":    (S2_13_V6, False),
    "r_nu":     (R_NU_V6,  True),
    "q_e":      (0.66793,  False),
}


def nf_to_no_m1_sum(nf_arr: np.ndarray):
    """Map array of ||k||*/||k||F values to NO sum(m_nu) in eV (vectorized via lookup)."""
    m1_grid = np.geomspace(1e-5, 0.2, 400)
    m1_grid = np.concatenate([[0.0], m1_grid])
    m2 = np.sqrt(m1_grid**2 + DM2_21_V6)
    m3 = np.sqrt(m1_grid**2 + DM2_31_V6)
    s_sum = m1_grid + m2 + m3
    norms = np.sqrt(m1_grid**2 + m2**2 + m3**2)
    nf_grid = s_sum / norms
    # Clamp below minimum NO value (1.155) to min sum (0.0587 eV)
    return np.interp(nf_arr, nf_grid, s_sum, left=float(s_sum[0]), right=float(s_sum[-1]))


def eval_model(qL, uR, dR, LL, eR, lam: float, gj: float = 1.0,
               shared_gj: bool = False, n: int = 50000, seed: int = 1616) -> dict:
    rng = np.random.default_rng(seed)
    mk = lambda ex: np.array([lam**p for p in ex], dtype=np.float64)
    w_QL, w_uR, w_dR, w_LL, w_eR = mk(qL), mk(uR), mk(dR), mk(LL), mk(eR)

    Cu = random_c(rng, n)
    Cd = random_c(rng, n)
    if shared_gj:
        Ce = np.transpose(Cd, (0, 2, 1)).copy()
        Ce[:, 1, 1] *= gj
    else:
        Ce = random_c(rng, n)
        if gj != 1.0:
            Ce[:, 1, 1] *= gj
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

    obs = {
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
        "q_e": koide_q_batch(se),
    }

    # Exact anomaly check: s_uR + s_dR == s_QL + s_LL and s_uR + s_eR == 2*s_QL
    sQL, suR, sdR, sLL, seR = map(sum, (qL, uR, dR, LL, eR))
    gs_exact = (abs((suR + sdR) - (sQL + sLL)) < 1e-9) and (abs((suR + seR) - 2 * sQL) < 1e-9)

    # Full empirical z-score / negative log-likelihood (14 observables!)
    nll = 0.0
    in_iqr = 0
    in_90 = 0
    rms_errs = []
    for k, (tgt, is_log) in TARGETS.items():
        arr = obs[k]
        q05, q25, q75, q95 = np.percentile(arr, [5, 25, 75, 95])
        if q25 <= tgt <= q75:
            in_iqr += 1
        if q05 <= tgt <= q95:
            in_90 += 1
        if is_log:
            x = np.log10(np.maximum(arr, 1e-300))
            xt = np.log10(tgt)
            rms_errs.append(float(np.median(x) - xt))
        else:
            x = arr
            xt = tgt
            rms_errs.append(float((np.median(x) - xt) / 0.15))
        mu, sd_x = float(np.mean(x)), max(float(np.std(x)), 1e-6)
        nll += 0.5 * ((xt - mu) / sd_x) ** 2 + np.log(sd_x)

    # DESI BAO + Planck LCDM neutrino mass survival: sum m_nu < 0.072 eV
    sum_mnu = nf_to_no_m1_sum(nf_batch(sv))
    desi_surv = float(np.mean(sum_mnu < 0.072))
    med_sum = float(np.median(sum_mnu))

    return {
        "gs_exact": gs_exact,
        "nll": float(nll),
        "rms": float(np.sqrt(np.mean(np.square(rms_errs)))),
        "in_iqr": in_iqr,
        "in_90": in_90,
        "desi_surv": desi_surv,
        "med_sum": med_sum,
    }


def main():
    contenders = [
        # (name, qL, uR, dR, LL, eR, lam, gj, shared_gj)
        ("0. Pure Anarchy",            (0,0,0), (0,0,0), (0,0,0), (0,0,0), (0,0,0), 0.20,  1.0, False),
        ("8. Dynkin (2,1,0)",          (2,1,0), (2,1,0), (2/3,1/3,0), (2/3,1/3,0), (2,1,0), 0.08, 1.0, False),
        ("10A. Dynkin (3,2,0)",        (3,2,0), (3,2,0), (1,2/3,0), (1,2/3,0), (3,2,0), 0.23, 1.0, False),
        ("11D. Dynkin (3,2,0)+GJ",     (3,2,0), (3,2,0), (1,2/3,0), (1,2/3,0), (3,2,0), 0.23, 3.0, False),
        ("10C. SU(5) (3,2,0)+GJ",      (3,2,0), (3,2,0), (1,0,0),   (1,0,0),   (3,2,0), 0.17, 3.0, False),
        ("11F. SU(5) (4,2,0)+GJ",      (4,2,0), (4,2,0), (1,0,0),   (1,0,0),   (4,2,0), 0.24, 3.0, False),
        ("12G. Broken QL!=uR +GJ",     (3,2,0), (5,2,0), (1,0,0),   (1,0,0),   (4,2,0), 0.21, 3.0, False),
        ("13J. 12G + LL(1,1/2,0)",     (3,2,0), (5,2,0), (1,0,0),   (1,0.5,0), (4,2,0), 0.21, 3.0, False),
        ("14C. Exact GS 16:16:16",     (3,2,0), (4,1,0), (1,0,0),   (1,0,0),   (3,2,0), 0.19, 3.0, False),
        ("15C. Exact GS 22:22:22 sh",  (4,3,0), (5,2,0), (1,0,0),   (1,0,0),   (5,2,0), 0.29,-3.0, True),
    ]

    print("=" * 98)
    print("STEP 16: BRUTAL DELUXE TOURNAMENT — n = 50,000 UNIVERSES EACH (PDG 2026 + NuFIT 6.0 + DESI)")
    print("=" * 98)
    print(f"{'Model':<26} | {'GS?':>3} | {'NLL(↓)':>7} {'RMS(↓)':>7} | "
          f"{'IQR':>5} {'90%':>5} | {'Sum m_v':>8} {'DESI<72':>8}")
    print("-" * 98)

    results = []
    for i, (name, qL, uR, dR, LL, eR, lam, gj, sh) in enumerate(contenders):
        r = eval_model(qL, uR, dR, LL, eR, lam, gj=gj, shared_gj=sh, n=50000, seed=1600 + i)
        results.append((name, r))
        print(f"{name:<26} | {'YES' if r['gs_exact'] else 'no':>3} | "
              f"{r['nll']:7.2f} {r['rms']:7.4f} | "
              f"{r['in_iqr']:2d}/14 {r['in_90']:2d}/14 | "
              f"{r['med_sum']:7.4f}eV {100*r['desi_surv']:6.1f}%")

    # Crown winners
    best_nll = min(results, key=lambda x: x[1]["nll"])
    best_gs_nll = min((x for x in results if x[1]["gs_exact"]), key=lambda x: x[1]["nll"])
    best_gs_rms = min((x for x in results if x[1]["gs_exact"]), key=lambda x: x[1]["rms"])
    best_desi = max((x for x in results if x[1]["gs_exact"] and x[1]["in_90"] >= 12),
                    key=lambda x: x[1]["desi_surv"], default=None)

    print("\n" + "=" * 98)
    print("SURVIVAL-OF-THE-FITTEST CHAMPIONS:")
    print(f"  1. Best OVERALL Empirical Log-Likelihood (NLL):     {best_nll[0]}  "
          f"(NLL={best_nll[1]['nll']:.2f}, {best_nll[1]['in_90']}/14 in 90%, DESI={100*best_nll[1]['desi_surv']:.1f}%)")
    print(f"  2. Best EXACT ANOMALY-CONSISTENT (NLL):             {best_gs_nll[0]}  "
          f"(NLL={best_gs_nll[1]['nll']:.2f}, {best_gs_nll[1]['in_90']}/14 in 90%, DESI={100*best_gs_nll[1]['desi_surv']:.1f}%)")
    print(f"  3. Best EXACT ANOMALY-CONSISTENT (Median RMS):      {best_gs_rms[0]}  "
          f"(RMS={best_gs_rms[1]['rms']:.4f}, {best_gs_rms[1]['in_90']}/14 in 90%, DESI={100*best_gs_rms[1]['desi_surv']:.1f}%)")
    if best_desi:
        print(f"  4. Best DESI SURVIVOR (exact GS & >=12/14 in 90%):  {best_desi[0]}  "
              f"(DESI={100*best_desi[1]['desi_surv']:.1f}%, med sum={best_desi[1]['med_sum']:.4f} eV)")
    print("=" * 98)
    print("Note: DESI < 0.072 eV is the LCDM 95% CL bound (relaxes to ~0.11-0.13 eV in w0waCDM).")


if __name__ == "__main__":
    main()
