"""
Step 9: Deep, tight-tolerance test of the 1-parameter SU(5) Dynkin-ratio
ansatz (r = T(10)/T(5bar) = 3.0) against ALL individual Standard Model
mass ratios, CKM angles, PMNS angles, Koide Q_e width, and neutrino m_1.

Model (1 free parameter: eps):
  w_10 (Q_L, u_R, e_R) = (eps^2,      eps,      1)
  w_5b (d_R, L_L)      = (eps^(2/r),  eps^(1/r), 1),  r = 3.0

Also compares against r = 2.0 (tensor rank) and r = inf (pure flat 5bar)
so we don't cherry-pick a single model.
"""

import numpy as np
from scipy.optimize import brentq
from neutrino_probe import DM2_21, DM2_31_NO, DM2_32_IO
from tensor_cost_probe import shape_metrics


def random_c(rng: np.random.Generator, n: int, sym: bool = False) -> np.ndarray:
    A = (rng.normal(size=(n, 3, 3)) + 1j * rng.normal(size=(n, 3, 3))) / np.sqrt(2.0)
    if sym:
        return 0.5 * (A + np.transpose(A, (0, 2, 1)))
    return A


def svd_left(M: np.ndarray):
    """Return sorted ascending singular values s and left unitary U (M M^dag)."""
    H = np.einsum("nij,nkj->nik", M, M.conj())
    w, U = np.linalg.eigh(H)
    s = np.sqrt(np.maximum(w, 0.0))
    return s, U


def koide_q_batch(s: np.ndarray) -> np.ndarray:
    sq = np.sqrt(np.maximum(s, 0.0))
    return np.sum(s, axis=1) / np.maximum(np.sum(sq, axis=1) ** 2, 1e-300)


def nf_batch(s: np.ndarray) -> np.ndarray:
    sh = s / np.maximum(np.linalg.norm(s, axis=1, keepdims=True), 1e-300)
    return np.sum(sh, axis=1)


def simulate(eps: float, r: float, n: int = 25000, seed: int = 909) -> dict:
    rng = np.random.default_rng(seed)
    w_10 = np.array([eps**2, eps, 1.0])
    if np.isinf(r):
        w_5b = np.array([1.0, 1.0, 1.0])
    else:
        e5 = eps ** (1.0 / r)
        w_5b = np.array([e5**2, e5, 1.0])

    Yu = random_c(rng, n) * np.outer(w_10, w_10)[None, :, :]
    Yd = random_c(rng, n) * np.outer(w_10, w_5b)[None, :, :]
    Ye = random_c(rng, n) * np.outer(w_5b, w_10)[None, :, :]
    Mv = random_c(rng, n, sym=True) * np.outer(w_5b, w_5b)[None, :, :]

    su, Uu = svd_left(Yu)
    sd, Ud = svd_left(Yd)
    se, Ue = svd_left(Ye)
    sv, Uv = svd_left(Mv)

    V_ckm = np.abs(np.einsum("nji,njk->nik", Uu.conj(), Ud))
    U_pmns = np.abs(np.einsum("nji,njk->nik", Ue.conj(), Uv))

    # Extract standard PMNS angles from |U|
    s2_13 = np.clip(U_pmns[:, 0, 2] ** 2, 0.0, 1.0)
    c2_13 = np.maximum(1.0 - s2_13, 1e-300)
    s2_12 = np.clip(U_pmns[:, 0, 1] ** 2 / c2_13, 0.0, 1.0)
    s2_23 = np.clip(U_pmns[:, 1, 2] ** 2 / c2_13, 0.0, 1.0)

    # Solar/atmospheric mass-squared ratio (assuming NO ordering)
    sv2 = sv ** 2
    r_nu = (sv2[:, 1] - sv2[:, 0]) / np.maximum(sv2[:, 2] - sv2[:, 0], 1e-300)

    I3 = np.eye(3)[None, :, :]
    ckm_d = np.linalg.norm(V_ckm - I3, axis=(1, 2))
    pmns_d = np.linalg.norm(U_pmns - I3, axis=(1, 2))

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
        "nf_u": nf_batch(su),
        "nf_d": nf_batch(sd),
        "nf_e": nf_batch(se),
        "nf_v": nf_batch(sv),
        "ckm_d": ckm_d,
        "pmns_d": pmns_d,
        "q_e": koide_q_batch(se),
    }


# SM @1e16 GeV log-targets (strictly symmetric score across all 13 observables!)
TARGETS_LOG = {
    "mc_mt":    np.log10(0.003166),
    "mu_mc":    np.log10(0.002052),
    "ms_mb":    np.log10(0.021232),
    "md_ms":    np.log10(0.050238),
    "mmu_mtau": np.log10(0.058823),
    "me_mmu":   np.log10(0.004737),
    "V_us":     np.log10(0.22543),
    "V_cb":     np.log10(0.04770),
    "V_ub":     np.log10(0.00419),
    "r_nu":     np.log10(DM2_21 / DM2_31_NO),
}
TARGETS_LIN = {
    "s2_12": 0.303,
    "s2_23": 0.572,
    "s2_13": 0.0220,
}


def median_rms_score(sim: dict) -> float:
    """Symmetric RMS error of model medians vs. actual SM @1e16 (dex for ratios, norm for angles)."""
    errs = []
    for k, tgt in TARGETS_LOG.items():
        med = np.median(sim[k])
        errs.append(np.log10(max(med, 1e-300)) - tgt)
    for k, tgt in TARGETS_LIN.items():
        med = np.median(sim[k])
        errs.append((med - tgt) / 0.15)  # ~15% natural scale for O(1) mixing
    return float(np.sqrt(np.mean(np.square(errs))))


def nf_to_no_m1(target_nf: float):
    def f(m1):
        m = np.array([m1, np.sqrt(m1**2 + DM2_21), np.sqrt(m1**2 + DM2_31_NO)])
        return shape_metrics(m)["nuc_frob"]
    if f(0.0) <= target_nf <= f(0.5):
        m1 = brentq(lambda x: f(x) - target_nf, 0.0, 0.5)
        s = m1 + np.sqrt(m1**2 + DM2_21) + np.sqrt(m1**2 + DM2_31_NO)
        return m1, s
    return None


def main():
    print("=" * 92)
    print("STEP 9: HIGH-RES 1-PARAMETER SCAN — ALL 13 INDIVIDUAL SM OBSERVABLES + KOIDE WIDTH")
    print("=" * 92)

    eps_grid = np.linspace(0.03, 0.14, 23)
    best_by_r = {}
    for label, r in [("Dynkin r=3.0", 3.0), ("Tensor r=2.0", 2.0), ("Flat5b r=inf", np.inf)]:
        best = None
        for eps in eps_grid:
            sim = simulate(eps, r, n=8000, seed=909)
            sc = median_rms_score(sim)
            if best is None or sc < best[0]:
                best = (sc, eps)
        best_by_r[label] = (r, best[1], best[0])
        print(f"  {label:<14}: best eps* = {best[1]:.4f}  (symmetric median RMS score = {best[0]:.4f})")

    # High-stat evaluation of Dynkin r=3.0 at its exact best-fit eps*
    _, eps_star, _ = best_by_r["Dynkin r=3.0"]
    print("\n" + "=" * 92)
    print(f"DEEP CHECK: SU(5) DYNKIN r = 3.0 AT eps* = {eps_star:.4f} (n = 25,000 random Universes)")
    print(f"  w_10 = {np.round([eps_star**2, eps_star, 1.0], 5)}")
    e5 = eps_star ** (1.0 / 3.0)
    print(f"  w_5b = {np.round([e5**2, e5, 1.0], 5)}")
    print("=" * 92)

    sim = simulate(eps_star, 3.0, n=25000, seed=42)
    rows = [
        ("m_c / m_t",        0.003166, sim["mc_mt"]),
        ("m_u / m_c",        0.002052, sim["mu_mc"]),
        ("m_s / m_b",        0.021232, sim["ms_mb"]),
        ("m_d / m_s",        0.050238, sim["md_ms"]),
        ("m_mu / m_tau",     0.058823, sim["mmu_mtau"]),
        ("m_e / m_mu",       0.004737, sim["me_mmu"]),
        ("|V_us|",           0.22543,  sim["V_us"]),
        ("|V_cb|",           0.04770,  sim["V_cb"]),
        ("|V_ub|",           0.00419,  sim["V_ub"]),
        ("PMNS sin^2 th12",  0.303,    sim["s2_12"]),
        ("PMNS sin^2 th23",  0.572,    sim["s2_23"]),
        ("PMNS sin^2 th13",  0.0220,   sim["s2_13"]),
        ("dm2_21 / dm2_31",  0.0296,   sim["r_nu"]),
        ("Koide Q_e",        0.66793,  sim["q_e"]),
    ]

    print(f"{'Observable':<18} | {'SM @1e16':>10} | {'Model Med':>10} | {'IQR (25%-75%)':>20} | {'In IQR?':>7}")
    print("-" * 80)
    in_iqr = 0
    for lbl, tgt, arr in rows:
        med = np.median(arr)
        q25, q75 = np.percentile(arr, [25, 75])
        ok = q25 <= tgt <= q75
        if ok:
            in_iqr += 1
        print(f"{lbl:<18} | {tgt:10.5f} | {med:10.5f} | {q25:9.5f} - {q75:8.5f} | {'YES' if ok else 'no':>7}")
    print("-" * 80)
    print(f"  Observables landing inside the model's central 50% (IQR): {in_iqr} / {len(rows)}")

    # Koide distribution width check
    qe = sim["q_e"]
    print("\nKOIDE Q_e DISTRIBUTION CHECK:")
    print(f"  Median = {np.median(qe):.5f}, Mean = {np.mean(qe):.5f}, Std = {np.std(qe):.5f}")
    print(f"  P(|Q_e - 2/3| < 0.005) = {100*np.mean(np.abs(qe - 2.0/3.0) < 0.005):.2f}%")
    print(f"  P(|Q_e - 2/3| < 0.020) = {100*np.mean(np.abs(qe - 2.0/3.0) < 0.020):.2f}%")

    # Neutrino mass m_1 prediction from model's ||k||*/||k||F
    nf_med = float(np.median(sim["nf_v"]))
    nf_25, nf_75 = np.percentile(sim["nf_v"], [25, 75])
    print("\nNEUTRINO MASS PREDICTION FROM r = 3.0 (Normal Ordering):")
    print(f"  Model ||k||*/||k||F: median = {nf_med:.4f} (IQR {nf_25:.4f} - {nf_75:.4f})")
    for lbl, val in [("Q25", nf_25), ("Median", nf_med), ("Q75", nf_75)]:
        res = nf_to_no_m1(val)
        if res is None:
            print(f"    {lbl:<6} ({val:.4f}): below NO m1=0 minimum (1.1550)")
        else:
            print(f"    {lbl:<6} ({val:.4f}): m_1 = {res[0]:.5f} eV, sum(m_nu) = {res[1]:.4f} eV")


if __name__ == "__main__":
    main()
