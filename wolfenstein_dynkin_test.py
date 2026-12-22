"""
Step 10: 1-parameter Wolfenstein (3, 2, 0) + SU(5) Dynkin r = 3.0 test.

Follows Step 9's exact diagnosis:
  Equal steps (2, 1, 0) forced |V_us| ~ |V_cb| ~ 0.11, whereas nature has
  |V_us| = 0.225 ~ 5 x |V_cb|.

So we test the EXACT same 1-parameter SU(5) Dynkin rule (r = T(10)/T(5b) = 3.0)
with the classic Wolfenstein charge assignment (3, 2, 0) on the 10 leg:

  Model A (1 param: lam, pure Dynkin r = 3.0):
    w_10 = (lam^3,     lam^2,     1)
    w_5b = (lam^(3/3), lam^(2/3), 1)  =  (lam, lam^(2/3), 1)

  Model B (1 param: lam, integer FN charges: 10=(3,2,0), 5b=(1,0,0)):
    w_10 = (lam^3, lam^2, 1)
    w_5b = (lam,   1,     1)

  Model C (Model B + classic zero-parameter Georgi-Jarlskog factor of 3
           on the (2,2) entry of Y_e relative to Y_d).
"""

import numpy as np
from dynkin_3_deep_test import (
    random_c, svd_left, koide_q_batch, nf_batch,
    median_rms_score, nf_to_no_m1,
)
from neutrino_probe import DM2_21, DM2_31_NO


def sim_weights(w_10: np.ndarray, w_5b: np.ndarray, gj_factor: float = 1.0,
                n: int = 25000, seed: int = 1010) -> dict:
    rng = np.random.default_rng(seed)

    Yu = random_c(rng, n) * np.outer(w_10, w_10)[None, :, :]
    Yd = random_c(rng, n) * np.outer(w_10, w_5b)[None, :, :]
    C_e = random_c(rng, n)
    if gj_factor != 1.0:
        # Classic Georgi-Jarlskog SU(5) Clebsch factor of 3 on (2,2) of Y_e
        C_e[:, 1, 1] *= gj_factor
    Ye = C_e * np.outer(w_5b, w_10)[None, :, :]
    Mv = random_c(rng, n, sym=True) * np.outer(w_5b, w_5b)[None, :, :]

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


def print_table(title: str, w_10, w_5b, sim: dict):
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
    print("\n" + "=" * 86)
    print(title)
    print(f"  w_10 = {np.round(w_10, 5)}   w_5b = {np.round(w_5b, 5)}")
    print(f"  Symmetric median RMS score (13 obs) = {median_rms_score(sim):.4f}")
    print("-" * 86)
    print(f"{'Observable':<18} | {'SM @1e16':>10} | {'Model Med':>10} | {'IQR (25%-75%)':>20} | {'In IQR?':>7}")
    print("-" * 86)
    in_iqr = 0
    for lbl, tgt, arr in rows:
        med = np.median(arr)
        q25, q75 = np.percentile(arr, [25, 75])
        ok = q25 <= tgt <= q75
        if ok:
            in_iqr += 1
        print(f"{lbl:<18} | {tgt:10.5f} | {med:10.5f} | {q25:9.5f} - {q75:8.5f} | {'YES' if ok else 'no':>7}")
    print("-" * 86)
    print(f"  Observables inside central 50% (IQR): {in_iqr} / {len(rows)}")
    nf_med = float(np.median(sim["nf_v"]))
    res = nf_to_no_m1(nf_med)
    if res is not None:
        print(f"  NO prediction from median ||k||*/||k||F={nf_med:.4f}: "
              f"m_1 = {res[0]:.5f} eV, sum(m_nu) = {res[1]:.4f} eV")
    else:
        print(f"  NO median ||k||*/||k||F={nf_med:.4f} (below NO m1=0 floor 1.1550)")


def main():
    print("=" * 86)
    print("STEP 10: 1-PARAMETER WOLFENSTEIN (3, 2, 0) + SU(5) DYNKIN r = 3.0")
    print("=" * 86)

    lam_grid = np.linspace(0.14, 0.30, 17)

    # Scan Model A (pure Dynkin r = 3.0)
    best_a = min(
        ((median_rms_score(sim_weights(np.array([l**3, l**2, 1.0]),
                                       np.array([l, l**(2/3), 1.0]), n=6000)), l)
         for l in lam_grid),
        key=lambda t: t[0],
    )
    # Scan Model B (integer FN charges: 10=(3,2,0), 5b=(1,0,0))
    best_b = min(
        ((median_rms_score(sim_weights(np.array([l**3, l**2, 1.0]),
                                       np.array([l, 1.0, 1.0]), n=6000)), l)
         for l in lam_grid),
        key=lambda t: t[0],
    )
    # Scan Model C (Model B + Georgi-Jarlskog factor 3 on (2,2) of Y_e)
    best_c = min(
        ((median_rms_score(sim_weights(np.array([l**3, l**2, 1.0]),
                                       np.array([l, 1.0, 1.0]), gj_factor=3.0, n=6000)), l)
         for l in lam_grid),
        key=lambda t: t[0],
    )

    print(f"  Model A (Dynkin r=3.0,   10=(3,2,0), 5b=(1, 2/3, 0)): best lam* = {best_a[1]:.3f}  (RMS = {best_a[0]:.4f})")
    print(f"  Model B (Integer FN,     10=(3,2,0), 5b=(1,   0, 0)): best lam* = {best_b[1]:.3f}  (RMS = {best_b[0]:.4f})")
    print(f"  Model C (Model B + GJ=3, 10=(3,2,0), 5b=(1,   0, 0)): best lam* = {best_c[1]:.3f}  (RMS = {best_c[0]:.4f})")

    la = best_a[1]
    w10_a, w5b_a = np.array([la**3, la**2, 1.0]), np.array([la, la**(2/3), 1.0])
    print_table(f"MODEL A: Pure Dynkin r=3.0  (lam* = {la:.3f}, 1 param)", w10_a, w5b_a,
                sim_weights(w10_a, w5b_a, n=25000, seed=101))

    lb = best_b[1]
    w10_b, w5b_b = np.array([lb**3, lb**2, 1.0]), np.array([lb, 1.0, 1.0])
    print_table(f"MODEL B: Integer FN 10=(3,2,0), 5b=(1,0,0)  (lam* = {lb:.3f}, 1 param)", w10_b, w5b_b,
                sim_weights(w10_b, w5b_b, n=25000, seed=102))

    lc = best_c[1]
    w10_c, w5b_c = np.array([lc**3, lc**2, 1.0]), np.array([lc, 1.0, 1.0])
    print_table(f"MODEL C: Model B + Georgi-Jarlskog factor 3  (lam* = {lc:.3f}, 1 param)", w10_c, w5b_c,
                sim_weights(w10_c, w5b_c, gj_factor=3.0, n=25000, seed=103))


if __name__ == "__main__":
    main()
