"""
Step 27: LIVE DECEMBER 2026 SCORECARD
         (JUNO 207-day + DESI DR2 + NuFIT 6.0 + PDG 2026)

Scores our exact finalists directly against the latest published late-2026
measurements:
  - JUNO (207 live days, late 2026):
      sin^2 th12 = 0.3036 +/- 0.0064
      dm2_21     = (7.388 +/- 0.078)e-5 eV^2   =>  r_nu = 0.02943
      (Nature June 2026, 59.1 days: sin^2 th12 = 0.3092, dm2_21 = 7.50e-5)
  - DESI DR2 + CMB (Planck/ACT):
      LCDM (95% CL)    : sum(m_nu) < 64 meV  (Feldman-Cousins: < 53 meV)
      w0waCDM (95% CL) : sum(m_nu) < 163 meV (>3 sigma preferred over LCDM!)
"""

import numpy as np
from dynkin_3_deep_test import random_c, svd_left, nf_batch
from discrete_flavor_nu_test import U_TBM
from observable_predictions import nf_to_m1

JUNO_S2_12 = 0.3036
JUNO_S2_12_ERR = 0.0064
JUNO_DM2_21 = 7.388e-5
DM2_31_NO = 2.51e-3
JUNO_R_NU = JUNO_DM2_21 / DM2_31_NO


def score_model(name, LL, eR, lam, gj=3.0, use_tbm=False, n=50000, seed=2727):
    rng = np.random.default_rng(seed)
    mk = lambda ex: np.array([lam**p for p in ex], dtype=np.float64)
    Ce = random_c(rng, n)
    Ce[:, 1, 1] *= gj
    Ye = Ce * np.outer(mk(LL), mk(eR))[None, :, :]
    _, Ue = svd_left(Ye)

    Cv = random_c(rng, n, sym=True)
    Mv = Cv * np.outer(mk(LL), mk(LL))[None, :, :]
    sv, Uv = svd_left(Mv)

    if use_tbm:
        U_p = np.abs(np.einsum("nji,jk->nik", Ue.conj(), U_TBM))
    else:
        U_p = np.abs(np.einsum("nji,njk->nik", Ue.conj(), Uv))

    s2_13 = np.clip(U_p[:, 0, 2] ** 2, 0.0, 1.0)
    c2_13 = np.maximum(1.0 - s2_13, 1e-300)
    s2_12 = np.clip(U_p[:, 0, 1] ** 2 / c2_13, 0.0, 1.0)

    sv2 = sv ** 2
    r_nu = (sv2[:, 1] - sv2[:, 0]) / np.maximum(sv2[:, 2] - sv2[:, 0], 1e-300)

    nf = nf_batch(sv)
    m1 = nf_to_m1(nf)
    s_sum_meV = (m1 + np.sqrt(m1**2 + JUNO_DM2_21) + np.sqrt(m1**2 + DM2_31_NO)) * 1000.0

    # JUNO 207-day pull (in units of model spread)
    s12_med = float(np.median(s2_12))
    s12_q05, s12_q95 = np.percentile(s2_12, [5, 95])
    juno_s12_ok = s12_q05 <= JUNO_S2_12 <= s12_q95

    r_med = float(np.median(r_nu))
    desi_lcdm = float(np.mean(s_sum_meV < 64.0))
    desi_w0wa = float(np.mean(s_sum_meV < 163.0))

    print(f"{name:<26} | {s12_med:6.3f} ({'IN' if juno_s12_ok else 'no'}) | "
          f"{r_med:6.4f} | {np.median(s_sum_meV):5.1f} meV | "
          f"{100*desi_lcdm:5.1f}% | {100*desi_w0wa:5.1f}%")


def main():
    print("=" * 98)
    print("STEP 27: LIVE DECEMBER 2026 SCORECARD (JUNO 207-DAY + DESI DR2 LCDM & w0waCDM)")
    print("=" * 98)
    print(f"JUNO 207-day targets : sin^2 th12 = {JUNO_S2_12:.4f} +/- {JUNO_S2_12_ERR:.4f} | "
          f"r_nu = dm2_21/dm2_31 = {JUNO_R_NU:.5f}")
    print(f"DESI DR2 + CMB 95% CL: LCDM < 64 meV  |  w0waCDM < 163 meV  (>3 sigma preferred!)\n")

    print(f"{'Model':<26} | {'s2_12 (90%)':^11} | {'r_nu':>6} | {'sum m_v':>9} | {'LCDM<64':>6} | {'w0wa<163':>8}")
    print("-" * 98)

    cases = [
        ("8.  Dynkin (2,1,0)",         (2/3,1/3,0), (2,1,0), 0.08, 1.0, False),
        ("13J 12G+LL(1,1/2,0)",        (1,0.5,0),   (4,2,0), 0.21, 3.0, False),
        ("14C 5:1 (16:16:16)",         (1,0,0),     (3,2,0), 0.18, 3.0, False),
        ("11F 6:1 (19:19:19)",         (1,0,0),     (4,2,0), 0.22, 3.0, False),
        ("15C 7:1 (22:22:22)",         (1,0,0),     (5,2,0), 0.26, 3.0, False),
        ("14C 5:1 + TBM (Step 21)",    (1,0,0),     (3,2,0), 0.18, 3.0, True),
        ("11F 6:1 + TBM (Step 21)",    (1,0,0),     (4,2,0), 0.22, 3.0, True),
        ("15C 7:1 + TBM (Step 21)",    (1,0,0),     (5,2,0), 0.26, 3.0, True),
    ]
    for i, args in enumerate(cases):
        score_model(*args, n=50000, seed=2700 + i)

    print("\n" + "=" * 98)
    print("Note: JUNO's 207-day sin^2 th12 dropped slightly from 0.3092 -> 0.3036, which moves")
    print("even closer to the TBM Solar Sum Rule region (away from 1/3 = 0.3333 -> cos d < 0)!")
    # Exact updated Solar Sum Rule at JUNO 207-day!
    s12, c12 = np.sqrt(JUNO_S2_12), np.sqrt(1.0 - JUNO_S2_12)
    s13 = np.sqrt(0.0220)
    cos_d = (JUNO_S2_12 - 1.0 / 3.0) / (np.sqrt(2.0) * s13 * s12 * c12)
    d_deg = np.degrees(np.arccos(np.clip(cos_d, -1.0, 1.0)))
    print(f"Updated Solar Sum Rule (JUNO 207-day): cos(delta_CP) = {cos_d:+.4f}  ==>  "
          f"delta_CP ~ {d_deg:.1f}° or {360-d_deg:.1f}°!")
    print("=" * 98)


if __name__ == "__main__":
    main()
