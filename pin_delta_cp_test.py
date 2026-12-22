"""
Step 23: Attacking the Step 22 Caveat — What Tightens cos(delta_CP)?

In Step 22, full 3x3 U_e @ U_TBM centered dead-on maximal CP violation
(delta_CP ~ 90/270 deg), BUT the IQR of cos(delta_CP) stayed broad
(-0.74 to +0.74) because U_e carried a sizable random 2-3 rotation.

Here we run four clean diagnostic tests (n = 200,000 universes where needed):
  A. Quick exact test of the two competing scales for theta_12^e:
       - Cabibbo scale:    sin(theta_C) / sqrt(2)   vs  sin(theta_13)
       - Lepton-GST scale: sqrt(m_e/m_mu) / sqrt(2) vs  sin(theta_13)
  B. Pure 1-2 rotation (theta_23^e = 0) on U_TBM:
       verify that removing the 2-3 angle collapses cos(delta_CP) straight
       onto the exact Solar Sum Rule value -0.262 (delta_CP ~ 105 / 255 deg)!
  C. Mildly suppressed 2-3 rotation (|U_e[1,2]| < 0.10 and < 0.05):
       measure exactly how tightly cos(delta_CP) sharpens as theta_23^e shrinks.
  D. Conditioning our 6:1 pure SU(5) model (19:19:19, lam=0.22) on the ACTUAL
     charged-lepton mass ratios (m_e/m_mu, m_mu/m_tau) + NuFIT 6.0 angles
     to see if real charged-lepton masses naturally sharpen delta_CP!
"""

import numpy as np
from dynkin_3_deep_test import random_c, svd_left
from discrete_flavor_nu_test import U_TBM
from brutal_deluxe_tournament import S2_12_V6, S2_13_V6, S2_23_V6


def extract_pmns_obs(U: np.ndarray):
    Ua = np.abs(U)
    s2_13 = np.clip(Ua[:, 0, 2] ** 2, 0.0, 1.0)
    c2_13 = np.maximum(1.0 - s2_13, 1e-300)
    s2_12 = np.clip(Ua[:, 0, 1] ** 2 / c2_13, 0.0, 1.0)
    s2_23 = np.clip(Ua[:, 1, 2] ** 2 / c2_13, 0.0, 1.0)

    J = np.imag(U[:, 0, 1] * U[:, 1, 2] * np.conj(U[:, 0, 2]) * np.conj(U[:, 1, 1]))
    s12, c12 = np.sqrt(s2_12), np.sqrt(1.0 - s2_12)
    s23, c23 = np.sqrt(s2_23), np.sqrt(1.0 - s2_23)
    s13, c13 = np.sqrt(s2_13), np.sqrt(c2_13)

    num_c = (Ua[:, 1, 0] ** 2) - (s12**2 * c23**2 + c12**2 * s23**2 * s13**2)
    den_c = 2.0 * s12 * c12 * s23 * c23 * s13
    cos_d = np.clip(num_c / np.maximum(den_c, 1e-300), -1.0, 1.0)
    return s2_12, s2_23, s2_13, cos_d, np.abs(J)


def summarize(label: str, cos_d: np.ndarray, s2_23: np.ndarray, J_abs: np.ndarray):
    if len(cos_d) < 5:
        print(f"  {label:<38} | n={len(cos_d):4d} (too few samples)")
        return
    q25, q50, q75 = np.percentile(cos_d, [25, 50, 75])
    iqr_w = q75 - q25
    d_med = np.degrees(np.arccos(np.clip(q50, -1.0, 1.0)))
    print(f"  {label:<38} | n={len(cos_d):5d} | cos(d)={q50:+.3f} [{q25:+.2f},{q75:+.2f}] "
          f"(W={iqr_w:.2f}) | d~{d_med:3.0f}°/{360-d_med:3.0f}° | s2_23={np.median(s2_23):.3f} | |J|={np.median(J_abs):.4f}")


def main():
    print("=" * 102)
    print("STEP 23: ATTACKING THE STEP 22 CAVEAT — WHAT TIGHTENS cos(delta_CP)?")
    print("=" * 102)

    # --- Test A: theta_12^e scale ---
    sin_th13 = np.sqrt(S2_13_V6)
    sin_thC = 0.22434
    sqrt_me_mmu = np.sqrt(0.004737)
    print("\nTEST A — Origin of the reactor angle sin(theta_13) = 0.1483 (NuFIT 6.0):")
    print(f"  Cabibbo hypothesis   sin(th_C)/sqrt(2)    = {sin_thC/np.sqrt(2):.4f}  "
          f"(error = {100*abs(sin_thC/np.sqrt(2)-sin_th13)/sin_th13:.1f}%!)")
    print(f"  Lepton-GST hypothesis sqrt(m_e/m_mu)/sq2  = {sqrt_me_mmu/np.sqrt(2):.4f}  "
          f"(error = {100*abs(sqrt_me_mmu/np.sqrt(2)-sin_th13)/sin_th13:.1f}% — RULED OUT!)")

    # --- Test B: Pure 1-2 charged-lepton rotation (theta_23^e = 0) ---
    print("\nTEST B — Pure 1-2 charged-lepton rotation (theta_23^e = 0, theta_12^e = Cabibbo):")
    rng = np.random.default_rng(2301)
    n_b = 100000
    th12_e = np.arcsin(np.clip(sin_thC + rng.normal(0, 0.015, size=n_b), 0.05, 0.40))
    phi = rng.uniform(0.0, 2.0 * np.pi, size=n_b)
    c, s = np.cos(th12_e), np.sin(th12_e)
    Ue_12 = np.zeros((n_b, 3, 3), dtype=np.complex128)
    Ue_12[:, 0, 0] = c
    Ue_12[:, 0, 1] = s * np.exp(1j * phi)
    Ue_12[:, 1, 0] = -s * np.exp(-1j * phi)
    Ue_12[:, 1, 1] = c
    Ue_12[:, 2, 2] = 1.0
    U_b = np.einsum("nji,jk->nik", Ue_12.conj(), U_TBM)
    s2_12, s2_23, s2_13, cos_d, J_abs = extract_pmns_obs(U_b)
    mask_b = (s2_12 >= 0.275) & (s2_12 <= 0.345) & (s2_13 >= 0.0203) & (s2_13 <= 0.0241)
    summarize("Pure 1-2 (theta_23^e = 0, Cabibbo)", cos_d[mask_b], s2_23[mask_b], J_abs[mask_b])

    # --- Test C: Full 6:1 pure SU(5) (19:19:19, lam=0.22) with increasing 2-3 suppression ---
    print("\nTEST C — Full 6:1 pure SU(5) (19:19:19, lam=0.22, n=250,000) conditioned on |U_e[1,2]|:")
    rng = np.random.default_rng(2302)
    n_c = 250000
    lam = 0.22
    w_LL = np.array([lam, 1.0, 1.0])
    w_eR = np.array([lam**4, lam**2, 1.0])
    Ce = random_c(rng, n_c)
    Ce[:, 1, 1] *= 3.0
    Ye = Ce * np.outer(w_LL, w_eR)[None, :, :]
    se, Ue = svd_left(Ye)
    U_c = np.einsum("nji,jk->nik", Ue.conj(), U_TBM)
    s2_12, s2_23, s2_13, cos_d, J_abs = extract_pmns_obs(U_c)
    ue23 = np.abs(Ue[:, 1, 2])
    m_mu_tau = se[:, 1] / np.maximum(se[:, 2], 1e-300)
    m_e_mu = se[:, 0] / np.maximum(se[:, 1], 1e-300)

    base = (s2_12 >= 0.275) & (s2_12 <= 0.345) & (s2_13 >= 0.0203) & (s2_13 <= 0.0241)
    summarize("Full 3x3 (unrestricted U_e[1,2])", cos_d[base], s2_23[base], J_abs[base])
    m1 = base & (ue23 < 0.20)
    summarize("Full 3x3 (|U_e[1,2]| < 0.20)", cos_d[m1], s2_23[m1], J_abs[m1])
    m2 = base & (ue23 < 0.10)
    summarize("Full 3x3 (|U_e[1,2]| < 0.10)", cos_d[m2], s2_23[m2], J_abs[m2])
    m3 = base & (ue23 < 0.05)
    summarize("Full 3x3 (|U_e[1,2]| < 0.05)", cos_d[m3], s2_23[m3], J_abs[m3])

    # --- Test D: Conditioning on REAL charged-lepton mass ratios too ---
    print("\nTEST D — Conditioning 6:1 pure SU(5) on REAL charged-lepton masses too:")
    mass_ok = (m_mu_tau >= 0.04) & (m_mu_tau <= 0.08) & (m_e_mu >= 0.0025) & (m_e_mu <= 0.0085)
    md = base & mass_ok
    summarize("Real (m_e/m_mu, m_mu/m_tau) + 3sig", cos_d[md], s2_23[md], J_abs[md])
    md2 = md & (ue23 < 0.20)
    summarize("Real masses + |U_e[1,2]| < 0.20", cos_d[md2], s2_23[md2], J_abs[md2])

    print("\n" + "=" * 102)
    print("Note: IQR width W = Q75 - Q25 measures sharpness (0.00 = razor sharp, ~1.4 = broad).")
    print("=" * 102)


if __name__ == "__main__":
    main()
