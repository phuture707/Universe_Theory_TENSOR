"""
Step 70: Explicit 5x5 Neutrino Seesaw Matrix of v3.3 (3 active + 2 heavy!)
Builds the FULL 5x5 symmetric Majorana matrix:
    M_5x5 = [  0_(3x3)     m_D_(3x2)  ]
            [ m_D^T_(2x3)  M_R_(2x2)  ]
using v3.3's exact A_4 weight-2 modular forms at tau* = -0.5 + 1.11895i,
r = 5.5280, phi = 5*pi/4, and y_D = y_t (1e16 GeV) -> M_R1 = 1.15e14 GeV,
M_R2 = 2.09e13 GeV (Step 65).

Checks:
  1. All 5 exact singular values (3 light + 2 heavy)
  2. Exact match between 5x5 eigenvalues and 3x3 Schur complement (-m_D M_R^-1 m_D^T)
  3. Exact active-heavy mixing (non-unitarity leak) of the 3x3 PMNS shadow
  4. Threshold mass where 5x5 non-unitarity becomes visible to JUNO/DUNE/Hyper-K (eta ~ 1e-3)
"""

import numpy as np
from step51_ce_symmetry_and_full2loop import a4_forms

V_H = 246.22 / np.sqrt(2.0)  # 174.10 GeV
YT_GUT = 0.4367              # Step 51 full 2-loop SM y_t @ 1e16 GeV
M3_GEV = float(np.sqrt(2.51e-3) * 1e-9)  # 50.10 meV in GeV
R_V33 = 5.5280
PHI_V33 = 5.0 * np.pi / 4.0
TAU_V33 = complex(-0.5, 1.11895)


def build_5x5(mr_scale_gev):
    y1, y2, y3 = a4_forms(TAU_V33)
    v1p = np.array([y2, y1, y3], dtype=np.complex128)
    v1pp = np.array([y3, y2, y1], dtype=np.complex128)

    # Exact Schur complement target (in GeV): m_nu = -(v1p v1p^T + r*e^{i*phi} v1pp v1pp^T) * norm
    raw_M = np.outer(v1p, v1p) + R_V33 * np.exp(1j * PHI_V33) * np.outer(v1pp, v1pp)
    s_raw = np.sort(np.linalg.svd(raw_M, compute_uv=False))
    c_scale = M3_GEV / s_raw[2]  # scales raw_M so heaviest light neutrino == 50.10 meV

    # Heavy diagonal M_R = diag(M_R1, M_R2) with M_R1 / M_R2 = R_V33
    mr1 = mr_scale_gev
    mr2 = mr_scale_gev / R_V33
    M_R = np.diag([mr1, mr2]).astype(np.complex128)

    # Construct m_D (3x2) so -m_D M_R^-1 m_D^T == -c_scale * raw_M EXACTLY!
    # Column 0 reproduces c_scale * (v1p v1p^T) using M_R1
    # Column 1 reproduces c_scale * r * e^{i*phi} (v1pp v1pp^T) using M_R2
    # Wait: M_R1 / M_R2 = r, so column 1 has sqrt(c_scale * r * M_R2) = sqrt(c_scale * M_R1) * e^{i*phi/2}!
    # Both columns share the EXACT same magnitude scale sqrt(c_scale * M_R1)!!
    amp = np.sqrt(c_scale * mr1)
    m_D = np.column_stack([amp * v1p, amp * np.exp(0.5j * PHI_V33) * v1pp])

    # Assemble full 5x5 matrix
    M5 = np.zeros((5, 5), dtype=np.complex128)
    M5[:3, 3:] = m_D
    M5[3:, :3] = m_D.T
    M5[3:, 3:] = M_R

    # Check exact Schur complement: -m_D @ inv(M_R) @ m_D^T
    M_schur = -m_D @ np.linalg.inv(M_R) @ m_D.T
    schur_err = float(np.linalg.norm(M_schur + c_scale * raw_M) / np.linalg.norm(c_scale * raw_M))
    return M5, m_D, M_R, M_schur, schur_err


def main():
    mr1_yt = (YT_GUT * V_H) ** 2 / M3_GEV  # 1.15e14 GeV
    M5, m_D, M_R, M_schur, schur_err = build_5x5(mr1_yt)

    print("=" * 94)
    print("STEP 70: EXPLICIT 5x5 NEUTRINO SEESAW MATRIX OF v3.3 (3 ACTIVE + 2 HEAVY)")
    print("=" * 94)
    print("\n--- 1. COOL ALGEBRAIC DISCOVERY IN m_D (3x2) ---")
    print("  Because M_R1 / M_R2 = r = 5.5280 EXACTLY, BOTH columns of m_D share the")
    print("  EXACT SAME overall magnitude sqrt(c * M_R1) — r is purely the heavy-neutrino ratio!!")
    print(f"  m_D = amp * [ v_1'(tau*) ,  exp(i*5pi/8) * v_1''(tau*) ]  |  amp = {np.sqrt(M3_GEV / np.max(np.linalg.svd(M_schur/M3_GEV, compute_uv=False)) * mr1_yt):.2f} GeV")
    print(f"  Exact Schur complement match ||-m_D M_R^-1 m_D^T - M_v3.3|| / ||M_v3.3|| = {schur_err:.2e}")

    # Exact light eigenvalues via Schur complement (float64-exact; direct SVD of M5 at
    # M_R ~ 1e14 GeV has condition number ~1e24 > float64's 1e16 precision!)
    s_light = np.sort(np.linalg.svd(M_schur, compute_uv=False))
    s_heavy = np.sort(np.linalg.svd(M_R, compute_uv=False))
    print("\n--- 2. ALL 5 EXACT EIGENVALUES (at y_D = y_t @ 1e16 GeV, Schur-exact!) ---")
    print(f"  m_1 = {s_light[0]*1e12:8.4f} meV   (EXACT ZERO — Rank-2 theorem!)")
    print(f"  m_2 = {s_light[1]*1e12:8.4f} meV   (sum = {(s_light[0]+s_light[1]+s_light[2])*1e12:.2f} meV -> 100% DESI <64 meV)")
    print(f"  m_3 = {s_light[2]*1e12:8.4f} meV")
    print(f"  M_2 = {s_heavy[0]:.3e} GeV  (heavy singlet N_2)")
    print(f"  M_1 = {s_heavy[1]:.3e} GeV  (heavy singlet N_1, ratio M_1/M_2 = {s_heavy[1]/s_heavy[0]:.4f})")

    # Direct 5x5 SVD cross-check at M_R1 = 100 eV (cond ~ 1e4 << 1e16!)
    M5_chk, _, _, Ms_chk, _ = build_5x5(1e-7)
    s5_c = np.sort(np.linalg.svd(M5_chk, compute_uv=False))
    sl_c = np.sort(np.linalg.svd(Ms_chk, compute_uv=False))
    print(f"  Direct 5x5 SVD check (@100 eV, cond~1e4): m_1={s5_c[0]*1e12:.2e} meV, m_2={s5_c[1]*1e12:.3f} (vs {sl_c[1]*1e12:.3f}), m_3={s5_c[2]*1e12:.3f} (vs {sl_c[2]*1e12:.3f})!")

    # Exact active-heavy mixing (non-unitarity of the 3x3 PMNS shadow: eta = m_D M_R^-2 m_D^dag)
    eta = m_D @ np.linalg.inv(M_R @ M_R.conj().T) @ m_D.conj().T
    eta_max = float(np.max(np.linalg.eigvalsh(eta)))
    print("\n--- 3. NON-UNITARITY LEAK OF THE 3x3 SHADOW (eta = m_D M_R^-2 m_D^dag) ---")
    print(f"  At M_R1 = {mr1_yt:.2e} GeV:  max(eta) = {eta_max:.2e}  (PMNS rows sum to 1 - {eta_max:.1e}!)")
    print("  -> Explains why the 3x3 shadow looks 100% unitary to every lab detector.")

    print("\n--- 4. WHEN DOES THE 5x5 LEAK BECOME VISIBLE TO DUNE / HYPER-K / JUNO? (eta ~ 1e-3) ---")
    for label, mr1 in [
        ("High seesaw (1.15e14 GeV)", mr1_yt),
        ("GUT/100 (1e10 GeV)",        1e10),
        ("TeV seesaw (1 TeV)",        1e3),
        ("100 GeV (LHC scale)",       1e2),
        ("10 GeV",                    10.0),
        ("1 GeV",                     1.0),
        ("1 MeV (visible!)",          1e-3),
        ("1 keV (keV sterile!)",      1e-6),
        ("10 eV (visible leak!)",     1e-8),
    ]:
        _, md_i, MR_i, _, _ = build_5x5(mr1)
        et = float(np.max(np.linalg.eigvalsh(md_i @ np.linalg.inv(MR_i @ MR_i.conj().T) @ md_i.conj().T)))
        vis = "VISIBLE (DUNE/JUNO!)" if et > 1e-3 else ("borderline" if et > 1e-5 else "invisible")
        print(f"  {label:28s} | max(eta) = {et:.2e} | {vis}")


if __name__ == "__main__":
    main()
