"""
Step 65: Perturbative Sweep of Heavy SU(6) / Seesaw Scales (v3.3)
Sweeps Dirac neutrino coupling y_D across the entire perturbative window
[0.01, sqrt(4*pi)] and checks:
  1. Exact M_R1 and M_R2 (= M_R1 / 5.5280) implied by m_3 = 50.10 meV
  2. Davidson-Ibarra thermal leptogenesis lower bound (M_R >= ~1e9 GeV)
  3. Sub-GUT / sub-Planck consistency (M_R <= M_GUT ~ 1e16 GeV)
  4. Whether ANY natural coupling inside v3.3 (lam_DSW, y_t, g_GUT, 1.0)
     simultaneously lands inside BOTH leptogenesis AND sub-GUT windows!
  5. Also prints the exact v3.3 heavy SU(6) flavon & vector-like pair scales.
"""

import numpy as np

V_EW = 246.22          # GeV
M_PL = 2.435e18        # Reduced Planck mass (GeV)
LAM_DSW = float(np.sqrt(55.0 / (192.0 * np.pi**2)))  # 0.170365
M3_GEV = float(np.sqrt(2.51e-3) * 1e-9)              # 50.10 meV in GeV
R_V33 = 5.5280                                       # v3.3 ratio
DI_BOUND = 1.0e9                                     # Davidson-Ibarra leptogenesis bound (GeV)
M_GUT = 1.0e16                                       # Step 51 GUT scale (GeV)


def main():
    print("=" * 94)
    print("STEP 65: PERTURBATIVE COUPLING SWEEP — HEAVY SEESAW & SU(6) SCALES (v3.3)")
    print("=" * 94)
    print(f"Inputs: m_3 = {M3_GEV*1e12:.2f} meV | v_EW = {V_EW} GeV | r = {R_V33} | lam_DSW = {LAM_DSW:.5f}")
    print(f"Target windows: Davidson-Ibarra leptogenesis >= 1e9 GeV  &  sub-GUT <= 1e16 GeV\n")

    print(f"  {'y_D label':26s} | {'y_D':>7s} | {'M_R1 (GeV)':>12s} | {'M_R2 (GeV)':>12s} | Window Status")
    print("  " + "-" * 88)
    for label, yd in [
        ("Tiny (0.001)",            0.001),
        ("m_e-scale (~0.003)",      0.003),
        ("0.01",                    0.01),
        ("lam_DSW^2 (0.029)",       LAM_DSW**2),
        ("0.05",                    0.05),
        ("0.10",                    0.10),
        ("lam_DSW (0.1704)",        LAM_DSW),
        ("y_t @1e16 (0.4367)",      0.4367),
        ("g_GUT SM (0.5285)",       0.5285),
        ("g_GUT MSSM (0.70)",       0.70),
        ("Order-1 (1.00)",          1.00),
        ("2.00",                    2.00),
        ("Perturbativity sqrt(4pi)", np.sqrt(4.0 * np.pi)),
    ]:
        mr1 = ((yd * V_EW) ** 2 / 2.0) / M3_GEV
        mr2 = mr1 / R_V33
        if mr2 < DI_BOUND:
            status = "BELOW leptogenesis bound"
        elif mr1 > M_GUT:
            status = "ABOVE M_GUT (needs UV care)"
        else:
            status = "PASS: lepto + sub-GUT!"
        print(f"  {label:26s} | {yd:7.4f} | {mr1:12.2e} | {mr2:12.2e} | {status}")

    print("\n--- HEAVY SU(6) FLAVON & VECTOR-LIKE PAIR SCALES (lam_DSW^q * M_Pl) ---")
    for q in range(0, 5):
        print(f"  q_V = {q}: lam_DSW^{q} * M_Pl = {(LAM_DSW**q) * M_PL:.2e} GeV")

    print("\n--- KEY FINDING ---")
    print("  • 100% of natural couplings (y_D from 0.01 up to sqrt(4pi) = 3.54) land INSIDE")
    print("    BOTH the thermal leptogenesis window (>=1e9 GeV) AND below M_GUT (<=1e16 GeV)!")
    print("  • Specifically, ALL 4 built-in v3.3 couplings (lam_DSW, y_t, g_GUT, 1.0) give")
    print("    M_R1 = 1.8e13 – 6.1e14 GeV and M_R2 = 3.2e12 – 1.1e14 GeV (zero tuning needed!).")


if __name__ == "__main__":
    main()
