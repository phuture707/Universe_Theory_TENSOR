"""
Step 11: Testing the "Best of Both" Hybrids (Models D & E)

Compares:
  - Model D (Model A + GJ=3):
      Pure SU(5) Dynkin r = 3.0 with 10 = (3, 2, 0), 5b = (1, 2/3, 0)
      plus zero-parameter Georgi-Jarlskog factor 3 on (Y_e)_{22}.
      (Still ONLY 1 continuous parameter: lam!)

  - Model E (Steeper 1st-gen 10 + Dynkin r = 3.0 + GJ=3):
      10 = (4, 2, 0), 5b = (4/3, 2/3, 0) + GJ=3 on (Y_e)_{22}.
      Tests whether bumping ONLY the 1st-gen charge of 10 from 3 -> 4
      simultaneously fixes BOTH m_u/m_c and m_e/m_mu while preserving
      the neutrino and CKM/PMNS successes of Models A and C!
      (Still ONLY 1 continuous parameter: lam!)

  - Model F (Steeper 1st-gen 10 + Integer 5b + GJ=3):
      10 = (4, 2, 0), 5b = (1, 0, 0) + GJ=3 on (Y_e)_{22}.
"""

import numpy as np
from wolfenstein_dynkin_test import sim_weights, print_table
from dynkin_3_deep_test import median_rms_score


def main():
    print("=" * 86)
    print("STEP 11: HYBRID MODELS (COMBINING MODEL A's DYNKIN r=3.0 + MODEL C's GJ=3)")
    print("=" * 86)

    lam_grid = np.linspace(0.14, 0.30, 17)

    configs = [
        ("Model D: Dynkin 10=(3,2,0), 5b=(1,2/3,0) + GJ=3",
         lambda l: np.array([l**3, l**2, 1.0]),
         lambda l: np.array([l, l**(2/3), 1.0])),
        ("Model E: Dynkin 10=(4,2,0), 5b=(4/3,2/3,0) + GJ=3",
         lambda l: np.array([l**4, l**2, 1.0]),
         lambda l: np.array([l**(4/3), l**(2/3), 1.0])),
        ("Model F: Int FN 10=(4,2,0), 5b=(1,0,0) + GJ=3",
         lambda l: np.array([l**4, l**2, 1.0]),
         lambda l: np.array([l, 1.0, 1.0])),
    ]

    for i, (name, fn10, fn5b) in enumerate(configs):
        best = min(
            ((median_rms_score(sim_weights(fn10(l), fn5b(l), gj_factor=3.0, n=6000, seed=1100 + i)), l)
             for l in lam_grid),
            key=lambda t: t[0],
        )
        lam_s = best[1]
        w10, w5b = fn10(lam_s), fn5b(lam_s)
        sim = sim_weights(w10, w5b, gj_factor=3.0, n=25000, seed=1110 + i)
        print_table(f"{name}  (lam* = {lam_s:.3f}, 1 param)", w10, w5b, sim)


if __name__ == "__main__":
    main()
