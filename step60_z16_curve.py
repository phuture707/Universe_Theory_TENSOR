"""
Step 60: Testing Z_16 (22.5°) & Diminishing Returns Curve (Z_8, Z_12, Z_16, Z_24)
Reuses step59_z9_comparison.test_zn directly to check whether finer even-order
clock groups genuinely improve physics or just add search freedom.
"""

import numpy as np
from step51_ce_symmetry_and_full2loop import a4_forms, LAM_DSW, qL, uR, dR, LL, eR
from step59_z9_comparison import test_zn


def main():
    rng = np.random.default_rng(6000)
    mk = lambda ex: np.array([LAM_DSW**p for p in ex], dtype=np.float64)
    W_u, W_d, W_e = np.outer(mk(qL), mk(uR)), np.outer(mk(qL), mk(dR)), np.outer(mk(LL), mk(eR))
    y1, y2, y3 = a4_forms(complex(-0.5, 1.11581))
    v1p, v1pp = np.array([y2, y1, y3]), np.array([y3, y2, y1])
    M_nu = np.outer(v1p, v1p) + 5.5283 * np.exp(1j * 5.0 * np.pi / 4.0) * np.outer(v1pp, v1pp)

    print("=" * 102)
    print("STEP 60: Z_16 (22.5°) & DIMINISHING RETURNS CURVE (Z_8 vs Z_12 vs Z_16 vs Z_24)")
    print("=" * 102)
    for N in (8, 12, 16, 24):
        test_zn(N, W_u, W_d, W_e, M_nu, rng)


if __name__ == "__main__":
    main()
