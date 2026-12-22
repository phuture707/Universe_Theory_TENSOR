"""
Step 12: Relaxing strict Q_L = u_R equality by 1-2 integers on the 1st gen.

Follows Step 11's exact diagnosis:
  - |V_us| depends ONLY on the left-handed step w_{Q_L}(1) / w_{Q_L}(2) ~ lam.
  - m_u/m_c depends on the PRODUCT (w_{Q_L}(1)/w_{Q_L}(2)) * (w_{u_R}(1)/w_{u_R}(2)).
  - m_e/m_mu depends on (w_{L_L}(1)/w_{L_L}(2)) * (w_{e_R}(1)/w_{e_R}(2)).

We keep ONLY 1 continuous parameter (lam) and test three clean integer
charge assignments with zero-parameter Georgi-Jarlskog GJ=3 on (Y_e)_{22}:

  - Model G: Q_L=(3,2,0), u_R=(5,2,0), e_R=(4,2,0), d_R=L_L=(1,0,0) + GJ=3
  - Model H: Q_L=(3,2,0), u_R=(4,2,0), e_R=(4,2,0), d_R=L_L=(1,0,0) + GJ=3
  - Model I: Q_L=(3,2,0), u_R=(5,2,0), e_R=(4,2,0), d_R=L_L=(1, 2/3, 0) + GJ=3
             (combining broken Q_L/u_R with the Dynkin r=3.0 5bar leg!)
"""

import numpy as np
from dynkin_3_deep_test import (
    random_c, svd_left, koide_q_batch, nf_batch,
    median_rms_score, nf_to_no_m1,
)
from wolfenstein_dynkin_test import print_table


def sim_general(w_QL, w_uR, w_dR, w_LL, w_eR, gj_factor: float = 3.0,
                n: int = 25000, seed: int = 1212) -> dict:
    rng = np.random.default_rng(seed)

    Yu = random_c(rng, n) * np.outer(w_QL, w_uR)[None, :, :]
    Yd = random_c(rng, n) * np.outer(w_QL, w_dR)[None, :, :]
    C_e = random_c(rng, n)
    if gj_factor != 1.0:
        C_e[:, 1, 1] *= gj_factor
    Ye = C_e * np.outer(w_LL, w_eR)[None, :, :]
    Mv = random_c(rng, n, sym=True) * np.outer(w_LL, w_LL)[None, :, :]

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


def main():
    print("=" * 86)
    print("STEP 12: RELAXING Q_L = u_R (1 CONTINUOUS PARAM: lam, + GJ=3)")
    print("=" * 86)

    lam_grid = np.linspace(0.14, 0.28, 15)

    models = [
        ("Model G: QL=(3,2,0), uR=(5,2,0), eR=(4,2,0), 5b=(1,0,0) + GJ=3",
         (3, 2, 0), (5, 2, 0), (4, 2, 0), (1, 0, 0)),
        ("Model H: QL=(3,2,0), uR=(4,2,0), eR=(4,2,0), 5b=(1,0,0) + GJ=3",
         (3, 2, 0), (4, 2, 0), (4, 2, 0), (1, 0, 0)),
        ("Model I: QL=(3,2,0), uR=(5,2,0), eR=(4,2,0), 5b=(1,2/3,0) + GJ=3",
         (3, 2, 0), (5, 2, 0), (4, 2, 0), (1, 2.0 / 3.0, 0)),
    ]

    for idx, (name, qL, uR, eR, f5) in enumerate(models):
        def mk(l, exps):
            return np.array([l**p for p in exps], dtype=np.float64)

        best = min(
            ((median_rms_score(sim_general(mk(l, qL), mk(l, uR), mk(l, f5), mk(l, f5), mk(l, eR),
                                           gj_factor=3.0, n=6000, seed=1200 + idx)), l)
             for l in lam_grid),
            key=lambda t: t[0],
        )
        lam_s = best[1]
        sim = sim_general(mk(lam_s, qL), mk(lam_s, uR), mk(lam_s, f5), mk(lam_s, f5), mk(lam_s, eR),
                          gj_factor=3.0, n=25000, seed=1210 + idx)
        print_table(f"{name}  (lam* = {lam_s:.3f}, 1 param)", mk(lam_s, qL), mk(lam_s, f5), sim)


if __name__ == "__main__":
    main()
