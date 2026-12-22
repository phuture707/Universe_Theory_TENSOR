"""
Step 13: Two real-physics tests on our best leg-cost model (Model G):

  1. SM Anomaly Cancellation Check (Green-Schwarz condition):
     Computes the exact mixed gauge anomaly coefficients for the U(1)
     leg charges (Q_L, u_R, d_R, L_L, e_R) with Standard Model
     SU(3)_c, SU(2)_L, U(1)_Y, and gravity!
       - A3 = sum_gen [2 q(Q_L) + q(u_R) + q(d_R)]
       - A2 = sum_gen [3 q(Q_L) + q(L_L)]
       - A1 = sum_gen [2*(1/6)^2 q(Q_L) + (2/3)^2 q(u_R) + (-1/3)^2 q(d_R)
                       + 2*(-1/2)^2 q(L_L) + (-1)^2 q(e_R)] * (3/5)
     In exact GUT-compatible Green-Schwarz anomaly cancellation:
       A3 : A2 : A1  =  1 : 1 : 1  (with k3 = k2 = k1 = 1)
       (or A3 = A2 = A1 = 0 for a strictly anomaly-free U(1)).

  2. Testing a mild L_L 2nd-gen tilt (to fix sin^2 th12 & dm2_21/dm2_31)
     + checking if a single (1,3) texture zero fixes |V_ub|,
     keeping ONLY 1 continuous parameter (lam).
"""

import numpy as np
from dynkin_3_deep_test import (
    random_c, svd_left, koide_q_batch, nf_batch,
    median_rms_score, nf_to_no_m1,
)
from wolfenstein_dynkin_test import print_table


def check_anomalies(name: str, q_QL, q_uR, q_dR, q_LL, q_eR):
    """Exact 1-loop mixed anomaly sums for a generation-dependent U(1) charge."""
    sQL, suR, sdR, sLL, seR = map(sum, (q_QL, q_uR, q_dR, q_LL, q_eR))
    # SU(3)^2 U(1): 2 * Q_L + u_R + d_R  (normalized by T(3) = 1/2 -> *2)
    A3 = 2 * sQL + suR + sdR
    # SU(2)^2 U(1): 3 * Q_L + L_L
    A2 = 3 * sQL + sLL
    # U(1)_Y^2 U(1) with GUT normalization C1 = (3/5) Y^2, times 2 to match A3/A2
    # Multiplicity of Q_L is 3 (color) * 2 (weak) = 6
    A1 = (6.0 / 5.0) * (
        6 * (1.0 / 36.0) * sQL
        + 3 * (4.0 / 9.0) * suR
        + 3 * (1.0 / 9.0) * sdR
        + 2 * (1.0 / 4.0) * sLL
        + 1 * (1.0) * seR
    )
    # Gravitational anomaly sum: Tr(q)
    Ag = 6 * sQL + 3 * suR + 3 * sdR + 2 * sLL + 1 * seR
    # Note: in our Yukawa convention Y_u ~ w_QL w_uR, charges of left/right
    # in the operator psi_L^c psi_R H add up with the same sign (+q_L + q_R).
    print(f"  {name:<26}: A3={A3:6.2f}  A2={A2:6.2f}  A1={A1:6.2f}  "
          f"A3/A2={A3/A2 if A2 else np.nan:5.2f}  A1/A2={A1/A2 if A2 else np.nan:5.2f}  "
          f"Tr(q)={Ag:6.2f}")


def sim_variant(w_QL, w_uR, w_dR, w_LL, w_eR, gj_factor=3.0, zero_13=False,
                n=25000, seed=1313):
    rng = np.random.default_rng(seed)
    Cu = random_c(rng, n)
    Cd = random_c(rng, n)
    Ce = random_c(rng, n)
    Cv = random_c(rng, n, sym=True)
    if gj_factor != 1.0:
        Ce[:, 1, 1] *= gj_factor
    if zero_13:
        Cu[:, 0, 2] = 0.0
        Cd[:, 0, 2] = 0.0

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
    print("=" * 90)
    print("STEP 13A: GREEN-SCHWARZ ANOMALY CANCELLATION CHECK (EXACT TARGET: A3 = A2 = A1)")
    print("=" * 90)
    # SU(5) anomaly-free models automatically satisfy A3 = A2 = A1 (let's verify!)
    check_anomalies("Model A (SU5 10=320,5=1,2/3,0)",
                    (3, 2, 0), (3, 2, 0), (1, 2/3, 0), (1, 2/3, 0), (3, 2, 0))
    check_anomalies("Model C (SU5 10=320,5=100)",
                    (3, 2, 0), (3, 2, 0), (1, 0, 0), (1, 0, 0), (3, 2, 0))
    check_anomalies("Model G (broken Q_L!=u_R)",
                    (3, 2, 0), (5, 2, 0), (1, 0, 0), (1, 0, 0), (4, 2, 0))
    check_anomalies("Model J (G + L_L tilt 1/2)",
                    (3, 2, 0), (5, 2, 0), (1, 0, 0), (1, 0.5, 0), (4, 2, 0))
    check_anomalies("Model K (G + L_L=(1,1/2,0) & eR)",
                    (3, 2, 0), (5, 2, 0), (1, 0, 0), (1, 0.5, 0), (4, 1.5, 0))

    print("\n" + "=" * 90)
    print("STEP 13B: FIXING THE LAST 3 MISSES (|V_ub|, sin^2 th12, dm2_21/dm2_31)")
    print("=" * 90)

    lam = 0.210
    def mk(exps):
        return np.array([lam ** p for p in exps], dtype=np.float64)

    # Pure anarchy baseline for compression comparison
    sim_anarchy = sim_variant(mk((0,0,0)), mk((0,0,0)), mk((0,0,0)), mk((0,0,0)), mk((0,0,0)),
                              gj_factor=1.0, n=10000, seed=1)
    print(f"Baseline Pure Anarchy (all charges = 0) RMS = {median_rms_score(sim_anarchy):.4f}")

    # Model G (baseline from Step 12)
    sim_g = sim_variant(mk((3,2,0)), mk((5,2,0)), mk((1,0,0)), mk((1,0,0)), mk((4,2,0)),
                        gj_factor=3.0, zero_13=False, n=25000, seed=1301)
    print(f"Model G (Step 12 baseline)              RMS = {median_rms_score(sim_g):.4f}")

    # Model J: Model G + mild L_L tilt (1, 1/2, 0)
    sim_j = sim_variant(mk((3,2,0)), mk((5,2,0)), mk((1,0,0)), mk((1,0.5,0)), mk((4,2,0)),
                        gj_factor=3.0, zero_13=False, n=25000, seed=1302)
    print_table("MODEL J: Model G + L_L=(1, 1/2, 0)  (lam = 0.210, 1 param)",
                mk((3,2,0)), mk((1,0.5,0)), sim_j)

    # Model J0: Model J + single (1,3) texture zero
    sim_j0 = sim_variant(mk((3,2,0)), mk((5,2,0)), mk((1,0,0)), mk((1,0.5,0)), mk((4,2,0)),
                         gj_factor=3.0, zero_13=True, n=25000, seed=1303)
    print_table("MODEL J0: Model J + (1,3) texture zero in Yu,Yd  (lam = 0.210)",
                mk((3,2,0)), mk((1,0.5,0)), sim_j0)


if __name__ == "__main__":
    main()
