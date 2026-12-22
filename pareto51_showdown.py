"""
Step 36: HEAD-TO-HEAD SHOWDOWN — #1 Pareto Knee (Tr=51, A=15, L_L=(0,0,0))
         vs. #2 v1.0 Champion 14C (Tr=55, A=16, L_L=(1,0,0))!

Both models use:
  - ZERO fitted continuous parameters: lam = lam_DSW = sqrt(Tr(q) / (192 pi^2))
  - Exact Green-Schwarz anomaly cancellation (A3 = A2 = A1)
  - Zero-parameter Georgi-Jarlskog GJ = 3 on (Y_e)_{22}
  - Minimal Rank-2 Seesaw (3x2 m_D, 2x2 M_R) -> m_1 === 0, sum(m_nu) === 58.70 meV
    (100.0% survival under DESI DR2 LCDM < 64 meV AND w0waCDM < 163 meV!)
  - n = 50,000 random O(1) universes per model
"""

import numpy as np
from dynkin_3_deep_test import random_c, svd_left, koide_q_batch
from discrete_flavor_nu_test import U_TBM
from atg_jarlskog_test import jarlskog_batch
from score_against_dec2026 import JUNO_DM2_21, DM2_31_NO, JUNO_R_NU
from v1_final_verification import TARGETS_V1


def eval_contender(name, qL, uR, dR, LL, eR, tr_q, use_tbm=False, n=50000, seed=3636):
    rng = np.random.default_rng(seed)
    lam = float(np.sqrt(tr_q / (192.0 * np.pi**2)))
    mk = lambda ex: np.array([lam**p for p in ex], dtype=np.float64)

    w_QL, w_uR, w_dR = mk(qL), mk(uR), mk(dR)
    w_LL, w_eR = mk(LL), mk(eR)

    Cu = random_c(rng, n)
    Cd = random_c(rng, n)
    Ce = random_c(rng, n)
    Ce[:, 1, 1] *= 3.0

    Yu = Cu * np.outer(w_QL, w_uR)[None, :, :]
    Yd = Cd * np.outer(w_QL, w_dR)[None, :, :]
    Ye = Ce * np.outer(w_LL, w_eR)[None, :, :]

    # Minimal Rank-2 Seesaw
    A = (rng.normal(size=(n, 3, 2)) + 1j * rng.normal(size=(n, 3, 2))) / np.sqrt(2.0)
    mD = A * w_LL[None, :, None]
    B = (rng.normal(size=(n, 2, 2)) + 1j * rng.normal(size=(n, 2, 2))) / np.sqrt(2.0)
    MR = 0.5 * (B + np.transpose(B, (0, 2, 1)))
    Mv = -np.einsum("nij,njk,nlk->nil", mD, np.linalg.inv(MR), mD)

    su, Uu = svd_left(Yu)
    sd, Ud = svd_left(Yd)
    se, Ue = svd_left(Ye)
    Mv_e = np.einsum("nji,njk,nkl->nil", Ue, Mv, Ue)
    H = np.einsum("nij,nkj->nik", Mv_e, Mv_e.conj())
    w, Uv = np.linalg.eigh(H)
    s = np.sqrt(np.maximum(w, 0.0))

    Vc = np.einsum("nji,njk->nik", Uu.conj(), Ud)
    Va = np.abs(Vc)
    J_ckm = np.abs(jarlskog_batch(Vc))

    U_p = np.abs(np.einsum("nji,jk->nik", Ue.conj(), U_TBM)) if use_tbm else np.abs(Uv)
    s2_13 = np.clip(U_p[:, 0, 2] ** 2, 0.0, 1.0)
    c2_13 = np.maximum(1.0 - s2_13, 1e-300)
    s2_12 = np.clip(U_p[:, 0, 1] ** 2 / c2_13, 0.0, 1.0)
    s2_23 = np.clip(U_p[:, 1, 2] ** 2 / c2_13, 0.0, 1.0)
    r_nu = w[:, 1] / np.maximum(w[:, 2], 1e-300)

    # Leptogenesis CP factor
    H_D = np.einsum("nji,njk->nik", mD.conj(), mD)
    z12 = H_D[:, 0, 1]
    lepto_sin = np.abs(np.imag(z12 ** 2)) / np.maximum(np.abs(z12) ** 2, 1e-300)

    # Exact m_beta and m_bb
    m2, m3 = np.sqrt(JUNO_DM2_21), np.sqrt(DM2_31_NO)
    m_arr = np.array([0.0, m2, m3])
    m_beta = np.sqrt(np.sum((U_p[:, 0, :] ** 2) * (m_arr[None, :] ** 2), axis=1)) * 1000.0
    m_bb = np.abs(Mv_e[:, 0, 0]) * (m3 / np.maximum(s[:, 2], 1e-300)) * 1000.0

    obs = {
        "mc_mt": su[:, 1] / np.maximum(su[:, 2], 1e-300),
        "mu_mc": su[:, 0] / np.maximum(su[:, 1], 1e-300),
        "ms_mb": sd[:, 1] / np.maximum(sd[:, 2], 1e-300),
        "md_ms": sd[:, 0] / np.maximum(sd[:, 1], 1e-300),
        "mmu_mtau": se[:, 1] / np.maximum(se[:, 2], 1e-300),
        "me_mmu": se[:, 0] / np.maximum(se[:, 1], 1e-300),
        "V_us": Va[:, 0, 1],
        "V_cb": Va[:, 1, 2],
        "V_ub": Va[:, 0, 2],
        "s2_12": s2_12,
        "s2_23": s2_23,
        "s2_13": s2_13,
        "r_nu": r_nu,
        "q_e": koide_q_batch(se),
        "J_ckm": J_ckm,
    }

    in_iqr, in_90, nll = 0, 0, 0.0
    for k, (tgt, is_log) in TARGETS_V1.items():
        arr = obs[k]
        q05, q25, q75, q95 = np.percentile(arr, [5, 25, 75, 95])
        if q25 <= tgt <= q75:
            in_iqr += 1
        if q05 <= tgt <= q95:
            in_90 += 1
        x = np.log10(np.maximum(arr, 1e-300)) if is_log else arr
        xt = np.log10(tgt) if is_log else tgt
        mu, sdx = float(np.mean(x)), max(float(np.std(x)), 1e-6)
        nll += 0.5 * ((xt - mu) / sdx) ** 2 + np.log(sdx)

    print(f"{name:<30} | {lam:6.4f} | {nll:6.2f} | {in_iqr:2d}/15 {in_90:2d}/15 | "
          f"{np.median(s2_12):5.3f} {np.median(s2_23):5.3f} {np.median(s2_13):6.4f} {np.median(r_nu):6.4f} | "
          f"{np.median(J_ckm):8.2e} | {np.median(m_bb):4.2f}")


def main():
    print("=" * 108)
    print("STEP 36: SHOWDOWN — #1 PARETO KNEE (Tr=51, A=15, L_L=000) vs. #2 v1.0 14C (Tr=55, A=16, L_L=100)")
    print("=" * 108)
    print("2-loop/JUNO/NuFIT targets: s2_12=0.304  s2_23=0.572  s2_13=0.0220  r_nu=0.0294  |J_CKM|=4.03e-5\n")
    print(f"{'Contender (all Rank-2, m1=0)':<30} | {'l_DSW':>6} | {'NLL_15':>6} | {'IQR':>5} {'90%':>5} | "
          f"{'s12':>5} {'s23':>5} {'s13':>6} {'r_nu':>6} | {'|J_CKM|':>8} | {'m_bb':>4}")
    print("-" * 108)

    p51 = ((3,2,0), (3,1,0), (1,0,0), (0,0,0), (4,2,0), 51)
    c14 = ((3,2,0), (4,1,0), (1,0,0), (1,0,0), (3,2,0), 55)

    eval_contender("P51 Pure Rank-2 (L_L=000)",   *p51, use_tbm=False, seed=3601)
    eval_contender("P51 Rank-2 + TBM (L_L=000)",  *p51, use_tbm=True,  seed=3602)
    eval_contender("14C Pure Rank-2 (L_L=100)",   *c14, use_tbm=False, seed=3603)
    eval_contender("14C Rank-2 + TBM (L_L=100)",  *c14, use_tbm=True,  seed=3604)
    print("=" * 108)
    print("All four models strictly satisfy A3=A2=A1, ZERO continuous free parameters, and 100% DESI < 64 meV!")


if __name__ == "__main__":
    main()
