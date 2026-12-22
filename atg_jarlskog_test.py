"""
Step 18: OUT-OF-SAMPLE CP-Violation (Jarlskog Invariant J_CKM) Test
         + ATG-Style 3-Legged Tensor Information-Cost Check!

We NEVER fit any of our models to the Jarlskog CP-violation invariant:
    J_CKM = Im( V_us V_cb V_ub^* V_cs^* )
    Observed @M_Z    ~ 3.08e-5
    Observed @1e16   ~ 3.9e-5   (scales as ~ |V_cb|^2 ~ (0.0477/0.0419)^2)

Testing J_CKM is a pure OUT-OF-SAMPLE prediction on all 4 finalists + Pure Anarchy!

Also computes ATG-inspired geometric/information cost metrics on the
normalized 3x3 Yukawa matrices (3-legged tensor connecting L_i, R_j, H):
  - Leg entanglement entropy S(rho_L) = S(Y Y^dag / Tr)  [same as S(rho_R)]
  - Mutual information I(L : R) = 2 * S(rho_L)  (pure state bipartition)
  - Total "wiring cost" across all 4 sectors: sum_{u,d,e,v} S_vN
  - Nuclear/Frobenius sum across all 4 sectors: sum_{u,d,e,v} (||Y||*/||Y||F - 1)
  - Representation charge-sum ratios: sum(Q_L, u_R, e_R) vs sum(d_R, L_L)
"""

import numpy as np
from dynkin_3_deep_test import random_c, svd_left
from rg_evolve import M_U_MZ, M_D_MZ, M_E_MZ, V_EW, SQRT2, G1_MZ, G2_MZ, G3_MZ, TH12, TH23, TH13, DELTA_CKM, M_Z, build_ckm, pack, unpack, sm_rge_1loop
from scipy.integrate import solve_ivp


def jarlskog_batch(V: np.ndarray) -> np.ndarray:
    """Exact Jarlskog invariant J = Im(V_us V_cb V_ub^* V_cs^*)."""
    return np.imag(V[:, 0, 1] * V[:, 1, 2] * np.conj(V[:, 0, 2]) * np.conj(V[:, 1, 1]))


def eval_atg_and_cp(name, qL, uR, dR, LL, eR, lam, gj=1.0, shared_gj=False, n=50000, seed=1818):
    rng = np.random.default_rng(seed)
    mk = lambda ex: np.array([lam**p for p in ex], dtype=np.float64)
    w_QL, w_uR, w_dR, w_LL, w_eR = mk(qL), mk(uR), mk(dR), mk(LL), mk(eR)

    Cu = random_c(rng, n)
    Cd = random_c(rng, n)
    if shared_gj:
        Ce = np.transpose(Cd, (0, 2, 1)).copy()
        Ce[:, 1, 1] *= gj
    else:
        Ce = random_c(rng, n)
        if gj != 1.0:
            Ce[:, 1, 1] *= gj
    Cv = random_c(rng, n, sym=True)

    Yu = Cu * np.outer(w_QL, w_uR)[None, :, :]
    Yd = Cd * np.outer(w_QL, w_dR)[None, :, :]
    Ye = Ce * np.outer(w_LL, w_eR)[None, :, :]
    Mv = Cv * np.outer(w_LL, w_LL)[None, :, :]

    su, Uu = svd_left(Yu)
    sd, Ud = svd_left(Yd)
    se, Ue = svd_left(Ye)
    sv, Uv = svd_left(Mv)

    # Unitary CKM and PMNS (keep phases!)
    V_ckm = np.einsum("nji,njk->nik", Uu.conj(), Ud)
    U_pmns = np.einsum("nji,njk->nik", Ue.conj(), Uv)

    J_ckm = np.abs(jarlskog_batch(V_ckm))
    J_pmns = np.abs(jarlskog_batch(U_pmns))

    # Entropy (wiring cost) per sector: S_vN(Y Y^dag / Tr) normalized to [0, 1]
    def sector_cost(s):
        p = (s ** 2) / np.maximum(np.sum(s ** 2, axis=1, keepdims=True), 1e-300)
        s_vn = -np.sum(p * np.log(np.maximum(p, 1e-300)), axis=1) / np.log(3.0)
        nf_m1 = np.sum(s / np.maximum(np.linalg.norm(s, axis=1, keepdims=True), 1e-300), axis=1) - 1.0
        return float(np.median(s_vn)), float(np.median(nf_m1))

    su_c, nu_c = sector_cost(su)
    sd_c, nd_c = sector_cost(sd)
    se_c, ne_c = sector_cost(se)
    sv_c, nv_c = sector_cost(sv)

    tot_S = su_c + sd_c + se_c + sv_c
    tot_NF = nu_c + nd_c + ne_c + nv_c

    # Check exact fraction of universes landing within factor of 3 of actual |J_CKM| ~ 3.9e-5
    j_hit = float(np.mean((J_ckm >= 1.3e-5) & (J_ckm <= 1.2e-4)))

    j_q25, j_med, j_q75 = np.percentile(J_ckm, [25, 50, 75])
    jp_med = float(np.median(J_pmns))

    print(f"{name:<24} | {j_med:9.2e} ({j_q25:7.1e}-{j_q75:7.1e}) | {100*j_hit:5.1f}% | "
          f"{jp_med:7.4f} | {tot_S:6.3f} | {tot_NF:6.3f}")

    return j_med, tot_S, tot_NF


def main():
    # Compute exact SM @1e16 GeV benchmarks
    V0 = build_ckm(TH12, TH23, TH13, DELTA_CKM)
    Yu0 = np.diag(M_U_MZ * SQRT2 / V_EW).astype(np.complex128)
    Yd0 = V0 @ np.diag(M_D_MZ * SQRT2 / V_EW).astype(np.complex128)
    Ye0 = np.diag(M_E_MZ * SQRT2 / V_EW).astype(np.complex128)
    y0 = pack(G1_MZ, G2_MZ, G3_MZ, Yu0, Yd0, Ye0)
    sol = solve_ivp(sm_rge_1loop, (0.0, np.log(1e16 / M_Z)), y0,
                    t_eval=[0.0, np.log(1e16 / M_Z)], rtol=1e-10, atol=1e-12)
    _, _, _, Yu_g, Yd_g, Ye_g = unpack(sol.y[:, -1])
    Uu, su_g, _ = np.linalg.svd(Yu_g)
    Ud, sd_g, _ = np.linalg.svd(Yd_g)
    Uu = Uu[:, np.argsort(su_g)]
    Ud = Ud[:, np.argsort(sd_g)]
    V_g = Uu.conj().T @ Ud
    J_sm_1e16 = abs(np.imag(V_g[0, 1] * V_g[1, 2] * np.conj(V_g[0, 2]) * np.conj(V_g[1, 1])))

    def s_cost_1(Y):
        s = np.linalg.svd(Y, compute_uv=False)
        p = (s**2) / np.sum(s**2)
        return float(-np.sum(p * np.log(np.maximum(p, 1e-300))) / np.log(3.0)), float(np.sum(s / np.linalg.norm(s)) - 1.0)

    su_sm, nu_sm = s_cost_1(Yu_g)
    sd_sm, nd_sm = s_cost_1(Yd_g)
    se_sm, ne_sm = s_cost_1(Ye_g)
    # Using NO m1=0.005 eV representative neutrino cost (S ~ 0.22, NF-1 ~ 0.25)
    print("=" * 98)
    print("STEP 18: OUT-OF-SAMPLE JARLSKOG CP-VIOLATION & ATG TENSOR WIRING COST (n = 50,000)")
    print("=" * 98)
    print(f"SM @1e16 GeV benchmarks:")
    print(f"  |J_CKM| (OUT-OF-SAMPLE target!) = {J_sm_1e16:.2e}  (at M_Z: 3.08e-5)")
    print(f"  Charged-sector sum S_vN = {su_sm+sd_sm+se_sm:.4f}  (+ nu ~0.22 -> total ~{su_sm+sd_sm+se_sm+0.22:.3f})")
    print(f"  Charged-sector sum (||Y||*/||Y||F - 1) = {nu_sm+nd_sm+ne_sm:.4f}  (+ nu ~0.25 -> total ~{nu_sm+nd_sm+ne_sm+0.25:.3f})\n")

    print(f"{'Model':<24} | {'|J_CKM| med (IQR)':^27} | {'Hit3x':>6} | {'|J_PMNS|':>7} | {'Tot S':>6} | {'Tot NF':>6}")
    print("-" * 98)

    models = [
        ("0. Pure Anarchy",        (0,0,0), (0,0,0), (0,0,0),     (0,0,0),     (0,0,0), 0.20,  1.0, False),
        ("8.  Dynkin (2,1,0)",     (2,1,0), (2,1,0), (2/3,1/3,0), (2/3,1/3,0), (2,1,0), 0.08,  1.0, False),
        ("13J 12G+LL(1,1/2,0)",    (3,2,0), (5,2,0), (1,0,0),     (1,0.5,0),   (4,2,0), 0.21,  3.0, False),
        ("14C Exact GS 16:16:16",  (3,2,0), (4,1,0), (1,0,0),     (1,0,0),     (3,2,0), 0.19,  3.0, False),
        ("15C Exact GS 22:22:22",  (4,3,0), (5,2,0), (1,0,0),     (1,0,0),     (5,2,0), 0.29, -3.0, True),
    ]
    for i, args in enumerate(models):
        eval_atg_and_cp(*args, n=50000, seed=1800 + i)

    print("-" * 98)
    print("Check the integer charge-sum ratio sum(Q_L, u_R, e_R) : sum(d_R, L_L):")
    print("  8.  Dynkin (2,1,0)     :  3 : 1   (exact T(10)/T(5bar) = 3)")
    print("  14C Exact GS 16:16:16  :  5 : 1   (sums: QL=5, uR=5, eR=5, dR=1, LL=1)")
    print("  15C Exact GS 22:22:22  :  7 : 1   (sums: QL=7, uR=7, eR=7, dR=1, LL=1)")


if __name__ == "__main__":
    main()
