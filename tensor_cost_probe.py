"""
Step 2: Parameter-free tensor/matrix cost probe for the Standard Model
charged fermion Yukawa matrices (Y_u, Y_d, Y_e) — NO neutrinos yet.

Reuses the 1-loop SM RG evolution from rg_evolve.py to compare shapes
at both M_Z (91.19 GeV) and GUT scale (1e16 GeV) against:
  - Pure rank-1 spike (1, 0, 0)
  - Perfectly flat / isotropic (1, 1, 1)/sqrt(3)
  - Random 3x3 complex Gaussian (Ginibre / "anarchy") ensemble
  - 1-parameter geometric (Froggatt-Nielsen) ladder (1, eps, eps^2)
  - Koide 45-degree cone in sqrt(m)-space

All cost functionals are evaluated on the normalized singular values
s_hat = s / ||s||_2 so overall scale drops out and we test pure geometry.
"""

import numpy as np
from scipy.integrate import solve_ivp
from rg_evolve import (
    M_Z, V_EW, SQRT2, G1_MZ, G2_MZ, G3_MZ,
    M_U_MZ, M_D_MZ, M_E_MZ, TH12, TH23, TH13, DELTA_CKM,
    build_ckm, pack, unpack, sm_rge_1loop,
)


def shape_metrics(s: np.ndarray) -> dict:
    """Compute parameter-free cost/shape metrics from positive singular values s."""
    s = np.sort(np.asarray(s, dtype=np.float64))  # ascending: s1 <= s2 <= s3
    s_hat = s / np.linalg.norm(s)
    p = s_hat ** 2  # eigenvalues of normalized Y^dag Y

    # 1. Nuclear / Frobenius norm ratio: in [1, sqrt(3) ~ 1.732]
    nuc_frob = float(np.sum(s_hat))

    # 2. Normalized von Neumann entropy: in [0, 1]
    s_vn = float(-np.sum(p * np.log(np.maximum(p, 1e-300))))
    s_vn_norm = s_vn / np.log(3.0)

    # 3. Effective rank: in [1, 3]
    eff_rank = float(np.exp(s_vn))

    # 4. Log-spread (std of ln s_i)
    ln_s = np.log(np.maximum(s, 1e-300))
    log_spread = float(np.std(ln_s))

    # 5. Koide Q and exact angle theta_K from (1,1,1) in sqrt(s)-space
    sqrt_s = np.sqrt(np.maximum(s, 0.0))
    q_koide = float(np.sum(s) / (np.sum(sqrt_s) ** 2))
    cos_theta = np.clip(np.sum(sqrt_s) / (np.sqrt(3.0) * np.linalg.norm(sqrt_s)), -1.0, 1.0)
    theta_deg = float(np.degrees(np.arccos(cos_theta)))

    # 6. Geometric-ladder test: compare r23 = s2/s3 vs r12 = s1/s2
    r23 = float(s[1] / s[2]) if s[2] > 0 else 0.0
    r12 = float(s[0] / s[1]) if s[1] > 0 else 0.0
    geom_mismatch = abs(np.log(r12 / r23)) if (r12 > 0 and r23 > 0) else np.inf
    eps_geom = float(np.sqrt(r12 * r23)) if (r12 > 0 and r23 > 0) else 0.0

    # 7. Exact best-fit 1-parameter rank-1 perturbation cost: ||s_hat - e3||_2
    dist_rank1 = float(np.linalg.norm(s_hat - np.array([0.0, 0.0, 1.0])))

    return {
        "nuc_frob": nuc_frob,
        "s_vn_norm": s_vn_norm,
        "eff_rank": eff_rank,
        "log_spread": log_spread,
        "koide_q": q_koide,
        "theta_deg": theta_deg,
        "r23": r23,
        "r12": r12,
        "eps_geom": eps_geom,
        "geom_mismatch": geom_mismatch,
        "dist_rank1": dist_rank1,
    }


def ginibre_baseline(n_samples: int = 50000, seed: int = 42) -> dict:
    """Monte Carlo mean of shape metrics for random 3x3 complex Gaussian matrices."""
    rng = np.random.default_rng(seed)
    mats = (rng.normal(size=(n_samples, 3, 3)) + 1j * rng.normal(size=(n_samples, 3, 3))) / np.sqrt(2.0)
    svs = np.linalg.svd(mats, compute_uv=False)
    keys = ["nuc_frob", "s_vn_norm", "eff_rank", "log_spread", "koide_q", "theta_deg", "dist_rank1"]
    accum = {k: np.empty(n_samples) for k in keys}
    for i in range(n_samples):
        m = shape_metrics(svs[i])
        for k in keys:
            accum[k][i] = m[k]
    return {k: (float(np.mean(v)), float(np.std(v))) for k, v in accum.items()}


def main():
    # Evolve to 1e16 GeV
    V0 = build_ckm(TH12, TH23, TH13, DELTA_CKM)
    Yu0 = np.diag(M_U_MZ * SQRT2 / V_EW).astype(np.complex128)
    Yd0 = V0 @ np.diag(M_D_MZ * SQRT2 / V_EW).astype(np.complex128)
    Ye0 = np.diag(M_E_MZ * SQRT2 / V_EW).astype(np.complex128)
    y0 = pack(G1_MZ, G2_MZ, G3_MZ, Yu0, Yd0, Ye0)

    t_gut = np.log(1e16 / M_Z)
    sol = solve_ivp(sm_rge_1loop, (0.0, t_gut), y0, t_eval=[0.0, t_gut], rtol=1e-10, atol=1e-12)

    print("=" * 84)
    print("STEP 2: PARAMETER-FREE TENSOR / MATRIX COST PROBE (NO NEUTRINOS)")
    print("=" * 84)

    header = (f"{'State / Sector':<18} | {'||Y||*/||Y||F':>13} {'S_vN':>7} {'EffRk':>6} "
              f"{'LogStd':>7} {'Koide Q':>8} {'Theta(°)':>8} {'d(Rank1)':>8}")
    print(header)
    print("-" * len(header))

    # Baselines
    for label, s in [
        ("Pure Rank-1", np.array([0.0, 0.0, 1.0])),
        ("Flat (1,1,1)", np.array([1.0, 1.0, 1.0])),
    ]:
        m = shape_metrics(s)
        ls = f"{m['log_spread']:7.3f}" if np.isfinite(m["log_spread"]) else "    inf"
        print(f"{label:<18} | {m['nuc_frob']:13.5f} {m['s_vn_norm']:7.5f} {m['eff_rank']:6.4f} "
              f"{ls} {m['koide_q']:8.5f} {m['theta_deg']:8.3f} {m['dist_rank1']:8.5f}")

    gb = ginibre_baseline()
    print(f"{'Random 3x3 (mean)':<18} | {gb['nuc_frob'][0]:13.5f} {gb['s_vn_norm'][0]:7.5f} "
          f"{gb['eff_rank'][0]:6.4f} {gb['log_spread'][0]:7.3f} {gb['koide_q'][0]:8.5f} "
          f"{gb['theta_deg'][0]:8.3f} {gb['dist_rank1'][0]:8.5f}")
    print("-" * len(header))

    # Actual SM sectors at M_Z and 1e16 GeV
    for scale_label, idx in [("M_Z", 0), ("1e16", -1)]:
        _, _, _, Yu, Yd, Ye = unpack(sol.y[:, idx])
        for name, Y in [("Up (u,c,t)", Yu), ("Down(d,s,b)", Yd), ("Lep(e,mu,tau)", Ye)]:
            sv = np.linalg.svd(Y, compute_uv=False)
            m = shape_metrics(sv)
            tag = f"{name} @{scale_label}"
            print(f"{tag:<18} | {m['nuc_frob']:13.5f} {m['s_vn_norm']:7.5f} {m['eff_rank']:6.4f} "
                  f"{m['log_spread']:7.3f} {m['koide_q']:8.5f} {m['theta_deg']:8.3f} {m['dist_rank1']:8.5f}")
        print("-" * len(header))

    # Geometric-ladder (Froggatt-Nielsen: 1, eps, eps^2) test at 1e16 GeV
    print("\nGEOMETRIC LADDER TEST (1, eps, eps^2) AT GUT SCALE (1e16 GeV):")
    print(f"{'Sector':<15} | {'m2/m3':>10} {'m1/m2':>10} {'eps=sqrt(r1r2)':>14} {'|ln(r12/r23)|':>14}")
    print("-" * 74)
    _, _, _, Yu, Yd, Ye = unpack(sol.y[:, -1])
    for name, Y in [("Up (u,c,t)", Yu), ("Down (d,s,b)", Yd), ("Lep (e,mu,tau)", Ye)]:
        m = shape_metrics(np.linalg.svd(Y, compute_uv=False))
        print(f"{name:<15} | {m['r23']:10.6f} {m['r12']:10.6f} {m['eps_geom']:14.6f} {m['geom_mismatch']:14.4f}")

    # Notice how far below random anarchy all three charged sectors sit!
    print("\nSIGMA-DISTANCE FROM RANDOM 3x3 ANARCHY (using ||Y||*/||Y||F at 1e16 GeV):")
    mean_nf, std_nf = gb["nuc_frob"]
    for name, Y in [("Up (u,c,t)", Yu), ("Down (d,s,b)", Yd), ("Lep (e,mu,tau)", Ye)]:
        nf = shape_metrics(np.linalg.svd(Y, compute_uv=False))["nuc_frob"]
        z = (nf - mean_nf) / std_nf
        print(f"  {name:<15}: ||Y||*/||Y||F = {nf:.5f}  (random = {mean_nf:.4f} +/- {std_nf:.4f}, z = {z:+.2f} sigma)")

    print("\nNote: Koide angle theta_K = 45.000 deg is Q = 2/3; pure rank-1 is 54.736 deg (Q = 1).")


if __name__ == "__main__":
    main()
