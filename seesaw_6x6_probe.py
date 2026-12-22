"""
Step 6: 6x6 Type-I Seesaw Monte Carlo Probe.

Tests the hypothesis:
  "Dirac neutrinos m_D are JUST as hierarchical/low-rank as the charged
   sectors (or sit near Step 5's ~1.13 extrapolation), and ONLY the
   completely gauge-neutral heavy right-handed Majorana block M_R flattens
   the spectrum and scrambles mixing into PMNS via:
        m_nu = - m_D @ inv(M_R) @ m_D^T"

Notice the gauge-charge symmetry behind this:
  nu_R carries ZERO SM charges (no SU(3)_c, no SU(2)_L, no U(1)_Y),
  so M_R has the fewest constraints of ANY 3x3 matrix in the theory.

We test four m_D shapes (at 1e16 GeV):
  - Up-like   (m_u, m_c, m_t)   : ||Y||*/||Y||F = 1.0032
  - Down-like (m_d, m_s, m_b)   : ||Y||*/||Y||F = 1.0221
  - Lep-like  (m_e, m_mu, m_tau): ||Y||*/||Y||F = 1.0573
  - Step5-ext (1, 0.13, 0.017)  : ||Y||*/||Y||F ~ 1.131 (Step 5 prediction)

Against two M_R regimes (20,000 random samples each):
  1. Anarchic M_R   : random 3x3 complex symmetric Gaussian (totally unconstrained)
  2. Squared-hier MR: M_R ~ U_R^T diag(d_i^2) U_R (matches m_D^2 scaling, "cancels" hierarchy)

Target observed light-neutrino benchmarks:
  - ||m_nu||*/||m_nu||F in [1.155, 1.45]   (NO m1=0 to NO m1~0.015 / IO m3=0)
  - || |U_PMNS| - I ||_F in [1.10, 1.65]   (observed PMNS = 1.3573)
  - Solar/atmospheric ratio r = dm2_21 / |dm2_31| (observed = 0.0296)
"""

import numpy as np
from scipy.integrate import solve_ivp
from rg_evolve import (
    M_Z, V_EW, SQRT2, G1_MZ, G2_MZ, G3_MZ,
    M_U_MZ, M_D_MZ, M_E_MZ, TH12, TH23, TH13, DELTA_CKM,
    build_ckm, pack, unpack, sm_rge_1loop,
)
from tensor_cost_probe import shape_metrics
from neutrino_probe import DM2_21, DM2_31_NO, PMNS_TH12, PMNS_TH23, PMNS_TH13, PMNS_DELTA


def random_haar_u3(rng: np.random.Generator, n: int) -> np.ndarray:
    Z = (rng.normal(size=(n, 3, 3)) + 1j * rng.normal(size=(n, 3, 3))) / np.sqrt(2.0)
    Q, R = np.linalg.qr(Z)
    d = np.diagonal(R, axis1=1, axis2=2)
    ph = d / np.abs(d)
    return Q * ph[:, None, :]


def random_complex_sym(rng: np.random.Generator, n: int) -> np.ndarray:
    A = (rng.normal(size=(n, 3, 3)) + 1j * rng.normal(size=(n, 3, 3))) / np.sqrt(2.0)
    return 0.5 * (A + np.transpose(A, (0, 2, 1)))


def batch_seesaw_metrics(m_d_diag: np.ndarray, regime: str, n: int = 20000, seed: int = 2026) -> dict:
    """Compute m_nu = - m_D @ inv(M_R) @ m_D^T for n samples (diagonal m_D basis)."""
    rng = np.random.default_rng(seed)
    d = np.sort(m_d_diag / np.linalg.norm(m_d_diag))  # ascending (d1, d2, d3)
    mD = np.diag(d).astype(np.complex128)

    if regime == "anarchic":
        MR = random_complex_sym(rng, n)
    elif regime == "squared_hier":
        # M_R eigenvalues proportional to d^2 (with random complex phases & Haar mixing)
        U_R = random_haar_u3(rng, n)
        evals = (d ** 2)[None, :] * np.exp(1j * rng.uniform(0, 2 * np.pi, size=(n, 3)))
        # Ensure invertible / avoid tiny rounding issues
        MR = np.einsum("nji,nj,njk->nik", U_R, evals, U_R)
    else:
        raise ValueError(regime)

    # Batched inverse: inv(M_R)
    MR_inv = np.linalg.inv(MR)
    # m_nu = - mD @ MR_inv @ mD^T (since mD is diagonal, simple broadcast scaling)
    m_nu = - (d[None, :, None] * MR_inv * d[None, None, :])

    # Eigendecompose m_nu^dag m_nu (Hermitian) to get singular values & U_PMNS cleanly
    H = np.einsum("nji,njk->nik", m_nu.conj(), m_nu)
    w, V = np.linalg.eigh(H)  # ascending eigenvalues = (m1^2, m2^2, m3^2)
    w = np.maximum(w, 0.0)
    s = np.sqrt(w)

    # Normalized nuclear/Frobenius ratio
    s_norm = np.linalg.norm(s, axis=1, keepdims=True)
    s_hat = s / np.maximum(s_norm, 1e-300)
    nuc_frob = np.sum(s_hat, axis=1)

    # Mixing matrix distance from identity: || |V| - I ||_F
    V_abs = np.abs(V)
    I3 = np.eye(3)[None, :, :]
    mix_dist = np.linalg.norm(V_abs - I3, axis=(1, 2))

    # Solar/atmospheric ratio r = (m2^2 - m1^2) / (m3^2 - m1^2) for NO-like spectrum
    dm2_21 = w[:, 1] - w[:, 0]
    dm2_31 = np.maximum(w[:, 2] - w[:, 0], 1e-300)
    ratio_21_31 = dm2_21 / dm2_31

    # Hit fractions
    hit_shape = (nuc_frob >= 1.155) & (nuc_frob <= 1.45)
    hit_mix = (mix_dist >= 1.10) & (mix_dist <= 1.65)
    hit_both = hit_shape & hit_mix
    hit_ratio = (ratio_21_31 >= 0.01) & (ratio_21_31 <= 0.10)

    return {
        "nf_med": float(np.median(nuc_frob)),
        "nf_q25": float(np.percentile(nuc_frob, 25)),
        "nf_q75": float(np.percentile(nuc_frob, 75)),
        "mix_med": float(np.median(mix_dist)),
        "hit_shape": float(np.mean(hit_shape)),
        "hit_mix": float(np.mean(hit_mix)),
        "hit_both": float(np.mean(hit_both)),
        "r_med": float(np.median(ratio_21_31)),
        "hit_ratio": float(np.mean(hit_ratio)),
    }


def main():
    # Evolve charged sectors to 1e16 GeV
    V0 = build_ckm(TH12, TH23, TH13, DELTA_CKM)
    Yu0 = np.diag(M_U_MZ * SQRT2 / V_EW).astype(np.complex128)
    Yd0 = V0 @ np.diag(M_D_MZ * SQRT2 / V_EW).astype(np.complex128)
    Ye0 = np.diag(M_E_MZ * SQRT2 / V_EW).astype(np.complex128)
    y0 = pack(G1_MZ, G2_MZ, G3_MZ, Yu0, Yd0, Ye0)
    t_gut = np.log(1e16 / M_Z)
    sol = solve_ivp(sm_rge_1loop, (0.0, t_gut), y0, t_eval=[0.0, t_gut], rtol=1e-10, atol=1e-12)
    _, _, _, Yu, Yd, Ye = unpack(sol.y[:, -1])

    s_up = np.sort(np.linalg.svd(Yu, compute_uv=False))
    s_dn = np.sort(np.linalg.svd(Yd, compute_uv=False))
    s_le = np.sort(np.linalg.svd(Ye, compute_uv=False))
    # Mild geometric ladder with ||Y||*/||Y||F ~ 1.131 (matching Step 5 extrapolation)
    s_s5 = np.array([0.115**2, 0.115, 1.0])

    # Observed benchmarks
    U_pmns = build_ckm(PMNS_TH12, PMNS_TH23, PMNS_TH13, PMNS_DELTA)
    obs_mix = np.linalg.norm(np.abs(U_pmns) - np.eye(3), "fro")
    obs_r = DM2_21 / DM2_31_NO

    print("=" * 90)
    print("STEP 6: 6x6 TYPE-I SEESAW PROBE  (m_nu = - m_D M_R^{-1} m_D^T, 20,000 samples each)")
    print("=" * 90)
    print(f"Observed targets: ||m_nu||*/||m_nu||F in [1.155, 1.45] | "
          f"||U-I||_F = {obs_mix:.3f} (win [1.10,1.65]) | dm2_21/dm2_31 = {obs_r:.4f}\n")

    cases = [
        ("Up-like   (m_u,c,t)", s_up),
        ("Down-like (m_d,s,b)", s_dn),
        ("Lep-like  (m_e,u,t)", s_le),
        ("Step5-ext (~1.13)  ", s_s5),
    ]

    for regime, desc in [
        ("anarchic",     "REGIME 1: Anarchic M_R (random 3x3 complex symmetric, gauge-neutral nu_R)"),
        ("squared_hier", "REGIME 2: Hierarchical M_R ~ U_R^T diag(d_i^2) U_R (matches m_D^2)"),
    ]:
        print(desc)
        print("-" * 90)
        print(f"{'m_D shape':<20} | {'m_D NF':>6} -> {'m_nu NF med (IQR)':>19} | "
              f"{'mix med':>7} | {'HitShp':>6} {'HitMix':>6} {'BOTH':>6} | {'r_med':>6}")
        print("-" * 90)
        for label, s_vec in cases:
            md_nf = shape_metrics(s_vec)["nuc_frob"]
            res = batch_seesaw_metrics(s_vec, regime)
            iqr = f"{res['nf_med']:.3f} ({res['nf_q25']:.2f}-{res['nf_q75']:.2f})"
            print(f"{label:<20} | {md_nf:6.3f} -> {iqr:>19} | "
                  f"{res['mix_med']:7.3f} | {100*res['hit_shape']:5.1f}% {100*res['hit_mix']:5.1f}% "
                  f"{100*res['hit_both']:5.1f}% | {res['r_med']:6.3f}")
        print()

    print("Key insight to look for:")
    print("  - If m_D is strongly hierarchical and M_R is anarchic, m_nu STAYS very hierarchical")
    print("    and mixing stays small (unlike observed PMNS!).")
    print("  - If M_R cancels the m_D^2 hierarchy (squared_hier), m_nu leaps straight into")
    print("    the observed flatness AND large PMNS mixing window!")


if __name__ == "__main__":
    main()
