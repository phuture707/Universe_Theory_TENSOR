"""
Step 4: Adding neutrinos via the 1-loop SM dimension-5 Weinberg operator
and comparing all four fermion sectors (Up, Down, Charged Leptons, Neutrinos)
against Rank-1, Flat, and Random 3x3 Anarchy baselines.

Because absolute neutrino mass scale and ordering are not yet pinned down,
we test four standard NuFIT-like benchmark scenarios:
  - NO (m1 = 0 eV)       : Normal ordering, lightest mass zero
  - NO (m1 = 0.01 eV)    : Normal ordering, mild offset
  - NO (m1 = 0.05 eV)    : Normal ordering, quasi-degenerate
  - IO (m3 = 0 eV)       : Inverted ordering, lightest mass zero

Also computes the PMNS vs CKM mixing distance || |V| - I ||_F and compares
against complex symmetric (Majorana) random matrix "anarchy".
"""

import numpy as np
from scipy.integrate import solve_ivp
from rg_evolve import (
    M_Z, V_EW, SQRT2, G1_MZ, G2_MZ, G3_MZ,
    M_U_MZ, M_D_MZ, M_E_MZ, TH12, TH23, TH13, DELTA_CKM,
    build_ckm, pack, unpack, sm_rge_1loop, extract_ckm,
)
from tensor_cost_probe import shape_metrics, ginibre_baseline

# --- Standard neutrino oscillation inputs (NuFIT-style central values) ---
DM2_21 = 7.42e-5   # eV^2
DM2_31_NO = 2.51e-3  # eV^2
DM2_32_IO = -2.49e-3 # eV^2

# PMNS mixing angles (radians)
PMNS_TH12 = np.radians(33.41)
PMNS_TH23 = np.radians(49.1)
PMNS_TH13 = np.radians(8.54)
PMNS_DELTA = np.radians(197.0)

# Higgs quartic at M_Z in V(H) = mu^2 H^dag H + lambda (H^dag H)^2 (m_H ~ 125.25 GeV)
LAMBDA_MZ = (125.25 ** 2) / (2.0 * V_EW ** 2)


def pack_with_nu(g1, g2, g3, lam, Yu, Yd, Ye, kappa):
    return np.concatenate([
        np.array([g1, g2, g3, lam], dtype=np.float64),
        Yu.real.ravel(), Yu.imag.ravel(),
        Yd.real.ravel(), Yd.imag.ravel(),
        Ye.real.ravel(), Ye.imag.ravel(),
        kappa.real.ravel(), kappa.imag.ravel(),
    ])


def unpack_with_nu(state):
    g1, g2, g3, lam = state[0], state[1], state[2], state[3]
    idx = 4
    def take_mat(i):
        re = state[i:i+9].reshape(3, 3)
        im = state[i+9:i+18].reshape(3, 3)
        return re + 1j * im, i + 18
    Yu, idx = take_mat(idx)
    Yd, idx = take_mat(idx)
    Ye, idx = take_mat(idx)
    kappa, idx = take_mat(idx)
    return g1, g2, g3, lam, Yu, Yd, Ye, kappa


def sm_rge_with_weinberg(t, state):
    """1-loop SM RGE including Higgs quartic lambda and Weinberg operator kappa."""
    g1, g2, g3, lam, Yu, Yd, Ye, kappa = unpack_with_nu(state)
    loop = 1.0 / (16.0 * np.pi**2)

    dg1 = loop * (41.0 / 10.0) * g1**3
    dg2 = loop * (-19.0 / 6.0) * g2**3
    dg3 = loop * (-7.0) * g3**3

    YuYu = Yu @ Yu.conj().T
    YdYd = Yd @ Yd.conj().T
    YeYe = Ye @ Ye.conj().T
    Ye_dag_Ye = Ye.conj().T @ Ye

    T = np.real(3.0 * np.trace(YuYu) + 3.0 * np.trace(YdYd) + np.trace(YeYe))
    T4 = np.real(
        3.0 * np.trace(YuYu @ YuYu)
        + 3.0 * np.trace(YdYd @ YdYd)
        + np.trace(YeYe @ YeYe)
    )

    I3 = np.eye(3, dtype=np.complex128)
    gamma_u = (17.0 / 20.0) * g1**2 + (9.0 / 4.0) * g2**2 + 8.0 * g3**2
    gamma_d = (1.0 / 4.0) * g1**2 + (9.0 / 4.0) * g2**2 + 8.0 * g3**2
    gamma_e = (9.0 / 4.0) * g1**2 + (9.0 / 4.0) * g2**2

    dYu = loop * (1.5 * (YuYu - YdYd) + (T - gamma_u) * I3) @ Yu
    dYd = loop * (1.5 * (YdYd - YuYu) + (T - gamma_d) * I3) @ Yd
    dYe = loop * (1.5 * YeYe + (T - gamma_e) * I3) @ Ye

    # 1-loop Higgs quartic beta function (V = mu^2 H^dag H + lambda (H^dag H)^2)
    dlam = loop * (
        24.0 * lam**2
        - (9.0 / 5.0 * g1**2 + 9.0 * g2**2) * lam
        + (27.0 / 200.0) * g1**4
        + (9.0 / 20.0) * g1**2 * g2**2
        + (9.0 / 8.0) * g2**4
        + 4.0 * T * lam
        - 2.0 * T4
    )

    # 1-loop Weinberg operator beta function: m_nu = - (v^2 / 4) kappa
    alpha_k = -3.0 * g2**2 + 4.0 * lam + 2.0 * T
    dkappa = loop * (alpha_k * kappa - 1.5 * (kappa @ Ye_dag_Ye + Ye_dag_Ye.T @ kappa))

    return pack_with_nu(dg1, dg2, dg3, dlam, dYu, dYd, dYe, dkappa)


def neutrino_masses_eV(scenario: str) -> np.ndarray:
    if scenario == "NO (m1=0)":
        m1 = 0.0
        return np.array([m1, np.sqrt(m1**2 + DM2_21), np.sqrt(m1**2 + DM2_31_NO)])
    elif scenario == "NO (m1=0.01)":
        m1 = 0.01
        return np.array([m1, np.sqrt(m1**2 + DM2_21), np.sqrt(m1**2 + DM2_31_NO)])
    elif scenario == "NO (m1=0.05)":
        m1 = 0.05
        return np.array([m1, np.sqrt(m1**2 + DM2_21), np.sqrt(m1**2 + DM2_31_NO)])
    elif scenario == "IO (m3=0)":
        m3 = 0.0
        m2 = np.sqrt(m3**2 + abs(DM2_32_IO))
        m1 = np.sqrt(m2**2 - DM2_21)
        return np.array([m1, m2, m3])
    raise ValueError(scenario)


def symmetric_anarchy_baseline(n_samples: int = 50000, seed: int = 123) -> dict:
    """Random 3x3 complex symmetric (Majorana) Gaussian matrices (anarchy)."""
    rng = np.random.default_rng(seed)
    A = (rng.normal(size=(n_samples, 3, 3)) + 1j * rng.normal(size=(n_samples, 3, 3))) / np.sqrt(2.0)
    M = 0.5 * (A + np.transpose(A, (0, 2, 1)))
    svs = np.linalg.svd(M, compute_uv=False)
    keys = ["nuc_frob", "s_vn_norm", "eff_rank", "koide_q", "theta_deg", "dist_rank1"]
    accum = {k: np.empty(n_samples) for k in keys}
    for i in range(n_samples):
        m = shape_metrics(svs[i])
        for k in keys:
            accum[k][i] = m[k]
    return {k: (float(np.mean(v)), float(np.std(v))) for k, v in accum.items()}


def main():
    V_ckm0 = build_ckm(TH12, TH23, TH13, DELTA_CKM)
    U_pmns0 = build_ckm(PMNS_TH12, PMNS_TH23, PMNS_TH13, PMNS_DELTA)

    Yu0 = np.diag(M_U_MZ * SQRT2 / V_EW).astype(np.complex128)
    Yd0 = V_ckm0 @ np.diag(M_D_MZ * SQRT2 / V_EW).astype(np.complex128)
    Ye0 = np.diag(M_E_MZ * SQRT2 / V_EW).astype(np.complex128)

    t_gut = np.log(1e16 / M_Z)

    print("=" * 86)
    print("STEP 4: ALL FOUR SECTORS AT 1e16 GeV — INCLUDING NEUTRINOS (WEINBERG OPERATOR)")
    print("=" * 86)
    header = (f"{'Sector / Baseline':<20} | {'||Y||*/||Y||F':>13} {'S_vN':>7} {'EffRk':>6} "
              f"{'Koide Q':>8} {'Theta(°)':>8} {'d(Rank1)':>8}")
    print(header)
    print("-" * len(header))

    # Baselines
    for label, s in [("Pure Rank-1", np.array([0.0, 0.0, 1.0])), ("Flat (1,1,1)", np.array([1.0, 1.0, 1.0]))]:
        m = shape_metrics(s)
        print(f"{label:<20} | {m['nuc_frob']:13.5f} {m['s_vn_norm']:7.5f} {m['eff_rank']:6.4f} "
              f"{m['koide_q']:8.5f} {m['theta_deg']:8.3f} {m['dist_rank1']:8.5f}")

    gb = ginibre_baseline()
    sb = symmetric_anarchy_baseline()
    print(f"{'Random 3x3 (Dirac)':<20} | {gb['nuc_frob'][0]:13.5f} {gb['s_vn_norm'][0]:7.5f} "
          f"{gb['eff_rank'][0]:6.4f} {gb['koide_q'][0]:8.5f} {gb['theta_deg'][0]:8.3f} {gb['dist_rank1'][0]:8.5f}")
    print(f"{'Random 3x3 (Major.)':<20} | {sb['nuc_frob'][0]:13.5f} {sb['s_vn_norm'][0]:7.5f} "
          f"{sb['eff_rank'][0]:6.4f} {sb['koide_q'][0]:8.5f} {sb['theta_deg'][0]:8.3f} {sb['dist_rank1'][0]:8.5f}")
    print("-" * len(header))

    # Run Weinberg RGE for each neutrino scenario
    nu_results = {}
    charged_printed = False
    for sc in ["NO (m1=0)", "NO (m1=0.01)", "NO (m1=0.05)", "IO (m3=0)"]:
        m_nu_eV = neutrino_masses_eV(sc)
        # m_nu = - (v^2 / 4) kappa  => kappa ~ m_nu_GeV (overall factor drops out in shape)
        m_nu_GeV = m_nu_eV * 1e-9
        kappa0 = U_pmns0.conj() @ np.diag(m_nu_GeV) @ U_pmns0.conj().T
        # Scale kappa0 by 4/v^2 (purely physical units)
        kappa0 = kappa0 * (4.0 / (V_EW ** 2))

        y0 = pack_with_nu(G1_MZ, G2_MZ, G3_MZ, LAMBDA_MZ, Yu0, Yd0, Ye0, kappa0)
        sol = solve_ivp(sm_rge_with_weinberg, (0.0, t_gut), y0, t_eval=[0.0, t_gut], rtol=1e-10, atol=1e-12)
        _, _, _, _, Yu, Yd, Ye, kappa = unpack_with_nu(sol.y[:, -1])

        if not charged_printed:
            for name, Y in [("Up (u,c,t) @1e16", Yu), ("Down(d,s,b) @1e16", Yd), ("Lep(e,mu,t) @1e16", Ye)]:
                m = shape_metrics(np.linalg.svd(Y, compute_uv=False))
                print(f"{name:<20} | {m['nuc_frob']:13.5f} {m['s_vn_norm']:7.5f} {m['eff_rank']:6.4f} "
                      f"{m['koide_q']:8.5f} {m['theta_deg']:8.3f} {m['dist_rank1']:8.5f}")
            print("-" * len(header))
            charged_printed = True

        sv_k = np.linalg.svd(kappa, compute_uv=False)
        m_k = shape_metrics(sv_k)
        nu_results[sc] = (m_nu_eV, m_k)
        tag = f"nu {sc}"
        print(f"{tag:<20} | {m_k['nuc_frob']:13.5f} {m_k['s_vn_norm']:7.5f} {m_k['eff_rank']:6.4f} "
              f"{m_k['koide_q']:8.5f} {m_k['theta_deg']:8.3f} {m_k['dist_rank1']:8.5f}")

    # Sigma-distance vs Majorana random anarchy
    print("\nSIGMA-DISTANCE FROM RANDOM 3x3 MAJORANA ANARCHY (||Y||*/||Y||F at 1e16 GeV):")
    mean_s, std_s = sb["nuc_frob"]
    for sc, (m_ev, mk) in nu_results.items():
        z = (mk["nuc_frob"] - mean_s) / std_s
        print(f"  nu {sc:<13} (sum m={np.sum(m_ev):.3f} eV): ||k||*/||k||F = {mk['nuc_frob']:.5f}  "
              f"(anarchy = {mean_s:.4f} +/- {std_s:.4f}, z = {z:+.2f} sigma)")

    # Mixing matrix distance comparison: CKM vs PMNS
    print("\nMIXING MATRIX DISTANCE FROM IDENTITY || |V| - I ||_F:")
    V_ckm_abs = np.abs(V_ckm0)
    U_pmns_abs = np.abs(U_pmns0)
    rng = np.random.default_rng(7)
    haar_dists = []
    for _ in range(5000):
        Z = (rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))) / np.sqrt(2.0)
        Q, _ = np.linalg.qr(Z)
        haar_dists.append(np.linalg.norm(np.abs(Q) - np.eye(3), "fro"))
    print(f"  CKM  (quarks)    : {np.linalg.norm(V_ckm_abs - np.eye(3), 'fro'):.4f}  (tightly aligned)")
    print(f"  PMNS (neutrinos) : {np.linalg.norm(U_pmns_abs - np.eye(3), 'fro'):.4f}  (wildly mixed)")
    print(f"  Random Haar 3x3  : {np.mean(haar_dists):.4f} +/- {np.std(haar_dists):.4f}")


if __name__ == "__main__":
    main()
