"""
1-loop Standard Model Renormalization Group (RG) evolution of the
3x3 Yukawa matrices (Y_u, Y_d, Y_e) and gauge couplings (g1, g2, g3)
from M_Z (91.19 GeV) up to the GUT scale (1e16 GeV).

Also computes tensor/matrix "cost" diagnostics at each scale:
  - Running masses & hierarchy ratios (m3/m2, m2/m1, m3/m1)
  - Rank-1 dominance: sigma_1^2 / sum(sigma_i^2)
  - Normalized von Neumann entropy of Y^dag Y (0 = pure rank-1, 1 = flat)
  - Effective rank: exp(S_vN)
  - Koide parameter Q = sum(m_i) / (sum(sqrt(m_i)))^2
  - CKM mixing angles and Frobenius distance ||V_CKM - I||_F
  - Classic m_b / m_tau unification check

Inputs use standard MS-bar values at M_Z = 91.1876 GeV (GUT-normalized g1).
"""

import time
import numpy as np
from scipy.integrate import solve_ivp

# --- Constants & MS-bar inputs at M_Z = 91.1876 GeV ---
M_Z = 91.1876        # GeV
V_EW = 246.22        # Higgs VEV (GeV), m_i = y_i * v / sqrt(2)
SQRT2 = np.sqrt(2.0)

# GUT-normalized gauge couplings at M_Z: g1 = sqrt(5/3) * g'
G1_MZ = 0.4614
G2_MZ = 0.6518
G3_MZ = 1.2143

# Running MS-bar quark and charged lepton masses at M_Z (GeV)
M_U_MZ = np.array([0.00127, 0.619, 171.7])
M_D_MZ = np.array([0.00267, 0.05316, 2.85])
M_E_MZ = np.array([0.00048657, 0.10272, 1.7462])

# Standard PDG CKM parameters
TH12 = 0.22735
TH23 = 0.0419
TH13 = 0.00368
DELTA_CKM = 1.196


def build_ckm(th12: float, th23: float, th13: float, delta: float) -> np.ndarray:
    c12, s12 = np.cos(th12), np.sin(th12)
    c23, s23 = np.cos(th23), np.sin(th23)
    c13, s13 = np.cos(th13), np.sin(th13)
    e_id = np.exp(-1j * delta)
    return np.array([
        [c12 * c13, s12 * c13, s13 * e_id],
        [-s12 * c23 - c12 * s23 * s13 * np.conj(e_id),
          c12 * c23 - s12 * s23 * s13 * np.conj(e_id),
          s23 * c13],
        [ s12 * s23 - c12 * c23 * s13 * np.conj(e_id),
         -c12 * s23 - s12 * c23 * s13 * np.conj(e_id),
          c23 * c13],
    ], dtype=np.complex128)


def pack(g1, g2, g3, Yu, Yd, Ye):
    return np.concatenate([
        np.array([g1, g2, g3], dtype=np.float64),
        Yu.real.ravel(), Yu.imag.ravel(),
        Yd.real.ravel(), Yd.imag.ravel(),
        Ye.real.ravel(), Ye.imag.ravel(),
    ])


def unpack(state):
    g1, g2, g3 = state[0], state[1], state[2]
    idx = 3
    def take_mat(i):
        re = state[i:i+9].reshape(3, 3)
        im = state[i+9:i+18].reshape(3, 3)
        return re + 1j * im, i + 18
    Yu, idx = take_mat(idx)
    Yd, idx = take_mat(idx)
    Ye, idx = take_mat(idx)
    return g1, g2, g3, Yu, Yd, Ye


def sm_rge_1loop(t, state):
    """1-loop Standard Model beta functions, dX/d(ln mu)."""
    g1, g2, g3, Yu, Yd, Ye = unpack(state)
    loop = 1.0 / (16.0 * np.pi**2)

    # Gauge beta functions: (41/10, -19/6, -7)
    dg1 = loop * (41.0 / 10.0) * g1**3
    dg2 = loop * (-19.0 / 6.0) * g2**3
    dg3 = loop * (-7.0) * g3**3

    YuYu = Yu @ Yu.conj().T
    YdYd = Yd @ Yd.conj().T
    YeYe = Ye @ Ye.conj().T

    # Trace term T = Tr(3 Yu^dag Yu + 3 Yd^dag Yd + Ye^dag Ye)
    T = np.real(3.0 * np.trace(YuYu) + 3.0 * np.trace(YdYd) + np.trace(YeYe))

    I3 = np.eye(3, dtype=np.complex128)
    gamma_u = (17.0 / 20.0) * g1**2 + (9.0 / 4.0) * g2**2 + 8.0 * g3**2
    gamma_d = (1.0 / 4.0) * g1**2 + (9.0 / 4.0) * g2**2 + 8.0 * g3**2
    gamma_e = (9.0 / 4.0) * g1**2 + (9.0 / 4.0) * g2**2

    # Left-multiplication form preserves CKM running correctly
    dYu = loop * (1.5 * (YuYu - YdYd) + (T - gamma_u) * I3) @ Yu
    dYd = loop * (1.5 * (YdYd - YuYu) + (T - gamma_d) * I3) @ Yd
    dYe = loop * (1.5 * YeYe + (T - gamma_e) * I3) @ Ye

    return pack(dg1, dg2, dg3, dYu, dYd, dYe)


def koide_q(masses: np.ndarray) -> float:
    return float(np.sum(masses) / (np.sum(np.sqrt(masses)) ** 2))


def tensor_diagnostics(Y: np.ndarray):
    """SVD + rank/entropy diagnostics for a 3x3 Yukawa matrix."""
    s = np.sort(np.linalg.svd(Y, compute_uv=False))  # ascending: (s1, s2, s3)
    p = (s ** 2) / np.sum(s ** 2)
    rank1_dom = float(p[2])
    vn_entropy = float(-np.sum(p * np.log(np.maximum(p, 1e-300))))
    norm_entropy = vn_entropy / np.log(3.0)
    eff_rank = float(np.exp(vn_entropy))
    masses = s * V_EW / SQRT2
    return masses, rank1_dom, norm_entropy, eff_rank, koide_q(masses)


def extract_ckm(Yu: np.ndarray, Yd: np.ndarray) -> np.ndarray:
    """Return V_CKM = U_uL^dag U_dL with singular values sorted ascending."""
    Uu, su, _ = np.linalg.svd(Yu)
    Ud, sd, _ = np.linalg.svd(Yd)
    Uu = Uu[:, np.argsort(su)]
    Ud = Ud[:, np.argsort(sd)]
    V = Uu.conj().T @ Ud
    return np.abs(V)


def main():
    t0 = time.perf_counter()

    # Initial matrices in up-diagonal basis: Yu = diag(y_u), Yd = V_CKM diag(y_d)
    V0 = build_ckm(TH12, TH23, TH13, DELTA_CKM)
    Yu0 = np.diag(M_U_MZ * SQRT2 / V_EW).astype(np.complex128)
    Yd0 = V0 @ np.diag(M_D_MZ * SQRT2 / V_EW).astype(np.complex128)
    Ye0 = np.diag(M_E_MZ * SQRT2 / V_EW).astype(np.complex128)

    y0 = pack(G1_MZ, G2_MZ, G3_MZ, Yu0, Yd0, Ye0)

    scales_gev = np.array([M_Z, 1e3, 1e6, 1e10, 1e14, 1e16])
    t_eval = np.log(scales_gev / M_Z)

    sol = solve_ivp(
        sm_rge_1loop,
        (0.0, t_eval[-1]),
        y0,
        t_eval=t_eval,
        method="RK45",
        rtol=1e-10,
        atol=1e-12,
    )
    elapsed_ms = (time.perf_counter() - t0) * 1000.0

    print(f"1-loop SM RG evolution complete in {elapsed_ms:.1f} ms")
    print("=" * 78)
    print(f"{'Scale (GeV)':>12} | {'g1':>6} {'g2':>6} {'g3':>6} | "
          f"{'y_t':>6} {'y_b':>7} {'y_tau':>7} | {'m_b/m_tau':>9}")
    print("-" * 78)

    for i, mu in enumerate(scales_gev):
        g1, g2, g3, Yu, Yd, Ye = unpack(sol.y[:, i])
        mu_u, *_ = tensor_diagnostics(Yu)
        mu_d, *_ = tensor_diagnostics(Yd)
        mu_e, *_ = tensor_diagnostics(Ye)
        yt = mu_u[2] * SQRT2 / V_EW
        yb = mu_d[2] * SQRT2 / V_EW
        ytau = mu_e[2] * SQRT2 / V_EW
        print(f"{mu:12.2e} | {g1:6.3f} {g2:6.3f} {g3:6.3f} | "
              f"{yt:6.3f} {yb:7.4f} {ytau:7.4f} | {mu_d[2]/mu_e[2]:9.3f}")

    print("\n" + "=" * 78)
    print("TENSOR / RANK / ENTROPY DIAGNOSTICS: M_Z vs. GUT SCALE (1e16 GeV)")
    print("=" * 78)
    header = (f"{'Sector':<10} {'Scale':>8} | {'m3/m2':>8} {'m2/m1':>8} {'m3/m1':>10} | "
              f"{'Rank1%':>8} {'S_norm':>7} {'EffRk':>6} {'Koide Q':>8}")
    print(header)
    print("-" * len(header))

    for label, idx in [("M_Z", 0), ("1e16", -1)]:
        _, _, _, Yu, Yd, Ye = unpack(sol.y[:, idx])
        for name, Y in [("Up (u,c,t)", Yu), ("Down(d,s,b)", Yd), ("Lep(e,u,t)", Ye)]:
            m, r1, sn, er, q = tensor_diagnostics(Y)
            print(f"{name:<10} {label:>8} | {m[2]/m[1]:8.1f} {m[1]/m[0]:8.1f} {m[2]/m[0]:10.0f} | "
                  f"{100*r1:7.4f}% {sn:7.5f} {er:6.4f} {q:8.5f}")
        print("-" * len(header))

    # CKM check at M_Z vs 1e16 GeV
    print("\nCKM MIXING |V_CKM| AT M_Z vs. 1e16 GeV:")
    for label, idx in [("M_Z", 0), ("1e16 GeV", -1)]:
        _, _, _, Yu, Yd, _ = unpack(sol.y[:, idx])
        V = extract_ckm(Yu, Yd)
        dist = np.linalg.norm(V - np.eye(3), "fro")
        print(f"  {label:<8}: |V_us|={V[0,1]:.5f}  |V_cb|={V[1,2]:.5f}  |V_ub|={V[0,2]:.5f}  "
              f"|| |V|-I ||_F = {dist:.5f}")


if __name__ == "__main__":
    main()
