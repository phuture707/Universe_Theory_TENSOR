"""
Step 8: Testing the origin of the (10 vs 5bar) leg-cost asymmetry
using SU(5) group-theory invariants, sweeping eps, and checking Koide Q.

In SU(5), the 10 is a rank-2 antisymmetric tensor and 5bar is a rank-1 vector:
  - Pure flat 5bar (rho = inf): w_5b = (1, 1, 1)
  - Dynkin index ratio T(10)/T(5bar) = (3/2)/(1/2) = 3.0
  - Tensor rank ratio  2 / 1                       = 2.0
  - Casimir ratio      C2(10)/C2(5bar) = 3.6/2.4   = 1.5

We define the 1-parameter group-theory leg ansatz:
  w_10 = (eps^2,      eps,      1)
  w_5b = (eps^(2/r),  eps^(1/r), 1)   where r = kappa_10 / kappa_5bar

so BOTH the mass hierarchies AND the 10-vs-5bar asymmetry come from
ONLY ONE parameter (eps) plus a fixed SU(5) group-theory ratio r!

Also checks:
  1. Best-fit eps* for each r against all 6 SM observables at 1e16 GeV.
  2. Whether eps* sits near natural GUT constants (alpha_GUT, g/4pi, etc.).
  3. Whether charged-lepton Koide Q = 0.6679 is typical or anomalous in
     the lopsided O(1) ensemble.
"""

import numpy as np


def random_c(rng: np.random.Generator, n: int, sym: bool = False) -> np.ndarray:
    A = (rng.normal(size=(n, 3, 3)) + 1j * rng.normal(size=(n, 3, 3))) / np.sqrt(2.0)
    if sym:
        return 0.5 * (A + np.transpose(A, (0, 2, 1)))
    return A


def batch_svd_nf_u_q(M: np.ndarray):
    """Return normalized nuclear/Frobenius, left unitary U, and Koide Q."""
    H = np.einsum("nij,nkj->nik", M, M.conj())  # M M^dag => left singular vectors U
    w, U = np.linalg.eigh(H)
    s = np.sqrt(np.maximum(w, 0.0))
    s_hat = s / np.maximum(np.linalg.norm(s, axis=1, keepdims=True), 1e-300)
    nf = np.sum(s_hat, axis=1)
    sqrt_s = np.sqrt(np.maximum(s, 0.0))
    q = np.sum(s, axis=1) / np.maximum(np.sum(sqrt_s, axis=1) ** 2, 1e-300)
    return nf, U, q


def eval_point(eps: float, ratio: float, n: int = 8000, seed: int = 808) -> dict:
    rng = np.random.default_rng(seed)
    w_10 = np.array([eps**2, eps, 1.0])
    if np.isinf(ratio):
        w_5b = np.array([1.0, 1.0, 1.0])
    else:
        e5 = eps ** (1.0 / ratio)
        w_5b = np.array([e5**2, e5, 1.0])

    Yu = random_c(rng, n) * np.outer(w_10, w_10)[None, :, :]
    Yd = random_c(rng, n) * np.outer(w_10, w_5b)[None, :, :]
    Ye = random_c(rng, n) * np.outer(w_5b, w_10)[None, :, :]
    Mv = random_c(rng, n, sym=True) * np.outer(w_5b, w_5b)[None, :, :]

    nf_u, U_u, _ = batch_svd_nf_u_q(Yu)
    nf_d, U_d, _ = batch_svd_nf_u_q(Yd)
    nf_e, U_e, q_e = batch_svd_nf_u_q(Ye)
    nf_v, U_v, _ = batch_svd_nf_u_q(Mv)

    I3 = np.eye(3)[None, :, :]
    ckm_d = np.linalg.norm(np.abs(np.einsum("nji,njk->nik", U_u.conj(), U_d)) - I3, axis=(1, 2))
    pmns_d = np.linalg.norm(np.abs(np.einsum("nji,njk->nik", U_e.conj(), U_v)) - I3, axis=(1, 2))

    # All 6 quantitative windows simultaneously
    win = (
        (nf_u < 1.02)
        & (nf_d >= 1.005) & (nf_d <= 1.15)
        & (nf_e >= 1.005) & (nf_e <= 1.15)
        & (nf_v >= 1.155) & (nf_v <= 1.65)
        & (ckm_d <= 0.60)
        & (pmns_d >= 1.05)
    )

    # Koide closeness: |Q_e - 2/3| < 0.005
    koide_hit = np.abs(q_e - (2.0 / 3.0)) < 0.005

    return {
        "hit6": float(np.mean(win)),
        "nf_u": float(np.median(nf_u)),
        "nf_d": float(np.median(nf_d)),
        "nf_e": float(np.median(nf_e)),
        "nf_v": float(np.median(nf_v)),
        "ckm": float(np.median(ckm_d)),
        "pmns": float(np.median(pmns_d)),
        "q_e_med": float(np.median(q_e)),
        "q_e_p90": float(np.percentile(q_e, 90)),
        "koide_hit": float(np.mean(koide_hit)),
    }


def main():
    eps_grid = np.array([0.02, 0.04, 0.06, 0.08, 0.10, 0.12, 0.15, 0.18, 0.22])
    ratios = [
        ("Casimir C2(10)/C2(5b) = 1.5", 1.5),
        ("Tensor rank   2 / 1   = 2.0", 2.0),
        ("Dynkin  T(10)/T(5b)   = 3.0", 3.0),
        ("Pure flat 5bar        = inf", np.inf),
    ]

    print("=" * 92)
    print("STEP 8: SU(5) GROUP-THEORY LEG-RATIO SWEEP  (ONLY 1 FREE PARAMETER: eps)")
    print("=" * 92)
    print(f"SM @1e16 targets: Up=1.003, Down=1.022, Lep=1.057, Nu=1.16-1.45, CKM=0.328, PMNS=1.357\n")

    print(f"{'SU(5) rule':<29} | {'eps*':>5} {'Hit6%':>6} | "
          f"{'Up':>5} {'Dn':>5} {'Lep':>5} {'Nu':>5} | {'CKM':>5} {'PMNS':>5} | {'Q_e med':>7}")
    print("-" * 92)

    best_overall = None
    for label, r in ratios:
        best = None
        for eps in eps_grid:
            res = eval_point(eps, r)
            if best is None or res["hit6"] > best[1]["hit6"]:
                best = (eps, res)
        eps_s, res = best
        print(f"{label:<29} | {eps_s:5.2f} {100*res['hit6']:5.1f}% | "
              f"{res['nf_u']:5.3f} {res['nf_d']:5.3f} {res['nf_e']:5.3f} {res['nf_v']:5.3f} | "
              f"{res['ckm']:5.3f} {res['pmns']:5.3f} | {res['q_e_med']:7.4f}")
        if best_overall is None or res["hit6"] > best_overall[2]["hit6"]:
            best_overall = (label, eps_s, res, r)

    # Fine check around best overall model's Koide Q distribution
    lbl, eps_s, res, r_s = best_overall
    print("\n" + "=" * 92)
    print(f"KOIDE Q CHECK ON BEST MODEL ({lbl}, eps* = {eps_s:.2f}):")
    print("=" * 92)
    print(f"  Observed charged-lepton Koide Q @1e16 : 0.66793  (2/3 = 0.66667)")
    print(f"  Model median Q_e                      : {res['q_e_med']:.4f}")
    print(f"  Model 90th percentile Q_e             : {res['q_e_p90']:.4f}")
    print(f"  Fraction within |Q_e - 2/3| < 0.005   : {100*res['koide_hit']:.2f}%")

    # Compare eps* to simple GUT-scale numbers
    g_gut = 0.53
    alpha_gut = g_gut**2 / (4.0 * np.pi)
    print("\n" + "=" * 92)
    print("NATURAL GUT-SCALE REFERENCE NUMBERS NEAR eps*:")
    print("=" * 92)
    print(f"  alpha_GUT = g^2 / (4 pi)      ~ {alpha_gut:.4f}")
    print(f"  g / (4 pi)                    ~ {g_gut / (4.0 * np.pi):.4f}")
    print(f"  sqrt(alpha_GUT)               ~ {np.sqrt(alpha_gut):.4f}  (Cabibbo-scale!)")
    print(f"  alpha_GUT^(1/2) / 2           ~ {0.5 * np.sqrt(alpha_gut):.4f}")


if __name__ == "__main__":
    main()
