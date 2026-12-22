"""
Step 7: The "Lopsided Left-Handed Leg" Tensor-Factorization Test.

Follows directly from Step 6's refutation of random M_R scrambling.
Tests the minimal outer-product ("leg-cost") ansatz inspired by
SU(5) lopsided flavor models (Albright-Barr, Hall-Murayama-Weiner):

    Y_f = C_f * outer(w_L, w_R)

where every entry of C_f is pure random O(1) complex Gaussian noise
(NO tuned zeros, NO special symmetries, NO aligned M_R!).

Only the 5 fermion representations (legs) carry simple 1-parameter weights:
    SU(5) 10   (Q_L, u_R, e_R):  w_10  = (eps_10^2, eps_10, 1)
    SU(5) 5bar (d_R, L_L)     :  w_5b  = (1, 1, 1)   [unconstrained!]

Compare TWO variants (20,000 random Universes each):
  - Variant A (Pure SU(5) lopsided, 1 parameter: eps):
      w(Q_L) = w(u_R) = w(e_R) = (eps^2, eps, 1)
      w(d_R) = w(L_L)          = (1, 1, 1)      [flat!]
  - Variant B (2 parameters: eps_10, eps_5b):
      w(Q_L) = w(u_R) = w(e_R) = (eps_10^2, eps_10, 1)
      w(d_R) = w(L_L)          = (eps_5b, eps_5b, 1)  [mildly suppressed 5bar]

Checks whether pure O(1) noise * leg-weights simultaneously reproduces:
  1. Extreme Up hierarchy    (actual @1e16: ||Y||*/||Y||F = 1.003)
  2. Moderate Down hierarchy (actual @1e16: ||Y||*/||Y||F = 1.022)
  3. Charged lepton hierarchy(actual @1e16: ||Y||*/||Y||F = 1.057)
  4. Flat-ish neutrinos      (target NO/IO: ||Y||*/||Y||F in [1.155, 1.65])
  5. Small CKM mixing        (actual @1e16: || |V| - I ||_F = 0.328)
  6. Huge PMNS mixing        (actual:       || |U| - I ||_F = 1.357)
"""

import numpy as np


def random_c(rng: np.random.Generator, n: int, sym: bool = False) -> np.ndarray:
    A = (rng.normal(size=(n, 3, 3)) + 1j * rng.normal(size=(n, 3, 3))) / np.sqrt(2.0)
    if sym:
        return 0.5 * (A + np.transpose(A, (0, 2, 1)))
    return A


def batch_svd_nf(M: np.ndarray):
    """Return normalized nuclear/Frobenius ratio and left unitary U (sorted asc)."""
    H = np.einsum("nij,nkj->nik", M, M.conj())  # M M^dag => left singular vectors U
    w, U = np.linalg.eigh(H)
    s = np.sqrt(np.maximum(w, 0.0))
    s_hat = s / np.maximum(np.linalg.norm(s, axis=1, keepdims=True), 1e-300)
    nf = np.sum(s_hat, axis=1)
    return nf, U


def run_variant(name: str, w_10: np.ndarray, w_5b: np.ndarray, n: int = 20000, seed: int = 707):
    rng = np.random.default_rng(seed)

    # Outer-product leg weights
    W_u = np.outer(w_10, w_10)[None, :, :]  # Q_L x u_R
    W_d = np.outer(w_10, w_5b)[None, :, :]  # Q_L x d_R
    W_e = np.outer(w_5b, w_10)[None, :, :]  # L_L x e_R
    W_v = np.outer(w_5b, w_5b)[None, :, :]  # L_L x L_L (Weinberg)

    Yu = random_c(rng, n) * W_u
    Yd = random_c(rng, n) * W_d
    Ye = random_c(rng, n) * W_e
    Mv = random_c(rng, n, sym=True) * W_v

    nf_u, U_u = batch_svd_nf(Yu)
    nf_d, U_d = batch_svd_nf(Yd)
    nf_e, U_e = batch_svd_nf(Ye)
    nf_v, U_v = batch_svd_nf(Mv)

    # Mixing matrices: V_CKM = U_u^dag U_d, U_PMNS = U_e^dag U_v
    I3 = np.eye(3)[None, :, :]
    V_ckm = np.einsum("nji,njk->nik", U_u.conj(), U_d)
    U_pmns = np.einsum("nji,njk->nik", U_e.conj(), U_v)

    ckm_d = np.linalg.norm(np.abs(V_ckm) - I3, axis=(1, 2))
    pmns_d = np.linalg.norm(np.abs(U_pmns) - I3, axis=(1, 2))

    # Ordering check: Up < Down~Lepton < Neutrino AND CKM << PMNS
    order_mass = (nf_u < nf_d) & (nf_d < nf_v) & (nf_e < nf_v)
    order_mix = ckm_d < 0.5 * pmns_d

    # Tight quantitative window match
    win = (
        (nf_u < 1.02)
        & (nf_d >= 1.005) & (nf_d <= 1.15)
        & (nf_e >= 1.005) & (nf_e <= 1.15)
        & (nf_v >= 1.155) & (nf_v <= 1.65)
        & (ckm_d <= 0.60)
        & (pmns_d >= 1.05)
    )

    print("=" * 88)
    print(f"{name}  (n = {n:,} random O(1) Universes)")
    print(f"  w_10 (Q_L, u_R, e_R) = {np.round(w_10, 4)}")
    print(f"  w_5b (d_R, L_L)      = {np.round(w_5b, 4)}")
    print("-" * 88)
    print(f"{'Observable':<22} | {'SM @1e16':>10} | {'Model Median':>12} | {'IQR (25%-75%)':>18}")
    print("-" * 88)
    for lbl, target, arr in [
        ("Up   ||Y||*/||Y||F", "1.003", nf_u),
        ("Down ||Y||*/||Y||F", "1.022", nf_d),
        ("Lep  ||Y||*/||Y||F", "1.057", nf_e),
        ("Nu   ||k||*/||k||F", "1.16-1.45", nf_v),
        ("CKM  || |V| - I ||", "0.328", ckm_d),
        ("PMNS || |U| - I ||", "1.357", pmns_d),
    ]:
        print(f"{lbl:<22} | {target:>10} | {np.median(arr):12.4f} | "
              f"{np.percentile(arr,25):8.4f} - {np.percentile(arr,75):7.4f}")
    print("-" * 88)
    print(f"  Qualitative ordering (Up < Down/Lep < Nu):  {100*np.mean(order_mass):5.1f}%")
    print(f"  Mixing split (CKM < 0.5 * PMNS):            {100*np.mean(order_mix):5.1f}%")
    print(f"  SIMULTANEOUS (mass order AND mixing split): {100*np.mean(order_mass & order_mix):5.1f}%")
    print(f"  ALL 6 QUANTITATIVE WINDOWS AT ONCE:         {100*np.mean(win):5.1f}%\n")


def main():
    # Variant A: pure 1-parameter SU(5) lopsided (eps = 0.08 ~ sqrt(m_c/m_t) or Cabibbo-ish)
    eps = 0.08
    run_variant(
        "VARIANT A: 1-parameter SU(5) lopsided (flat 5bar)",
        w_10=np.array([eps**2, eps, 1.0]),
        w_5b=np.array([1.0, 1.0, 1.0]),
    )

    # Variant B: 2-parameter lopsided (mildly weighted 5bar: [0.4, 0.7, 1.0])
    run_variant(
        "VARIANT B: 2-parameter SU(5) lopsided (mildly suppressed 5bar)",
        w_10=np.array([eps**2, eps, 1.0]),
        w_5b=np.array([0.4, 0.7, 1.0]),
    )


if __name__ == "__main__":
    main()
