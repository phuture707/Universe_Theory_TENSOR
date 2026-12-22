"""
Step 32: THE DESI DR2 LEASH — Can Zero-Noise A4 Modular Seesaw Survive
         Cosmology (sum(m_nu) < 163 meV and < 72 meV)?

In Step 31, the full zero-noise A4 Type-I seesaw nailed sin^2 th12,
sin^2 th13, and r_nu to 0.00 sigma (chi^2 = 13.69) — BUT cheated by
pushing g1 -> 6.0 into a quasi-degenerate corner with sum(m_nu) = 365 meV!

Now we put a hard DESI DR2 cosmological leash on the optimizer:
  - Run A: w0waCDM leash  ->  sum(m_nu) < 163 meV
  - Run B: Tight leash    ->  sum(m_nu) <  80 meV
  - Run C: Strict LCDM    ->  sum(m_nu) <  64 meV
"""

import numpy as np
from scipy.optimize import minimize
from modular_a4_full_seesaw import S_A4_P, print_fit
from modular_a4_seesaw_exact import build_M_triplet, obs_from_M, chi2_obs, S_A4


def run_leashed(label: str, cap_meV: float, n_rand: int = 8000, seed: int = 3232):
    rng = np.random.default_rng(seed)

    def loss(p):
        rt, it, g1m, g1p, g2m, g2p = p
        if abs(rt) > 0.52 or it < 0.86 or it > 2.2 or g1m < 0 or g2m < 0 or g1m > 6 or g2m > 6:
            return 1e9
        MR = build_M_triplet(complex(rt, it)) + (g1m * np.exp(1j * g1p)) * S_A4 + (g2m * np.exp(1j * g2p)) * S_A4_P
        if abs(np.linalg.det(MR)) < 1e-10:
            return 1e9
        o = obs_from_M(-np.linalg.inv(MR), "NO")
        c2 = chi2_obs(o, "NO")
        # Smooth hard wall penalty above cap_meV
        if o["sum_meV"] > cap_meV:
            c2 += 1e4 * (o["sum_meV"] - cap_meV) ** 2
        return float(c2)

    starts = []
    for _ in range(n_rand):
        rt = float(rng.uniform(-0.5, 0.5))
        it = float(rng.uniform(0.87, 1.85))
        if rt**2 + it**2 < 0.99:
            continue
        p = (rt, it, float(rng.uniform(0.05, 3.0)), float(rng.uniform(-np.pi, np.pi)),
             float(rng.uniform(0.05, 3.0)), float(rng.uniform(-np.pi, np.pi)))
        starts.append((loss(p), p))
    starts.sort(key=lambda x: x[0])

    best_opt = None
    for _, p0 in starts[:10]:
        opt = minimize(loss, p0, method="Nelder-Mead", options={"maxiter": 6000, "xatol": 1e-7})
        if best_opt is None or opt.fun < best_opt.fun:
            best_opt = opt

    rt, it, g1m, g1p, g2m, g2p = best_opt.x
    MR = build_M_triplet(complex(rt, it)) + (g1m * np.exp(1j * g1p)) * S_A4 + (g2m * np.exp(1j * g2p)) * S_A4_P
    o = obs_from_M(-np.linalg.inv(MR), "NO")
    c2_raw = chi2_obs(o, "NO")
    print_fit(
        f"{label}  (cap sum(m_v) < {cap_meV:.0f} meV)",
        o, c2_raw,
        f"tau*={rt:+.5f}+{it:.5f}i | g1*={g1m:.4f}e^({np.degrees(g1p):+.1f}°i) | g2*={g2m:.4f}e^({np.degrees(g2p):+.1f}°i)",
    )


def main():
    print("=" * 92)
    print("STEP 32: ZERO-NOISE A4 MODULAR SEESAW UNDER HARD DESI DR2 LEASHES")
    print("=" * 92)
    run_leashed("A. DESI w0waCDM leash", 163.0, n_rand=8000, seed=3201)
    run_leashed("B. Tight NO leash    ",  80.0, n_rand=8000, seed=3202)
    run_leashed("C. Strict LCDM leash ",  64.0, n_rand=8000, seed=3203)


if __name__ == "__main__":
    main()
