"""
Step 28: ZERO-CONTINUOUS-PARAMETER TEST — Locking lambda to the
         Dine-Seiberg-Witten (1987) Gravitational-Anomaly Scale!

    lambda_DSW  =  sqrt( Tr(q) / (192 * pi^2) )

With ZERO fitted continuous parameters:
  - 5:1  14C  (Tr(q) = 55):  lambda_DSW = 0.1704   (fitted was 0.18)
  - 6:1  11F  (Tr(q) = 65):  lambda_DSW = 0.1852   (fitted was 0.22)
  - 7:1  15C  (Tr(q) = 75):  lambda_DSW = 0.1989   (fitted was 0.26)

Also sweeps lambda in small steps around 0.1704 -> 0.190 for 5:1 14C to see
how sensitive NLL, RMS, IQR, |J_CKM|, and DESI survival are to tiny nudges
between 0.170 and 0.180 (and checks the exact delta Tr(q) = +6 nudge!).
"""

import numpy as np
from brutal_deluxe_tournament import eval_model
from atg_jarlskog_test import jarlskog_batch
from dynkin_3_deep_test import random_c, svd_left


def get_j_ckm(qL, uR, dR, LL, eR, lam, gj=3.0, n=30000, seed=2800):
    rng = np.random.default_rng(seed)
    mk = lambda ex: np.array([lam**p for p in ex], dtype=np.float64)
    Cu = random_c(rng, n)
    Cd = random_c(rng, n)
    Yu = Cu * np.outer(mk(qL), mk(uR))[None, :, :]
    Yd = Cd * np.outer(mk(qL), mk(dR))[None, :, :]
    _, Uu = svd_left(Yu)
    _, Ud = svd_left(Yd)
    V = np.einsum("nji,njk->nik", Uu.conj(), Ud)
    return float(np.median(np.abs(jarlskog_batch(V))))


def main():
    print("=" * 94)
    print("STEP 28: ZERO-CONTINUOUS-PARAMETER DINE-SEIBERG-WITTEN TEST  [lam = sqrt(Tr(q) / 192 pi^2)]")
    print("=" * 94)

    models = [
        ("5:1 14C (16:16:16)", (3,2,0), (4,1,0), (1,0,0), (1,0,0), (3,2,0), 55, 0.18),
        ("6:1 11F (19:19:19)", (4,2,0), (4,2,0), (1,0,0), (1,0,0), (4,2,0), 65, 0.22),
        ("7:1 15C (22:22:22)", (4,3,0), (5,2,0), (1,0,0), (1,0,0), (5,2,0), 75, 0.26),
    ]

    print(f"{'Model':<20} | {'Tr(q)':>5} | {'lam_DSW':>7} {'fit':>5} | "
          f"{'NLL(DSW)':>8} {'RMS':>6} {'IQR':>5} {'90%':>5} | {'|J_CKM|':>9}")
    print("-" * 94)
    for i, (name, qL, uR, dR, LL, eR, trq, lam_fit) in enumerate(models):
        lam_dsw = float(np.sqrt(trq / (192.0 * np.pi**2)))
        res = eval_model(qL, uR, dR, LL, eR, lam_dsw, gj=3.0, n=40000, seed=2800 + i)
        j_m = get_j_ckm(qL, uR, dR, LL, eR, lam_dsw, seed=2850 + i)
        print(f"{name:<20} | {trq:5d} | {lam_dsw:7.4f} {lam_fit:5.2f} | "
              f"{res['nll']:8.2f} {res['rms']:6.3f} {res['in_iqr']:2d}/14 {res['in_90']:2d}/14 | {j_m:9.2e}")

    print("\n" + "=" * 94)
    print("FINE NUDGE SWEEP FOR 5:1 14C (16:16:16) AROUND lam_DSW = 0.1704 -> 0.1800 -> 0.2000")
    print("=" * 94)
    print(f"{'lambda':>8} | {'Note':<20} | {'NLL(↓)':>7} {'RMS(↓)':>7} | {'IQR':>5} {'90%':>5} | {'DESI<72':>7} | {'|J_CKM|':>9}")
    print("-" * 94)

    qL, uR, dR, LL, eR = (3,2,0), (4,1,0), (1,0,0), (1,0,0), (3,2,0)
    sweep = [
        (0.155, "below DSW"),
        (0.165, "just below DSW"),
        (0.1704, "EXACT DSW (Tr=55)"),
        (0.175, "midpoint 0.17-0.18"),
        (0.1794, "DSW (Tr=55 + 6)"),
        (0.185, "above fit"),
        (0.195, "higher"),
        (0.205, "Cabibbo-ish"),
    ]
    for i, (lam, note) in enumerate(sweep):
        res = eval_model(qL, uR, dR, LL, eR, lam, gj=3.0, n=40000, seed=2900 + i)
        j_m = get_j_ckm(qL, uR, dR, LL, eR, lam, seed=2950 + i)
        print(f"{lam:8.4f} | {note:<20} | {res['nll']:7.2f} {res['rms']:7.4f} | "
              f"{res['in_iqr']:2d}/14 {res['in_90']:2d}/14 | {100*res['desi_surv']:6.1f}% | {j_m:9.2e}")

    print("\nReference: SM @1e16 GeV |J_CKM| = 4.08e-05  (2-loop: 4.03e-05)")
    print("Note: sqrt(61 / 192 pi^2) = 0.1794 (just +6 to Tr(q), e.g., 1 heavy vector-like pair!).")


if __name__ == "__main__":
    main()
