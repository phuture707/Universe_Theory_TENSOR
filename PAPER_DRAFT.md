# Exact Anomaly-Consistent Leg-Cost Textures for the Standard Model Flavor Hierarchy

**Repository:** `phuture707/Universe_Theory_TENSOR`  
**Timestamp:** `2026-12-22T01:21:12Z`  
**Status:** Reproducible computational exploration / pre-registered predictions (not peer-reviewed)

![Summary Dashboard](./summary_dashboard.svg)

---

## Abstract

Motivated by the question of whether the Standard Model's fermion mass hierarchy and mixing contrast (hierarchical/aligned quarks vs. flatter/scrambled neutrinos) can emerge from minimal tensor-cost and arithmetic consistency constraints, we perform a 26-step computational study evolving Standard Model Yukawa matrices from $M_Z$ to $10^{16}\text{ GeV}$ (1-loop and dominant 2-loop QCD/top-Yukawa RG equations). We test and refute naive gauge-strength scaling ($R^2 \approx 0.66$) and random right-handed Majorana scrambling in a 6×6 Type-I seesaw (`0.0%–0.5%` hit rate), then perform an exhaustive Diophantine search over `2,756` small-integer Froggatt–Nielsen leg-charge assignments strictly obeying exact GUT-compatible Green–Schwarz anomaly cancellation ($A_3 = A_2 = A_1$).

We identify a sharp golden plateau at charge-sum ratios `sum(10) : sum(5bar) = 5:1 – 8:1` (`A = 16, 19, 22, 25`), where **1-continuous-parameter** models ($\lambda \approx 0.18 - 0.26$) with a zero-parameter Georgi–Jarlskog factor of 3 place **14/14** observables inside their 90% intervals (`RMS ≈ 0.495–0.572`), crush pure anarchy (`ΔNLL ≈ 491`) and minimal symmetric $SO(10)$ (`ΔNLL ≈ 43`), predict the **out-of-sample** quark Jarlskog CP-violation invariant (`|J_CKM| = 4.09×10⁻⁵` vs. SM `4.08×10⁻⁵` for `7:1`), and **pass a full 41,340-trial look-elsewhere correction** (`p = 1.5%–4.5%`, `~2.0σ–2.4σ`). Combining these exact anomaly-consistent charged-lepton matrices with a zero-parameter Tribimaximal ($A_4/S_4$) neutrino seed yields `13/13` inside 90% CI (`11/13` inside IQR for pure $SU(5)$ `6:1`, `NLL_13 = -14.82` for `5:1`). Across all finalists, we pre-register **Normal Ordering**, $\sum m_\nu \in [62.7,\; 74.2]\text{ meV}$, $m_\beta \in [12.8,\; 16.8]\text{ meV}$, and Majorana $m_{\beta\beta} \in [2.5,\; 5.5]\text{ meV}$.

---

## Key Quantitative Milestones

1. **Unbroken Monotonic Ladder (Steps 1–4):** Normalized nuclear-to-Frobenius ratio $\|Y\|_*/\|Y\|_F$ at $10^{16}\text{ GeV}$ runs monotonically from Pure Rank-1 (`1.000`) → Up (`1.003`) → Down (`1.022`) → Charged Leptons (`1.057`) → Neutrinos NO $m_1=0$ (`1.155`) → Random Majorana Anarchy (`1.533`) → Flat (`1.732`).
2. **Refuted Hypotheses (Steps 5–6):**
   - Naive exponential scaling in 1-loop gauge anomalous dimension $\gamma_f$ fails (`R^2 ≈ 0.66`).
   - Random heavy right-handed Majorana matrices $M_R$ in a 6×6 seesaw do **not** flatten or scramble a hierarchical $m_D$ (`0.0%–0.5%` simultaneous hit rate).
3. **Exact Green–Schwarz Conservation Laws (Steps 13–15, 20):**
   $$s_{u_R} + s_{d_R} = s_{Q_L} + s_{L_L}, \qquad s_{u_R} + s_{e_R} = 2 s_{Q_L}$$
   Across `k:1` (`k = 1..9`, `A = 3k + 1`), performance forms a sharp plateau at **`5:1 – 8:1`**:
   - **`5:1` (`14C`, `16:16:16`, $\lambda = 0.18$):** `NLL = -13.37`, `9/14` IQR, `14/14` 90% CI, `56.1%` DESI `<72 meV`, out-of-sample `|J_CKM| = 3.43×10⁻⁵`.
   - **`6:1` (`11F`, pure $SU(5)$ `19:19:19`, $\lambda = 0.22$):** `NLL = -13.03`, **`10/14` IQR**, `14/14` 90% CI, `50.1%` DESI `<72 meV`.
   - **`7:1` (`15C`, shared $C_e=C_d^T$ `22:22:22`, $\lambda = 0.26$):** **`NLL = -13.56`**, **`RMS = 0.497`**, `8/14` IQR, `14/14` 90% CI, out-of-sample `|J_CKM| = 4.09×10⁻⁵` (at $\lambda = 0.29$).
4. **Tribimaximal Neutrino Seed & Solar Sum Rule (Steps 21–23):**
   - `U_PMNS = U_e^\dagger U_TBM` automatically lifts $\sin^2\theta_{13}$ from `0` to `0.0189` (`5:1`) / `0.0282` (`6:1`) vs. NuFIT 6.0 `0.0220`, reaching **`NLL_13 = -14.82`** and **`11/13` IQR**.
   - Suppressing `|U_e[1,2]|` collapses the IQR width of $\cos\delta_{\text{CP}}$ by **`5.6×`** (`1.41 → 0.25`), centering on **`δ_CP ≈ 96° / 264°`** (`|J_PMNS| ≈ 0.033`).
5. **Stress & Falsification Tests (Steps 24–26):**
   - Scale invariance across $10^{14}–10^{19}\text{ GeV}$: max NLL drift `0.006–0.033`.
   - Dominant 2-loop QCD + top-Yukawa RG shifts: all mass ratios/CKM shift `< 0.7%`; champion NLL shifts `-0.003` to `-0.016`.
   - Full `2,756 × 15 = 41,340`-trial look-elsewhere test: **`p = 4.0%`** (scrambled, w/ GJ=3), **`p = 1.5%`** (random-hier), **`p = 4.5%`** (scrambled, no GJ=3).

---

## Limitations & Open Questions

- The `p = 1.5%–4.5%` look-elsewhere result is a **`~2.0σ–2.4σ` structural signal**, not a `5σ` discovery.
- These are **effective** leg-cost textures: the dynamical origin of $\lambda \approx 0.18–0.22$, the `GJ = 3` Clebsch factor, and the $U_{\text{TBM}}$ neutrino seed remain open UV-completion questions (e.g., modular flavor symmetries $A_4/S_4$, warped extra dimensions, or ATG-inspired tensor-network optimization).
- Full **pre-registered experimental predictions** (JUNO, Hyper-K, DUNE, DESI, Euclid, Simons Obs., KATRIN/Project 8, LEGEND-1000/nEXO) are archived in [`PREDICTIONS_2026.md`](./PREDICTIONS_2026.md).

---

## Reproducibility

Every script runs in seconds with Python 3.13 + `numpy` + `scipy` (no external data files required):

```bash
python rg_evolve.py
python brutal_deluxe_tournament.py
python observable_predictions.py
python atg_jarlskog_test.py
python full_tower_and_svg.py
python discrete_flavor_nu_test.py
python stress_and_null_test.py
python look_elsewhere_test.py
python twoloop_sensitivity.py
```
