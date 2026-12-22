# Pre-Registered Predictions (December 2026)

- **Last updated:** `2026-12-22T15:46:17Z` (**`v3.3-complete`, Steps 1–70 — unbroken `SU(6)`-descended `14C` + `5×5` seesaw**)
- **Active source scripts:** [`verify_all.py`](./verify_all.py), [`step63_su6_reconcile_ur.py`](./step63_su6_reconcile_ur.py), [`step69_grand_finale.py`](./step69_grand_finale.py), [`step70_explicit_5x5_seesaw.py`](./step70_explicit_5x5_seesaw.py)
- **Status:** Speculative research log / falsifiable benchmark card (not a peer-reviewed claim).

---

## Current Active Predictions (`v3.1` & `v3.2-final`, `Z_12` + `A_4` Rank-2)

*Anchored to **JUNO 207-day** ($\Delta m^2_{21} = 7.388\times 10^{-5}\text{ eV}^2$, $\sin^2\theta_{12} = 0.3036 \pm 0.0064$) + **NuFIT 6.0 NO** ($\Delta m^2_{31} = 2.51\times 10^{-3}\text{ eV}^2$). Minimal Rank-2 enforces $m_1 \equiv 0.000\text{ meV}$ and $\sum m_\nu \equiv 58.70\text{ meV}$ **exactly** (zero random cloud!).*

| Active Model | Ordering | $m_1$ (`meV`) | $\sum m_\nu$ (`meV`) | $m_\beta$ (`meV`) | $m_{\beta\beta}$ (`meV`, Majorana) | `sin²θ_12` | `sin²θ_23` | `sin²θ_13` | **`sin(δ_CP)`** |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`v3.2-final` (`Z_12` full `C_e`)** | **NO** | **`0.000`** | **`58.70`** | `8.78` | **`3.04`** | `0.3114` | `0.5185` | `0.0215` | **`+0.9527`** |
| **`v3.1 #1` (`α=210°, φ=225°`)** | **NO** | **`0.000`** | **`58.70`** | **`8.78`** | **`2.22`** | **`0.3036`** | **`0.5340`** | **`0.0220`** | **`+0.9896`** |
| **`v3.1 #2` (`α≡φ≡225°`)** | **NO** | **`0.000`** | **`58.70`** | `8.78` | **`2.22`** | **`0.3036`** | `0.6448` | **`0.0220`** | **`+1.0000`** |
| **`v3.1 #3` (`α=30°`, LO)** | **NO** | **`0.000`** | **`58.70`** | `8.78` | **`2.22`** | `0.3038` | `0.4661` | **`0.0220`** | **`-0.9896`** |
| **`14C` Rank-2 + TBM (50k MC)** | **NO** | **`0.000`** | **`58.70`** | `8.24` | `1.81` | `0.339` | `0.481` | `0.0171` | `|J|≈0.016` |

- **DESI DR2 $\Lambda$CDM (`< 64 meV` 95% CL):** **`100.0%` PASS** (`58.70 meV`).
- **Inverted Ordering escape hatch (`Step 38` / `Step 64`):** **NONE** (`5̄=(0,0,1)` fails `θ_13` & `r_nu` by `22×–39×`).
- **Exact quark CP (`v3.3` unbroken `SU(6)` Sym `Z_12`):** **`|J_CKM| = 3.90e-5`** (2-loop SM: `4.04e-5`, **`RMS = 0.0409` / `1.10×`**!).

### Heavy UV / `SU(6)` Scale Windows (Step 65 — Order-of-Magnitude Estimates, Far Beyond LHC)
| Heavy State | Scale Window (`GeV`) | Note |
| :--- | :---: | :--- |
| **Heavy `N_1` (seesaw)** | **`1.8 × 10¹³ – 6.1 × 10¹⁴`** | Across built-in `v3.3` couplings (`λ_DSW`, `y_t`, `g_GUT`, `1.0`) |
| **Lighter `N_2` (`N_1 / 5.53`)** | **`3.2 × 10¹² – 1.1 × 10¹⁴`** | **100%** of `y_D ∈ [0.01, √4π]` pass leptogenesis (`≥10⁹`) & sub-GUT (`≤10¹⁶`)! |
| **`SU(6)` GUT Higgs / `5 ⊕ 5̄'` / `Z'`** | **`2.1 × 10¹⁵ – 4.15 × 10¹⁷`** | $\lambda_{\mathrm{DSW}}^q M_{\mathrm{Pl}}$ (`q = 1..4`); decouples cleanly above colliders |

*Honest note: low-energy data only fixes the seesaw ratio $m_D^2 / M_R$ and relative scales (`r = 5.53`, `λ_DSW = 0.1704`), so these are order-of-magnitude UV windows, not exact masses.*

---

## Historical Baseline — Step 17 (`2026-12-22T01:04:14Z`, Pre-Rank-2 / Pre-`Z_12`)

*Preserved untouched for transparent timestamping (`observable_predictions.py`, `n = 50,000` random $\mathcal{O}(1)$ universes; NuFIT 6.0 $\Delta m^2_{21} = 7.43\times 10^{-5}\text{ eV}^2$, $\Delta m^2_{31} = 2.51\times 10^{-3}\text{ eV}^2$).*

| Finalist | Exact `A3=A2=A1`? | Ordering | $m_1$ (`meV`) | $\sum m_\nu$ (`meV`) | $m_\beta$ (`meV`) | $m_{\beta\beta}$ (`meV`, Majorana) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`8. Dynkin (2,1,0)`** | **YES** | **NO** | `3.28` (`0.00–13.18`) | **`62.71`** (`58.72–80.73`) | `13.60` (`5.52–29.86`) | `4.14` (`0.84–17.46`) |
| **`13J. 12G + LL(1,1/2,0)`** | no | **NO** | `4.38` (`0.00–14.32`) | **`64.34`** (`58.72–83.14`) | `14.77` (`5.89–32.61`) | `4.46` (`0.90–20.46`) |
| **`14C. Exact GS 16:16:16`** | **YES** | **NO** | `8.39` (`0.73–12.88`) | **`71.21`** (`59.49–80.10`) | `12.82` (`6.20–26.51`) | `2.50` (`0.53–14.22`) |
| **`15C. Exact GS 22:22:22`** | **YES** | **NO** | `9.94` (`2.42–16.04`) | **`74.17`** (`61.54–86.87`) | `16.84` (`8.64–34.19`) | `5.46` (`1.19–23.51`) |

---

## How Upcoming Experiments Score Us

| Experiment | Status (Dec 2026) | What It Measures | Our Prediction / Falsification Criterion |
| :--- | :--- | :--- | :--- |
| **JUNO** *(China)* | **Live** (data-taking since Aug 2025) | Mass ordering (NO vs. IO) + $\Delta m^2_{21}, \Delta m^2_{31}, \sin^2\theta_{12}$ | **NO.** Finding **Inverted Ordering (IO)** knocks out all 4 finalists at once. |
| **Hyper-Kamiokande** *(Japan)* | Construction (cavern done Jul 2025; target ~2028) | Mass ordering + $\delta_{\text{CP}}$ + $\theta_{23}$ octant | **NO**; $\theta_{23}$ octant consistent with lower/near-maximal (`~0.48`). |
| **DUNE** *(US)* | Construction | Mass ordering + $\delta_{\text{CP}}$ (1,300 km matter effect) | **NO.** |
| **DESI + CMB** *(Planck/ACT)* | Active | $\sum m_\nu$ ($\Lambda$CDM 95% CL ~`53–64 meV`; $w_0w_a$CDM ~`163 meV`) | **All 4 sit in `62.7–74.2 meV`.** If $\Lambda$CDM holds strictly below `~59 meV`, all 4 face tension alongside oscillations themselves. |
| **Euclid & Simons Obs.** | Scaling up | Independent $\sum m_\nu$ & dark energy ($w_0w_a$) cross-check | Distinguishes true `~63–74 meV` Normal Ordering from evolving dark energy. |
| **KATRIN / Project 8** | Active / Planned | Kinematic $m_\beta$ (KATRIN ~`450 meV`; Project 8 target ~`40 meV`) | **Null detection** predicted (`m_β ≈ 13–17 meV`, below even Project 8's target). |
| **KamLAND-Zen / LEGEND-1000 / nEXO** | Active / Planned | $0\nu\beta\beta$ effective mass $m_{\beta\beta}$ (target ~`5–20 meV`) | If Majorana: **`m_ββ ≈ 2.5–5.5 meV`** (far below IO's `~15–50 meV` band). Seeing `m_ββ ≳ 25 meV` strongly disfavors all 4. |

---

## Can This Help JUNO Directly?
Honestly, **no new signal is needed for JUNO**—JUNO is already engineered to measure $\Delta m^2_{21}$, $\Delta m^2_{31}$, $\sin^2\theta_{12}$, and Normal vs. Inverted Ordering directly from the reactor antineutrino spectrum with sub-3% energy resolution. What a timestamped repo like this provides is **clean pre-registration**: committing to specific, falsifiable numerical bands *before* JUNO, DUNE, Hyper-K, Euclid, and LEGEND-1000 publish definitive results.
