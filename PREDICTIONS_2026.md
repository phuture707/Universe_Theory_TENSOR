# Pre-Registered Predictions (December 2026)

- **Timestamp:** `2026-12-22T01:04:14Z`
- **Source script:** [`observable_predictions.py`](./observable_predictions.py) (`n = 50,000` random $\mathcal{O}(1)$ universes per finalist)
- **Status:** Speculative research log / falsifiable benchmark card (not a peer-reviewed claim).

---

## Summary Table (All values in `meV`; divide by `1000` for `eV`)

*Format: **median** `(5% – 95% interval)`, anchored to NuFIT 6.0 Normal Ordering ($\Delta m^2_{21} = 7.43\times 10^{-5}\text{ eV}^2$, $\Delta m^2_{31} = 2.51\times 10^{-3}\text{ eV}^2$).*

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
