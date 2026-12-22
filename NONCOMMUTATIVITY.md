# Non-Commutativity, Heisenberg Uncertainty & Matter–Antimatter Asymmetry

- **Timestamp:** `2026-12-22T02:09:53Z`
- **Verification script:** [`commutator_jarlskog.py`](./commutator_jarlskog.py)

---

## The Core Insight

In quantum mechanics, the **Heisenberg uncertainty principle** comes directly from **non-commuting matrices** ($[A, B] = AB - BA \neq 0$): when two matrices fail to commute, it is mathematically impossible for a particle to have sharp simultaneous values of both properties.

Inside our **`14C`** flavor model ($Q_L=(3,2,0),\; u_R=(4,1,0),\; d_R=L_L=(1,0,0),\; e_R=(3,2,0),\; \lambda_{\text{DSW}} = 0.1704$, Rank-2 seesaw), the **exact same non-commutativity** produces:

1. **Flavor mixing (`V_CKM` and `U_PMNS`)** — quarks and leptons cannot simultaneously sit in a sharp basis for *both* partners of their weak doublet.
2. **Neutrino oscillations** — because $[Y_e Y_e^\dagger, M_\nu M_\nu^\dagger]$ is large, a neutrino produced in a definite *flavor* (electron/muon/tau) is a **quantum superposition** of 3 different mass waves that fall out of sync as they travel to detectors like JUNO.
3. **CP violation (matter vs. antimatter)** — the Jarlskog invariant is literally proportional to the determinant of the commutator:
   $$\det\!\left(-i [H_u, H_d]\right) \;=\; 2\, J_{\text{CKM}}\, (m_t^2 - m_c^2)(m_t^2 - m_u^2)(m_c^2 - m_u^2)(m_b^2 - m_s^2)(m_b^2 - m_d^2)(m_s^2 - m_d^2)$$
   If the matrices commuted, $J_{\text{CKM}} \equiv 0$ — no flavor mixing and no quark CP violation.

---

## Numerical Verification in `14C` (`commutator_jarlskog.py`)

Measured normalized commutator $\|[A, B]\|_F / (\|A\|_F \|B\|_F)$ across **`n = 20,000`** random `14C` universes:

| Sector | Commutator | Median Normalized Norm | Physical Consequence |
| :--- | :---: | :---: | :--- |
| **Quarks** | $[Y_u Y_u^\dagger,\; Y_d Y_d^\dagger]$ | **`0.0517`** | Tiny mismatch → tight `V_CKM`, rare decays suppressed |
| **Leptons** | $[Y_e Y_e^\dagger,\; M_\nu M_\nu^\dagger]$ | **`0.5765`** | **`11.16×` larger mismatch** → huge `U_PMNS`, strong oscillations |

**Exact Jarlskog identity check (sample 0):**
- `det(-i [H_u, H_d]) = +4.11873251e-11`
- `2 * J_CKM * ΔU * ΔD = -4.11873251e-11` *(sign from ascending/descending eigenvalue order)*
- **Relative error:** **`4.11 × 10⁻¹⁰`**

---

## Can `14C` "Cheat" Heisenberg?
- **For a single particle: No.** You can never measure incompatible properties (like position & momentum, or neutrino flavor & exact mass) sharply at the same instant.
- **For the *parameters* of the universe: Partially.** Because `14C` couples all 4 matrices through shared legs ($Q_L, L_L$) and exact anomaly conservation ($A_3 = A_2 = A_1 = 16$), measuring one subset (quark masses + CKM) statistically constrains another ($m_1 = 0$, $\sum m_\nu = 58.70\text{ meV}$, $|J_{\text{CKM}}| \approx 2.5\times 10^{-5}$, $m_{\beta\beta} \approx 1.8\text{ meV}$).
