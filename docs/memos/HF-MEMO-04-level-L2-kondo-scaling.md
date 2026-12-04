# HF-MEMO-04 — Level L2: the exchange, its logarithm, and the Kondo temperature

*heavy-fermions reference · memo 4 · 2026-11-23 · License: CC-BY-SA-4.0*

## 1. What L2 is

The step from the Anderson impurity (L1) to the Kondo model: the Schrieffer–Wolff transformation turns the charge fluctuations of a singly occupied level into a spin exchange J; poor man's scaling follows J as the conduction band is narrowed; the scale at which it grows large is the Kondo temperature. One convention throughout: J in H_K = J **S**·**s**₀, so that J is the singlet–triplet splitting that level L0 measures. Canonical tier: `shared/canonical-equations/hf-l2-kondo-scaling.md` (HF-L2-1 … 7).

## 2. What is in place

- **Oracle** `shared/physics/hf_kondo.py`: the Schrieffer–Wolff coupling, the two-site splitting by L0, the one- and two-loop flows by three routes (RK4 in l, closed forms, Gauss–Legendre for the inverse map in ln g), the Kondo temperature at one and two loops, the Anderson coupling g = 8Δ/(πU).
- **Fortran and Pascal** (`backends/*/src/hf_kondo.*`): the same with their own arithmetic. RK4 with 2000 steps (Press et al. 1986, §15.1), the Gauss–Legendre nodes of L1, the Jacobi solver of L0 for the two-site splitting.
- **Golden vectors** `shared/golden-vectors/l2-kondo.{json,dat}`: 6 Schrieffer–Wolff, 6 flow and 3 Anderson cases. Both backends 15/15, worst 2 % of the tolerance. The flow tolerance carries its condition: a rounding error made at l′ reaches l multiplied by β(g(l))/β(g(l′)).
- **Formal** `shared/formal/HfKondo.lean`: 9 theorems, core Lean, standard axioms only; premises tied to the oracle; 4 mutants.
- **Tests:** 28 oracle tests, 2 backend golden runs, 7 more formal tests; seven mutations of the Fortran module each fail the golden test.

## 3. Findings

1. **Level L0 already holds Schrieffer–Wolff, and tests it away from the symmetric point.** The two-site splitting tends to J = 2V²(1/(−ε_d) + 1/(ε_d + U)) at every point of the local-moment regime checked (five, including a level 0.2 below the Fermi energy). Halving V quarters the relative error, to 1.2 %: the error is second order, as the transformation says.

2. **At the symmetric point the error of Schrieffer–Wolff has a closed form.** With the exact two-site identity of L0, U(J − D) = 2D². Schrieffer–Wolff overestimates the splitting at every U, by at most 2J/U relative. Proved in Lean.

3. **Kondo's logarithm is the first correction of the flow.** g(l) = g₀ + g₀²l + g₀³l² + g₀⁴l³/(1 − g₀l), exactly at one loop (proved). Squared in a rate it gives Kondo's 1 + 2g₀ ln(D/T) (1 + 4ρ₀J′ ln(D/T) in the convention of his paper).

4. **The two-loop flow has a fixed point at g = 2 that is not physics.** It is where the truncated β function vanishes; the numerical flows end there (to 10⁻⁹ at l = 200). The two-loop T_K differs from the one-loop one by √(g/(2 − g)), 0.29 at g = 0.16: a factor of three that the one-loop scale does not see.

5. **From L1's parameters, the one-loop exponent is Haldane's.** At the symmetric point with a flat band, g = 8Δ/(πU) and T_K = D exp(−πU/(8Δ)): the leading exponent of Haldane's T_K. The next term (+πΔ/(2U)) and Haldane's cutoff √(UΔ) in place of D need charge fluctuations beyond second order in V; L2 does not claim them.

6. **What the tests can see.** Two mutations pass the golden test, and both are equivalent: the code reads the hopping from one triangle of the matrix, and the triplet at 2S_z = −2 has the energy of the one at +2. Each surviving mutation was checked to be no bug before being written down as equivalent. The quadrature of the inverse map was first done in g: 160 points then gave only 3·10⁻¹³ over g₁/g₀ = 100, because the double pole at g = 0 sits just outside the interval. In ln g the integrand is smooth and the error is at rounding.

## 4. Limits of L2

- **Perturbative in V and in g.** Nothing here reaches the strong-coupling regime below T_K. The flow is stopped by the divergence (one loop) or by a truncation artefact (two loops).
- **No resistivity as a function of T.** The third-order logarithm is shown as a property of the flow, not computed as a transport coefficient.
- **No potential scattering, no asymmetric T_K.** The potential-scattering term of Schrieffer–Wolff and Haldane's level renormalisation away from the symmetric point are not included.
- **Textbook anchors partly checked** (2026-12-01): Hewson's chapter titles against the publisher's contents (ch. 3 "The Kondo Problem", ch. 4 "Renormalization Group Calculations"); which of the two holds the two-loop equation, and the section of Numerical Recipes 1986 for RK4, need the printed books, doctrine C3.
- **Formal layer without analysis.** The invariance of T_K involves exp and ln; it is checked numerically, not proved. Core Lean has no real numbers; Mathlib would be needed.

## 5. Next

1. Station gate for L2 (package `hf-l2-2026-11-23`, after `hf-pub-2026-11-23`).
2. L3: the impurity at strong coupling, the resonance that L0 could only point at. The candidate is Wilson's numerical renormalisation group on a logarithmic chain, the first level where the scaling of L2 is carried out non-perturbatively.
3. With v0.2.0: engineer chapter 04 and shad chapter 03 (the Kondo logarithm), with the script that prints their numbers; derivation ledgers for all three levels. *Status 2026-11-26:* written and tested (package `hf-docs-l2-2026-11-26`); the analytic proofs with Mathlib are in `shared/formal/analytic/` (package `hf-l2f-2026-11-25`).
