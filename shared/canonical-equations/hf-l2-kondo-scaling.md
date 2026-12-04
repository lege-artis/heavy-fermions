# HF-L2 — From the Anderson impurity to the Kondo model: exchange, scaling, Kondo temperature

*License: CC-BY-SA-4.0. Canonical tier of the heavy-fermions reference, level L2.*

Every equation carries an identifier (HF-L2-n). The code that implements it and the test that checks it are named under each. Units: energies as given, ħ = k_B = 1, Fermi level at 0.

**Convention, stated once.** The Kondo coupling J is defined by H_K = J **S**·**s**₀, with **S** the impurity spin ½ and **s**₀ = ½ Σ_{kk′} c†_k **σ** c_k′ the conduction spin density at the impurity. Two spins ½ coupled by J split into singlet and triplet by exactly J, so J is the number that level L0 measures (HF-L0-7). Texts that write H_K = J′ **S**·**σ** (Kondo 1964; Hewson 1993, ch. 3) use J′ = J/2; every formula below is converted to theirs by that substitution. The dimensionless coupling is g = ρ₀J, with ρ₀ the conduction density of states per spin at the Fermi level (flat band of half-width D: ρ₀ = 1/(2D)).

## HF-L2-1. The Schrieffer–Wolff coupling

In the local-moment regime −U < ε_d < 0 the impurity of HF-L1-1 holds one electron; charge fluctuations to zero or two electrons cost a = −ε_d and b = ε_d + U. Eliminating them to second order in V (Schrieffer and Wolff, 1966) leaves a spin exchange

J = 2V² (1/a + 1/b) = 2V² (1/(−ε_d) + 1/(ε_d + U)),

positive (antiferromagnetic) throughout the regime, and 8V²/U at the symmetric point ε_d = −U/2. A potential-scattering term of the same order vanishes at the symmetric point and is not used here.

*Code:* `shared/physics/hf_kondo.py` (`sw_exchange`), `backends/fortran/src/hf_kondo.f90` (`sw_exchange`), `backends/pascal/src/hf_kondo.pas` (`SwExchange`). *Formal:* `shared/formal/HfKondo.lean` `sw_symmetric`, `sw_pos`. *Test:* `tests/test_l2_oracle.py::test_sw_symmetric_point_is_8v2_over_u`, `::test_sw_needs_the_local_moment_regime`.

## HF-L2-2. The two-site model is the test of HF-L2-1

The two-site Anderson model of HF-L0-6 with the bath level at the Fermi level, ε_d and U arbitrary in the regime, two electrons: its singlet–triplet splitting E_T − E_S, computed exactly (level L0), tends to J as V → 0, with a relative error O(V²/min(a, b)²). In the singlet both virtual processes of HF-L2-1 are open; in the triplet the Pauli principle closes them, so the triplet does not move to second order.

At the symmetric point the exact splitting D obeys 8V² − UD = 2D² (HF-L0-7). With UJ = 8V² this is an identity for the error of Schrieffer–Wolff:

U (J − D) = 2D²,  hence  0 ≤ J − D ≤ 2J²/U.

The Schrieffer–Wolff value is an upper bound at every U, and its relative excess is at most 2J/U = 16V²/U².

*Code:* `two_site_splitting` (all three implementations, with the L0 eigensolver). *Formal:* `sw_excess`, `sw_excess_bounds` (premise from `HfTwoSite.lean` `and_exchange_identity`). *Test:* `::test_sw_is_the_two_site_splitting_to_second_order` (five points of the regime; halving V quarters the error), `::test_symmetric_two_site_sw_excess_identity`.

## HF-L2-3. Poor man's scaling, one loop

Lower the conduction bandwidth from D₀ to D, l = ln(D₀/D), and fold the eliminated states into the coupling (Anderson, 1970). To second order in g:

dg/dl = β₁(g) = g².

Its solution g(l) = g₀/(1 − g₀l) grows as the band shrinks and diverges at l = 1/g₀: the antiferromagnetic coupling flows to strong coupling. The flow is a one-parameter group: flowing by l₁ and then l₂ is flowing by l₁ + l₂.

*Code:* `flow_rk4` (classical RK4, 2000 steps; Press et al. 1986, §15.1), `flow_exact`, `scaling_length` (the inverse map l(g₀ → g₁) = ∫dg/β, 160-point Gauss–Legendre in ln g). *Formal:* `rg_semigroup`. *Test:* `::test_rk4_against_the_closed_form`, `::test_scaling_length_by_quadrature`, `::test_rk4_is_fourth_order`, `::test_one_loop_diverges_at_l_equal_1_over_g0`.

## HF-L2-4. The Kondo temperature, and Kondo's logarithm

Along the one-loop flow 1/g + l is constant, so

T_K = D exp(−1/g)

has the same value at every stage of the scaling: it is the one energy scale the coupling defines. Perturbation theory sees it as a logarithm. Expanded in g₀,

g(l) = g₀ + g₀² l + g₀³ l² + O(g₀⁴ l³),

and a rate of order g², such as the spin-flip scattering rate behind the resistivity, acquires the factor 1 + 2g₀ ln(D/T) when the flow is stopped at l = ln(D/T). This is Kondo's third-order result (Kondo 1964; 1 + 4ρ₀J′ ln(D/T) in the convention J′ = J/2). It grows as T falls, and the perturbation series fails when g₀ ln(D/T) ≈ 1, at T ≈ T_K.

*Code:* `kondo_temperature`, `kondo_series`. *Formal:* `rg_invariant` (1/h = 1/g₀ − l), `kondo_series` (the remainder is g₀⁴l³/(1 − g₀l), exactly). *Test:* `::test_kondo_temperature_is_invariant_along_the_flow`, `::test_kondo_logarithm_is_the_third_order_of_the_flow` (halving g₀ at fixed l divides the remainder by 16).

## HF-L2-5. Two loops

To third order in g (convention J; Pauli form dg′/dl = 2g′² − 2g′³):

dg/dl = β₂(g) = g² − g³/2.

Its integrand 1/β₂ = 2/(g²(2 − g)) splits into 1/g² + 1/(2g) + 1/(2(2 − g)), and the flow keeps

1/g − ½ ln(g/(2 − g)) + l

constant. The zero of β₂ at g = 2 is an artefact of the truncation: the two-loop flow stops there instead of reaching strong coupling. The truncation is trustworthy only while g ≪ 1.

*Code:* `beta(g, 2)`, `flow_rk4(…, loops=2)`, `flow_exact` (bisection on the invariant). *Formal:* `twoloop_partial_fractions`. *Test:* the HF-L2-3 tests at two loops, `::test_two_loop_flow_stops_at_the_truncation_fixed_point`.

## HF-L2-6. The two-loop Kondo temperature

From the invariant of HF-L2-5,

T_K = D exp(−1/g) √(g/(2 − g)),

the one-loop scale times a prefactor ∝ √g: the √(ρ₀J) of the standard result (Hewson 1993, ch. 3; anchor to be checked). The prefactor is not small: at g = 0.159 it is 0.294.

*Code:* `kondo_temperature(…, loops=2)`. *Test:* `::test_kondo_temperature_is_invariant_along_the_flow` at two loops.

## HF-L2-7. From the Anderson parameters to T_K

At the symmetric point with a flat band, ρ₀ = 1/(2D) and Δ = πρ₀V² (HF-L1-2), the Schrieffer–Wolff coupling is

g = ρ₀ · 8V²/U = 8Δ/(πU),

and the one-loop Kondo temperature is T_K = D exp(−πU/(8Δ)). The exponent πU/(8Δ) is the leading term of Haldane's T_K for the symmetric Anderson model (Haldane 1978). The next term, +πΔ/(2U), and the prefactor (Haldane's effective cutoff is of order √(UΔ), not D) come from charge fluctuations beyond second order in V, and are not part of this level.

*Code:* `anderson_coupling`. *Formal:* `haldane_exponent` (πU ρ₀J = 8Δ). *Test:* `::test_anderson_coupling_and_haldane_exponent`.

## Validation (L2)

| Layer | What | Bound |
|---|---|---|
| Closed forms | HF-L2-1, 3, 4, 6, 7; the two-loop flow by bisection on its invariant | 10⁻¹¹ (RK4) to 10⁻¹⁵ |
| Level L0 | HF-L2-2: two-site splitting against J at five points of the regime, error ∝ V²; the symmetric excess identity at 40 random points | ratio 4 within 1.2 %; 10⁻⁹ |
| Independent routes | RK4 in l against the closed form; Gauss–Legendre in ln g for the inverse map; RK4 order measured (error ratio 16 per halving) | 10⁻¹¹, 10⁻¹³ |
| Golden vectors | 6 Schrieffer–Wolff, 6 flow and 3 Anderson cases (`shared/golden-vectors/l2-kondo.*`) | Fortran and Pascal 15/15, worst 2 % of the tolerance |
| Mutation | RK4 weight, RK4 stage, step count, two-loop coefficient, Schrieffer–Wolff factor, Jacobian of ln g, two-loop prefactor: each fails the golden test (Fortran); two equivalent mutations (the hopping read from one triangle; the triplet at 2S_z = −2) pass, as they must | — |
| Formal | 9 theorems in core Lean (`shared/formal/HfKondo.lean`) and 9 with Mathlib (`shared/formal/analytic/HfKondoAnalytic.lean`), standard axioms only; premises tied to the oracle at 50 random points; 4 + 2 false variants fail to compile | `tests/test_formal.py` |

## Derivation ledger (L2)

Each step of the derivations above, with what secures it. **premise**: a physics input, not a theorem (its source is named). **lean**: proved in core Lean (`shared/formal/HfKondo.lean`, `HfTwoSite.lean`). **mathlib**: proved in Lean with Mathlib v4.36.0 (`shared/formal/analytic/HfKondoAnalytic.lean`, compiled on the reference station; record `FORMAL-HFKONDOANALYTIC-v0.1.json`). **test**: checked numerically, with the bound it holds to. `tests/test_formal.py::test_derivation_ledger_references_exist` checks that every name below exists.

| # | Step | Secured by | Bound |
|---|---|---|---|
| 1 | H_K = J **S**·**s**₀ with J = 2V²(1/a + 1/b) from the Anderson model | premise (Schrieffer and Wolff 1966, second order in V) | — |
| 2 | J = 8V²/U at the symmetric point; J > 0 in the regime | lean:`sw_symmetric`, lean:`sw_pos` | exact |
| 3 | Two-site splitting → J, error ∝ V² | test:`test_l2_oracle.py::test_sw_is_the_two_site_splitting_to_second_order` | ratio 4 within 1.2 % |
| 4 | Symmetric excess U(J − D) = 2D², 0 ≤ J − D ≤ 2J²/U | lean:`sw_excess`, lean:`sw_excess_bounds` | exact |
| 5 | dg/dl = g² (one loop) | premise (Anderson 1970, second order in g) | — |
| 6 | g₀/(1 − g₀l) solves it | mathlib:`flow1_hasDerivAt` | exact |
| 7 | … and is the only positive solution on [0, L] | mathlib:`flow1_invariant`, mathlib:`flow1_unique` | exact |
| 8 | The flow is a group; 1/g + l is invariant | lean:`rg_semigroup`, lean:`rg_invariant` | exact |
| 9 | T_K = D₀e^{−l}e^{−1/g} is the same at every stage | mathlib:`tk1_invariant` | exact |
| 10 | Kondo's series g₀ + g₀²l + g₀³l², remainder g₀⁴l³/(1 − g₀l) | lean:`kondo_series` | exact |
| 11 | dg/dl = g² − g³/2 (two loops) | premise (Hewson 1993, ch. 3; anchor to be checked) | — |
| 12 | 1/β₂ in partial fractions | lean:`twoloop_partial_fractions` | exact |
| 13 | 1/g − ½ ln(g/(2 − g)) + l is invariant along any two-loop flow with 0 < g < 2 | mathlib:`flow2_invariant` | exact |
| 14 | T_K = D₀e^{−l}e^{−1/g}√(g/(2 − g)) is the same at every stage | mathlib:`tk2_form`, mathlib:`tk2_invariant` | exact |
| 15 | Scaling lengths ∫dg/β = closed forms (fundamental theorem of calculus) | mathlib:`scaling_length1`, mathlib:`scaling_length2` | exact |
| 16 | The code's RK4 reproduces the exact flow | test:`test_l2_oracle.py::test_rk4_against_the_closed_form`, test:`test_l2_oracle.py::test_rk4_is_fourth_order` | 10⁻¹¹ relative; error ratio 16 per halving |
| 17 | The code's Gauss–Legendre reproduces the scaling length | test:`test_l2_oracle.py::test_scaling_length_by_quadrature` | 10⁻¹³ |
| 18 | Fortran and Pascal reproduce the oracle | test:`test_l2_backends.py::test_fortran_golden_l2`, test:`test_l2_backends.py::test_pascal_golden_l2` | 64 ε √2000 g β(g)/β(g₀) for the flow; worst 2 % of it |
| 19 | g = 8Δ/(πU); exponent πU/(8Δ) is Haldane's leading term | lean:`haldane_exponent`; premise (Haldane 1978) for the comparison | exact |

What stays outside the proofs, whatever library: the premises 1, 5, 11, 19 (physics, perturbative), and floating-point rounding (steps 16–18), which is bounded by tests and checked by planted bugs. Lean has no IEEE-754 library comparable to Coq's Flocq.

## References

Anderson, P. W. (1961). Localized magnetic states in metals. *Physical Review* 124, 41.
Kondo, J. (1964). Resistance minimum in dilute magnetic alloys. *Progress of Theoretical Physics* 32, 37.
Schrieffer, J. R., and Wolff, P. A. (1966). Relation between the Anderson and Kondo Hamiltonians. *Physical Review* 149, 491.
Anderson, P. W. (1970). A poor man's derivation of scaling laws for the Kondo problem. *Journal of Physics C* 3, 2436.
Haldane, F. D. M. (1978). Scaling theory of the asymmetric Anderson model. *Physical Review Letters* 40, 416.
Hewson, A. C. (1993). *The Kondo Problem to Heavy Fermions.* Cambridge University Press. Chapter 3: poor man's scaling, the two-loop T_K. Chapter titles checked against the publisher's contents (ch. 3 "The Kondo Problem", ch. 4 "Renormalization Group Calculations"); which of the two holds the two-loop equation, and its section and equation number, are to be checked against the printed book.
Press, W. H., Flannery, B. P., Teukolsky, S. A., and Vetterling, W. T. (1986). *Numerical Recipes.* Cambridge University Press. §4.5 (Gauss–Legendre), §15.1 (Runge–Kutta; section number of the 1986 edition to be checked).
