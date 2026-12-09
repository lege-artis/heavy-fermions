# HF-L3 — The numerical renormalisation group for the Anderson impurity

*License: CC-BY-SA-4.0. Canonical tier of the heavy-fermions reference, level L3.*

Every equation carries an identifier (HF-L3-n). The code that implements it and the test that checks it are named under each. Units: half-bandwidth D = 1, ħ = k_B = gμ_B = 1, Fermi level at 0. The model is that of HF-L1-1: an impurity level ε_d with on-site repulsion U, hybridised with a flat band of half-width 1; Γ = πρ₀V² is the hybridisation width (Δ of level L1).

Level L2 followed the Kondo coupling down to the scale where perturbation theory fails, T ≈ T_K. This level goes below it, without perturbation theory: Wilson's method computes the spectrum of the impurity in the band iteratively, energy shell by energy shell. It shows the free moment of L1 and L2 screened into a singlet at T ≪ T_K (HF-L3-6, 7) and, at T = 0, the Kondo resonance pinned at the Fermi level by Friedel's sum rule (HF-L3-8 … 10).

## HF-L3-1. Logarithmic discretisation

The band is cut into intervals Λ^{−(n+1)} < |ε| < Λ^{−n}, n = 0, 1, 2, …, with Λ > 1, and each interval is represented by one state (Wilson 1975; Krishna-murthy, Wilkins and Wilson 1980). The discretised band couples to the impurity as the continuum does, except that the density of states at the Fermi level is reduced by

A_Λ = ½ ln Λ · (1 + 1/Λ)/(1 − 1/Λ),

which tends to 1 as Λ → 1 (1.0397, 1.0690, 1.0986 at Λ = 2, 2.5, 3). The chain run with Γ describes the continuum with Γ/A_Λ; to compute the continuum model at Γ, the chain is run with Γ A_Λ (Bulla, Costi and Pruschke 2008, eq. (22), §II.B).

*Code:* `a_lambda` (all three implementations: `shared/physics/hf_nrg.py`, `backends/fortran/src/hf_nrg.f90`, `backends/pascal/src/hf_nrg.pas` `ALambda`). *Test:* `tests/test_l3_oracle.py::test_kondo_temperature_is_independent_of_lambda`.

## HF-L3-2. The Wilson chain

The discretised band is mapped exactly onto a semi-infinite chain f₀, f₁, … with the impurity coupled to f₀ only:

H = H_imp + V₀ Σ_s (f†₀s d_s + h.c.) + Σ_{n≥0} t_n Σ_s (f†_ns f_{n+1,s} + h.c.),

V₀ = √(2Γ/π),  t_n = (1 + 1/Λ)(1 − Λ^{−(n+1)}) / (2 √(1 − Λ^{−(2n+1)}) √(1 − Λ^{−(2n+3)})) · Λ^{−n/2}

for the flat band (Bulla et al. 2008: t_n eq. (32), its large-n form eq. (33), the coupling √(ξ₀/π) = V eq. (25), §II.C; H_N and the recursion eqs. (35)–(36), §II.D). The hoppings fall off as (1 + 1/Λ)/2 · Λ^{−n/2}: site n carries the energy scale Λ^{−n/2}, and adding it refines the spectrum by that factor.

*Code:* `wilson_hopping`, `impurity_coupling`. *Test:* `::test_wilson_hoppings_large_n`; `::test_u0_levels_are_sums_of_one_particle_levels` (the chain at U = 0 against its one-particle levels).

## HF-L3-3. The iteration

H_N, the chain truncated after site N, scaled so that its low-lying energies are of order one:

H_N = Λ^{(N−1)/2} [H_imp + V₀ Σ_s (f†₀s d_s + h.c.) + Σ_{n<N} t_n Σ_s (f†_ns f_{n+1,s} + h.c.)],

H_{N+1} = √Λ H_N + Λ^{N/2} t_N Σ_s (f†_Ns f_{N+1,s} + h.c.).

Step N = 0 is the impurity together with f₀ (16 states); the impurity enters as a site −1 with H_{−1} = Λ^{−1} H_imp and coupling V₀ in place of a hopping. After each step the energies are shifted so that the ground state is at 0.

*Code:* `run` (oracle), `nrg_run` (Fortran), `NrgRun` (Pascal). *Test:* `::test_spectrum_equals_exact_diagonalisation` (steps 0–2, nothing truncated, against level L0 with its independent Fock-space conventions).

## HF-L3-4. Blocks and the fermion sign

The charge Q and 2S_z are conserved; H_{N+1} is built and diagonalised block by block. A state of step N+1 is |r, s⟩ = S†_s |r⟩, |r⟩ a kept eigenstate of H_N, S†_s the creation string of the new site (s = 0, ↑, ↓, ↑↓ = c†_↑c†_↓|0⟩), the new site's operators standing to the left. Moving f_{N+1} past the string of the old sites costs nothing; moving it past S†_s costs (−1)^{n(s)}:

⟨r′, s′| f†_N f_{N+1} |r, s⟩ = (−1)^{n(s′)} ⟨s′|c|s⟩ ⟨r′|f†_N|r⟩,  ⟨r′, s′| f†_{N+1} |r, s⟩ = δ_{rr′} ⟨s′|c†|s⟩.

The matrices ⟨w′|f†_{N+1,s}|w⟩ in the new eigenbasis are what the next step needs; they are carried block by block, from (Q, 2S_z) to (Q + 1, 2S_z ± 1).

**With the spin symmetry.** H commutes with the total spin, so a block can be labelled by (Q, S) and hold one entry per multiplet. Operators are then stored as reduced matrix elements, ⟨r′ S′ m′| f†_σ |r S m⟩ = ⟨S m; ½ σ | S′ m′⟩ ⟨r′‖f†‖r⟩. The new site couples to S_r as 0, as a doublet (to S_r ± ½) or as the pair. The coefficients of the hopping and of the new site's f† follow from the highest-weight states expanded in the product basis with Clebsch–Gordan coefficients, and the fermion sign is the one above. This second oracle reproduces the first state for state wherever both keep the same states. Its blocks are a factor 2–3 smaller and it runs 3–4 times faster, which brings Λ = 2 and E_max = 15 within reach.

*Code:* `_add_site`; `add_site`; `AddSite`; with SU(2): `shared/physics/hf_nrg_su2.py`, `backends/fortran/src/hf_nrg_su2.f90` (`add_site_su2`), `backends/pascal/src/hf_nrg_su2.pas` (`AddSiteSU2`). Eigensolver of the backends: Householder tridiagonalisation and implicit QL (Wilkinson and Reinsch 1971, II/2 and II/4; EISPACK). *Test:* `::test_spectrum_equals_exact_diagonalisation`; `::test_flow_to_the_strong_coupling_fixed_point`; `tests/test_l3_su2.py` (the SU(2) iteration against this one, untruncated and truncated).

## HF-L3-5. Truncation by energy

The dimension grows by 4 per step. After each step the states with E ≤ E_max are kept (at most a cap, 6000 by default); the cut is moved up to the next gap larger than 10⁻⁸, so that no multiplet is split. Below E_max the spectrum of H_N is accurate because the truncated states lie at energies that the following steps scale out of view (Wilson 1975).

A fixed number of kept states — the first version of this level — is not enough: the highest kept energy then depends on the degeneracies, and a decoupled spin, doubling every multiplet, reaches lower energies with the same number of states (measured: the free moment came out 0.217 instead of 1/4).

*Code:* `_cut`, `EMAX = 15`, `NKEEP_CAP = 6000`. *Test:* `::test_energy_cutoff_keeps_whole_multiplets`, `::test_free_moment_is_one_quarter`.

## HF-L3-6. Thermodynamics

Step N describes the temperature T_N = Λ^{−(N−1)/2}/β̄, β̄ = 0.6 (Krishna-murthy et al. 1980). The impurity contribution to the susceptibility,

T χ_imp(T_N) = ⟨S_z²⟩ − ⟨S_z⟩² (chain with impurity) − the same for the free chain f₀ … f_N,

is computed from every eigenstate of H_N before truncation: the states discarded at step N are still eigenstates of H_N, and only their successors are lost. The free chain is computed with the same truncation, so that what truncation does to the band cancels in the difference. The chain with the impurity has one site more than the free chain; for one parity of N one of them has a zero mode, and the two parities oscillate about each other. The value at T is the mean of two consecutive steps, at the geometric mean of their temperatures.

Limits: T χ_imp = 1/8 for a free orbital at T ≫ U (four states equally likely), 1/4 for a free moment, → 0 below T_K (screening).

*Code:* `t_chi`, `impurity_susceptibility`, `averaged`, `free_chain_t_chi` (the free chain exactly, as a check). *Test:* `::test_free_orbital_at_high_temperature`, `::test_free_moment_is_one_quarter`, `::test_screening_below_the_kondo_temperature`, `::test_all_states_of_a_step_carry_the_thermodynamics`.

## HF-L3-7. The Kondo temperature

Wilson's definition: T_K χ_imp(T_K) = 0.0701 (Wilson 1975), read off the averaged curve, linear in ln T between steps. For the symmetric model it is compared with Haldane's form (Haldane 1978)

T_H = √(UΓ/2) exp(−πU/(8Γ) + πΓ/(2U)),

whose leading exponent πU/(8Γ) is the one-loop 1/g of level L2 (HF-L2-7). Measured (Λ = 3, E_max = 11, the chain run with Γ A_Λ): T_K/T_H = 0.394 ± 0.002 for U/Γ = 6 … 14, over which T_K falls by a factor 40. The constant is a measurement of this code; its comparison with the published value (Krishna-murthy et al. 1980) is open.

*Code:* `kondo_temperature_wilson`. *Test:* `::test_kondo_temperature_converges_in_emax`, `::test_kondo_temperature_is_independent_of_lambda`, `::test_kondo_temperature_has_haldanes_exponent`.

## HF-L3-8. The impurity operators through the iteration

The impurity's creation operator d†_↑ and its occupation n_d act on the old part of a state |r, s⟩ = S†_s |r⟩. Moving d† past the string S†_s costs (−1)^{n(s)}; n_d is even and moves freely:

⟨r′, s′| d† |r, s⟩ = δ_{ss′} (−1)^{n(s)} ⟨r′|d†|r⟩,  ⟨r′, s′| n_d |r, s⟩ = δ_{ss′} ⟨r′|n_d|r⟩.

Carried from step to step in the new eigenbasis, block by block, and truncated with the states, the matrices are exact matrix elements of the true operators between the constructed states. At each step the ground multiplet (E − E₀ ≤ 10⁻⁸/2) gives the poles of the impurity Green's function, averaged over the multiplet: particle poles at E_r with weight |⟨r|d†|g⟩|², hole poles at −E_r with |⟨r|d|g⟩|², and ⟨n_d⟩. While nothing is truncated the weights add up to 1 and the hole weight is ⟨n_↑⟩ ({d, d†} = 1).

*Code:* `run(…, dynamics=True)`, `_transform_impurity`, `_poles` (oracle); `transform_impurity`, `impurity_poles` (Fortran); `TransformImpurity`, `ImpurityPoles` (Pascal). *Test:* `::test_impurity_poles_equal_exact_diagonalisation` (steps 0 and 2, against level L0's Lehmann poles), `::test_untruncated_weight_is_one_and_hole_weight_is_n_up`.

## HF-L3-9. The spectral function

Step N resolves frequencies of order ω_N = Λ^{−(N−1)/2}. The poles of all steps are patched into one spectrum at T = 0 (Sakai, Shimizu and Kasuya 1989; Costi, Hewson and Zlatić 1994). Even and odd steps have different spectra, so only the steps of the last step's parity are used, two steps (a factor Λ) apart; each contributes the poles with E in [x₀, x₀Λ) in its own units, x₀ = 2. The first contributes everything above x₀, the last everything below x₀Λ. The discrete poles are broadened with a logarithmic Gaussian (Bulla, Costi and Vollhardt 2001; anchor to be checked):

P(ω, ω_p) = e^{−b²/4} / (b |ω_p| √π) · exp(−(ln(ω/ω_p)/b)²),  ωω_p > 0,  b = 0.6.

It conserves the weight of each pole. A constant density, however, comes out multiplied by e^{−b²/4}, because ∫ eˣ e^{−x²/b²} dx = b√π e^{b²/4}. The estimator of a smooth A(ω) is therefore the broadened A averaged over one log-period (a factor Λ²) around ±ω, divided by e^{−b²/4}. Patching uses the ground state of each step, not the final one; the total weight is then not exactly 1 (measured 0.94–1.04).

*Code:* `spectral_poles`, `broaden`, `a_smoothed` (oracle); `broaden`, `a_smoothed` (Fortran); `Broaden`, `ASmoothed` (Pascal). *Test:* `::test_broadening_bias_is_exp_minus_b2_over_4`.

## HF-L3-10. The Kondo resonance and Friedel's sum rule

At T = 0 the impurity of a Fermi liquid obeys Friedel's sum rule (Langreth 1966): the spectral function at the Fermi level is fixed by the occupation alone,

π Γ A_σ(0) = sin²(π n_d/2),

1 at the symmetric point, whatever U. At U = 0 it is the resonant level, π Γ A(0) = Γ²/(ε_d² + Γ²). In the Kondo regime the weight at ω = 0 forms a narrow resonance of width of order T_K, which no perturbative level of this ladder produces (L1 puts the weight in two satellites at ±U/2; L2 has no spectral function). Measured (chain run with Γ A_Λ, A read at 10⁻³ T_H): π Γ A(0) = 1.0004 at the symmetric point, within 0.1 % of sin²(π n_d/2) away from it, at Λ = 2, 2.5 and 3 alike. The resonant level at U = 0 matches its exact value within 0.3 %. The half-width of the resonance is 1.5–1.7 T_H for U/Γ = 6 … 14.

*Code:* `spectral_function`, `a_smoothed`. *Test:* `::test_friedel_sum_rule`, `::test_resonant_level_height_is_exact`, `::test_kondo_resonance_width_scales_with_t_k`.

## Validation (L3)

| Layer | What | Bound |
|---|---|---|
| Exact limits | U = 0: every level a sum of one-particle levels (4^{N+2} states); U ≠ 0, steps 0–2: the whole spectrum against exact diagonalisation (L0); strong-coupling fixed point: the free chain without impurity and f₀ | 10⁻¹³, 10⁻¹², 10⁻⁴ |
| Thermodynamic limits | free orbital 1/8; free moment 1/4 at every step; screening T χ_imp → 0 | 10⁻⁴; 10⁻⁸; 10⁻⁷ |
| Truncation | free chain by the NRG against its exact one-particle sum: all states of a step better than kept states alone by > 8×, improving with E_max | < 10⁻³ at E_max = 9 |
| Convergence | T_K at E_max 10 against 11; at Λ = 2.5 against 3 with Γ A_Λ (13 % apart without the correction); T_K/T_H constant over U/Γ = 6, 10, 14 | 0.2 %; 1 %; 1 % |
| Dynamics | poles against exact diagonalisation (L0), untruncated; sum rule; Friedel at Λ = 2.5, 3 (symmetric and asymmetric); resonant level at U = 0; broadening bias; resonance width ∝ T_K | 10⁻¹²; 10⁻¹³; 0.5 %; 1 %; 0.2 %; 10 % |
| Golden vectors | thermodynamics: 4 cases (symmetric Kondo, asymmetric, mixed valence, resonant level), every step: state counts exactly, lowest 8 energies, T χ_imp, T_K (`shared/golden-vectors/l3-nrg.*`); dynamics: 3 cases, every step: ground multiplet, n_d, window weights and moments; total weight; A at 4 frequencies (`l3-spectral.*`); the SU(2) iteration: 4 cases (Λ = 3, 2.5, 3, 2; E_max up to 8), every step: multiplet, state and kept counts exactly, lowest 8 multiplet energies, T χ_imp, T_K (`l3-su2.*`) | tolerances measured as 64 × the change under the rounding model (blocks and eigenvectors perturbed); Fortran, Pascal x86-64 and Pascal i386 all pass, worst 23 % |
| Mutation | see HF-MEMO-05 | — |

## Derivation ledger (L3)

**premise**: a physics or numerical-method input (source named). **test**: checked numerically, with its bound. No step of this level is proved in Lean: the iteration is numerical linear algebra on matrices of thousands of rows, and its errors are bounded by the tests below. `tests/test_formal.py::test_derivation_ledger_references_exist` checks every name.

| # | Step | Secured by | Bound |
|---|---|---|---|
| 1 | The logarithmically discretised band reproduces the continuum up to A_Λ | premise (Wilson 1975; Krishna-murthy et al. 1980) | — |
| 2 | Hoppings and V₀ of the flat band | premise (Bulla et al. 2008, eqs. 32–36); test:`test_l3_oracle.py::test_wilson_hoppings_large_n` | 2Λ^{−n} relative |
| 3 | The chain at U = 0 is a free-fermion chain | test:`test_l3_oracle.py::test_u0_levels_are_sums_of_one_particle_levels` | 10⁻¹³ |
| 4 | Block construction and fermion sign reproduce the full Hamiltonian | test:`test_l3_oracle.py::test_spectrum_equals_exact_diagonalisation` | 10⁻¹² |
| 5 | Truncation by energy keeps whole multiplets | test:`test_l3_oracle.py::test_energy_cutoff_keeps_whole_multiplets` | exact |
| 6 | The iteration reaches the strong-coupling fixed point | test:`test_l3_oracle.py::test_flow_to_the_strong_coupling_fixed_point` | 10⁻⁴ |
| 7 | T_N = Λ^{−(N−1)/2}/β̄ and the free-chain subtraction | premise (Krishna-murthy et al. 1980) | — |
| 8 | All states of a step carry its thermodynamics | test:`test_l3_oracle.py::test_all_states_of_a_step_carry_the_thermodynamics` | < 10⁻³ |
| 9 | Free orbital, free moment, screening | test:`test_l3_oracle.py::test_free_orbital_at_high_temperature`, test:`test_l3_oracle.py::test_free_moment_is_one_quarter`, test:`test_l3_oracle.py::test_screening_below_the_kondo_temperature` | 10⁻⁴, 10⁻⁸, 10⁻⁷ |
| 10 | T_K converged in E_max and independent of Λ | test:`test_l3_oracle.py::test_kondo_temperature_converges_in_emax`, test:`test_l3_oracle.py::test_kondo_temperature_is_independent_of_lambda` | 0.2 %, 1 % |
| 11 | T_K has Haldane's exponent | test:`test_l3_oracle.py::test_kondo_temperature_has_haldanes_exponent`; premise (Haldane 1978) for the form | 1 % |
| 12 | Fortran and Pascal reproduce the oracle | test:`test_l3_backends.py::test_fortran_golden_l3`, test:`test_l3_backends.py::test_pascal_golden_l3`, test:`test_l3_backends.py::test_fortran_spectral_golden_l3`, test:`test_l3_backends.py::test_pascal_spectral_golden_l3`, test:`test_l3_backends.py::test_fortran_su2_golden_l3`, test:`test_l3_backends.py::test_pascal_su2_golden_l3` | measured tolerances; worst 23 % |
| 13 | d† and n_d carried through the iteration give the exact Lehmann poles | test:`test_l3_oracle.py::test_impurity_poles_equal_exact_diagonalisation`, test:`test_l3_oracle.py::test_untruncated_weight_is_one_and_hole_weight_is_n_up` | 10⁻¹², 10⁻¹³ |
| 14 | Patching the steps of one parity and broadening logarithmically give A(ω) | premise (Sakai et al. 1989; Bulla et al. 2001) | — |
| 15 | The broadening multiplies a constant density by e^{−b²/4} | test:`test_l3_oracle.py::test_broadening_bias_is_exp_minus_b2_over_4` | 0.2 % |
| 16 | Friedel's sum rule holds; the resonant level is exact | premise (Langreth 1966); test:`test_l3_oracle.py::test_friedel_sum_rule`, test:`test_l3_oracle.py::test_resonant_level_height_is_exact` | 0.5 %, 1 % |
| 17 | The Kondo resonance has the width T_K | test:`test_l3_oracle.py::test_kondo_resonance_width_scales_with_t_k` | 10 % |
| 18 | The SU(2) iteration (reduced matrix elements, Clebsch–Gordan recoupling) equals the U(1) one | test:`test_l3_su2.py::test_su2_spectrum_equals_u1_untruncated`, test:`test_l3_su2.py::test_su2_truncated_run_equals_u1` | 10⁻¹³; T_K to 10⁻¹⁰ |

What stays outside: the premises 1, 2, 7, 11, 14 and 16 (the discretisation and its correction, the thermodynamic convention, Haldane's form, the patching and broadening scheme, Friedel's sum rule as a theorem of Fermi liquids), and the truncation itself, which is bounded by convergence in E_max, not by a theorem.

## References

Wilson, K. G. (1975). The renormalization group: critical phenomena and the Kondo problem. *Reviews of Modern Physics* 47, 773.
Krishna-murthy, H. R., Wilkins, J. W., and Wilson, K. G. (1980). Renormalization-group approach to the Anderson model of dilute magnetic alloys. I. Static properties for the symmetric case. *Physical Review B* 21, 1003.
Haldane, F. D. M. (1978). Scaling theory of the asymmetric Anderson model. *Physical Review Letters* 40, 416.
Bulla, R., Costi, T. A., and Pruschke, T. (2008). Numerical renormalization group method for quantum impurity systems. *Reviews of Modern Physics* 80, 395. Equation numbers checked on 2026-12-01 in the arXiv version cond-mat/0701105 dated 5 February 2008 (eqs. (22), (25), (32), (33), (35), (36); §III.A.3 for 4T_K χ_imp(0) = 0.413 and R_W = 2, both after Wilson 1975); the printed version is not compared.
Langreth, D. C. (1966). Friedel sum rule for Anderson's model of localized impurity states. *Physical Review* 150, 516.
Sakai, O., Shimizu, Y., and Kasuya, T. (1989). Single-particle and magnetic excitation spectra of degenerate Anderson model with finite f-f Coulomb interaction. *Journal of the Physical Society of Japan* 58, 3666.
Costi, T. A., Hewson, A. C., and Zlatić, V. (1994). Transport coefficients of the Anderson model via the numerical renormalization group. *Journal of Physics: Condensed Matter* 6, 2519.
Bulla, R., Costi, T. A., and Vollhardt, D. (2001). Finite-temperature numerical renormalization group study of the Mott transition. *Physical Review B* 64, 045103.
Wilkinson, J. H., and Reinsch, C. (1971). *Handbook for Automatic Computation, Vol. II: Linear Algebra.* Springer. Contributions II/2 (tred2) and II/4 (tql2).
Smith, B. T., et al. (1976). *Matrix Eigensystem Routines — EISPACK Guide.* Lecture Notes in Computer Science 6, Springer.
Williams, J. W. J. (1964). Algorithm 232: Heapsort. *Communications of the ACM* 7, 347.
