# HF-L4 — The periodic Anderson model in the slave-boson mean field

*License: CC-BY-SA-4.0. Canonical tier of the heavy-fermions reference, level L4.*

Every equation carries an identifier (HF-L4-n, n = 1 … 8). The code that implements it and the test that checks it are named under each. Units: half-bandwidth D = 1, ħ = k_B = 1. Code: `shared/physics/hf_pam.py` (oracle), `backends/fortran/src/hf_pam.f90`, `backends/pascal/src/hf_pam.pas`; tests: `tests/test_l4_oracle.py`, `tests/test_l4_backends.py`.

Levels L1 to L3 placed one f level in a band. Level L4 places one on every site of a lattice. Each f moment is screened as in L3, but the screened moments now share one coherent Fermi liquid: the f states join the conduction band, the Fermi surface counts them (Luttinger), and the band at the Fermi level becomes flat, so that the quasiparticles are heavy. The method is the simplest one that shows this: the slave-boson mean field, exact in the limit of large spin degeneracy N and used here at N = 2. It gives the renormalised f level, the hybridisation gap and the effective mass in closed form.

## HF-L4-1. The model and the slave boson

Per site i and spin s: a conduction band ε_k, flat, in [−D, D] (density of states ρ = 1/(2D) per spin and site), an f level ε_f, and a local hybridisation V:

H = Σ_ks ε_k c†_ks c_ks + ε_f Σ_is f†_is f_is + V Σ_is (c†_is f_is + h.c.),  with n_f,i ≤ 1 (U = ∞).

The constraint is imposed with a slave boson (Coleman 1984; Read and Newns 1983): f_is → b†_i f_is, with Q_i = Σ_s f†_is f_is + b†_i b_i = 1 enforced by a Lagrange multiplier λ_i. At the saddle point the boson condenses, b_i → r (real, uniform), λ_i → λ, and the problem becomes one of free fermions with

ε̃_f = ε_f + λ,  Ṽ = r V,

plus the constant λ(r² − 1) per site. The electron density n = n_c + n_f per site (both spins) is held fixed, 0 < n < 2; T = 0.

*Code:* `solve` (the saddle point; HF-L4-5). *Test:* `tests/test_l4_oracle.py::test_saddle_point_is_stationary_in_the_energy`.

## HF-L4-2. The hybridised bands and the gaps

Every k carries the 2 × 2 problem [[ε, Ṽ], [Ṽ, ε̃_f]], ε = ε_k:

E_±(ε) = ½ [(ε + ε̃_f) ± √((ε − ε̃_f)² + 4Ṽ²)].

The lower band runs from E_lo = E_−(−D) to E_−(D) < ε̃_f, the upper from E_+(−D) > ε̃_f to E_+(D). The direct gap (the smallest vertical distance, at ε = ε̃_f) is 2Ṽ. The indirect gap, from the top of the lower band to the bottom of the upper one, is

Δ_ind = E_+(−D) − E_−(D) = (E_+(−D) − ε̃_f) + (ε̃_f − E_−(D)),

written as the sum of two positive distances, each computed without cancellation (`above`): the difference of the band edges would lose |ε̃_f|/Δ_ind ulps in the Kondo limit, where Δ_ind ≈ Ṽ²/(D − ε̃_f) + Ṽ²/(D + ε̃_f) is of order Ṽ²/D (2.5·10⁻⁵ in the deep Kondo case of the golden vectors).

*Code:* `bands`, `above`, `gaps` (Fortran `pam_above`, `pam_gaps`; Pascal `PamAbove`, `PamGaps`). *Test:* `::test_bands_solve_the_two_by_two_problem`, `::test_hybridisation_gaps`.

## HF-L4-3. The inverted dispersion and Luttinger's theorem

Each band is inverted exactly: ε(E) = E − Ṽ²/(E − ε̃_f). A state of energy E carries the f weight

w_f(E) = Ṽ² / (Ṽ² + (E − ε̃_f)²),

and the measure transforms as dε = (1 + Ṽ²/(E − ε̃_f)²) dE. For n < 2 only the lower band is occupied, up to μ = E_−(ε*). The occupied states fill the range ε < ε* of the flat band, so

n = 2ρ (ε* + D),  i.e.  ε* = D (n − 1),  μ = E_−(D (n − 1)).

The Fermi level sits where n free electrons would put it, not where the n_c conduction electrons alone would: the Fermi surface counts the f electrons (Luttinger's theorem for the heavy Fermi liquid). The distance of the renormalised level above the Fermi energy,

T* = ε̃_f − μ = ε̃_f − E_−(ε*),

is computed directly (`tstar`), not as ε̃_f − μ.

*Code:* `tstar`, `mu_of_n`. *Test:* `::test_luttinger_the_fermi_surface_counts_the_f_electrons`.

## HF-L4-4. The occupations in closed form

With HF-L4-3 every integral over the occupied states is elementary in E. From w_f dε = Ṽ²/(E − ε̃_f)² dE, and from the amplitudes of the lower-band state, c f = w_f (E − ε̃_f)/Ṽ:

n_f = 2ρ Ṽ² (1/T* − 1/(ε̃_f − E_lo)),

⟨c†f + f†c⟩ = 4ρ Ṽ ln(T*/(ε̃_f − E_lo)),

per site, both spins, and n_c = n − n_f.

*Code:* `occupations_t`, `occupations` (Fortran `pam_occupations`, Pascal `PamOccupations`). *Test:* `::test_closed_forms_equal_quadrature` (Gauss–Legendre in ε, 1000 nodes, with the eigenvectors of the 2 × 2 problem at each node, no use of the inverted dispersion).

## HF-L4-5. The saddle point and the coherence scale

The mean-field energy per site at fixed n is E(r, λ) = 2ρ ∫_{−D}^{ε*} E_−(ε) dε + λ (r² − 1). By Hellmann–Feynman (∂E_−/∂ε̃_f = w_f, ∂E_−/∂Ṽ = 2cf) its two derivatives vanish where

n_f + r² = 1  (∂/∂λ),  λ r + (V/2) ⟨c†f + f†c⟩ = 0  (∂/∂r).

With HF-L4-4 the second is

ε̃_f − ε_f = 2ρV² ln((ε̃_f − E_lo)/T*),

equivalently T* = (ε̃_f − E_lo) exp(−λ/(2ρV²)). It is solved by nested bisection: for given r, ε̃_f from the second equation (g(ε̃_f) → −∞ as T* → 0⁺, g > 0 for large ε̃_f; the bracket is widened around ε* until it holds); then r on [10⁻⁸, 1] from the first (h(1) = n_f > 0). Each bisection runs NBIS = 200 halvings or until the midpoint is an end point. T* is the coherence scale of the lattice: below it the f states are part of the Fermi liquid.

*Code:* `solve`, `coherence_scale` (Fortran `pam_solve`, Pascal `PamSolve`). *Test:* `::test_saddle_point_equations_hold`, `::test_saddle_point_is_stationary_in_the_energy`, `::test_coherence_scale_identity`.

## HF-L4-6. The effective mass

The quasiparticle mass relative to the bare band is the inverse slope of the dispersion at the Fermi level:

m*/m = dε/dE |_μ = 1 + Ṽ²/T*² = 1/(1 − w_f(μ)).

It is also the enhancement of the density of states at the Fermi level, and hence of the Sommerfeld coefficient, γ/γ₀ = m*/m (premise: the Fermi-liquid relation, Coleman 2015).

*Code:* `mass_ratio` (Fortran `pam_mass_ratio`, Pascal `PamMassRatio`). *Test:* `::test_mass_ratio_three_ways` (the closed form against the derivative of the inverted dispersion, the central slope of the band itself, and the f weight of the eigenvector).

## HF-L4-7. The Kondo limit and the empty level

For a deep f level (μ₀ − ε_f ≫ 2ρV², μ₀ = D (n − 2)) the f level is singly occupied, n_f → 1 and r → 0, and the n − 1 conduction electrons alone fix the Fermi level: μ → μ₀. Then ε̃_f → μ₀, ε̃_f − E_lo → D + μ₀, and HF-L4-5 becomes

T* → T_K^lat = (D + μ₀) exp(−(μ₀ − ε_f)/(2ρV²)),

the exponent π|ε_f − μ₀|/(NΔ) of the large-N Kondo scale, with N = 2 and Δ = πρV². With n_f ≈ 2ρṼ²/T* ≈ 1, Ṽ² ≈ D T*, and

m*/m → D/T*:

the mass is enhanced by the inverse of the Kondo scale. For an f level far above the Fermi energy the opposite limit holds: n_f → 0, r → 1, m*/m → 1.

*Test:* `::test_kondo_limit` (T*/T_K^lat → 1 within 10⁻⁴ at ε_f = −1.5; m*/m · T* = 1 within 2 %), `::test_empty_level_limit`.

## HF-L4-8. The lattice against the single impurity

One f level in the same band and the same mean field, with the Fermi level μ of the host: G_f(z) = 1/(z − ε̃_f − Ṽ² G_c(z)), G_c(z) = ρ ln((z + D)/(z − D)), and the same two saddle-point equations, n_f + r² = 1 and λr + (V/2)⟨c₀†f + f†c₀⟩ = 0. The occupations are integrals on the imaginary axis z = μ + iν, where every integrand is smooth:

n_f = 2 [½ + (1/π) ∫₀^∞ Re G_f dν],  ⟨c₀†f + f†c₀⟩ = (4/π) ∫₀^∞ Re(Ṽ G_c G_f) dν.

The λ equation has up to three roots; the Kondo root is the one above μ. In the Kondo limit the resonance sits at μ with width Δ̃ = πρṼ², and for Δ̃ ≪ ν ≪ D the integrand of the hybridisation is −πρṼ/ν, cut off below by Δ̃ and above by both band edges: ∫ (arctan(ν/(D + μ)) + arctan(ν/(D − μ)) − π) dν/ν = −π ln(√((D + μ)(D − μ))/Δ̃). Hence

Δ̃ → T_K^imp = √((D + μ)(D − μ)) exp(−(μ − ε_f)/(2ρV²)).

The lattice scale of HF-L4-7 has the same exponent but sees only the lower band edge: its λ equation integrates the occupied states only, and the hybridisation is diagonal in k, so the empty states above μ do not enter. At the Fermi level of the host, μ₀ = D(n_c − 1), n_c = n − 1:

T*/T_K^imp → (D + μ₀)/√(D² − μ₀²) = √(n_c/(2 − n_c)).

The two scales are equal at half filling of the conduction band; with fewer conduction electrons the lattice scale lies below the impurity scale, by √n_c for n_c → 0. This is a statement of the mean field. Nozières (1998) argues that the energy below which the lattice is a Fermi liquid is much smaller than the impurity's Kondo temperature and proportional to the number of conduction electrons; the mean field gives √n_c. Whether fluctuations beyond it produce the stronger reduction is not decided here.

*Code:* `impurity_occupations`, `impurity_occupations_real_axis` (the independent route: the band part on the real axis plus the bound state below the band), `impurity_solve`. Oracle only: the impurity is a reference for the lattice, not a deliverable solver. *Test:* `::test_impurity_occupations_two_routes`, `::test_impurity_saddle_point_equations_hold`, `::test_impurity_kondo_scale`, `::test_lattice_scale_against_impurity_scale`.

## Validation (L4)

| Layer | What | Bound |
|---|---|---|
| Exact algebra | bands against the 2 × 2 eigenproblem; the inverted dispersion; `above` against ε̃_f − E_− | 10⁻¹⁴; 10⁻¹²; 10⁻¹³ relative |
| Closed forms | n, n_f, n_c, ⟨c†f + f†c⟩ against Gauss–Legendre in ε with the eigenvectors (6 cases, mixed valence to Kondo) | 10⁻¹¹ |
| Saddle point | both equations; both derivatives of E(r, λ) vanish at the solution (by finite differences of the quadrature) and not at 1.1 r | 10⁻¹²; 10⁻⁸ against > 10⁻³ |
| Luttinger | μ = E_−(D (n − 1)); not E_−(D (n_c − 1)) | 10⁻¹³ |
| Mass | three ways | 10⁻⁷, 10⁻⁶, 10⁻¹⁰ relative |
| Limits | Kondo: T*/T_K^lat = 0.908, 0.989, 0.9987, 0.99995 for ε_f = −0.8, −1.0, −1.2, −1.5 (V = 0.3, n = 1.8); empty level | 10⁻⁴; n_f < 0.01 |
| Impurity | imaginary axis against real axis with the bound state; saddle point; Δ̃/T_K^imp → 1; T*/Δ̃ → √(n_c/(2 − n_c)) at n = 1.8, 1.6, 1.4 | 10⁻¹³, 10⁻¹²; 10⁻¹¹; 10⁻⁴; 10⁻³ (2 % at n = 1.4) |
| Golden vectors | 6 cases (mixed valence, intermediate, Kondo, deep Kondo with m*/m = 8.4·10⁴, Kondo at lower density, near-empty level), 9 numbers each (`shared/golden-vectors/l4-pam.*`) | relative tolerances measured as 64 × the change under input perturbations of 4 ε, floored at 64 ε; Fortran bit-identical, Pascal x86-64 worst 1.6 %, Pascal i386 1.0 % |
| Mutation | see HF-MEMO-06 | — |

## Derivation ledger (L4)

**premise**: a physics or numerical-method input (source named). **test**: checked numerically, with its bound. No step of this level is proved in Lean yet; the closed forms of HF-L4-4 are elementary integrals that could be (open). `tests/test_formal.py::test_derivation_ledger_references_exist` checks every name.

| # | Step | Secured by | Bound |
|---|---|---|---|
| 1 | U = ∞ is imposed by a slave boson and a Lagrange multiplier; the saddle point is the mean field, exact at N → ∞ | premise (Coleman 1984; Read and Newns 1983) | — |
| 2 | The mean-field bands solve the 2 × 2 problem at every k | test:`test_l4_oracle.py::test_bands_solve_the_two_by_two_problem` | 10⁻¹⁴ |
| 3 | The inverted dispersion and the f weight turn the occupations into closed forms | test:`test_l4_oracle.py::test_closed_forms_equal_quadrature` | 10⁻¹¹ |
| 4 | The saddle-point equations are the two derivatives of the mean-field energy | test:`test_l4_oracle.py::test_saddle_point_is_stationary_in_the_energy`, test:`test_l4_oracle.py::test_saddle_point_equations_hold` | 10⁻⁸; 10⁻¹² |
| 5 | The λ equation in closed form gives T* | test:`test_l4_oracle.py::test_coherence_scale_identity` | 10⁻¹⁰ |
| 6 | The Fermi surface counts the f electrons | test:`test_l4_oracle.py::test_luttinger_the_fermi_surface_counts_the_f_electrons`; premise (Luttinger's theorem) for its generality beyond the mean field | 10⁻¹³ |
| 7 | m*/m is the inverse slope of the band and 1/(1 − w_f) | test:`test_l4_oracle.py::test_mass_ratio_three_ways` | 10⁻⁷ |
| 8 | The direct and the indirect hybridisation gap | test:`test_l4_oracle.py::test_hybridisation_gaps` | 10⁻⁶ |
| 9 | The Kondo limit: T* → T_K^lat, m*/m → D/T* | test:`test_l4_oracle.py::test_kondo_limit` | 10⁻⁴; 2 % |
| 10 | The empty level: no mass enhancement | test:`test_l4_oracle.py::test_empty_level_limit` | 2 % |
| 11 | γ/γ₀ = m*/m | premise (Fermi-liquid theory; Coleman 2015) | — |
| 12 | Fortran and Pascal reproduce the oracle | test:`test_l4_backends.py::test_fortran_golden_l4`, test:`test_l4_backends.py::test_pascal_golden_l4` | measured tolerances; worst 1.6 % |
| 13 | The impurity occupations on the imaginary axis equal the real axis with the bound state | test:`test_l4_oracle.py::test_impurity_occupations_two_routes` | 10⁻¹³, 10⁻¹² |
| 14 | The impurity Kondo scale has both band edges; the lattice scale only the lower one | test:`test_l4_oracle.py::test_impurity_kondo_scale`, test:`test_l4_oracle.py::test_lattice_scale_against_impurity_scale` | 10⁻⁴; 10⁻³ |

What stays outside: the premises 1, 6 (beyond the mean field) and 11, and the mean field itself, whose errors at N = 2 (fluctuations of b and λ, the 1/N corrections) are not bounded here. The comparison of T* with the single-impurity T_K of L3, which includes the fluctuations the mean field leaves out, is open.

## References

Read, N., and Newns, D. M. (1983). On the solution of the Coqblin–Schrieffer Hamiltonian by the large-N expansion technique. *Journal of Physics C* 16, 3273.
Coleman, P. (1984). New approach to the mixed-valence problem. *Physical Review B* 29, 3035.
Coleman, P. (2015). *Introduction to Many-Body Physics.* Cambridge University Press. Chapter 17, "Heavy electrons", and chapter 18, "Mixed valence, fluctuations, and topology" (titles checked against the publisher's contents; sections and equations to be checked against the printed book).
Hewson, A. C. (1993). *The Kondo Problem to Heavy Fermions.* Cambridge University Press. Chapters 7 and 8, "N-fold Degenerate Models I, II" (titles checked against the publisher's contents; the slave-boson mean field section to be checked against the printed book).
Nozières, P. (1998). Some comments on Kondo lattices and the Mott transition. *European Physical Journal B* 6, 447–457. doi:10.1007/s100510050571. (Exhaustion. Checked against the abstract: the energy limiting the Fermi-liquid range is much smaller than the single-impurity Kondo temperature and proportional to the number of electrons.)
Press, W. H., Flannery, B. P., Teukolsky, S. A., and Vetterling, W. T. (1986). *Numerical Recipes.* Cambridge University Press. Section 9.1 (bisection).
