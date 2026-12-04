# HF-L1 — The Anderson impurity in unrestricted Hartree–Fock

*License: CC-BY-SA-4.0. Canonical tier of the heavy-fermions reference, level L1.*

Every equation carries an identifier (HF-L1-n). The code that implements it and the test that checks it are named under each. Units: energies as given, ħ = 1, temperature zero, Fermi level at 0.

## HF-L1-1. The model and its Hartree–Fock decoupling

One interacting level d, coupled by V to conduction states:

H = Σ_{k,s} ε_k n_ks + ε_d Σ_s n_ds + U n_d↑ n_d↓ + V Σ_{k,s} (d†_s c_ks + h.c.)

(Anderson, 1961). Unrestricted Hartree–Fock replaces U n_d↑ n_d↓ by U⟨n_d↓⟩ n_d↑ + U⟨n_d↑⟩ n_d↓ − U⟨n_d↑⟩⟨n_d↓⟩. Each spin then moves in a one-body problem with the level

E_s = ε_d + U n_{−s},

and its impurity occupation is a function F of that level alone, n_s = F(E_s). The self-consistency is a pair of equations,

n_↑ = F(ε_d + U n_↓),  n_↓ = F(ε_d + U n_↑),

solved as one equation in x = n_↓: g(x) = F(ε_d + U F(ε_d + U x)) − x = 0 on [0, 1]. Its roots are all the Hartree–Fock solutions: the non-magnetic one (n_↑ = n_↓) and, when it exists, a magnetic pair related by spin reversal. In ascending x the up-polarised solution comes first.

*Code:* `shared/physics/hf_mf.py` (`scf_roots`, `scan_roots`), `backends/fortran/src/hf_mf.f90` (`scf_roots`), `backends/pascal/src/hf_mf.pas` (`ScfRoots`). Roots are found by a scan at x_j = j/1001 and bisection to adjacent doubles; 1001 is odd, so x = 1/2 is never a scan node. An end of [0, 1] is a root when |g| ≤ 64ε there: a spin species that is empty or full has the occupation 0 or 1 only to a few ulp, and on which side of zero the rounding falls depends on the LAPACK build. Inside the interval an exact zero is refused.

## HF-L1-2. Hybridisation function

The conduction states enter through Γ(z) = V² Σ_k 1/(z − ε_k). For a flat band of half-width D (density of states ρ₀ = 1/(2D)) and with the hybridisation width Δ = πρ₀V²:

Γ(z) = (Δ/π) ln((z + D)/(z − D)).

- On the real axis inside the band: Γ(ω + i0) = Λ(ω) − iΔ, with Λ(ω) = (Δ/π) ln((D + ω)/(D − ω)).
- Outside the band, Γ is real.
- On the imaginary axis: Γ(iν) = −i g(ν), with g(ν) = (2Δ/π) arctan(D/ν).

The wide-band limit D → ∞ gives Λ = 0 and g = Δ. The impurity Green's function is G_s(z) = 1/(z − E_s − Γ(z)).

*Code:* `Bath.g`, `in_band_lambda` (oracle); `gnu`, `spectral_density` (Fortran); `GNu`, `SpectralDensity` (Pascal).

## HF-L1-3. Wide band: the occupation in closed form

With Λ = 0 the spectral density is a Lorentzian of half-width Δ, and

F(E) = 1/2 − arctan(E/Δ)/π.

*Code:* `wide_occupation`. *Test:* `test_wide_band_occupation_closed_form`. Over E ∈ [−40, 40] and Δ from 0.02 to 3, the quadrature of HF-L1-4 agrees with this formula to 4·10⁻¹⁵, and its derivative F′ agrees with the finite difference to 10⁻⁷ relative.

## HF-L1-4. The occupation on the imaginary axis

For any bath, n = ∫_{−∞}^{0} ρ(ω) dω = 1/2 + (1/π) ∫₀^∞ Re G(iν) dν. With Γ(iν) = −i g(ν) this becomes

F(E) = 1/2 − (E/π) ∫₀^∞ dν / ((ν + g(ν))² + E²),  F′(E) = −(1/π) ∫₀^∞ dν (a² − E²)/(a² + E²)², a = ν + g(ν).

The integrand is smooth and decays like 1/ν². The split-off states of HF-L1-6 are contained in it without being located. Numerically:

- The substitution ν = c t/(1 − t), with c = (Δ² + E²)^{1/2}, keeps the poles of the integrand at a distance of order one from (0, 1).
- The resulting integral over (0, 1) is summed with the 160-point Gauss–Legendre rule. The oracle takes its nodes from numpy; the backends compute them by Newton's method (Press et al. 1986, §4.5).

Against adaptive quadrature the rule is accurate to 10⁻¹⁴ up to D/Δ = 600. The order is set by measurement: 96 points give 1.5·10⁻¹² there, 128 give 4·10⁻¹⁵, and 160 give 7·10⁻¹⁶.

*Code:* `occupation`, `occupation_slope`. *Test:* `test_flat_band_quadrature_against_adaptive`.

## HF-L1-5. Wide band: the symmetric point and Anderson's phase boundary

**Symmetric point.** At ε_d = −U/2, with n_↑ = (1 + m)/2 and n_↓ = (1 − m)/2, the level of the up spin is E_↑ = −Um/2. The moment solves

m = (2/π) arctan(U m/(2Δ)).

- m = 0 is always a solution.
- A non-zero solution exists for U > U_c = πΔ (the local-moment criterion U/(πΔ) > 1).
- Inverted, the equation gives every solution in closed form: U(m) = 2Δ tan(πm/2)/m, 0 < m < 1.
- Near the threshold: m² ≈ (12/π²)(U/U_c − 1).
- At large U: m = 1 − 4Δ/(πU) + O((Δ/U)²).

**Away from the symmetric point.** The magnetic region is bounded by a curve parametric in the non-magnetic occupation n₀ ∈ (0, 1):

U = πΔ / sin²(πn₀),  ε_d = Δ cot(πn₀) − U n₀.

On this curve U F′(E) = −1 at the non-magnetic level E = Δ cot(πn₀). Its lowest point, n₀ = 1/2, is U_c = πΔ.

*Code:* `wide_u_of_moment`, `wide_phase_boundary`, `critical_u`. *Tests:* `test_wide_critical_u_is_pi_delta`, `test_wide_symmetric_moment_parametric` (m = 0.1 … 0.99, to 10⁻¹²), `test_wide_symmetric_limits`, `test_wide_phase_boundary` (one solution at 0.98 U, three at 1.02 U, for n₀ = 0.2 … 0.8).

## HF-L1-6. Flat band: spectral density and split-off states

Inside the band the impurity spectral density is

ρ(ω) = (1/π) Δ / ((ω − E − Λ(ω))² + Δ²).

Λ(ω) diverges logarithmically at both band edges, so ω − E − Λ(ω) = 0 always has one root above and one below the band, for every Δ > 0. These are the split-off (bound) states. The one above lies at ω = D + s, where

D + s − E − (Δ/π) ln((2D + s)/s) = 0,  Z = 1 / (1 + (Δ/π) · 2D/(s(2D + s)))

is its weight, 1/(1 − Λ′). The state below the band is the mirror image of the upper state of the level −E.

**What is reported.** The distance s is reported, not ω. It can lie so close to the edge that D + s rounds to D in double precision: at Δ = 0.1D and E = −0.9D the upper state lies at s = 2.4·10⁻²⁶ D, with weight 7.5·10⁻²⁵.

**How s is found.** By bisection in y = ln s between s = 10⁻³⁰⁰ D and s = D + |E| + 2Δ. The upper end always brackets the root: f(D + |E| + 2Δ) ≥ 2D + 2Δ − (Δ/π) ln 3 > 0.

**Sum rule and occupation.** The total weight is one, ∫_{−D}^{D} ρ dω + Z_low + Z_high = 1. The occupation from the real axis, ∫_{−D}^{0} ρ dω + Z_low, equals F(E) of HF-L1-4.

**The split-off state can carry most of the moment.** At D = 1, Δ = 0.5, U = 2 (`flat-sym-U2`) the majority level lies at E_↑ = −0.745. Its state below the band carries Z = 0.520: more than half of the up-spin impurity weight sits outside the continuum.

*Code:* `bound_states`, `spectral_density`. *Tests:*

- `test_flat_band_sum_rule_and_two_routes`: 10⁻¹¹, the band edges integrated in y = −ln(D − |ω|).
- `test_bound_state_is_a_pole`.
- `test_flat_band_tends_to_wide_band`: the error falls as Δ/D.

## HF-L1-7. The instability: the condition of a root, and the finite-band U_c

The slope of the self-consistency at a root is

g′(x) = U² F′(E_↑) F′(E_↓) − 1.

Its modulus gp is the condition of the root: an error δg moves the root by δg/gp. The golden tolerances carry it.

At the symmetric non-magnetic solution (E = 0), g′ = U² F′(0)² − 1, so the magnetic pair appears at

U_c = 1 / |F′(0)| = π / ∫₀^∞ dν / (ν + g(ν))².

For the wide band this is πΔ. For the flat band it is lower, and to first order in Δ/D

U_c(D) = πΔ (1 − 2Δ/(πD)) + O((Δ/D)² ln(D/Δ)).

| D/Δ | 2 | 5 | 10 | 20 | 100 | 1000 |
|---|---|---|---|---|---|---|
| U_c / (πΔ) | 0.7975 | 0.8984 | 0.9439 | 0.9703 | 0.99373 | 0.999364 |
| first order, 1 − 2Δ/(πD) | 0.6817 | 0.8727 | 0.9363 | 0.9682 | 0.99363 | 0.999363 |

Anderson's criterion U = πΔ is the wide-band statement. A band twice as wide as the hybridisation width lowers the threshold by 20 %.

*Code:* `critical_u`. *Tests:* `test_finite_band_critical_u` (monotone in D, below πΔ, remainder within 2πΔ ln(D/Δ)(Δ/D)² at D/Δ = 100 and 1000), `test_finite_band_critical_u_is_the_threshold` (one solution at 0.98 U_c, three at 1.02 U_c).

## HF-L1-8. Discrete bath: Hartree–Fock on a matrix, against the exact ground state

Site 1 is the impurity, sites 2 … L the bath, with h and ε as in HF-L0-1 and U on site 1 only. With N_↑ and N_↓ electrons:

- F is the impurity weight in the N_s lowest eigenvectors of the one-body matrix with the impurity level E_s.
- The energy is E_HF = Σ_{k ≤ N_↑} λ_k↑ + Σ_{k ≤ N_↓} λ_k↓ − U n_↑ n_↓.
- E_HF is stationary in n at a solution, so it is less sensitive to rounding than n.

Each solution is a Slater determinant in the sector (N_↑ + N_↓, N_↑ − N_↓), so E_HF ≥ E_exact of that sector. E_exact is the ground state computed by level L0, with equality at U = 0.

*Code:* `DiscreteBath`, `discrete_solutions` (oracle); `discrete_levels`, `hf_energy` with `jacobi_eigen` of L0 (Fortran); `DiscreteLevels`, `HFEnergy` with `JacobiEigen` (Pascal). *Tests:* `test_discrete_hf_is_a_variational_bound` (12 random clusters, 2–4 sites, random fillings), `test_discrete_hf_is_exact_at_u0`. The compiled golden tests check the bound as well, against their own L0 diagonalisation.

## HF-L1-9. Two sites in closed form: what the mean field gets right and wrong

Take the symmetric two-site model of HF-L0-6 (ε_d = −U/2, ε_c = 0, hybridisation V, one up and one down electron). The up level is E_↑ = −Um/2. The d-weight of the lowest eigenvector of [[E_↑, V], [V, 0]] gives

m = U m / (2 (U²m²/4 + 4V²)^{1/2}),

so m = 0 or m = (1 − 16V²/U²)^{1/2}. The moment appears at U = 4V. The energies are

E_UHF = −2V − U/4 (U ≤ 4V),  E_UHF = −U/2 − 4V²/U (U > 4V).

Compared with the exact results of HF-L0-6/7:

- **The triplet −U/2 is a single determinant:** Hartree–Fock gives it exactly.
- **Half the exchange.** The exact singlet lies J = 8V²/U below the triplet; UHF lies 4V²/U below it. Hartree–Fock recovers half of the exchange that L2 will call the Kondo coupling. The fraction (E_T − E_UHF)/(E_T − E_exact) is 0.667 at U = 3, 0.530 at U = 8, 0.505 at U = 20 and 0.501 at U = 60 (V = 0.5).
- **The moment is an artefact.** The exact ground state is a non-degenerate singlet, ⟨S^z_d⟩ = 0. UHF buys its energy by breaking spin symmetry, m > 0.
- **The local moment is not an artefact.** ⟨m_z²⟩ = 4⟨(S^z_d)²⟩ is large in both. At large U the deficit 1 − ⟨m_z²⟩ is 16V²/U² exactly and 8V²/U² in UHF: the mean field keeps half of the charge fluctuation, as it keeps half of the exchange. Just above U = 4V it underestimates the local moment (U = 3: 0.778 against 0.800).

*Code:* `two_site_moment`, `two_site_energy`, `hf_local_moment_sq`. *Tests:* `test_two_site_closed_forms` (U = 0.5 … 60), `test_two_site_half_the_exchange`, `test_two_site_moment_is_an_artefact`.

## Validation (L1)

| Layer | What | Against |
|---|---|---|
| Closed forms | HF-L1-3, -5, -9; U_c = πΔ; the two-site model | the formulas above, 10⁻¹² (quadrature 4·10⁻¹⁵) |
| Independent routes | real-axis occupation and sum rule (adaptive quadrature, scipy) against the imaginary-axis sum; split-off states as poles; flat → wide band; Hartree–Fock against exact diagonalisation (variational bound) | 10⁻¹¹ … 10⁻¹⁴ |
| Golden vectors | 9 continuum cases (wide and flat band, symmetric and asymmetric, one and three solutions) and 6 discrete clusters (2–4 sites, equal and unequal fillings): F(E), U_c, every solution's n_↑, n_↓, split-off states, ρ(ω), E_HF, E_exact | the oracle, within a rounding bound scaled by the condition of each quantity (backends/fortran/tests/test_l1_golden.f90, header) |
| Formal | HF-L1-9 as theorems (`shared/formal/HfTwoSite.lean`: `uhf_level`, `uhf_selfconsistent`, `uhf_energy`, `half_exchange`) | Lean 4.36.0, standard axioms only; `tests/test_formal.py` |
| Mutation | flat-band g without the factor 2; quadrature weights off by 10⁻¹²; the Jacobian of the map dropped; Newton for the nodes stopped at 10⁻⁶; Λ wrong outside the band; sign of Λ inside the band; double counting dropped; spin species swapped; filling off by one | each fails the golden test (Fortran; five of them also checked in Pascal) |

The spin-swap mutation fails only the two clusters with N_↑ ≠ N_↓. Every case with equal fillings is blind to it, as only the ring was able to see the fermion sign in L0.

## Derivation ledger (L1)

Kinds as in the L2 ledger; *candidate*: checked numerically today, provable with Mathlib.

| # | Step | Secured by | Bound |
|---|---|---|---|
| 1 | The Hartree–Fock decoupling HF-L1-1 | premise (mean-field approximation, Anderson 1961) | — |
| 2 | The occupation as an integral on the imaginary axis | test:`test_l1_oracle.py::test_flat_band_sum_rule_and_two_routes` (real axis against imaginary axis); *candidate* (contour rotation) | 10⁻¹¹ |
| 3 | Wide band: F(E) = 1/2 − arctan(E/Δ)/π | test:`test_l1_oracle.py::test_wide_band_occupation_closed_form`; *candidate* | 4·10⁻¹⁵ |
| 4 | 160-point Gauss–Legendre is enough | test:`test_l1_oracle.py::test_flat_band_quadrature_against_adaptive` | 10⁻¹⁴ against adaptive quadrature |
| 5 | U_c = πΔ; U(m) = 2Δ tan(πm/2)/m; the phase boundary | test:`test_l1_oracle.py::test_wide_critical_u_is_pi_delta`, test:`test_l1_oracle.py::test_wide_symmetric_moment_parametric`, test:`test_l1_oracle.py::test_wide_phase_boundary`; *candidate* | 10⁻¹⁴ relative (U_c); 10⁻¹² (moment, boundary) |
| 6 | Split-off states are poles; sum rule | test:`test_l1_oracle.py::test_bound_state_is_a_pole`, test:`test_l1_oracle.py::test_flat_band_sum_rule_and_two_routes` | pole 10⁻¹² max(1, \|E\|), weight 10⁻⁸ relative, sum rule 10⁻¹¹ |
| 7 | Finite-band U_c and its first-order law | test:`test_l1_oracle.py::test_finite_band_critical_u`, test:`test_l1_oracle.py::test_finite_band_critical_u_is_the_threshold` | inequalities: U_c below πΔ and rising with D; the first-order remainder below 2πΔ ln(D/Δ)/(D/Δ)²; the number of solutions changes within ±2 % of U_c |
| 8 | Discrete bath: E_HF ≥ E_exact (variational bound) | test:`test_l1_oracle.py::test_discrete_hf_is_a_variational_bound`, test:`test_l1_oracle.py::test_discrete_hf_is_exact_at_u0` | 10⁻¹² |
| 9 | Two sites: the self-consistency closes, E_UHF = −U/2 − 4V²/U, half of the exchange at every U | lean:`uhf_level`, lean:`uhf_selfconsistent`, lean:`uhf_energy`, lean:`half_exchange`; test:`test_l1_oracle.py::test_two_site_half_the_exchange` | exact |
| 10 | Fortran and Pascal reproduce the oracle | test:`test_l1_backends.py::test_fortran_golden_l1`, test:`test_l1_backends.py::test_pascal_golden_l1` | 64 ε √160 × the condition of each quantity; worst 1 % of it |

## References

Anderson, P. W. (1961). Localized magnetic states in metals. *Physical Review* 124, 41.
Hewson, A. C. (1993). *The Kondo Problem to Heavy Fermions.* Cambridge University Press. Chapter 1 ("Models of Magnetic Impurities", title checked against the publisher's contents): the Anderson model and its mean-field theory (section and equation anchors to be checked against the printed book).
Coleman, P. (2015). *Introduction to Many-Body Physics.* Cambridge University Press.
Press, W. H., Flannery, B. P., Teukolsky, S. A., and Vetterling, W. T. (1986). *Numerical Recipes.* Cambridge University Press. §4.5 (Gauss–Legendre nodes, GAULEG), §9.1 (bisection, RTBIS).
Parlett, B. N. (1998). *The Symmetric Eigenvalue Problem.* SIAM.
Higham, N. J. (2002). *Accuracy and Stability of Numerical Algorithms*, 2nd ed. SIAM.
