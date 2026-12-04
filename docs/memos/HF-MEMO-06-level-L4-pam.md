# HF-MEMO-06 — Level L4: the periodic Anderson model, heavy bands in the slave-boson mean field

*heavy-fermions reference · memo 6 · 2026-11-30, impurity and chapters the same day · License: CC-BY-SA-4.0*

## 1. What L4 is

Levels L1 to L3 placed one f level in a band, and L3 showed its moment screened below T_K. Level L4 places an f level on every site of a lattice: the periodic Anderson model at U = ∞, N = 2, in the slave-boson mean field (Read and Newns 1983; Coleman 1984). The screened moments do not stay separate. They join the conduction electrons in one Fermi liquid: the f level is renormalised to just above the Fermi energy, a hybridisation gap opens, the Fermi surface counts the f electrons, and the band at the Fermi level becomes flat, so that the quasiparticles are heavy. For a flat conduction band every quantity of the mean field is a closed form in the band energy, and the saddle point is two equations in two unknowns. Canonical tier: `shared/canonical-equations/hf-l4-pam.md` (HF-L4-1 … 8, and the derivation ledger).

## 2. What is in place

- **Oracle** `shared/physics/hf_pam.py`: the bands; the distance of the renormalised level above the lower band without cancellation; Luttinger's Fermi level; n_f and ⟨c†f + f†c⟩ in closed form; the saddle point at fixed electron density by nested bisection; T*, m*/m, the direct and the indirect gap. As an independent route: the occupations by Gauss–Legendre in ε with the 2 × 2 eigenvectors at each node, and the mean-field energy E(r, λ).
- **Fortran and Pascal** (`backends/*/src/hf_pam.*`): the same, step for step, with their own arithmetic; no library.
- **Golden vectors** `shared/golden-vectors/l4-pam.{json,dat}`: 6 cases, from mixed valence (n_f = 0.77, m*/m = 32) through the Kondo regime (n_f = 0.9999, m*/m = 8.4·10⁴) to a nearly empty level (n_f = 0.035, m*/m = 1.08); nine numbers each (r, ε̃_f, μ, λ, n_f, T*, m*/m, the two gaps). Fortran reproduces the oracle bit for bit; Pascal x86-64 to 1.6 % of the tolerance, Pascal i386 to 1.0 %.
- **Tests:** 50 oracle tests (11 of them for the single impurity in the same mean field), 2 backend golden runs; the derivation ledger in the test of all ledgers.

## 3. Findings

1. **Every integral is elementary.** The dispersion of each band inverts exactly, ε(E) = E − Ṽ²/(E − ε̃_f), and the f weight times the measure is Ṽ²/(E − ε̃_f)² dE. The occupations are then n_f = 2ρṼ²(1/T* − 1/(ε̃_f − E_lo)) and ⟨c†f + f†c⟩ = 4ρṼ ln(T*/(ε̃_f − E_lo)), with T* = ε̃_f − μ. Against Gauss–Legendre in ε with the eigenvectors (1000 nodes) they agree to 10⁻¹⁴, and to 5·10⁻¹³ in the deep Kondo case. There, 400 nodes were not enough: the f weight is a peak of width Ṽ ≈ 3·10⁻³ at the Fermi level.

2. **The saddle point is where the energy is stationary.** Both equations (n_f + r² = 1, and λr + (V/2)⟨c†f + f†c⟩ = 0) were checked against finite differences of the mean-field energy computed by quadrature: both derivatives vanish to 10⁻⁸ at the solution and are larger than 10⁻³ at 1.1 r.

3. **Luttinger's theorem.** The Fermi level sits at μ = E_−(D(n − 1)), where n free electrons would put it, and not at E_−(D(n_c − 1)), where the conduction electrons alone would. The large Fermi surface includes the f electrons.

4. **The Kondo limit is reached, with the lattice scale.** For a deep f level, T* tends to T_K^lat = (D + μ₀) exp(−(μ₀ − ε_f)/(2ρV²)), μ₀ = D(n − 2): T*/T_K^lat = 0.908, 0.989, 0.9987, 0.99995 for ε_f = −0.8, −1.0, −1.2, −1.5 (V = 0.3, n = 1.8). The exponent is that of the large-N impurity Kondo scale, π|ε_f − μ₀|/(NΔ) with N = 2 and Δ = πρV²; the band edge enters as D + μ₀, the distance of the Fermi level of the n − 1 conduction electrons above the band bottom. The mass follows, m*/m · T* = 1 within 2 % (D = 1): the effective mass is the inverse of the coherence scale. Far above the Fermi energy the level stays empty: n_f < 0.01, r > 0.995, m*/m < 1.02 at ε_f = 2.

5. **The mass three ways.** m*/m = 1 + Ṽ²/T*² is the derivative of the inverted dispersion at μ (to 10⁻⁷), the inverse central slope of the band computed from its eigenvalues (to 10⁻⁶), and 1/(1 − w_f) from the f weight of the eigenvector (to 10⁻¹⁰).

6. **Two cancellations, found by the i386 build.** The first golden file reported T* as ε̃_f − μ and the indirect gap as E_+(−D) − E_−(D). In the deep Kondo case both are differences of numbers near −0.2 that are 10⁻⁵ apart, and they lose |μ|/T* ≈ 1.7·10⁴ ulps. The tolerance, measured from input perturbations, did not see this, because the difference is smooth in the inputs; only its rounding is large. The Pascal i386 build (x87, extended intermediates) failed the indirect gap by one digit in the sixteenth place, at 1.4 tolerances. Both are now computed directly. T* is the cancellation-free distance of the level above the lower band. The indirect gap is the sum of two such positive distances, (E_+(−D) − ε̃_f) + (ε̃_f − E_−(D)). The same change was made in the oracle and in both backends. With it, i386 passes at 1.0 % of the tolerance. The lesson is recorded for the generator: input perturbations measure conditioning, not the rounding of the final formula, so every reported quantity must be computed without cancellation, or the rounding model must include it.

7. **The lattice scale against the impurity scale.** The oracle also solves one f level in the same band and the same mean field (HF-L4-8), on the imaginary axis, where every integrand is smooth; an independent route on the real axis (the band part by adaptive quadrature, plus the bound state that the flat band's logarithmic edge always binds) agrees to 10⁻¹³. In the Kondo limit the width of the impurity's resonance tends to T_K^imp = √((D + μ)(D − μ)) exp(−(μ − ε_f)/(2ρV²)): 1.00003 of it at ε_f = −1.2 (V = 0.25, n = 1.6). Both band edges enter, through the real part of the conduction Green's function. The lattice scale has the same exponent but only the lower edge, because its λ equation integrates the occupied states and the hybridisation is diagonal in k. So T*/T_K^imp → √(n_c/(2 − n_c)): 0.81645 against 0.81650 at n_c = 0.8, 0.6544 against 0.6547 at n_c = 0.6. The two scales are equal at half filling of the conduction band; with fewer conduction electrons the lattice scale lies lower, by √n_c as n_c → 0. The ratio was first seen in the numbers (1.22476 for the impurity, √1.5 = 1.22474) and then derived. Four mutations of the impurity code (the tail of the hybridisation integral, the bound state, the conduction Green's function, the choice of root) each fail its tests.

8. **What the tests can see.** Fourteen mutations of the Fortran module were run, and all fourteen fail the golden test, each in all six cases: the sign in the cancellation-free branch, 4Ṽ² → 2Ṽ², ε* = Dn, ρ = 1/D, n_f without the band bottom, Ṽ in place of V in the λ equation, the sign of its logarithm, n_f + r in place of n_f + r², the side the bisection keeps, 40 bisection steps in place of 200, the mass prefactor, the indirect gap as twice one distance, μ = ε̃_f + T*, and λ = ε̃_f + ε_f. Three mutations of the oracle (made while it was written) each failed many oracle tests.

## 4. Limits of L4

- **Mean field only.** The slave-boson saddle point is exact as N → ∞. At N = 2 the fluctuations of b and λ (the 1/N corrections) are not included and not bounded; the mean field also has a spurious transition to r = 0 at finite temperature, which T = 0 avoids.
- **T = 0, flat band, local V, U = ∞.** No temperature dependence, no k-dependent hybridisation, no finite U.
- **The lattice against the impurity only in the mean field.** Finding 7 compares the two scales within one approximation. Whether fluctuations beyond it lower T* further at low conduction density (Nozières' exhaustion argument), and how T* compares with the T_K of L3, which includes them for the impurity, are open.
- **Released as v0.3.0**, with the chapters shad 05 and engineer 06.
- **Anchors partly checked** (2026-12-01): the chapter titles of Coleman 2015 (17, 18) and Hewson 1993 (7, 8) against the publisher's contents, Nozières 1998 against its abstract. Sections and equation numbers of the two books need the printed books, doctrine C3.
- **Not formal.** No step of L4 is proved in Lean; the closed forms of HF-L4-4 are elementary integrals that could be.

## 5. Next

- T* against the T_K of L3 at the same ε_f and V (finite U there, U = ∞ here: an L3 run near the U = ∞ limit is needed first).
- The SU(2) NRG in the Fortran and Pascal backends (HF-MEMO-05, finding 8).

## References

As in the canonical tier `hf-l4-pam.md`: Read and Newns (1983); Coleman (1984); Coleman (2015); Hewson (1993); Nozières (1998); Press et al. (1986).
