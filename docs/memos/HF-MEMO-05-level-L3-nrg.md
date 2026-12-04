# HF-MEMO-05 — Level L3: the numerical renormalisation group, below the Kondo temperature

*heavy-fermions reference · memo 5 · 2026-11-28, dynamics 2026-11-29 · License: CC-BY-SA-4.0*

## 1. What L3 is

Level L2 followed the Kondo coupling down to T ≈ T_K, where perturbation theory fails. Level L3 crosses that scale without perturbation theory: Wilson's numerical renormalisation group for the Anderson impurity of L1. The band is discretised logarithmically and mapped onto a chain, and the chain is diagonalised site by site, one energy shell per step. The free moment of L1 and L2 is seen to be screened into a singlet, and T_K is measured rather than estimated. At T = 0 the impurity's spectral function shows the Kondo resonance at the Fermi level, with the height Friedel's sum rule demands. Canonical tier: `shared/canonical-equations/hf-l3-nrg.md` (HF-L3-1 … 10, and the derivation ledger).

## 2. What is in place

- **Oracle** `shared/physics/hf_nrg.py`: the Wilson chain, the iteration block by block in (Q, 2S_z), truncation by an energy cutoff with whole multiplets, the thermodynamics of each step from all its eigenstates, the free-chain subtraction, the even–odd average, Wilson's T_K, the correction A_Λ; the impurity operators d†_↑ and n_d through the iteration, the poles of the ground multiplet, patching and logarithmic broadening, the spectral function.
- **Fortran and Pascal** (`backends/*/src/hf_nrg.*`): the same with their own arithmetic, with their own eigensolver: Householder tridiagonalisation and implicit QL (Wilkinson and Reinsch 1971, II/2 and II/4), no library. The Pascal kernels are compiled without range checks (5× faster; every index is bounded by its loop); everything else keeps them.
- **Golden vectors** `shared/golden-vectors/l3-nrg.{json,dat}`: 4 cases (symmetric Kondo, asymmetric, mixed valence, resonant level at U = 0), every step: dimension and states kept, compared exactly; the lowest 8 energies, T χ_imp and T_K, compared within measured tolerances. `l3-spectral.{json,dat}`: 3 cases, every step: the ground multiplet (exactly), n_d, weights and moments of the poles in the step's window; the total weight; A at four frequencies. Fortran, Pascal x86-64 and Pascal i386 pass all, worst 23 % of the tolerance (Pascal x86-64, n_d).
- **Tests:** 42 oracle tests, 4 backend golden runs; the derivation ledger in the test of all ledgers. The convergence tests use E_max 10 against 11 and three points of U/Γ, so that the gate on the station stays within a few minutes.

## 3. Findings

1. **Truncation by a fixed number of states was the error of the first version.** With 150–600 states the highest kept energy was 3.5–7.6 and moved with the degeneracies of the spectrum. A decoupled spin doubles every multiplet, so the same number of states reaches lower energies: the free moment came out 0.217, and T_K moved by nearly a factor 2 with the number of states. Two changes removed it. The states are now kept up to an energy E_max. The thermodynamics of step N uses every eigenstate of H_N, including those about to be discarded, which are still exact eigenstates of H_N. The free moment is now 1/4 to 10⁻⁹.

2. **T_K converges.** At Λ = 3, U = 0.3, Γ = 0.03: T_K = 6.150·10⁻⁴, 6.143·10⁻⁴ and 6.144·10⁻⁴ for E_max = 10, 11 and 12. The free chain by the NRG against its exact one-particle sum: 2.2·10⁻³ at E_max = 7, 7.8·10⁻⁴ at 9. Kept states alone would give 2.8·10⁻² and 1.8·10⁻².

3. **A_Λ is what makes Λ disappear.** Run with Γ, the chain describes the continuum at Γ/A_Λ. Run with Γ A_Λ, T_K at Λ = 2.5 and 3 agrees to 0.3 %; without the correction the two differ by 13 %.

4. **The exponent is Haldane's, and the leading term is L2's.** T_K over √(UΓ/2) exp(−πU/(8Γ) + πΓ/(2U)) is 0.394 ± 0.002 for U/Γ = 6 … 14, over which T_K falls by a factor 40. The leading exponent πU/(8Γ) is the one-loop 1/g of L2 (HF-L2-7). The next term, πΓ/(2U), is the charge-fluctuation correction that L2 could not claim; here it is in the data. The constant 0.394 is this code's measurement; the comparison with the published value is open (corpus).

5. **Golden tolerances measured, not assumed.** The generator reruns the oracle under a rounding model, for three seeds. Every block is perturbed by its backward rounding error (a symmetric matrix of elements ε max|H|), and its eigenvectors by a loss of orthogonality of √n ε. The tolerance of each quantity is 64 times the largest change seen: up to 10⁻¹¹ on energies, 3·10⁻¹³ on T χ_imp, 10⁻¹² on n_d. The state counts and the ground multiplets do not change under the model. The margin was measured as well: at 16 times the model the oracle stays below half the tolerance, at 64 times it reaches 1.1–1.4 of it. The generator also refuses a case where an energy lies within 10⁻⁶ of E_max or of a window edge, or a gap within 10⁻¹¹ of the multiplet threshold: there, rounding could decide the truncation. The eigenvector part was added when the Pascal backend on x86-64 carried n_d through 24 steps to 0.8 of a tolerance measured without it. LAPACK's eigh, which the oracle uses, keeps its vectors orthogonal to ε; Householder and QL, which the backends use, to about √n ε.

6. **A rounding dependence found by the station, removed.** The Pascal backend on the reference station is an i386 build. Its x87 unit evaluates E − E₀ in extended precision, so the highest kept state of a block could miss the cut by one ulp. At step 1 it then lost a block of four states, and every later step differed. All three implementations now compare against the cut plus half the gap in which the cut lies. The gap is at least 10⁻⁸ by construction, so the margin changes no count in exact arithmetic, and the golden vectors are unchanged. The failure was reproduced in the cloud with the i386 compiler (identical numbers to the station's), and the fix passes there, 4/4.

7. **The Kondo resonance, and the bias of the broadening.** The impurity operators carried through the iteration give the exact Lehmann poles while nothing is truncated (against level L0, to 10⁻¹²). Patched and broadened, the spectrum at first gave π Γ A(0) between 0.75 and 1.20, depending on Λ and b. Two effects were superposed. The first was log-periodic: the poles sit one window (a factor Λ) apart, so A must be averaged over one period. The second was a bias of the kernel itself: the logarithmic Gaussian conserves each pole's weight, but a constant density comes out multiplied by e^{−b²/4} (0.914 at b = 0.6), which the measurement reproduced to four digits. With both removed, π Γ A(0) is 1.0004 at the symmetric point and within 0.1 % of sin²(π n_d/2) away from it, at Λ = 2, 2.5 and 3 alike. At U = 0 the resonant level matches its exact Γ²/(ε² + Γ²) within 0.3 %; there ⟨n_↑⟩ itself carries the discretisation (0.243 for the continuum's 0.25). The half-width of the resonance is 1.5–1.7 T_H for U/Γ = 6 … 14. Patching loses or double-counts up to 6 % of the total weight, at energies far above T_K, because each step contributes poles from its own ground state.

8. **What the tests can see.** Fourteen mutations of the Fortran module were run. Twelve fail the golden test: the fermion sign of the new site, the sign of c_↓, V₀, the hopping prefactor, the energy cut, β̄, the QL convergence test, the even–odd average, the sign of the new-site operator, the scale factor √Λ, the impurity energies, and the Householder sign. Three of the twelve fail by exhausting the run (state explosion or no convergence) rather than by a number. Two pass, and both are equivalent here. ⟨S_z⟩ = 0 by spin symmetry, so dropping ⟨S_z⟩² changes nothing. The multiplet extension of the cut never acts under an energy cut, because a degenerate multiplet lies entirely on one side of E_max; it decides only when the state cap does, which the golden cases exclude by construction. The oracle test of whole multiplets covers it. Eight mutations of the dynamics (the fermion sign of d†, the multiplet average, the window width, the kernel's normalisation, the removal of the bias, n_d of the impurity, the parity of the patch, the ground threshold) each fail the spectral golden test.

## 4. Limits of L3

- **Λ = 2 is not claimed.** At E_max ≥ 10 it needs more states than the cap of 6000 in the present implementation, which uses only Q and S_z, not SU(2) spin.
- **Dynamics at T = 0 only.** No finite-temperature spectra, hence no resistivity ρ(T); the patching scheme is the simple one (no complete Fock space, no z-averaging), which is what costs the few per cent of total weight.
- **The symmetric model is the tested case.** The asymmetric and mixed-valence cases are in the golden vectors (the backends reproduce them), but no physics claim is made for them.
- **Anchors unchecked** (equation numbers of Bulla et al. 2008; the published Wilson ratio and T_K constant of Krishna-murthy et al. 1980), doctrine C3.
- **Not formal.** No step of L3 is proved in Lean; its errors are bounded by convergence tests and by the golden comparison.

## 5. Next

- Documentation chapters for L3 (shad 04, engineer 05), with the figures of T χ_imp(T) across the three regimes and of the Kondo resonance.
- SU(2) spin symmetry in the iteration (multiplets as single states), which would bring Λ = 2 and E_max = 15 within reach.
- Release v0.2.0 with L2 and L3 once the station gate has passed.

## References

As in the canonical tier `hf-l3-nrg.md`: Wilson (1975); Krishna-murthy, Wilkins and Wilson (1980); Haldane (1978); Langreth (1966); Sakai, Shimizu and Kasuya (1989); Costi, Hewson and Zlatić (1994); Bulla, Costi and Vollhardt (2001); Bulla, Costi and Pruschke (2008); Wilkinson and Reinsch (1971).
