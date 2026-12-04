# HF-L0 — Two-site models: the Hubbard dimer and the two-site Anderson model

*License: CC-BY-SA-4.0. Canonical tier of the heavy-fermions reference, level L0.*

Every equation carries an identifier (HF-L0-n). The code that implements it and the test that checks it are named under each. Units: energies in units of the hopping t (Hubbard) or as given (Anderson); ħ = 1.

## HF-L0-1. The cluster Hamiltonian

On L sites with spin s ∈ {↑, ↓}:

H = Σ_{i≠j, s} h_ij c†_is c_js + Σ_{i, s} ε_i n_is + Σ_i U_i n_i↑ n_i↓

with h real symmetric and zero on the diagonal. The Hubbard model (Hubbard, 1963) has h_ij = −t on bonds, ε_i = −μ, U_i = U. The Anderson impurity model (Anderson, 1961) has one interacting site d (ε_d, U) hybridised by V with non-interacting bath sites (ε_c, U = 0).

*Code:* `shared/physics/hf_ed.py` (`Model`, `hamiltonian`), `backends/fortran/src/hf_ed.f90` (`hamiltonian`), `backends/pascal/src/hf_ed.pas` (`Hamiltonian`).

## HF-L0-2. Fock space, ordering sign, sectors

Mode m = 2i + s (site i from 0, s = 0 for ↑, 1 for ↓); a Fock state is the bit mask of its occupied modes. With that ordering,

c_m |n⟩ = (−1)^{Σ_{m'<m} n_{m'}} |n − e_m⟩,  c†_m |n⟩ = (−1)^{Σ_{m'<m} n_{m'}} |n + e_m⟩

(Jordan–Wigner). H conserves N and S_z, so it is block-diagonal in sectors (N, 2S_z); each sector lists its states in increasing bit-mask order, and each block is diagonalised exactly.

On an open cluster (the dimers, the open three-site chain) the ordering signs can be absorbed into the signs of the basis states, and the spectrum does not see them. On a ring the hop that closes the loop passes the other electrons, its sign depends on their number, and the spectrum changes. In the golden set only the four-site ring pins the sign (`tests/test_l0_oracle.py::test_fermion_sign_matters_on_the_ring`, golden vector `hubbard-ring4-U4`): leaving the sign out fails that one case and passes the other eleven.

## HF-L0-3. Hubbard dimer: ground state at half filling

Two sites, two electrons, S_z = 0. In the basis of the covalent singlet |S⟩ = (c†_1↑c†_2↓ − c†_1↓c†_2↑)|0⟩/√2 and the ionic combinations |D±⟩ = (c†_1↑c†_1↓ ± c†_2↑c†_2↓)|0⟩/√2, |D−⟩ decouples at energy U, the triplet lies at 0, and |S⟩, |D+⟩ mix through the hopping with matrix element of size 2t:

E_± = (U ± √(U² + 16t²)) / 2,  E_0 = E_− = (U − √(U² + 16t²)) / 2.

*Code:* `hf_ed.hubbard_dimer_e0`. *Test:* `test_hubbard_dimer_closed_forms`.

## HF-L0-4. Double occupancy (Hellmann–Feynman)

D = Σ_i ⟨n_i↑ n_i↓⟩ = ∂E_0/∂U = ½ (1 − U / √(U² + 16t²)).

D = ½ at U = 0 (uncorrelated: each site doubly occupied with probability ¼) and D → 4t²/U² at large U.

## HF-L0-5. Spin correlation and the kinetic exchange

Only the covalent part carries a moment on each site, so ⟨S^z_1 S^z_2⟩ = −(1 − D)/4. The singlet–triplet splitting is J = E_T − E_0 = −E_0 → 4t²/U for U ≫ t: the antiferromagnetic kinetic exchange that a Mott insulator is left with.

*Test:* `test_hubbard_dimer_closed_forms`, `test_hubbard_dimer_exchange_limit`.

## HF-L0-6. Two-site Anderson model, symmetric point

Site d with ε_d = −U/2 and U, one bath site c with ε_c = 0, hybridisation V, two electrons. The covalent singlet now lies at ε_d + ε_c = −U/2, the ionic states |dd⟩ and |cc⟩ at 2ε_d + U = 0 and 0; the combination (|dd⟩ + |cc⟩)/√2 mixes with |S⟩ through a matrix element of size 2V, the other stays at 0, the triplet sits at −U/2:

E_0 = −U/4 − √(U²/16 + 4V²).

*Code:* `hf_ed.anderson_symmetric_e0`. *Test:* `test_anderson_symmetric_closed_forms`.

## HF-L0-7. The singlet–triplet splitting is the Schrieffer–Wolff exchange

Δ_ST = E_T − E_0 = −U/4 + √(U²/16 + 4V²) → 8V²/U  (U ≫ V).

The limit is the exchange constant of the Schrieffer–Wolff transformation (Schrieffer and Wolff, 1966), J = 2V² [1/|ε_d| + 1/(ε_d + U)] = 8V²/U at the symmetric point, for H_eff = J S_d · s_c, whose singlet–triplet splitting is J. Level L2 derives it; L0 already contains it.

*Test:* `test_anderson_exchange_is_schrieffer_wolff`.

## HF-L0-8. Impurity double occupancy

With ε_d = −U/2 the Hamiltonian depends on U through −(U/2) n_d + U n_d↑ n_d↓, and ⟨n_d⟩ = 1 by particle–hole symmetry, so

d = ⟨n_d↑ n_d↓⟩ = ½ + ∂E_0/∂U = ¼ − (U/16) / √(U²/16 + 4V²),

from ¼ at U = 0 to 0 as U → ∞: the local moment forms.

## HF-L0-9. Green's function: Lehmann poles

For the mode c = c_{d↑} (mode 0) and a non-degenerate ground state |0⟩ with N electrons:

G(ω) = Σ_n |⟨n|c†|0⟩|² / (ω − (E_n^{N+1} − E_0) + i0⁺) + Σ_m |⟨m|c|0⟩|² / (ω − (E_0 − E_m^{N−1}) − i0⁺),

a finite set of poles whose weights sum to ⟨{c, c†}⟩ = 1. The implementations report the poles (position, weight) in ascending order, merging degenerate levels (closer than 10⁻⁸) and dropping weights below 10⁻¹⁰, which vanish by symmetry.

In the symmetric Anderson model the poles come in ± pairs with equal weights. At U ≫ V almost all weight sits in two satellites near ±U/2 (the atomic levels, broadened in a real metal into the Hubbard bands), and a small weight in a pair of poles at energies of the order of the exchange scale: the two-site caricature of the Kondo resonance. With one bath site it cannot become a resonance pinned at the Fermi level; that needs a continuum (L3) or a self-consistent bath (L6).

*Test:* `test_hamiltonian_symmetric_and_sum_rule`, `test_anderson_symmetric_closed_forms` (± symmetry); golden vectors for all poles.

## Validation (L0)

| Layer | What | Against |
|---|---|---|
| Closed forms | HF-L0-3 … HF-L0-8, the U = 0 limit | the formulas above, 10⁻¹² |
| Golden vectors | 12 clusters (`shared/golden-vectors/l0-clusters.*`): sector spectrum, ground-state observables, Green's-function poles | the oracle (numpy/LAPACK), within a rounding bound: 64 ε √n ‖H‖ for energies, 64 ε √n ‖H‖/gap for eigenvector quantities |
| Formal | HF-L0-3, 4, 6, 7 as theorems over any linearly ordered field (`shared/formal/HfTwoSite.lean`: `dimer_*`, `and_*`); the Lean matrix equals the oracle's sector Hamiltonian | Lean 4.36.0, standard axioms only; `tests/test_formal.py` |
| Mutation | no ordering sign; U on n instead of n↑n↓; wrong Jacobi update; wrong pole sign | each must fail the golden test (checked when the tolerance rule was set) |

## Derivation ledger (L0)

Kinds as in the L2 ledger: **premise**, **lean** (core Lean, `shared/formal/HfTwoSite.lean`), **mathlib**, **test** (with its bound). A step marked *candidate* is checked numerically today and is provable with Mathlib; it is listed so that the order of future proofs is visible.

| # | Step | Secured by | Bound |
|---|---|---|---|
| 1 | The cluster Hamiltonian HF-L0-1 | premise (model definition: Hubbard 1963, Anderson 1961) | — |
| 2 | Fock space, ordering sign, sectors | test:`test_l0_oracle.py::test_hamiltonian_symmetric_and_sum_rule`, test:`test_l0_oracle.py::test_fermion_sign_matters_on_the_ring` | exact (integer matrices) |
| 3 | The (N = 2, 2S_z = 0) matrix of two sites is the matrix of the proofs | test:`test_formal.py::test_lean_premise_is_the_oracle_matrix` | exact, 50 random points |
| 4 | Dimer eigenpairs, ground state lowest for either sign of U | lean:`dimer_ground`, lean:`dimer_upper`, lean:`dimer_triplet`, lean:`dimer_ionic`, lean:`dimer_orthogonal`, lean:`dimer_roots`, lean:`dimer_lowest` | exact |
| 5 | Dimer double occupancy | lean:`dimer_docc` | exact |
| 6 | Two-site Anderson ground state and triplet | lean:`and_ground`, lean:`and_triplet` | exact |
| 7 | Splitting identity and bounds 8V²U/(U² + 16V²) ≤ D ≤ 8V²/U | lean:`and_exchange_identity`, lean:`and_exchange_nonneg`, lean:`and_exchange_bounds` | exact |
| 8 | The oracle's numbers equal the closed forms | test:`test_l0_oracle.py::test_hubbard_dimer_closed_forms`, test:`test_l0_oracle.py::test_anderson_symmetric_closed_forms`, test:`test_l0_oracle.py::test_anderson_exchange_is_schrieffer_wolff` | 10⁻¹² max(1, U); the ratio to 8V²/U within 100 V²/U² |
| 9 | Fortran and Pascal reproduce the oracle | test:`test_l0_backends.py::test_fortran_golden`, test:`test_l0_backends.py::test_pascal_golden` | 64 ε √n ‖H‖ (energies), ‖H‖/gap more for eigenvector quantities |

## References

Anderson, P. W. (1961). Localized magnetic states in metals. *Physical Review* 124, 41.
Hubbard, J. (1963). Electron correlations in narrow energy bands. *Proceedings of the Royal Society A* 276, 238.
Schrieffer, J. R., and Wolff, P. A. (1966). Relation between the Anderson and Kondo Hamiltonians. *Physical Review* 149, 491.
Hewson, A. C. (1993). *The Kondo Problem to Heavy Fermions.* Cambridge University Press.
Coleman, P. (2015). *Introduction to Many-Body Physics.* Cambridge University Press.
Press, W. H., Flannery, B. P., Teukolsky, S. A., and Vetterling, W. T. (1986). *Numerical Recipes.* Cambridge University Press. §11.1 (Jacobi transformations).
Rutishauser, H. (1971). The Jacobi method for real symmetric matrices. In Wilkinson and Reinsch (eds.), *Handbook for Automatic Computation* II. Springer.
Parlett, B. N. (1998). *The Symmetric Eigenvalue Problem.* SIAM.
Higham, N. J. (2002). *Accuracy and Stability of Numerical Algorithms*, 2nd ed. SIAM.
