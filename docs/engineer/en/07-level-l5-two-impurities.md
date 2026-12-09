# 07 — Level L5: two impurities, RKKY against Kondo, Doniach's crossing

*heavy-fermions engineer tier · chapter 07 · License: CC-BY-SA-4.0*

Canonical tier: [`hf-l5-two-impurities.md`](../../../shared/canonical-equations/hf-l5-two-impurities.md) (HF-L5-1 … 5, and the derivation ledger). Memo: [`HF-MEMO-07`](../../memos/HF-MEMO-07-level-L5-two-impurities.md).

## What it computes

Two spin-½ moments coupled by J_K > 0 to the conduction-electron spin at the sites r₁ and r₂ of an open tight-binding chain of L sites (L ≤ 6 in the backends; L = 4 and 6 in the tests), hopping t, at half filling, T = 0:

- **exact ground state** by sectors of total 2S_z = 0, 2, 4: the energy E₀, its total spin S (0, 1 or 2), the impurity correlation ⟨S₁ · S₂⟩, the lowest singlet and the lowest triplet level;
- **the RKKY coupling** of the same chain at second order in J_K, from the orbitals φ_n and levels e_n of the free chain: J_RKKY = −J_K² Σ_{n occ, m empty} φ_n(r₁)φ_m(r₁)φ_n(r₂)φ_m(r₂)/(e_m − e_n);
- **Doniach's crossing** of T_K = D e^{−1/g} and T_RKKY = c D g²: g_c = −1/(2 W(−√c/2)) on both real branches of Lambert's W.

## How

**Sector basis.** A basis state is a pair (chain Fock state, impurity bits); bit a of the impurity index is moment a, set = up, with no fermion sign. The impurity index 0 … 3 is the outer loop, the chain states of the matching chain 2S_z (in increasing bit-mask order, from `sector_states` of level L0) the inner one. The chain modes and the Jordan–Wigner signs are those of L0 (mode 2i + s). At L = 6 the 2S_z = 0 sector has 1250 states.

**Multiplets.** Total spin is conserved but not used as a quantum number. A level of 2S_z = 0 that reappears in 2S_z = 2 (within 10⁻⁹) belongs to a multiplet with S ≥ 1; the lowest singlet is the lowest level of 2S_z = 0 that does not reappear, the lowest triplet the lowest level of 2S_z = 2 that is not in 2S_z = 4. ⟨S₁ · S₂⟩ is evaluated on the 2S_z = 0 member of the ground multiplet; the code refuses a ground level that appears twice in that sector (an accidental degeneracy, as for two free spins left on isolated sites at strong coupling).

**Eigenvalues.** The oracle uses LAPACK (`numpy.linalg.eigh`); the backends use the cyclic Jacobi rotations of L0, which read the upper triangle. The RKKY sum diagonalises the L × L hopping matrix the same way and refuses an open shell (degenerate Fermi level).

**Lambert's W.** Halley's iteration, started near the branch point −1/e from the series W = −1 ± p − p²/3 (p = √(2(1 + e z)); Corless et al. 1996) and elsewhere from ln(−z) − ln(−ln(−z)) on W₋₁ or from z on W₀. The oracle uses SciPy's `lambertw` and checks it against bisection of ln T_K − ln T_RKKY.

## Golden vectors and tolerance

`shared/golden-vectors/l5-two-impurities.{json,dat}`: six chains of four sites (distance 1, 2 and 3; weak, intermediate and screening coupling), six numbers each: E₀, S (compared exactly), ⟨S₁ · S₂⟩, the singlet and the triplet level, J_RKKY; then four lines of Doniach's crossing (c = 10⁻⁴, 10⁻², 0.1, 0.5), g_c on both branches.

The tolerance of each number (`tools/make_golden.py`, `write_l5`) is 64 times its largest change when t and J_K are perturbed by a few ε, floored by its rounding scale: 64 ε (2t + J_K) √N₀ for the energies (N₀ the dimension of the 2S_z = 0 sector), the same divided by the gap above the ground level for ⟨S₁ · S₂⟩, and 64 ε times the sum of the moduli of its terms for J_RKKY. The crossings g_c: 64 times their change when c is perturbed by a few ε, floored at 64 ε. The floors matter: the perturbations measure how the numbers depend on the inputs, not the rounding of the eigensolver or of a sum with cancelling terms (HF-MEMO-06, finding 6).

| Backend | l5-two-impurities |
|---|---|
| Fortran (gfortran -O2) | 10/10, worst 1.7 % of the tolerance |
| Pascal x86-64 (fpc -O-) | 10/10, worst 1.7 % |
| Pascal i386, x87 (the reference station) | 10/10, worst 1.4 % |

## Run

```sh
python -m pytest tests/test_l5_oracle.py tests/test_l5_backends.py    # 30 + 2; about 20 s
cd backends/fortran && make test-l5                                   # RESULT: PASS 10/10
python examples/shad/c6-kondo-against-rkky/main.py                    # the numbers of shad chapter 06
```

A pair from the oracle:

```python
import hf_two_imp as ti
r = ti.two_impurity(4, 1.0, 1.0, (0, 3))      # L, t, J_K, sites
print(r.spin, r.s1s2)                          # 0, -0.4399: a singlet, partly screened
print(r.e_triplet - r.e_singlet)               # 0.1843
print(ti.rkky_chain(4, 1.0, 1.0, (0, 3)))      # 0.0671: second order only, J_K = t is not weak
print(ti.doniach_crossing(0.1), ti.doniach_crossing(0.1, branch=0))   # 0.1716, 2.6112
```

## Where to look in the code

| Step | Oracle (`hf_two_imp.py`) | Fortran (`hf_two_imp.f90`) | Pascal (`hf_two_imp.pas`) |
|---|---|---|---|
| sector basis | `sector_basis` | `ti_sector_basis` | `TiSectorBasis` |
| Hamiltonian | `hamiltonian`, `_flip` | `ti_hamiltonian` | `TiHamiltonian`, `Flip` |
| ⟨S₁ · S₂⟩ | `imp_spin_correlation` | `ti_spin_correlation` | `TiSpinCorrelation` |
| multiplets, ground state | `two_impurity` | `ti_two_impurity`, `diag_sector`, `lowest_not_in` | `TiTwoImpurity`, `DiagSector`, `LowestNotIn` |
| RKKY | `chain_orbitals`, `rkky_chain` | `ti_chain_orbitals`, `ti_rkky_chain` | `TiRkkyChain` |
| Lambert's W, crossing | `doniach_crossing` (SciPy), `doniach_crossing_bisect` | `ti_lambert_w`, `ti_doniach_crossing` | `TiLambertW`, `TiDoniachCrossing` |
