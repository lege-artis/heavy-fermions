# lege-artis/heavy-fermions — v0.4.0

**Tag:** `v0.4.0`
**Status:** Level L5 added to the ladder: two magnetic moments in one sea of conduction electrons, and the competition that decides whether a lattice of moments orders or becomes a heavy Fermi liquid. Two Kondo spins on a chain are solved exactly; the RKKY coupling of the same chain is computed at second order; Doniach's comparison of the two energy scales is solved in closed form with Lambert's W. The spin-symmetric NRG of level L3 now runs in the Fortran and Pascal backends too.

---

## What is new

| Level | Model | Method |
|---|---|---|
| L5 | two spin-½ moments coupled by J_K to an open tight-binding chain at half filling | exact diagonalisation by sectors of total S_z, multiplets from the reappearance of levels across sectors; ⟨S₁ · S₂⟩; the RKKY coupling of the same chain from its orbitals at second order in J_K; Doniach's crossing of T_K = D e^{−1/g} and T_RKKY = c D g² as g_c = −1/(2 W(−√c/2)) on both real branches of Lambert's W |
| L3 | the single-impurity Anderson model | the iteration on multiplets of charge and total spin, previously Python only, in the Fortran and Pascal backends |

## Validation

| Layer | What | Result |
|---|---|---|
| L5 physics | the RKKY sign rule (singlet at odd distance, triplet at even) on chains of 4 and 6 sites; the singlet-triplet splitting tends to J_RKKY with a deviation linear in J_K, extrapolated to 1 within 2·10⁻³; Kondo screening removes ⟨S₁ · S₂⟩ monotonically; two local singlets at strong coupling; the crossing against bisection to 10⁻¹², no crossing above c = 4/e² | 30 oracle tests |
| Golden vectors | L5: 6 chains (distance 1, 2, 3; weak to screening coupling), 6 numbers each, and 4 Doniach lines on both branches; tolerances measured from input perturbations and floored by the rounding scale of each quantity | Fortran 10/10 at 1.7 % of the tolerance; Pascal x86-64 1.7 %, i386 (x87) 1.4 % |
| L3 SU(2) backends | golden vectors `l3-su2`, 4 cases (Λ = 2 among them) | Fortran 3 % of the tolerance, Pascal x86-64 6 %, i386 3 % |
| Mutation | L5: 5 planted bugs in the Fortran module, 6 in the Pascal unit, 5 in the oracle; L3 SU(2): 14 in the Fortran module (4 shown equivalent) | all non-equivalent ones caught |
| Documentation | the example scripts of shad chapters 01–06 are run and their printouts compared with the chapters | 12 tests |

Two findings worth knowing. On a finite chain the Kondo screening of the pair is a crossover at J_K of order t, the level spacing of the chain, not at an exponentially small Kondo scale; that scale appears only in the infinite metal, where Doniach's comparison applies. And the golden-vector tolerances of L5 carry a rounding floor from the start: perturbing the inputs measures how the numbers depend on them, not the rounding of the eigensolver or of a sum with cancelling terms, the lesson of the 32-bit build in v0.3.0.

## What's in this release

- **Code** (Apache-2.0): the oracle (`hf_ed`, `hf_mf`, `hf_kondo`, `hf_nrg`, `hf_nrg_su2`, `hf_pam`, `hf_two_imp`), the Fortran and Pascal backends with Makefiles (`make test-l5`), `tools/make_golden.py`, `tools/formal_build.py`, `tools/mathlib_names.py`, the Lean sources (core and Mathlib), `examples/shad/`.
- **Tests**: `tests/` (315), and each backend's `make test` (L0 12, L1 15, L2 15, L3 4 + 3 + 4, L4 6, L5 10 cases).
- **Documentation** (CC-BY-SA-4.0):
  - canonical — `shared/canonical-equations/` (HF-L0-1 … 9, HF-L1-1 … 9, HF-L2-1 … 7, HF-L3-1 … 10, HF-L4-1 … 8, HF-L5-1 … 5), each with a **derivation ledger**;
  - engineer — `docs/engineer/en/` 00 Quick start, 01 Level L0, 02 Level L1, 03 The formal layer, 04 Level L2, 05 Level L3, 06 Level L4, 07 Level L5;
  - shad — `docs/shad/` 00 Prologue, 01 Two sites, 02 The mean-field moment, 03 The Kondo logarithm, 04 Below the Kondo temperature, 05 Heavy bands, 06 Kondo against RKKY;
  - memos — `docs/memos/` HF-MEMO-01, 02, 04 (level L2), 05 (level L3), 06 (level L4), 07 (level L5).
- **Citation**: `CITATION.cff` with the concept DOI 10.5281/zenodo.24830493 (all versions); this version's own DOI is on its Zenodo record.
- **CI**: Python, Fortran, Pascal, Lean.

## Known limits of v0.4.0

- **L5 is a finite chain.** Both mechanisms and the crossover between them are exact on four and six sites, but there is no thermodynamic limit and no phase transition. The quantum critical point of the two-impurity Kondo model (Jones and Varma 1987) needs the NRG of L3 extended to two impurities.
- **Doniach's constant c is a parameter.** Computing it for a lattice and a distance, and replacing the one-loop T_K by the T_K of L3, are later steps.
- **L3 at T = 0 for dynamics**, with the simple patching scheme; **Wilson's T = 0 constant**: T_K χ_imp(0) = 0.107–0.111 at Λ = 3 against Wilson's 0.1033, a delta that depends on Λ and is not explained yet.
- **L4 is a mean field** (exact as N → ∞, used at N = 2).
- **Lean** covers the closed forms of levels L0 and L2. L1, L3, L4 and L5 are tested, not proved; their ledgers say so step by step. The crossing equation of L5 and its branch condition are the next candidates.
- **Anchors**: bibliographic data of the L5 references were checked against DOI and ADS records; the content of the papers (equations, sections) is not yet checked against the printed texts (doctrine C3).
- **The Mathlib proofs** compile where a Lake project with Mathlib v4.36.0 is built (`HF_MATHLIB_PROJECT`); elsewhere their tests check the recorded result by hash.
- **Development record:** some comments cite design and handoff documents of the development history; those documents are not part of this repository.

## Next (v0.5.0)

Level L6: dynamical mean-field theory, starting with an exact-diagonalisation impurity solver for the Hubbard model on the Bethe lattice (the Mott transition), then the periodic Anderson model.

## Sibling projects

- [lege-artis/kh-sim](https://github.com/lege-artis/kh-sim) — 2D Navier–Stokes and the Kelvin–Helmholtz instability; the same multi-implementation discipline.
- [lege-artis/fourier](https://github.com/lege-artis/fourier) — the DFT/FFT canonical reference.
