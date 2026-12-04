# 03 — The formal layer: what the Lean proofs check, and what they do not

*heavy-fermions engineer tier · chapter 03 · License: CC-BY-SA-4.0*

## Why a fourth language

The tests of this repository compare numbers: the Fortran and Pascal results against the oracle's, and the oracle's against closed forms. A closed form is itself a derivation: a few lines of algebra on paper, from a matrix to an eigenvalue, from an eigenvalue to a limit. Lean 4 checks such lines mechanically. The file [`shared/formal/HfTwoSite.lean`](../../../shared/formal/HfTwoSite.lean) proves the closed forms of levels L0 and L1 that the tests rely on, over any linearly ordered field, using only the core language (no library).

## The chain, and its links

| Link | What it checks | What it leaves open |
|---|---|---|
| Lean proof | the conclusion follows from the stated premises: eigenpairs, bounds, the self-consistency | whether the premise (a 4 × 4 matrix) is the code's Hamiltonian |
| premise test | the matrix written in Lean equals, entry by entry, the matrix the oracle builds from the Fock space (`tests/test_formal.py`) | whether the Fock-space construction is the physics |
| closed-form tests | the oracle's numbers equal the proved formulas | rounding only |
| golden vectors | Fortran and Pascal reproduce the oracle within a rounding bound | — |
| mutants | nine false statements fail to compile (five for L0–L1, four for L2); each tolerance rule is broken by planted bugs | — |

Every link checks the step below it. None checks that a two-site cluster is a heavy-fermion material; the ladder's later levels and the literature say how far it is from one.

## What is proved

| Theorem | Statement |
|---|---|
| `dimer_ground`, `dimer_upper`, `dimer_triplet`, `dimer_ionic`, `dimer_orthogonal`, `dimer_roots` | the four eigenpairs of the Hubbard dimer's sector, with E_± = (U ± s)/2, s² = U² + 16t² |
| `dimer_lowest` | E_− is the lowest, for either sign of U |
| `dimer_docc` | the double occupancy (1 − U/s)/2 |
| `and_ground`, `and_triplet` | the two-site Anderson ground state −U/4 − r, r² = U²/16 + 4V², and the triplet at −U/2 |
| `and_exchange_identity`, `and_exchange_nonneg`, `and_exchange_bounds` | the splitting D obeys 8V² − U D = 2D², hence 8V²U/(U² + 16V²) ≤ D ≤ 8V²/U |
| `uhf_level`, `uhf_selfconsistent`, `uhf_energy` | two-site Hartree–Fock: with U²(1 − m²) = 16V² the self-consistency closes and E_UHF = −U/2 − 4V²/U |
| `half_exchange` | Hartree–Fock's 4V²/U lies between D/2 and (U² + 16V²)/(2U²) · D |

## Two things the proofs found

1. **The text assumed more than it needed.** The canonical tier states the exchange limits for U ≫ V and the ground state for repulsive U. Neither hypothesis is needed: the bounds are exact for every U, and E_− is the lowest level for either sign of U. The hypotheses were removed and the proofs still went through: two had been reported unused by the compiler's linter, the third needed one more step of the argument.
2. **"Half the exchange" is an inequality, not only a limit.** The statement that Hartree–Fock recovers half of the exchange holds as a two-sided bound at every U. The limit V/U → 0 is read off it.

## Verify

```sh
lean --version                         # Lean (version 4.36.0, ...)
lean shared/formal/HfTwoSite.lean      # prints 17 lines "... depends on axioms: [propext, Classical.choice, Quot.sound]"
python tools/formal_build.py --check   # compiles again and compares with the records FORMAL-*.json
python -m pytest tests/test_formal.py  # records, premises, numbers, nine mutants
```

## Rules

- No `sorry`, no `axiom`, no `native_decide`; the tests reject the file otherwise.
- A proof counts as checked only where it was compiled. The record is bound to the file by its hash.
- Each hypothesis is listed in the file header with the place where the canonical tier states it, or "silent".
