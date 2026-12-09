# 00 — Quick start

*heavy-fermions engineer tier · chapter 00 · License: CC-BY-SA-4.0*

This tier tells you how to build, run and check the reference, and what each part computes and how. The story behind it is the [shad tier](../../shad/00-prologue.md); the equations with their derivations are the [canonical tier](../../../shared/canonical-equations/).

## What you need

| Part | Needs |
|---|---|
| Python reference (the oracle) | Python 3.11+, NumPy; for the tests also pytest, SciPy, PyYAML; for the figures Matplotlib |
| Fortran implementation | gfortran (any recent version; built with `-std=f2018 -pedantic`) |
| Pascal implementation | Free Pascal 3.2 |
| Formal layer | Lean 4.36.0, no library (`lean --version`) |

## Hello, two sites

From the repository root:

<!-- hello-world -->
```python
import sys; sys.path.insert(0, "shared/physics")
import hf_ed as ed, hf_mf as mf
gs = ed.ground_state(ed.hubbard_dimer(1.0, 4.0), 2, 0)
print(f"Hubbard dimer, U = 4: E0 = {gs.e0:.12f}")
print(f"closed form:          E0 = {ed.hubbard_dimer_e0(1.0, 4.0):.12f}")
print(f"wide band, Delta = 0.5: U_c = {mf.critical_u(mf.Bath(0.5)):.12f}")
print(f"flat band, D = 1:       U_c = {mf.critical_u(mf.Bath(0.5, 1.0)):.12f}")
```

It prints:

<!-- hello-world-output -->
```text
Hubbard dimer, U = 4: E0 = -0.828427124746
closed form:          E0 = -0.828427124746
wide band, Delta = 0.5: U_c = 1.570796326795
flat band, D = 1:       U_c = 1.252727509458
```

The first two lines are level L0: exact diagonalisation against the closed form (U − (U² + 16t²)^{1/2})/2. The last two are level L1: the Hartree–Fock threshold of the Anderson impurity, πΔ for an infinitely wide band and 20 % less for a band only twice as wide as Δ ([02](02-level-l1-hartree-fock.md)).

## Run the checks

```sh
python -m pytest tests                   # oracle, golden runs of both backends, formal layer, documentation
cd backends/fortran && make test         # RESULT: PASS 12/12 (L0), 15/15 (L1), 15/15 (L2), 4/4 and 3/3 (L3)
cd backends/pascal  && make test         # the same, in Pascal
python tools/formal_build.py --check     # the Lean proofs against their record (compiled again if Lean is found)
python tools/make_golden.py              # regenerate the golden vectors from the oracle
```

Tests that need a compiler or Lean are skipped, with the reason, where the tool is missing. A release is cut only from a run where nothing is skipped.

## Layout

| Path | What |
|---|---|
| `shared/physics/hf_ed.py`, `hf_mf.py`, `hf_kondo.py`, `hf_nrg.py` | the oracle: L0 exact diagonalisation, L1 Hartree–Fock, L2 Schrieffer–Wolff and scaling, L3 numerical renormalisation group |
| `shared/canonical-equations/` | the canonical tier: equations HF-Ln-k, each with its code and test |
| `shared/golden-vectors/` | the oracle's numbers for the compiled implementations |
| `shared/formal/` | the formal layer: Lean proofs and their verification records |
| `backends/fortran/`, `backends/pascal/` | the validated implementations and their golden tests |
| `tests/` | closed forms, independent routes, golden runs, formal layer, documentation |
| `docs/` | engineer tier, shad tier, memos |
| `examples/shad/` | the scripts behind the shad chapters' figures |

## The rule behind the layout

Python is the prototype and the oracle: it is short, and its linear algebra is LAPACK, independent of anything written here. The deliverable solvers are Fortran and Pascal, written by hand so that every step can be followed, and each must reproduce the oracle's golden vectors within a rounding bound derived from the conditioning of each quantity. The Lean layer proves the closed forms that the tests compare against: a proof checks that a conclusion follows from its premises, and a test ties each premise to the code ([03](03-formal-layer.md)). Level L2, the Kondo problem by Schrieffer–Wolff and scaling, is [04](04-level-l2-kondo-scaling.md); level L3, below the Kondo temperature by Wilson's numerical renormalisation group, is [05](05-level-l3-nrg.md); level L4, the lattice of f levels in the slave-boson mean field, is [06](06-level-l4-pam.md); level L5, two impurities with the RKKY interaction against the Kondo effect, is [07](07-level-l5-two-impurities.md).
