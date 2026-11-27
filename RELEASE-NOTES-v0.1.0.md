# lege-artis/heavy-fermions — v0.1.0

**Tag:** `v0.1.0`
**Status:** First public release. Levels L0 and L1 of a ladder of heavy-fermion models, each solved by a Python oracle and by hand-rolled Fortran and Pascal, the closed forms behind the tests proved in Lean.

---

## What this is

A canonical reference for heavy-fermion physics, climbed from models whose answers are known exactly. Two levels are complete:

| Level | Model | Method |
|---|---|---|
| L0 | Hubbard and Anderson clusters of two to four sites | exact diagonalisation in Fock space (Jordan–Wigner sign, particle-number and spin sectors, Jacobi eigensolver), observables, Lehmann poles of the Green's function |
| L1 | Anderson impurity in a wide band, a flat band of finite width, and a discrete bath | unrestricted Hartree–Fock: occupation on the imaginary axis (160-point Gauss–Legendre), all self-consistent solutions by scan and bisection, split-off states, spectral density; the variational bound against L0 |

Each is implemented three times:

| Implementation | Role |
|---|---|
| Python / NumPy (`shared/physics/`) | the reference oracle |
| Fortran (`backends/fortran`) | validated implementation |
| Pascal (`backends/pascal`) | validated implementation, bound to *Numerical Recipes* (1986) |

## Validation

| Layer | What | Result |
|---|---|---|
| Closed forms | dimer and two-site Anderson spectra, double occupancy, exchange; Anderson's U_c = πΔ and the wide-band moment; two-site Hartree–Fock | to 10⁻¹² |
| Independent routes | real axis against imaginary axis, adaptive quadrature, Hartree–Fock against exact diagonalisation | 91 oracle tests |
| Golden vectors | 12 clusters (L0), 9 continuum cases and 6 clusters (L1); every tolerance carries the condition of its quantity | Fortran and Pascal 12/12 and 15/15 |
| Mutation | 4 planted bugs in L0, 9 in L1; each fails the golden test | all caught |
| Formal | 17 theorems in Lean 4.36.0 (core only), standard axioms only; the Lean matrix equals the oracle's for 50 random parameter sets; 5 false variants fail to compile | 10 tests |
| Documentation | the Hello-World snippet and both shad example scripts are run and their printouts compared with the chapters | 8 tests |

Two findings of the formal layer: the exchange bounds 8V²U/(U² + 16V²) ≤ E_T − E_0 ≤ 8V²/U and the ground state of the dimer hold for every U, so the hypotheses U ≥ 0 and U ≫ V that the paper derivation carried are not needed.

## What's in this release

- **Code** (Apache-2.0): the oracle, the Fortran and Pascal backends with Makefiles, `tools/make_golden.py`, `tools/formal_build.py`, the Lean sources, `examples/shad/`.
- **Tests**: `tests/` (113), and each backend's `make test`.
- **Documentation** (CC-BY-SA-4.0), three tiers:
  - canonical — `shared/canonical-equations/` (HF-L0-1 … 9, HF-L1-1 … 9);
  - engineer — `docs/engineer/en/` 00 Quick start, 01 Level L0, 02 Level L1, 03 The formal layer;
  - shad — `docs/shad/` 00 Prologue, 01 Two sites, 02 The mean-field moment, with `examples/shad/c1-two-sites/` and `c2-mean-field-moment/`;
  - memos — `docs/memos/` HF-MEMO-01 (scope, ladder, anchors), HF-MEMO-02 (level L1).
- **CI**: four GitHub Actions workflows: Python, Fortran, Pascal, Lean.
- **Governance**: `LICENSE`, `LICENSE-DOCS`, `NOTICE`, `TRADEMARK.md`, `CONTRIBUTING.md`, `CODE_OF_CONDUCT.md`, `SECURITY.md`.

## Known limits of v0.1.0

- **Temperature zero only**; magnetic mean fields only.
- **No continuum energy at L1.** It needs the phase shift, which L2 introduces; energies are compared in the discrete bath.
- **Textbook anchors** (Hewson's sections and equations) are cited but not yet checked against the printed book (doctrine C3); the C3 citation audit of kh-sim is not yet ported.
- **CI** installs the distribution compilers; the reference run with zero skipped tests is made on a workstation before each release.
- **Development record:** some comments cite design and handoff documents of the development history; those documents are not part of this repository.

## Next (v0.2.0)

Level L2: the Schrieffer–Wolff transformation (and its exchange 8V²/U, already met at L0), Kondo's third-order logarithm, poor man's scaling and the Kondo temperature, with the scaling invariant proved in Lean.

## Sibling projects

- [lege-artis/kh-sim](https://github.com/lege-artis/kh-sim) — 2D Navier–Stokes and the Kelvin–Helmholtz instability; the same multi-implementation discipline.
- [lege-artis/fourier](https://github.com/lege-artis/fourier) — the DFT/FFT canonical reference.
