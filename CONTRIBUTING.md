# Contributing to heavy-fermions

heavy-fermions climbs a ladder of heavy-fermion models, each rung validated
before the next one starts. Contributions to the Python oracle, the Fortran and
Pascal implementations, the formal layer, the documentation tiers or the tests
are welcome.

## Ground Rules

- **Physics rule.** The solvers are written in Fortran and Pascal, with the
  Python oracle as their reference. Other languages are welcome for data
  handling and presentation, not for the solvers themselves.
- **Validation first.** Every change to a solver must keep the golden vectors
  passing in both compiled implementations, with the tolerances stated in their
  test headers (doctrine C2: each tolerance carries the condition of its quantity).
- **Closed forms where they exist.** A new quantity comes with a test against a
  closed form or an independent route (another integration path, another method).
- **Formal layer.** An algebraic statement that the code relies on and that can be
  proved in Lean without escape hatches (`sorry`, `axiom`, `native_decide`) is
  proved in `shared/formal/`, and its premises are tied to the code by a test.
- **Doctrine C3.** A routine that implements a textbook method cites the
  reference, section and equation in its header.
- One feature or fix per pull request; commit messages in the imperative mood.
- No project-brand identifiers from outside heavy-fermions in source, docs or
  comments (see SECURITY.md for the maintainer contact channel).

## Local Development

```bash
python -m pytest tests                      # oracle, backends (need gfortran, fpc), formal layer (needs lean)
cd backends/fortran && make test            # golden vectors, L0 and L1
cd backends/pascal  && make test
python tools/formal_build.py --check        # Lean proofs against their records
python tools/make_golden.py                 # regenerate the golden vectors from the oracle
```

## Pull Request Checklist

- [ ] `python -m pytest tests` passes with no skipped tests on a machine with
  gfortran, fpc and Lean 4.36.0
- [ ] Golden vectors regenerated only when the oracle changed, with the reason in the PR
- [ ] Lean records regenerated (`python tools/formal_build.py`) when a `.lean` file changed
- [ ] Documentation chapters still print what their scripts print (`tests/docs/`)
- [ ] One feature or one fix per PR; imperative commit messages

For security-sensitive findings, see SECURITY.md before opening a public issue.
