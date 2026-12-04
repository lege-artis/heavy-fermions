# shared/formal — the Lean layer

Machine-checked algebra behind the closed forms that the tests of levels L0, L1 and L2 rely on. Lean 4.36.0 core only (pinned in [`lean-toolchain`](lean-toolchain)); no library, so a single `lean` binary checks everything.

| File | What | Record |
|---|---|---|
| [`HfTwoSite.lean`](HfTwoSite.lean) | 17 theorems: the Hubbard dimer's eigenpairs and ground state (HF-L0-3, 4), the two-site Anderson model and its exchange bounds (HF-L0-6, 7), two-site Hartree–Fock (HF-L1-9) | [`FORMAL-HFTWOSITE-v0.1.json`](FORMAL-HFTWOSITE-v0.1.json) |
| [`HfKondo.lean`](HfKondo.lean) | 9 theorems: the Schrieffer–Wolff coupling and its excess over the exact two-site splitting (HF-L2-1, 2), the one-loop flow as a group, its invariant and Kondo's series (HF-L2-3, 4), the two-loop partial fractions (HF-L2-5), Haldane's exponent (HF-L2-7) | [`FORMAL-HFKONDO-v0.1.json`](FORMAL-HFKONDO-v0.1.json) |

## Rules

- No `sorry`, `axiom`, `native_decide`, `unsafe` or `implemented_by`. Every theorem depends on the standard axioms only (`propext`, `Classical.choice`, `Quot.sound`), which `#print axioms` at the end of each file reports and the record stores.
- A record holds the sha256 of the source (line endings normalised to LF) and the axioms of each theorem. A `.lean` file that changed without a new record fails `tools/formal_build.py --check`.
- A proof checks that a conclusion follows from its premises. Whether the premises are the code's is checked by [`tests/test_formal.py`](../../tests/test_formal.py): the 4 × 4 matrix written in Lean is compared entry by entry with the one the oracle builds from the Fock space, for 50 random parameter sets; the premises of `HfKondo.lean` (the Schrieffer–Wolff coupling, the one-loop flow, the two-loop β, the Anderson coupling) against the oracle at 50 random points.
- Nine false variants of the theorems (mutants) are compiled by the same test and must fail.

## Run

```sh
python tools/formal_build.py --check     # compile, axioms, hashes against the records
python tools/formal_build.py             # rewrite the records after a deliberate change
python -m pytest tests/test_formal.py    # premises, mutants, numeric instances
```

The tool finds `lean` from `LEAN=…`, the `PATH`, or `~/.elan/bin`. Without it, the compile tests skip and `--check` exits with status 3.

The engineer chapter [03 — The formal layer](../../docs/engineer/en/03-formal-layer.md) explains the chain from proof to code and the two hypotheses the proofs showed to be unnecessary.

License: the `.lean` sources are Apache-2.0, this README CC-BY-SA-4.0.
