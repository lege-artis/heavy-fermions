# heavy-fermions

A canonical reference for heavy-fermion physics, climbed as a ladder of models from two-site clusters to dynamical mean-field theory, every rung validated before the next one starts. Laid out like [`lege-artis/kh-sim`](https://github.com/lege-artis/kh-sim): a Python reference oracle, hand-rolled **Fortran** and **Pascal** implementations that reproduce its golden vectors, a **Lean** layer that machine-checks the closed forms the tests rely on, and three documentation tiers.

**Status (v0.1.0):** levels **L0** (two-site Hubbard and Anderson clusters by exact diagonalisation) and **L1** (the Anderson impurity in unrestricted Hartree–Fock: wide band, flat band, discrete bath) complete. Next: **L2**, the Schrieffer–Wolff exchange, Kondo's logarithm and the Kondo temperature. Scope, ladder and anchors: [`docs/memos/HF-MEMO-01-scope-ladder-anchors.md`](docs/memos/HF-MEMO-01-scope-ladder-anchors.md); level L1: [`docs/memos/HF-MEMO-02-level-L1-hartree-fock.md`](docs/memos/HF-MEMO-02-level-L1-hartree-fock.md).

## Start here

| If you want | Read |
|---|---|
| the story: why an electron can act heavy, and how a calculation earns trust | [Just Shad's Guide to the Heavy-Fermion Galaxy](docs/shad/README.md) |
| to run it and know what it computes | [engineer tier](docs/engineer/en/00-quick-start.md) |
| the equations, each with its code and test | [canonical tier](shared/canonical-equations/) |
| what the Lean proofs check, and what they do not | [engineer 03 — The formal layer](docs/engineer/en/03-formal-layer.md) |

## Layout

| Path | What |
|---|---|
| `shared/physics/hf_ed.py` | Python oracle, L0: Fock-space ED, observables, Lehmann poles |
| `shared/physics/hf_mf.py` | Python oracle, L1: unrestricted Hartree–Fock, continuum and discrete baths |
| `shared/canonical-equations/` | Canonical tier: equations HF-Ln-k with their code and tests |
| `shared/golden-vectors/` | Oracle outputs for the compiled implementations (`tools/make_golden.py`) |
| `shared/formal/` | Lean 4 proofs of the closed forms, with their records (`tools/formal_build.py`) |
| `shared/reference-bibliography/refs.bib` | Sources, L0–L6 |
| `backends/fortran/`, `backends/pascal/` | The validated implementations and their golden tests (`make test`) |
| `tests/` | Closed forms, oracle consistency, backend golden runs, formal premises and mutants, documentation tiers |
| `docs/engineer/en/`, `docs/shad/`, `examples/shad/` | Engineer and shad tiers; the scripts that render the shad figures |
| `docs/memos/` | The memo series (English) |

## Run

```sh
python -m pytest tests                      # 113 tests; backend runs need gfortran and fpc, the formal layer lean
cd backends/fortran && make test            # RESULT: PASS 12/12 (L0), RESULT: PASS 15/15 (L1)
cd backends/pascal  && make test            # RESULT: PASS 12/12 (L0), RESULT: PASS 15/15 (L1)
python tools/formal_build.py --check        # 17 theorems, standard axioms only
python tools/make_golden.py                 # regenerate the golden vectors from the oracle
```

## License

Code (including the Lean sources and example scripts): Apache-2.0, see [`LICENSE`](LICENSE). Documentation: CC-BY-SA-4.0, see [`LICENSE-DOCS`](LICENSE-DOCS). Names policy: [`TRADEMARK.md`](TRADEMARK.md).
