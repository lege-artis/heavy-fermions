# heavy-fermions

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24830493.svg)](https://doi.org/10.5281/zenodo.24830493)

A canonical reference for heavy-fermion physics, climbed as a ladder of models from two-site clusters to dynamical mean-field theory, every rung validated before the next one starts. Laid out like [`lege-artis/kh-sim`](https://github.com/lege-artis/kh-sim): a Python reference oracle, hand-rolled **Fortran** and **Pascal** implementations that reproduce its golden vectors, a **Lean** layer that machine-checks closed forms the tests rely on (levels L0 and L2 so far; a derivation ledger in every level says which steps are proved, which are tested and which are premises), and three documentation tiers.

**Status (v0.4.0):** levels **L0** (two-site Hubbard and Anderson clusters by exact diagonalisation), **L1** (the Anderson impurity in unrestricted Hartree–Fock: wide band, flat band, discrete bath), **L2** (the Schrieffer–Wolff exchange, poor man's scaling, Kondo's logarithm and the Kondo temperature, with the scaling invariants proved with Mathlib), **L3** (Wilson's numerical renormalisation group: the moment screened below T_K, T_K converged and compared with Haldane's form, the Kondo resonance and Friedel's sum rule; the iteration also on spin multiplets, in the oracle and both backends), **L4** (the periodic Anderson model in the slave-boson mean field: the hybridised bands and the gap, the large Fermi surface, the mass as the inverse of the coherence scale, the lattice scale against the impurity's) and **L5** (two impurities: the RKKY pair and its sign rule, Kondo screening of both moments, Doniach's crossing of the two scales) complete, each with its chapters in the engineer and shad tiers. Scope, ladder and anchors: [`docs/memos/HF-MEMO-01-scope-ladder-anchors.md`](docs/memos/HF-MEMO-01-scope-ladder-anchors.md); level L1: [`docs/memos/HF-MEMO-02-level-L1-hartree-fock.md`](docs/memos/HF-MEMO-02-level-L1-hartree-fock.md); level L2: [`docs/memos/HF-MEMO-04-level-L2-kondo-scaling.md`](docs/memos/HF-MEMO-04-level-L2-kondo-scaling.md); level L3: [`docs/memos/HF-MEMO-05-level-L3-nrg.md`](docs/memos/HF-MEMO-05-level-L3-nrg.md); level L4: [`docs/memos/HF-MEMO-06-level-L4-pam.md`](docs/memos/HF-MEMO-06-level-L4-pam.md); level L5: [`docs/memos/HF-MEMO-07-level-L5-two-impurities.md`](docs/memos/HF-MEMO-07-level-L5-two-impurities.md).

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
| `shared/physics/hf_kondo.py` | Python oracle, L2: Schrieffer–Wolff, one- and two-loop scaling, Kondo temperature |
| `shared/physics/hf_nrg.py`, `hf_nrg_su2.py` | Python oracle, L3: Wilson's NRG, thermodynamics and spectral function; the iteration on spin multiplets |
| `shared/physics/hf_pam.py` | Python oracle, L4: periodic Anderson model in the slave-boson mean field |
| `shared/physics/hf_two_imp.py` | Python oracle, L5: two Kondo spins on a chain, RKKY coupling, Doniach's crossing |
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
python -m pytest tests                      # 315 tests; backend runs need gfortran and fpc, the formal layer lean
cd backends/fortran && make test            # PASS 12/12 (L0), 15/15 (L1), 15/15 (L2), 4/4 3/3 4/4 (L3), 6/6 (L4), 10/10 (L5)
cd backends/pascal  && make test            # the same
python tools/formal_build.py --check        # 26 theorems, standard axioms only
python tools/make_golden.py                 # regenerate the golden vectors from the oracle
```

## License

Code (including the Lean sources and example scripts): Apache-2.0, see [`LICENSE`](LICENSE). Documentation: CC-BY-SA-4.0, see [`LICENSE-DOCS`](LICENSE-DOCS). Names policy: [`TRADEMARK.md`](TRADEMARK.md).
