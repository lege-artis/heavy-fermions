# lege-artis/heavy-fermions — v0.3.0

**Tag:** `v0.3.0`
**Status:** Level L4 added to the ladder: from one screened moment to a lattice of them. The periodic Anderson model in the slave-boson mean field shows the heavy Fermi liquid: two hybridised bands and the gap between them, a Fermi surface that counts the f electrons, and quasiparticles whose mass is the inverse of the coherence scale. Level L3 gains a second oracle that uses the spin symmetry.

---

## What is new

| Level | Model | Method |
|---|---|---|
| L4 | the periodic Anderson model at U = ∞, two spin states, a flat band, at fixed electron density | the slave-boson mean field (Coleman 1984; Read and Newns 1983): the inverted dispersion turns every integral over the occupied states into a closed form; the saddle point by nested bisection; T*, m*/m, the direct and the indirect gap; Luttinger's Fermi level; the Kondo limit. As a reference, one f level in the same band and the same mean field |
| L3 | the single-impurity Anderson model | a second NRG oracle on multiplets of charge and total spin, with reduced matrix elements and recoupling from Clebsch–Gordan expansions; equal to the first to rounding, 3–4 times faster |

## Validation

| Layer | What | Result |
|---|---|---|
| L4 closed forms | occupations and hybridisation against Gauss–Legendre quadrature in ε with the 2 × 2 eigenvectors; the saddle point against finite differences of the mean-field energy; Luttinger's Fermi level; the mass three ways | 10⁻¹¹ to 10⁻¹⁴ |
| L4 physics | Kondo limit: T*/T_K^lat = 0.908, 0.989, 0.9987, 0.99995 as ε_f deepens, m*/m · T* → 1; the empty level without mass enhancement; the single impurity on the imaginary and on the real axis (with the bound state below the band) to 10⁻¹³; its Kondo scale √(D² − μ²) exp(−(μ − ε_f)/(2ρV²)); the lattice scale below the impurity's by √(n_c/(2 − n_c)) | 50 oracle tests |
| L3 SU(2) | the multiplet iteration against the U(1) one, untruncated and truncated | 18 tests; 10⁻¹³, T_K to 10⁻¹⁰ |
| Golden vectors | L4: 6 cases from mixed valence to a nearly empty level, 9 numbers each, tolerances measured from the conditioning of the saddle point | Fortran bit for bit; Pascal x86-64 and i386 (x87) within 1.6 % of the tolerance |
| Mutation | L4: 14 planted bugs in the Fortran module, 4 in the impurity oracle | all caught |
| Documentation | the example scripts of shad chapters 01–05 are run and their printouts compared with the chapters | 11 tests |

Two findings worth knowing. In the Kondo limit T* and the indirect gap are differences of two nearly equal numbers, and computed as such they lose four digits; the 32-bit Pascal build found it, and both are now computed as positive distances. And within the mean field, the lattice scale and the impurity scale differ in their prefactor only: the impurity mixes with every state of the band, empty ones included, and feels both band edges; the lattice feels only the lower one. The ratio √(n_c/(2 − n_c)) was first seen in the numbers and then derived.

## What's in this release

- **Code** (Apache-2.0): the oracle (`hf_ed`, `hf_mf`, `hf_kondo`, `hf_nrg`, `hf_nrg_su2`, `hf_pam`), the Fortran and Pascal backends with Makefiles (`make test-l4`), `tools/make_golden.py`, `tools/formal_build.py`, `tools/mathlib_names.py`, the Lean sources (core and Mathlib), `examples/shad/`.
- **Tests**: `tests/` (279), and each backend's `make test` (L0 12, L1 15, L2 15, L3 4 + 3, L4 6 cases).
- **Documentation** (CC-BY-SA-4.0):
  - canonical — `shared/canonical-equations/` (HF-L0-1 … 9, HF-L1-1 … 9, HF-L2-1 … 7, HF-L3-1 … 10, HF-L4-1 … 8), each with a **derivation ledger**;
  - engineer — `docs/engineer/en/` 00 Quick start, 01 Level L0, 02 Level L1, 03 The formal layer, 04 Level L2, 05 Level L3, 06 Level L4;
  - shad — `docs/shad/` 00 Prologue, 01 Two sites, 02 The mean-field moment, 03 The Kondo logarithm, 04 Below the Kondo temperature, 05 Heavy bands;
  - memos — `docs/memos/` HF-MEMO-01, 02, 04 (level L2), 05 (level L3), 06 (level L4).
- **CI**: Python, Fortran, Pascal, Lean.

## Known limits of v0.3.0

- **L4 is a mean field.** Exact as the degeneracy N → ∞, used at N = 2; the fluctuations of the boson and the multiplier are not included and not bounded. T = 0, flat band, local hybridisation, U = ∞. Whether fluctuations lower the lattice scale further at low conduction density (Nozières 1998, exhaustion) is outside this level.
- **L3 at T = 0 for dynamics**, with the simple patching scheme (up to 6 % of the total weight lost or double-counted far above T_K). The Fortran and Pascal backends keep the U(1) iteration; the SU(2) oracle is Python only.
- **Wilson's T = 0 constant.** With T_K defined by T χ_imp(T_K) = 0.0701, this code gives T_K χ_imp(0) = 0.107–0.111 at Λ = 3, against Wilson's 0.1033 (4 T_K χ_imp(0) = 0.413, as Bulla, Costi and Pruschke 2008 quote it); the delta depends on Λ and is not explained yet.
- **Anchors**: the equation numbers of Bulla et al. 2008 are checked in its arXiv version, the chapter titles of Hewson 1993 and Coleman 2015 against the publisher's contents, Nozières 1998 against its abstract. Sections and equations inside the two books, and the Anderson-model prefactor of Krishna-murthy et al. 1980, are not yet checked (doctrine C3).
- **The Mathlib proofs** compile where a Lake project with Mathlib v4.36.0 is built (`HF_MATHLIB_PROJECT`); elsewhere their tests check the recorded result by hash.
- **Development record:** some comments cite design and handoff documents of the development history; those documents are not part of this repository.

## Next (v0.4.0)

The spin symmetry in the Fortran and Pascal NRG; then level L5: two impurities, the RKKY interaction against the Kondo effect, and the Doniach diagram.

## Sibling projects

- [lege-artis/kh-sim](https://github.com/lege-artis/kh-sim) — 2D Navier–Stokes and the Kelvin–Helmholtz instability; the same multi-implementation discipline.
- [lege-artis/fourier](https://github.com/lege-artis/fourier) — the DFT/FFT canonical reference.
