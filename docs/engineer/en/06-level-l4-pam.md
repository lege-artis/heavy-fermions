# 06 — Level L4: the periodic Anderson model in the slave-boson mean field

*heavy-fermions engineer tier · chapter 06 · License: CC-BY-SA-4.0*

Canonical tier: [`hf-l4-pam.md`](../../../shared/canonical-equations/hf-l4-pam.md) (HF-L4-1 … 8, and the derivation ledger). Memo: [`HF-MEMO-06`](../../memos/HF-MEMO-06-level-L4-pam.md).

## What it computes

The periodic Anderson model at U = ∞ with two spin states, a flat band of half-width 1 and a local hybridisation V, at fixed electron density n per site (0 < n < 2), T = 0, in the slave-boson mean field:

- **the saddle point**: the boson amplitude r (Ṽ = rV) and the multiplier λ (ε̃_f = ε_f + λ), from n_f + r² = 1 and the λ equation;
- **what the heavy Fermi liquid shows**: the Fermi level μ (Luttinger: μ = E_−(D(n − 1))), the coherence scale T* = ε̃_f − μ, the mass m*/m = 1 + Ṽ²/T*², the direct gap 2Ṽ and the indirect gap;
- **a reference** (oracle only): one f level in the same band and the same mean field, its Kondo scale Δ̃ = πρṼ², and the ratio T*/Δ̃.

## How

**Closed forms.** The dispersion of each band is inverted exactly, ε(E) = E − Ṽ²/(E − ε̃_f), so every integral over the occupied states is elementary in E: n_f = 2ρṼ²(1/T* − 1/(ε̃_f − E_lo)), ⟨c†f + f†c⟩ = 4ρṼ ln(T*/(ε̃_f − E_lo)). The tests check them against Gauss–Legendre quadrature in ε with the 2 × 2 eigenvectors at each node.

**Nested bisection.** For given r, ε̃_f solves the λ equation (the bracket is widened around ε* until the signs differ); r then solves n_f + r² = 1 on [10⁻⁸, 1]. Each bisection runs NBIS = 200 halvings or stops when the midpoint is an end point. Fortran and Pascal run the same bisections in the same order, which is why Fortran reproduces the oracle bit for bit.

**No cancellation.** T* is computed as the distance of the level above the lower band, `above(ef, vt, eps*)`, written as 2Ṽ²/(√(a² + 4Ṽ²) − a) when a = ε̃_f − ε* < 0; never as ε̃_f − μ. The indirect gap is the sum of two such distances, never the difference of two band edges. In the Kondo limit both differences lose |μ|/T* ≈ 10⁴ ulps, and the i386 build (x87 extended precision) failed a golden comparison on one of them before the change.

**The impurity.** Its occupations are integrals on the imaginary axis z = μ + iν (Gauss–Legendre in ln ν, 60 panels of 32 nodes, from 10⁻¹⁷ to 10⁸, the 1/ν² tails added). An independent route on the real axis, the band part by adaptive quadrature plus the bound state below the band, agrees to 10⁻¹³. The λ equation of the impurity has up to three roots; the Kondo root lies above μ and is bracketed from μ upward.

## Golden vectors and tolerance

`shared/golden-vectors/l4-pam.{json,dat}`: 6 cases (mixed valence, intermediate, Kondo, deep Kondo, Kondo at lower density, nearly empty level), 9 numbers each: r, ε̃_f, μ, λ, n_f, T*, m*/m, the direct and the indirect gap.

The relative tolerance of each number is measured by `tools/make_golden.py` (`write_l4`): the oracle is rerun with ε_f, V and n perturbed by up to 4 ε (three seeds), and the tolerance is 64 times the largest relative change, floored at 64 ε. This measures the conditioning of the saddle point; it does not see the rounding of a final subtraction, which is why every reported number is computed without one.

| Backend | l4-pam |
|---|---|
| Fortran (gfortran -O2) | 6/6, bit for bit |
| Pascal x86-64 (fpc -O-) | 6/6, worst 1.6 % of the tolerance |
| Pascal i386, x87 (the reference station) | 6/6, worst 1.0 % |

## Run

```sh
python -m pytest tests/test_l4_oracle.py tests/test_l4_backends.py   # 50 + 2; about 15 s
cd backends/fortran && make test-l4                                  # RESULT: PASS 6/6
python examples/shad/c5-heavy-bands/main.py                          # the numbers of shad chapter 05
```

A saddle point from the oracle:

```python
import hf_pam as pm
s = pm.solve(-0.8, 0.3, 1.8)                  # eps_f, V, n; D = 1
print(s.n_f, s.ts, pm.mass_ratio(s))          # 0.9898, 9.24e-4, 1073
print(pm.gaps(s))                             # direct 2 V~ = 0.0605, indirect 1.90e-3
r, ef, nf, dt = pm.impurity_solve(-0.8, 0.3, -0.2)   # one impurity at the host's Fermi level mu_0 = n - 2
```

## Where to look in the code

| Step | Oracle (`hf_pam.py`) | Fortran (`hf_pam.f90`) | Pascal (`hf_pam.pas`) |
|---|---|---|---|
| bands, distance above the band | `bands`, `above` | `pam_above` | `PamAbove` |
| Fermi level, T* | `tstar`, `mu_of_n` | `pam_tstar` | `PamTstar` |
| occupations | `occupations_t` | `pam_occupations` | `PamOccupations` |
| saddle point | `_ef_of_r`, `solve` | `ef_of_r`, `h_r`, `pam_solve` | `EfOfR`, `HR`, `PamSolve` |
| mass, gaps | `mass_ratio`, `gaps` | `pam_mass_ratio`, `pam_gaps` | `PamMassRatio`, `PamGaps` |
| independent routes | `quadrature`, `energy` | — | — |
| the impurity | `impurity_occupations`, `impurity_occupations_real_axis`, `impurity_solve` | — | — |
