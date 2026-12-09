# 05 — Level L3: the numerical renormalisation group

*heavy-fermions engineer tier · chapter 05 · License: CC-BY-SA-4.0*

Canonical tier: [`hf-l3-nrg.md`](../../../shared/canonical-equations/hf-l3-nrg.md) (HF-L3-1 … 10, and the derivation ledger). Memo: [`HF-MEMO-05`](../../memos/HF-MEMO-05-level-L3-nrg.md).

## What it computes

The single-impurity Anderson model (ε_d, U, a flat band of half-width 1, hybridisation width Γ) by Wilson's numerical renormalisation group:

- **the Wilson chain**: hoppings t_n of the logarithmically discretised flat band, the impurity coupling V₀ = √(2Γ/π), the correction A_Λ (run the chain with Γ A_Λ to describe the continuum at Γ);
- **the iteration**: H_N block by block in charge Q and 2S_z, truncated after each step to the states with E − E₀ ≤ E_max (whole multiplets);
- **thermodynamics**: T χ_imp(T_N) from every eigenstate of H_N, the free chain subtracted, even–odd averaged; Wilson's T_K (T χ_imp = 0.0701);
- **dynamics at T = 0**: d†_↑ and n_d carried through the iteration, the poles of the ground multiplet at every step, patched (steps of one parity, windows a factor Λ wide) and broadened with a logarithmic Gaussian; A(0) and Friedel's sum rule.

## How

**Fermion sign.** A state of step N+1 is |r, s⟩ = S†_s |r⟩, the new site's operators to the left. The hopping between the last two sites then carries (−1)^{n(s′)}, an old-site operator such as d† carries (−1)^{n(s)}, and the new site's operators carry no sign.

**Eigensolver.** The oracle uses LAPACK (`numpy.linalg.eigh`) block by block. Fortran and Pascal use their own Householder tridiagonalisation and implicit QL (Wilkinson and Reinsch 1971, II/2 and II/4), with no library. The Pascal kernels are compiled without range checks (5× faster); every other line keeps them.

**Truncation and rounding.** The cut lies in a gap of at least 10⁻⁸, and each block counts its states below the cut plus half that gap. Without the margin, the i386 Pascal build on the reference station, whose x87 unit evaluates E − E₀ in extended precision, lost a block of four states at step 1.

**Thermodynamics from all states.** The states discarded at step N are still eigenstates of H_N; using them for T χ at T_N removes most of the truncation error (the free chain against its exact sum: 2·10⁻³ at E_max = 7, against 3·10⁻² with the kept states alone).

**A second oracle with the spin symmetry.** `hf_nrg_su2.py` runs the same iteration on multiplets (charge Q, total spin S) with reduced matrix elements. It equals `hf_nrg.py` state for state wherever both keep the same states (`tests/test_l3_su2.py`), runs 3–4 times faster, and reaches E_max = 15 and Λ = 2. The backends carry it too: `hf_nrg_su2.f90` and `hf_nrg_su2.pas` (golden vectors `l3-su2`). In Pascal every real constant that meets an integer is typed `Double(...)`: FPC evaluates an integer divided by an untyped constant such as 2.0 in single precision on x86-64.

**Spectral function.** `broaden` conserves each pole's weight; a constant density comes out multiplied by e^{−b²/4}. `a_smoothed` averages over one log-period of the poles and removes that factor: it is the estimator of A(0) and of the line shape.

## Golden vectors and tolerance

`shared/golden-vectors/l3-nrg.{json,dat}`: 4 cases, every step: state counts (exact), the lowest 8 energies, T χ_imp, T_K. `l3-spectral.{json,dat}`: 3 cases, every step: the ground multiplet (exact), n_d, weight and first moment of the poles in the step's window; the total weight; A at 4 frequencies. `l3-su2.{json,dat}`: 4 cases of the SU(2) iteration (Λ = 2 among them), every step: multiplets, states and multiplets kept (exact), the lowest 8 multiplet energies, T χ_imp, T_K.

The tolerances are measured, not derived: `tools/make_golden.py` reruns the oracle with `hf_nrg.ROUNDING_NOISE` set. Every block is then perturbed by ε max|H| before diagonalisation and its eigenvectors by √n ε after; the tolerance is 64 times the largest change over three seeds. The generator refuses cases where rounding could decide a discrete choice: an energy within 10⁻⁶ of E_max or of a window edge, a gap within 10⁻¹¹ of the multiplet threshold.

| Backend | l3-nrg | l3-spectral | l3-su2 |
|---|---|---|---|
| Fortran (gfortran -O2) | 4/4, worst 8 % of the tolerance | 3/3, worst 3 % | 4/4, worst 3 % |
| Pascal x86-64 (fpc -O-) | 4/4, worst 7 % | 3/3, worst 23 % | 4/4, worst 6 % |
| Pascal i386, x87 (the reference station) | 4/4, worst 7 % | 3/3, worst 2 % | 4/4, worst 3 % |

## Run

```sh
python -m pytest tests/test_l3_oracle.py tests/test_l3_backends.py   # 42 + 6; about two minutes
python -m pytest tests/test_l3_su2.py                                # 18: the SU(2) oracle against the U(1) one
cd backends/fortran && make test-l3                                  # RESULT: PASS 4/4, 3/3, 4/4
python examples/shad/c4-below-the-kondo-temperature/main.py         # the numbers of shad chapter 04
```

A thermodynamic run and a spectral function from the oracle:

```python
import numpy as np, hf_nrg as nrg
lam, u, gamma = 3.0, 0.3, 0.03                       # continuum Gamma; the chain gets Gamma A_Lambda
g = gamma * nrg.a_lambda(lam)
ts, tc = nrg.impurity_susceptibility(-u / 2, u, g, lam=lam, nmax=40, emax=9.0)
tk = nrg.kondo_temperature_wilson(ts, tc)            # ~6.1e-4
steps, om, wt = nrg.spectral_function(-u / 2, u, g, lam=lam, nmax=42, emax=8.0)
print(tk, np.pi * gamma * nrg.a_smoothed(om, wt, 1e-6, lam))   # Friedel: 1.000
```

## Where to look in the code

| Step | Oracle (`hf_nrg.py`) | Fortran (`hf_nrg.f90`) | Pascal (`hf_nrg.pas`) |
|---|---|---|---|
| chain | `wilson_hopping`, `impurity_coupling`, `a_lambda` | same names | `WilsonHopping`, `ImpurityCoupling`, `ALambda` |
| one step | `_add_site` | `add_site` (`sym_eigen`: `tred2`, `tql2`) | `AddSite` (`SymEigen`: `Tred2`, `Tql2`) |
| iteration, truncation | `run`, `_cut` | `nrg_run` | `NrgRun`, `NrgCore` |
| thermodynamics | `t_chi`, `impurity_susceptibility`, `averaged`, `kondo_temperature_wilson` | `impurity_susceptibility`, `averaged`, `kondo_temperature_wilson` | `ImpuritySusceptibility`, `KondoTemperatureWilson` |
| dynamics | `_transform_impurity`, `_poles`, `spectral_poles`, `broaden`, `a_smoothed` | `transform_impurity`, `impurity_poles`, `broaden`, `a_smoothed` | `TransformImpurity`, `ImpurityPoles`, `NrgSpectral`, `Broaden`, `ASmoothed` |
| SU(2) iteration | `hf_nrg_su2.py`: `cg_half`, `_expand`, `_k_hop`, `_k_newsite`, `_add_site`, `run`, `impurity_susceptibility` | `hf_nrg_su2.f90`: `cg_half`, `expand`, `k_hop`, `k_newsite`, `add_site_su2`, `nrg_run_su2`, `impurity_susceptibility_su2` | `hf_nrg_su2.pas`: `CgHalf`, `Expand`, `KHop`, `KNewSite`, `AddSiteSU2`, `NrgRunSU2`, `ImpuritySusceptibilitySU2` |
