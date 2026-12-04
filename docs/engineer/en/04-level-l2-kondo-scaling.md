# 04 — Level L2: Schrieffer–Wolff, poor man's scaling, the Kondo temperature

*heavy-fermions engineer tier · chapter 04 · License: CC-BY-SA-4.0*

Canonical tier: [`hf-l2-kondo-scaling.md`](../../../shared/canonical-equations/hf-l2-kondo-scaling.md) (HF-L2-1 … 7, and the derivation ledger).

## What it computes

One convention throughout: the Kondo coupling J in H_K = J **S**·**s**₀, so that J equals the singlet–triplet splitting that level L0 measures. Texts that write J′ **S**·**σ** use J′ = J/2. The dimensionless coupling is g = ρ₀J, the scaling variable l = ln(D₀/D).

- **Schrieffer–Wolff:** J = 2V²(1/(−ε_d) + 1/(ε_d + U)) in the local-moment regime −U < ε_d < 0, and the exact two-site splitting it approximates (L0 solver).
- **The flow** of g at one loop (dg/dl = g²) and two loops (g² − g³/2).
- **The inverse map**, the scaling length l(g₀ → g₁) = ∫dg/β(g).
- **The Kondo temperature** at one loop, D exp(−1/g), and two loops, D exp(−1/g)√(g/(2 − g)).
- **From the Anderson parameters** at the symmetric point with a flat band: g = 8Δ/(πU).

## How

**Flow: three routes, used against each other.**

- *RK4* in l with 2000 equal steps (Press et al. 1986, §15.1): the algorithm of the Fortran and Pascal code.
- *Closed forms*: g₀/(1 − g₀l) at one loop; at two loops, bisection on the invariant 1/g − ½ ln(g/(2 − g)) + l.
- *Quadrature* of the inverse map with the 160-point Gauss–Legendre rule of L1, in the variable ln g. In g the integrand has a double pole at g = 0 just outside the interval, and 160 points gave only 3·10⁻¹³ over g₁/g₀ = 100; in ln g it is smooth and the error is at rounding.

**Two-site splitting.** The lowest level of the sector 2S_z = 2 minus the lowest of 2S_z = 0, two electrons, by the Jacobi solver of L0.

## Golden vectors and tolerance

`shared/golden-vectors/l2-kondo.{json,dat}` hold 6 Schrieffer–Wolff cases, 6 flows (one and two loops, 3 to 4 values of l each) and 3 Anderson cases.

| Quantity | Tolerance |
|---|---|
| J, g | 64 ε × the value |
| two-site splitting | 2 × 64 ε √ndim max(1, U, \|ε_d\|): two L0 energies |
| g(l) by RK4 | 64 ε √2000 max(g, g₀) β_max/β(g₀): a rounding error made at l′ reaches l multiplied by β(g(l))/β(g(l′)) |
| scaling length | 64 ε √160 \|L\| |
| T_K | 64 ε T_K max(1, 1/g): the exponent −1/g carries ε/g |

Both languages pass 15/15, the worst deviation 2 % of the tolerance. Seven deliberate bugs each fail; two equivalent changes pass, as they must.

## What is proved

The derivation ledger of the canonical tier lists the 19 steps from the Anderson model to T_K. Each step is marked as one of four kinds:

- a **premise** (the perturbative physics, with its source);
- a theorem in **core Lean** (`shared/formal/HfKondo.lean`, 9 theorems: the Schrieffer–Wolff value and sign, its exact excess over the two-site splitting, the group property and invariant of the one-loop flow, Kondo's series with its remainder, the two-loop partial fractions, Haldane's exponent);
- a theorem with **Mathlib** (`shared/formal/analytic/HfKondoAnalytic.lean`, 9 theorems: the one-loop flow is the only positive solution; T_K is the same at every stage at one and two loops; the scaling lengths by the fundamental theorem of calculus);
- a **numerical test**, with its bound.

A test checks that every theorem and test the ledger names exists.

The Mathlib file needs a Lake project with Mathlib v4.36.0 built (`HF_MATHLIB_PROJECT`). Where there is none, its compile tests skip and its record is checked by hash only. The record was written where it was compiled, and carries the Lean and Mathlib versions.

## Run

```sh
python -m pytest tests/test_l2_oracle.py tests/test_l2_backends.py   # 28 + 2
cd backends/fortran && make test-l2                                  # RESULT: PASS 15/15
python tools/formal_build.py --check                                 # records of both formal layers
python examples/shad/c3-kondo-logarithm/main.py                      # the numbers of shad chapter 03
```

## Where to look in the code

| Step | Oracle (`hf_kondo.py`) | Fortran (`hf_kondo.f90`) | Pascal (`hf_kondo.pas`) |
|---|---|---|---|
| Schrieffer–Wolff | `sw_exchange` | `sw_exchange` | `SwExchange` |
| two-site splitting | `two_site_splitting` | `two_site_splitting` | `TwoSiteSplitting` |
| β, flow | `beta`, `flow_rk4`, `flow_exact` | `beta`, `flow_rk4` | `Beta`, `FlowRK4` |
| scaling length | `scaling_length` | `scaling_length` | `ScalingLength` |
| T_K, Anderson coupling | `kondo_temperature`, `anderson_coupling` | same names | `KondoTemperature`, `AndersonCoupling` |
