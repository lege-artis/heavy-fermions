# 02 — Level L1: the Anderson impurity in unrestricted Hartree–Fock

*heavy-fermions engineer tier · chapter 02 · License: CC-BY-SA-4.0*

Canonical tier: [`hf-l1-anderson-hartree-fock.md`](../../../shared/canonical-equations/hf-l1-anderson-hartree-fock.md) (HF-L1-1 … 9).

## What it computes

Each spin sees the level E_s = ε_d + U n_{−s}, and its occupation is a function of that level alone, n_s = F(E_s). The code finds every solution of n_↑ = F(ε_d + U n_↓), n_↓ = F(ε_d + U n_↑) for three baths:

- **wide band**: hybridisation width Δ = πρ₀V², everything in closed form;
- **flat band** of half-width D: also the two split-off states, one below and one above the band, and the spectral density inside it;
- **discrete bath**: a few orbitals, with the Hartree–Fock energy, compared with exact diagonalisation (level L0).

## How

**Occupation.** F(E) = 1/2 − (E/π) ∫₀^∞ dν/((ν + g(ν))² + E²), on the imaginary axis.

- g = Δ for the wide band, (2Δ/π) arctan(D/ν) for the flat band.
- The substitution ν = c t/(1 − t), c = (Δ² + E²)^{1/2}, maps the integral onto (0, 1).
- A 160-point Gauss–Legendre rule sums it. The nodes come from numpy in the oracle and from Newton's method in Fortran and Pascal (Press et al. 1986 §4.5).
- The order was set by measurement against adaptive quadrature: below 10⁻¹⁵ up to D/Δ = 600.

**Self-consistency.** One equation in x = n_↓: g(x) = F(ε_d + U F(ε_d + U x)) − x on [0, 1].

- Scanned at x_j = j/1001, so that x = 1/2 is never a node, and each sign change bisected to adjacent doubles.
- An end of the interval is a root when |g| ≤ 64ε there. A full cluster (every orbital doubly occupied) has its only solution at x = 1, and its occupation, a sum of squared eigenvector components, is 1 only to a few ulp: exactly 1 with one LAPACK build, 1 + 1 ulp with another.
- The roots come out in ascending order: the up-polarised solution, the non-magnetic one, its mirror.
- |g′(x)| = |U² F′ F′ − 1| at a root is its condition. The tolerances carry it.

**Split-off states.** For the flat band, the state above the band at ω = D + s solves D + s − E − (Δ/π) ln((2D + s)/s) = 0. It is found by bisection in ln s, and its weight is Z = 1/(1 − Λ′).

- s is reported, not ω: for a level far from the band, D + s rounds to D in double precision.
- The state below the band is the mirror image of the upper state of the level −E.

**Discrete bath.**

- F is the impurity weight in the N_s lowest eigenvectors of the one-body matrix, diagonalised by the Jacobi solver of L0.
- The energy is E_HF = Σ occupied levels − U n_↑ n_↓.
- E_HF ≥ E_exact of the sector: a Hartree–Fock solution is a Slater determinant of that sector, so the exact ground state lies at or below it.

## Golden vectors and tolerance

`shared/golden-vectors/l1-hartree-fock.{json,dat}` hold:

- **continuum**: 9 cases, wide and flat band, symmetric and asymmetric, with one or three solutions;
- **discrete**: 6 clusters of two to four sites, some with unequal spin fillings.

The tolerances are scaled by the condition of each quantity:

| Quantity | Tolerance |
|---|---|
| F(E) | 64 ε √NQ |
| occupations | × max(1, U/Δ)/min(1, \|g′\|) |
| discrete occupations | × ‖H‖/(gap at the Fermi level) |
| E_HF | no condition factor: it is stationary at a solution |

Both languages pass 15/15, the worst deviation 1 % of the tolerance. Nine deliberate bugs each fail; swapping the spin species is seen only by the clusters with N_↑ ≠ N_↓.

## Where to look in the code

| Step | Oracle | Fortran | Pascal |
|---|---|---|---|
| Gauss–Legendre nodes | numpy `leggauss` | `gauss_legendre` | `GaussLegendre` |
| F(E), F′(E), U_c | `occupation`, `occupation_slope`, `critical_u` | same names | `Occupation`, `OccupationSlope`, `CriticalU` |
| all solutions | `continuum_roots`, `discrete_solutions` | `scf_roots` | `ScfRoots` |
| split-off states | `bound_states` | `bound_states` | `BoundStates` |
| spectral density | `spectral_density` | `spectral_density` | `SpectralDensity` |
| discrete bath | `DiscreteBath` | `discrete_levels`, `hf_energy` | `DiscreteLevels`, `HFEnergy` |
