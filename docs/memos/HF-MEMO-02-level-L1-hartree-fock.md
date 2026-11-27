# HF-MEMO-02 — Level L1: the Hartree–Fock moment and what it costs

*heavy-fermions reference · memo 2 · 2026-11-20 · License: CC-BY-SA-4.0*

## 1. What L1 is

The Anderson impurity in unrestricted Hartree–Fock (Anderson 1961), in three baths that share one code path:

- **Wide band.** Everything is in closed form.
- **Flat band of finite width.** It has split-off states and a shifted threshold.
- **Discrete bath of one to three orbitals.** The mean field is compared there with the exact diagonalisation of level L0.

Canonical tier: `shared/canonical-equations/hf-l1-anderson-hartree-fock.md` (HF-L1-1 … 9).

## 2. What is in place

- **Oracle** `shared/physics/hf_mf.py`. It computes the occupation F(E) as a 160-point sum on the imaginary axis, all self-consistent solutions by scan and bisection, the split-off states, the spectral density, and the discrete-bath energies.
- **Fortran and Pascal** (`backends/*/src/hf_mf.*`). They do the same with their own arithmetic:
  - Gauss–Legendre nodes by Newton's method (Press et al. 1986, §4.5);
  - bisection to adjacent doubles (§9.1);
  - for the discrete bath and its exact reference, the Jacobi solver of L0.
- **Golden vectors** `shared/golden-vectors/l1-hartree-fock.{json,dat}`: 9 continuum cases and 6 clusters. Both backends pass 15/15, the worst deviation 1 % of the tolerance. Each tolerance carries the condition of its quantity: 1/|g′| for a self-consistent root, 1/gap at the Fermi level for a discrete occupation. E_HF is stationary at a root and gets none.
- **Tests:**
  - 61 oracle tests, against closed forms and against independent routes: real axis against imaginary axis, adaptive quadrature, Hartree–Fock against exact diagonalisation.
  - The two backend golden runs.
  - Nine mutations, each caught.
- **Suite:** 102 tests in `heavy-fermions/tests` with the L0 and the literature-registry tests.

## 3. Findings

1. **Anderson's criterion U = πΔ is a wide-band statement.** With a flat band of half-width D the threshold is U_c = π / ∫₀^∞ dν/(ν + (2Δ/π) arctan(D/ν))², lower than πΔ. To first order, U_c = πΔ(1 − 2Δ/(πD)).

   | D/Δ | U_c/(πΔ) |
   |---|---|
   | 2 | 0.80 |
   | 10 | 0.944 |
   | 100 | 0.9937 |

   The first-order law is accurate from D/Δ ≈ 20.

2. **In a narrow band the moment lives partly outside the continuum.** The band edges always bind one state above and one below the band. At D = 1, Δ = 0.5, U = 2 the majority level (E_↑ = −0.745) puts 52 % of its weight into the state below the band. A level far from the band leaves its mirror state within 2.4·10⁻²⁶ D of the edge. The code therefore reports the distance s from the edge, not the position D + s, which rounds to D.

3. **The mean field buys half of the exchange, and pays with the symmetry.** Two sites, in closed form:
   - The moment appears at U = 4V, with m = (1 − 16V²/U²)^{1/2}.
   - E_UHF = −U/2 − 4V²/U, against the exact singlet at −U/2 − 8V²/U and the triplet at −U/2.
   - Hartree–Fock gets the triplet exactly, since it is one determinant, and half of the exchange J = 8V²/U that L2 will derive as the Kondo coupling. The share is 0.667 at U = 3, 0.530 at U = 8, 0.505 at U = 20, 0.501 at U = 60 (V = 0.5).
   - The ordered moment m > 0 is the artefact: the exact ground state is a singlet with ⟨S^z_d⟩ = 0.
   - The local moment ⟨m_z²⟩ is real. At large U, Hartree–Fock overestimates it: the deficit is 8V²/U² instead of 16V²/U². It keeps half of the charge fluctuation, as it keeps half of the exchange.

   This is the failure that the ladder is built to repair. L2 derives the exchange and its logarithm, L3 restores the singlet as a Kondo resonance.

4. **What the tests can see.** As in L0, a test sees only what its cases distinguish:
   - **Spin swap.** Swapping the two spin species in the self-consistency fails only the two clusters with N_↑ ≠ N_↓. The continuum cases and the equal-filling clusters are blind to it. The golden set therefore keeps unequal fillings.
   - **Node accuracy.** Stopping Newton's iteration for the nodes at 10⁻⁶ looks harmless and is not: the nodes are then wrong by about 10⁻¹², and every continuum case fails.
   - **Quadrature order.** The order 160 was chosen by measurement against adaptive quadrature: 96 points give 1.5·10⁻¹² at D/Δ = 600, 160 give 7·10⁻¹⁶.
   - **An end root decided by rounding.** A full cluster has its only solution at the end x = 1 of the scan. The first version accepted an end root only for an exact zero. One machine's LAPACK gave the full occupation as exactly 1, another as 1 + 1 ulp, and the second found no solution. An end root is now accepted within 64ε, in all three implementations; the golden vectors did not change.

5. **A harness lesson.** A mutation run in Pascal first linked a stale compiled unit and reported the same result for every mutation. The Makefile and the backend test now build with `fpc -B`.

## 4. Limits of L1

- **Temperature zero only.**
- **No continuum energy.** The Hartree–Fock energy of the continuum baths needs the phase shift, which L2 introduces. Energies are compared only in the discrete bath.
- **Magnetic solutions only.** No superconducting or charge-ordered mean fields.
- **Textbook anchors unchecked.** Hewson's chapter and equation anchors are to be checked against the printed book before they are marked verified (doctrine C3).

## 5. Next

*Status 2026-11-23:* L1 validated; v0.1.0 published with the engineer and shad chapters for L0 and L1 and the formal layer (`shared/formal/`, engineer chapter 03).

1. **L2:** the Schrieffer–Wolff transformation, Kondo's third-order resistivity, poor man's scaling and T_K. Its anchor numbers already exist: 8V²/U from L0, and the half of it that L1 misses.
2. **v0.1.x:** the C3 citation audit ported from kh-sim; Hewson's anchors checked against the printed book.
