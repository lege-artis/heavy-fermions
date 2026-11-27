# 01 — Level L0: exact diagonalisation of small clusters

*heavy-fermions engineer tier · chapter 01 · License: CC-BY-SA-4.0*

Canonical tier: [`hf-l0-two-site-models.md`](../../../shared/canonical-equations/hf-l0-two-site-models.md) (HF-L0-1 … 9).

## What it computes

For a cluster of up to six sites with hopping h (real symmetric, zero diagonal), on-site energies ε and repulsions U:

- the spectrum of one sector (N electrons, 2S_z), exactly;
- in its ground state: the double occupancies ⟨n_i↑ n_i↓⟩ and the spin correlations ⟨S^z_i S^z_j⟩;
- the impurity Green's function of mode 0 as Lehmann poles (position, weight).

## How

**Fock space.** The mode index is m = 2i + s. A state is the bit mask of its occupied modes. c_m and c†_m carry the Jordan–Wigner sign (−1)^(occupied modes below m). A sector lists its states in increasing bit-mask order, and the Hamiltonian is built element by element in that order.

**Eigensolver.** The oracle uses LAPACK (`numpy.linalg.eigh`). Fortran and Pascal use cyclic Jacobi rotations written out in full (Press et al. 1986 §11.1, Rutishauser 1971), so the two routes share no code.

**Green's function.** Addition poles lie at E_n(N+1) − E_0 with weight |⟨n|c†_0|0⟩|². Removal poles lie at E_0 − E_m(N−1) with weight |⟨m|c_0|0⟩|². Poles closer than 10⁻⁸ are merged; weights below 10⁻¹⁰ are dropped (they vanish by symmetry).

## Golden vectors and tolerance

`shared/golden-vectors/l0-clusters.{json,dat}` hold 12 clusters:

- the Hubbard dimer at five values of U;
- the symmetric Anderson pair at four values of U;
- an asymmetric Anderson pair;
- an open three-site chain;
- a four-site ring.

The compiled tests compare energies within 64 ε √n ‖H‖. Quantities built from eigenvectors are compared within 64 ε √n ‖H‖/gap, because an eigenvector is only as accurate as ε‖H‖ divided by the gap (Parlett 1998). The worst deviation is 2 % of the tolerance in both languages.

**Mutation check.** Four deliberate bugs each fail this rule:

- no ordering sign;
- U applied to n instead of n↑n↓;
- a wrong Jacobi update;
- a wrong pole sign.

The ordering sign is seen by one cluster only, the ring ([shad 01](../../shad/01-two-sites.md)).

## Where to look in the code

| Step | Oracle | Fortran | Pascal |
|---|---|---|---|
| sector states | `sector_states` | `sector_states` | `SectorStates` |
| Hamiltonian | `hamiltonian` | `hamiltonian` | `Hamiltonian` |
| eigensolver | `numpy.linalg.eigh` | `jacobi_eigen` | `JacobiEigen` |
| ground state, observables | `ground_state` | `ground_state` | `GroundState` |
| Lehmann poles | `green_poles` | `green_poles` | `GreenPoles` |
