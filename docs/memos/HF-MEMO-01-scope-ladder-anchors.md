# HF-MEMO-01 — Heavy fermions: scope, model ladder, anchors

*heavy-fermions reference · memo 1 · 2026-10-27 · License: CC-BY-SA-4.0*

## 1. Scope

A canonical reference for the physics of heavy fermions, built the way kh-sim is built: from toy models whose answers are known in closed form, upward to the methods the field actually uses, each level validated before the next one starts. The target is not a production many-body code. It is a ladder a reader can climb with the numbers checked at every rung, and a body of memos, posts and articles written from those numbers.

The physical question the ladder answers: how a lattice of local moments, each coupled to conduction electrons, ends up as a Fermi liquid whose quasiparticles are hundreds of times heavier than the electron (CeCu₂Si₂, Steglich et al., 1979; review Stewart, 1984), and when it does not.

## 2. Platform and pattern

| Layer | Rule |
|---|---|
| Models | Prototype and oracle in Python (NumPy/LAPACK). The validated solution is written in **Fortran and Pascal**, hand-rolled and readable, and must reproduce the oracle's golden vectors within a stated rounding bound (doctrine C2). Python is never the deliverable solver; Rust/Scala are not used for solvers |
| Tests | Closed forms first (C1, textbook anchors), golden vectors second (C2), citation headers on every textbook routine (C3), complexity audit where a claim is made (C4); every tolerance rule is mutation-tested once, when it is set |
| Documents | Three tiers as in kh-sim: canonical (equations with identifiers HF-Ln-k, each naming its code and test), engineer (running and reading), shad (the story, with runnable scripts whose printouts the suite checks) |
| Location | `heavy-fermions/` in the monorepo, laid out like `kh-sim/`; private until level L1 is complete, then published as `lege-artis/heavy-fermions` through the same staging-dir publish |
| Outputs | Memos in English with the code (this series); posts in Czech through 3-fold-path after L1 and L4; articles at L4 and L6 |

## 3. The ladder

| Level | Model and method | Anchors | Validates | Output |
|---|---|---|---|---|
| **L0** | Two-site Hubbard and Anderson clusters, exact diagonalisation in (N, S_z) sectors, Lehmann poles | Hubbard 1963; Anderson 1961; Schrieffer–Wolff 1966 (limit only); Hewson 1993; Coleman 2015 | Fock space and fermion signs, sector bookkeeping, eigensolver, Green's function and sum rule | this memo; golden vectors; Fortran + Pascal green |
| **L1** | Anderson impurity in a flat-band continuum, unrestricted Hartree–Fock: hybridisation width Δ = πρV², the local-moment criterion U/πΔ > 1 at the symmetric point | Anderson 1961; Hewson 1993 | Self-consistency, continuum Green's functions, the first broken symmetry — and its failure (the moment is an artefact of the mean field at low energy) | memo 2; first public release; post 1 |
| **L2** | Schrieffer–Wolff transformation; Kondo's third-order resistivity; poor man's scaling and T_K | Schrieffer–Wolff 1966; Kondo 1964; Anderson 1970; Hewson 1993 | Perturbative structure, the logarithm, the scaling equation integrated numerically; J = 8V²/U already in L0 | memo 3 |
| **L3** | Impurity numerics: Lanczos ED on a logarithmically discretised bath (Wilson chain), an NRG-lite | Wilson 1975; Hewson 1993 | Kondo resonance at the Fermi level, T_K scaling, Friedel sum rule | memo 4 |
| **L4** | Periodic Anderson model, slave-boson (large-N) mean field: renormalised f level, hybridisation gap, heavy bands, m*/m | Read–Newns 1983; Coleman 1984; Coleman 2015 | Lattice coherence, effective mass from the band curvature | memo 5; article 1; post 2 |
| **L5** | Two impurities: RKKY against Kondo; the Doniach diagram | Doniach 1977; Jones and Varma 1987; Hewson 1993 | The competition that decides magnetic order versus heavy Fermi liquid | memo 6 |
| **L6** | Dynamical mean-field theory with the ED impurity solver of L0/L3, for the Hubbard model and the PAM | Caffarel–Krauth 1994; Georges et al. 1996 | Self-consistent bath, Mott transition, heavy quasiparticle weight Z | memo 7; article 2 (capstone) |

The ladder is deliberately cyclic at the end: L6's impurity solver is L0's exact diagonalisation with a bath fitted at every iteration, so the machinery validated on two sites is the machinery of the capstone.

## 4. Level L0 — what is in place

- **Oracle** `shared/physics/hf_ed.py`: Fock-space Hamiltonian for any cluster of up to six sites (h, ε, U), sector diagonalisation, ground-state observables (⟨n↑n↓⟩, ⟨S^z S^z⟩), Lehmann poles of the site-0 Green's function.
- **Canonical tier** `shared/canonical-equations/hf-l0-two-site-models.md`, HF-L0-1 … 9, all closed forms derived in the basis of covalent and ionic states.
- **Golden vectors** `shared/golden-vectors/l0-clusters.{json,dat}`: 12 clusters (Hubbard dimer U = 0…20, symmetric Anderson U = 0…40, an asymmetric Anderson case, an open 3-site chain, a 4-site ring).
- **Fortran and Pascal** (`backends/*/src/hf_ed.*`): the same Hamiltonian, cyclic Jacobi rotations written out (Press et al. 1986 §11.1; Rutishauser 1971), the same pole bookkeeping. Both: 12/12, worst deviation 2 % of the tolerance.
- **Tests** `tests/`: 30 closed-form and consistency tests of the oracle, plus the two backend golden runs (skipped where the compiler is absent).

Findings worth carrying up the ladder:

1. **Two scales of exchange appear already on two sites.** Hubbard dimer: E_T − E_0 → 4t²/U (kinetic exchange). Anderson pair: E_T − E_0 → 8V²/U, exactly the Schrieffer–Wolff J of the symmetric model. L2 derives what L0 already computes.
2. **The two-site spectral function is a caricature of the Kondo problem.** At U = 40, V = 0.5 the impurity weight sits 99.4 % in satellites at ±U/2 and 0.6 % in a pair of poles near ±0.04, the exchange scale. One bath site cannot pin a resonance at the Fermi level; that is the motivation for L3 and L6, stated in numbers.
3. **The fermion sign needs a loop to be seen.** Leaving out the ordering sign fails only the 4-site ring; on the dimers and the open chain the signs can be absorbed into the basis. Golden sets for later levels must contain at least one cluster with a closed loop. This is kh-sim's chapter-4 lesson in a new form: a test sees only what its cases can distinguish.
4. **Eigenvector quantities need a condition-aware tolerance.** At U = 40 the oracle's own two satellite weights, equal by symmetry, differ by 2·10⁻¹³: eigenvector accuracy scales as ε‖H‖/gap (Parlett 1998). The golden rule is therefore 64 ε √n ‖H‖ for energies and 64 ε √n ‖H‖/gap for eigenvector quantities; four mutations (no ordering sign, U on n instead of n↑n↓, a wrong Jacobi update, a wrong removal-pole sign) each fail it.

## 5. Next

*Status 2026-11-23:* items 1 and 2 done; v0.1.0 is the first public release (see `HF-MEMO-02-level-L1-hartree-fock.md`). Item 3 stays open for v0.1.x.

*Status 2026-11-29:* levels L2 and L3 validated and released as v0.2.0 (memos HF-MEMO-04 and HF-MEMO-05; the memo numbers of the table above were planned before the levels were built). L3 delivers what the table names: the Kondo resonance at the Fermi level, the scaling of T_K, Friedel's sum rule.

*Status 2026-11-30:* level L4 validated in code (memo HF-MEMO-06): the slave-boson mean field of the periodic Anderson model in the oracle and in both backends, with golden vectors. Chapters shad 05 and engineer 06; released as v0.3.0.

*Status 2026-12-06:* level L5 validated in code (memo HF-MEMO-07): two Kondo spins on a chain by exact diagonalisation, the RKKY coupling at second order and Doniach's crossing, in the oracle and in both backends, with golden vectors. Chapters shad 06 and engineer 07; released as v0.4.0.

1. L0 validated on a reference workstation: oracle tests, Fortran and Pascal golden runs on its compilers.
2. L1: Hartree–Fock Anderson impurity with a flat band; closed forms for the symmetric-point moment and the critical U; Fortran and Pascal self-consistency loops; engineer and shad chapters 1. Publication of `lege-artis/heavy-fermions` v0.1.0 at its close.
3. Open for L0, not blocking: a C4 audit of the Jacobi solver (O(n³) per sweep), the C3 allowlist and its audit script, ported from kh-sim.

## References

As in `shared/reference-bibliography/refs.bib`; section and page anchors are checked against the printed books before a citation is marked verified.
