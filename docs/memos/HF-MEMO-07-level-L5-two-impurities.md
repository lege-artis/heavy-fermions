# HF-MEMO-07 — Level L5: two impurities, the RKKY interaction against the Kondo effect

*heavy-fermions reference · memo 7 · 2026-12-06, backends and chapters the same day · License: CC-BY-SA-4.0*

## 1. What L5 is

Levels L2 and L3 screened one moment; level L4 placed one on every site and assumed that all of them are screened. Level L5 asks whether they are. The conduction electrons screen each moment (the Kondo effect) and at the same time couple every pair of moments through the spin polarisation they carry (the RKKY interaction). Screened moments make the heavy Fermi liquid of L4; coupled moments order. L5 studies the competition with two moments, exactly, on an open tight-binding chain, and compares the two energy scales in the thermodynamic limit as Doniach (1977) did. Canonical tier: `shared/canonical-equations/hf-l5-two-impurities.md` (HF-L5-1 … 5, and the derivation ledger).

## 2. What is in place

- **Oracle** `shared/physics/hf_two_imp.py`: two Kondo spins on an open chain by exact diagonalisation in the sectors 2S_z = 0, 2, 4; multiplets from the reappearance of levels across sectors; ⟨S₁ · S₂⟩; the RKKY coupling of the same chain at second order from its orbitals; T_K and T_RKKY; Doniach's crossing by Lambert's W (SciPy) and, independently, by bisection.
- **Fortran and Pascal** (`backends/*/src/hf_two_imp.*`): the same, with the Jacobi rotations of L0 for every eigenvalue problem and Halley's iteration for both real branches of W; no library.
- **Golden vectors** `shared/golden-vectors/l5-two-impurities.{json,dat}`: six chains of four sites (distance 1, 2, 3; J_K from 0.3 t to 3 t), six numbers each (E₀, S, ⟨S₁ · S₂⟩, the singlet and the triplet level, J_RKKY), and Doniach's crossing for c = 10⁻⁴, 10⁻², 0.1, 0.5 on both branches. Fortran 10/10 at 1.7 % of the tolerance, Pascal x86-64 at 1.7 %, Pascal i386 (x87) at 1.4 %.
- **Tests:** 30 oracle tests, 2 backend golden runs; the derivation ledger (11 steps) in the test of all ledgers.
- **Chapters:** engineer 07, shad 06 with three figures and the script `examples/shad/c6-kondo-against-rkky/main.py`.

## 3. Findings

1. **The sign rule.** At J_K = 0.05 t the ground state of the pair is a singlet with ⟨S₁ · S₂⟩ = −¾ (within 2·10⁻³) for odd distance and a triplet with +¼ for even distance, on chains of four and six sites, six geometries. At half filling on a bipartite chain every term of the RKKY sum carries the sign (−1)^{r₂ − r₁}.

2. **The splitting is the RKKY coupling.** (E_T − E_S)/J_RKKY − 1 is linear in J_K: halving J_K from 0.04 t to 0.02 t halves the deviation (ratio 2 ± 0.1), and Richardson's extrapolation to J_K = 0 gives 1 within 2·10⁻³ for all six geometries. On six sites at J_K = 0.02 t the ratio is 1.007 to 1.027 (shad 06). Far from weak coupling the second order is no measure: at J_K = t, distance 3 on four sites, the splitting is 0.184 t and J_RKKY 0.067 t.

3. **Screening is a crossover of size t on the chain.** |⟨S₁ · S₂⟩| falls monotonically with J_K for every geometry, below 10⁻² at J_K = 10 t. On six sites the fall happens between J_K ≈ t and 4 t for distance 1, 2 and 3 alike: on a finite chain the scale at which a local singlet wins is the level spacing, of order t, not an exponential Kondo scale. At J_K = 100 t (four sites, distance 3) E₀/J_K = −3/2 within 4/J_K: two local singlets.

4. **An accidental degeneracy at strong coupling.** On six sites with the moments at 1 and 4, J_K = 100 t binds sites 1 and 4 and leaves sites 0 and 5 isolated, each with one free electron: the ground level of 2S_z = 0 is degenerate, and ⟨S₁ · S₂⟩ is not defined by the level alone. The oracle refuses such a case (the ground level must appear once in 2S_z = 0), and the shad script uses the moments at 0 and 5 for its strong-coupling line, where the remaining four sites form one chain.

5. **Doniach's crossing in closed form.** e^{−1/g} = c g² becomes −u e^{−u} = −√c/2 with u = 1/(2g), so g_c = −1/(2 W(−√c/2)). W₋₁ gives Doniach's point g_c < ½, W₀ a second crossing at g > ½ outside the range of both formulas; both agree with bisection to 10⁻¹². No crossing exists for c > 4/e² ≈ 0.5413, and at c → 4/e² both crossings tend to g = ½ (to 10⁻⁵ at 10⁻¹² below the threshold: the crossing moves as the square root of the distance to it).

6. **Tolerances need a rounding floor.** Perturbing t and J_K by a few ε measures how the numbers depend on the inputs. It does not see the rounding of the Jacobi eigensolver (about ε (2t + J_K) √N₀ for an eigenvalue), the conditioning of an eigenvector by the gap above the ground level (for ⟨S₁ · S₂⟩), or the cancellation in the RKKY sum, whose terms alternate in sign. Each tolerance is therefore the larger of 64 times the perturbation and 64 ε times the rounding scale of its quantity, the lesson of HF-MEMO-06 (finding 6) applied before the first backend run. With it the worst comparison is at 1.7 % of the tolerance.

7. **What the tests can see.** Five mutations of the Fortran module and six of the Pascal unit each fail the golden test; the Pascal six are the spin-flip element (on both sides of the diagonal), the transverse part of ⟨S₁ · S₂⟩, the sign of the RKKY sum, the number of occupied orbitals, the factor of the crossing and the Jordan–Wigner sign. One more was not caught and is equivalent: halving the spin-flip element on one side of the diagonal only changes the lower triangle, which the Jacobi solver never reads; halved on both sides it fails. Five mutations of the oracle, made while it was written, each failed its tests.

## 4. Limits of L5

- **A finite chain.** Both mechanisms and the crossover between them are exact on four and six sites, but there is no thermodynamic limit and no phase transition. The quantum critical point of the two-impurity Kondo model with particle-hole symmetry (Jones and Varma 1987), between the RKKY singlet and two Kondo singlets, needs the NRG of L3 extended to two impurities.
- **c is a parameter.** Doniach's comparison takes T_RKKY = c D g² with c given; computing c for a lattice and a distance, and replacing the one-loop T_K by the T_K of L3, are later steps.
- **Half filling, closed shell.** The RKKY sum refuses a degenerate Fermi level; away from half filling the sign rule is the oscillation with 2k_F, not the sublattice alternation.
- **Released as v0.4.0**, with the chapters shad 06 and engineer 07.
- **Not formal.** The crossing equation and its branch condition (c ≤ 4/e², g_c < ½ on W₋₁) are the candidates for a Lean proof.
- **Anchors checked against index records** (2026-12-06): titles, journals, volumes and first pages of Ruderman and Kittel (1954), Yosida (1957), Doniach (1977), Jones and Varma (1987) and Corless et al. (1996) against their DOI or ADS records; Kasuya (1956) by title and journal. The content of each (equations, sections) needs the printed papers, doctrine C3.

## 5. Next

- The two-impurity NRG (L3 machinery, two channels), to reach the Jones–Varma point.
- c for the chain and for a cubic lattice from the RKKY sum, to place the six-site results on Doniach's axis.
- Lean: the crossing equation and its branches.

## References

As in the canonical tier `hf-l5-two-impurities.md` and `shared/reference-bibliography/refs.bib`: Ruderman and Kittel (1954); Kasuya (1956); Yosida (1957); Doniach (1977); Jones and Varma (1987); Corless et al. (1996); Hewson (1993).
