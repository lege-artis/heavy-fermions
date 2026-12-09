# HF-L5 — Two impurities: the RKKY interaction against the Kondo effect

*License: CC-BY-SA-4.0. Canonical tier of the heavy-fermions reference, level L5 (first increment).*

Every equation carries an identifier (HF-L5-n, n = 1 … 5). The code that implements it and the test that checks it are named under each. Units: hopping t = 1 on the chain, half-bandwidth D = 1 in the Doniach comparison, ħ = k_B = 1. Code: `shared/physics/hf_two_imp.py` (oracle), `backends/fortran/src/hf_two_imp.f90` and `backends/pascal/src/hf_two_imp.pas` (backends); tests: `tests/test_l5_oracle.py`, and `tests/test_l5_backends.py` with the golden vectors `shared/golden-vectors/l5-two-impurities.dat` (six chain cases, four Doniach lines; written by `tools/make_golden.py`).

Levels L2 to L3 screened one magnetic moment; level L4 placed one on every site and let them form a heavy Fermi liquid. Between the two lies the question that decides which state a real lattice of moments chooses. The conduction electrons do two things at once: each moment is screened by them (the Kondo effect), and the polarisation cloud a moment leaves in the electron sea couples it to every other moment (the RKKY interaction, after Ruderman, Kittel, Kasuya and Yosida). Screened moments form a heavy Fermi liquid; coupled moments order magnetically. Level L5 studies the competition where it is smallest: two moments. It does so exactly on a finite chain, where both effects and their crossover are computed without approximation, and then compares the two energy scales in the thermodynamic limit as Doniach did.

## HF-L5-1. Two Kondo spins on a chain

An open tight-binding chain of L sites (L = 4 and 6 here), at half filling (L electrons), carries two spin-½ moments S_1 and S_2 coupled locally to the electron spin at the sites r_1 and r_2:

H = −t Σ_{i,s} (c†_{i s} c_{i+1 s} + h.c.) + J_K (S_1 · s(r_1) + S_2 · s(r_2)),  s(r) = ½ Σ_{ab} c†_{r a} σ_{ab} c_{r b},  J_K > 0.

The total spin and its z component are conserved. The Hamiltonian is diagonalised exactly in each sector 2S_z^tot = 0, 2, 4; a level of 2S_z = 0 that reappears in 2S_z = 2 belongs to a multiplet with S ≥ 1. The ground multiplet, its spin S and the impurity spin correlation ⟨S_1 · S_2⟩ are the observables. The chain is bipartite and the filling is a closed shell, so that the Fermi sea is non-degenerate.

*Code:* `sector_basis`, `hamiltonian`, `imp_spin_correlation`, `two_impurity`. *Test:* `::test_hamiltonian_symmetric_and_sector_dimension`, `::test_weak_coupling_energy_is_the_fermi_sea`.

## HF-L5-2. The RKKY coupling at second order

For J_K → 0 the electrons can be eliminated at second order in J_K. With the real orbitals φ_n and levels e_n of the chain, n occupied and m empty in the Fermi sea, the part of the second-order energy that couples the two moments is

H_eff = J_RKKY S_1 · S_2,  J_RKKY(r_1, r_2) = −J_K² Σ_{n occ, m empty} φ_n(r_1) φ_m(r_1) φ_n(r_2) φ_m(r_2) / (e_m − e_n).

The parts that involve one moment only shift all multiplets of the pair alike. The singlet-triplet splitting of the pair is then E_T − E_S = J_RKKY + O(J_K³). On a bipartite chain at half filling the products of orbital amplitudes alternate with the sublattice, so J_RKKY > 0 (antiferromagnetic, singlet ground state, ⟨S_1 · S_2⟩ → −¾) when r_2 − r_1 is odd, and J_RKKY < 0 (ferromagnetic, triplet, ⟨S_1 · S_2⟩ → +¼) when it is even.

*Code:* `chain_orbitals`, `rkky_chain`. *Test:* `::test_singlet_triplet_splitting_tends_to_rkky`, `::test_rkky_sign_rule_at_weak_coupling`, `::test_rkky_symmetry_and_scaling`.

## HF-L5-3. Kondo screening of the pair

As J_K grows, each moment binds a conduction electron in a local singlet, and the two moments no longer see each other: |⟨S_1 · S_2⟩| falls from ¾ or ¼ to zero. In the limit J_K → ∞ the ground state is two local singlets with energy

E_0 = 2 · (−¾ J_K) + O(t² / J_K),

the remaining L − 2 electrons moving on the chain with the two bound sites removed. Between the two limits the finite chain shows the crossover continuously; it has no phase transition, which needs an infinite system.

*Code:* `two_impurity`. *Test:* `::test_kondo_screening_kills_the_pair_correlation`, `::test_strong_coupling_energy_two_local_singlets`.

## HF-L5-4. The two scales and Doniach's crossing

In the thermodynamic limit, with ρ = 1/(2D) the density of states per spin and g = ρ J_K, the Kondo scale at one loop is that of level L2 (HF-L2), and the RKKY scale is of second order in g:

T_K = D e^{−1/g},  T_RKKY = c D g².

The constant c depends on the lattice and on the distance between the moments; here it is a parameter. Doniach (1977) compared the two: for small g, T_RKKY ≫ T_K and the moments order before they are screened; for larger g the Kondo effect wins. The scales cross where e^{−1/g} = c g². With u = 1/(2g) this is 2u e^{−u} = √c, that is −u e^{−u} = −√c/2, so that

g_c = −1 / (2 W(−√c/2)),

W being Lambert's W function. A real solution exists for √c/2 ≤ 1/e, that is c ≤ 4/e². The lower real branch W_{−1} gives u > 1 and g_c < ½: this is Doniach's point. The principal branch W_0 gives a second crossing at g > ½, where neither scale is valid. At c = 4/e² the two crossings meet at g = ½.

*Code:* `t_kondo`, `t_rkky`, `doniach_crossing`, `doniach_crossing_bisect`. *Test:* `::test_doniach_crossing_closed_form`, `::test_doniach_no_crossing_above_threshold_and_touching_at_it`, `::test_doniach_regimes`.

## HF-L5-5. What the first increment does not claim

The finite chain shows the two mechanisms and their crossover, not the thermodynamic limit: there is no quantum critical point on it. In the two-impurity Kondo model with particle-hole symmetry, Jones and Varma found such a point between the RKKY singlet and the Kondo-screened state; the NRG of level L3 extended to two impurities would be needed to reach it. The Doniach comparison treats c as a parameter; computing it for a given lattice, and replacing the one-loop T_K by the L3 value, are later steps.

## Derivation ledger (L5)

**premise**: a physics or numerical-method input (source named). **test**: checked numerically, with its bound. No step of this level is proved in Lean yet; the crossing equation of HF-L5-4 and its branch condition are candidates. `tests/test_formal.py::test_derivation_ledger_references_exist` checks every name.

| # | Step | Secured by | Bound |
|---|---|---|---|
| 1 | Two Kondo spins on an open chain; total S_z is conserved, the Hamiltonian is real symmetric | test:`test_l5_oracle.py::test_hamiltonian_symmetric_and_sector_dimension` | exact |
| 2 | For J_K → 0 the ground state is the Fermi sea with an energy shift of second order | test:`test_l5_oracle.py::test_weak_coupling_energy_is_the_fermi_sea` | ratio 4 ± 0.05 |
| 3 | The singlet-triplet splitting of the pair tends to the RKKY coupling of the same chain | test:`test_l5_oracle.py::test_singlet_triplet_splitting_tends_to_rkky` | 2·10⁻³ after extrapolation |
| 4 | The sign of the RKKY coupling follows the sublattice at half filling | test:`test_l5_oracle.py::test_rkky_sign_rule_at_weak_coupling`; premise (bipartite chain, particle-hole symmetry) | 2·10⁻³ |
| 5 | J_RKKY is symmetric in the two sites and of second order in J_K | test:`test_l5_oracle.py::test_rkky_symmetry_and_scaling` | 10⁻¹³ |
| 6 | Kondo screening removes the correlation of the pair | test:`test_l5_oracle.py::test_kondo_screening_kills_the_pair_correlation` | monotone; 10⁻² at J_K = 10 t |
| 7 | At strong coupling the ground state is two local singlets | test:`test_l5_oracle.py::test_strong_coupling_energy_two_local_singlets` | 4/J_K |
| 8 | The Kondo scale at one loop and the RKKY scale of second order | premise (HF-L2; Doniach 1977) | — |
| 9 | The crossing in closed form by Lambert's W, both branches | test:`test_l5_oracle.py::test_doniach_crossing_closed_form` | 10⁻¹² |
| 10 | No crossing above c = 4/e²; the two crossings meet at g = ½ | test:`test_l5_oracle.py::test_doniach_no_crossing_above_threshold_and_touching_at_it` | 10⁻⁵ |
| 11 | Below g_c the RKKY scale exceeds the Kondo scale, above it the Kondo scale | test:`test_l5_oracle.py::test_doniach_regimes` | — |

## References

- Ruderman, M. A., and Kittel, C. (1954). Indirect exchange coupling of nuclear magnetic moments by conduction electrons. *Phys. Rev.* 96, 99.
- Kasuya, T. (1956). A theory of metallic ferro- and antiferromagnetism on Zener's model. *Prog. Theor. Phys.* 16, 45.
- Yosida, K. (1957). Magnetic properties of Cu-Mn alloys. *Phys. Rev.* 106, 893.
- Doniach, S. (1977). The Kondo lattice and weak antiferromagnetism. *Physica B+C* 91, 231.
- Jones, B. A., and Varma, C. M. (1987). Study of two magnetic impurities in a Fermi gas. *Phys. Rev. Lett.* 58, 843.
- Corless, R. M., Gonnet, G. H., Hare, D. E. G., Jeffrey, D. J., and Knuth, D. E. (1996). On the Lambert W function. *Adv. Comput. Math.* 5, 329.
- Hewson, A. C. (1993). *The Kondo Problem to Heavy Fermions*. Cambridge University Press.

Titles, journals, volumes and first pages were checked against the DOI or ADS records on 2026-12-06 (Kasuya 1956: title and journal only); the content of each paper (equations, sections) is not yet checked against the printed text (doctrine C3). Entries with DOIs: `shared/reference-bibliography/refs.bib`. The engineer tier is [chapter 07](../../docs/engineer/en/07-level-l5-two-impurities.md), the story tier [shad 06](../../docs/shad/06-kondo-against-rkky.md), the memo [HF-MEMO-07](../../docs/memos/HF-MEMO-07-level-L5-two-impurities.md).
