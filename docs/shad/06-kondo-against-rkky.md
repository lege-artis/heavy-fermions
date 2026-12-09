# Chapter 6 — Kondo against RKKY

*Just Shad's Guide to the Heavy-Fermion Galaxy · chapter 06 · License: CC-BY-SA-4.0*

## Two things the sea does at once

Chapter 4 showed one moment screened by the sea of conduction electrons. Chapter 5 placed a moment on every site and let all of them be screened, into one heavy Fermi liquid. It took that outcome for granted. A real heavy-fermion compound does not always choose it: many order magnetically instead, and some sit so close to the border between the two that a little pressure moves them across it.

The reason is that the sea does two things with every moment. It screens it, binding one of its electrons to the moment in a singlet: the Kondo effect. And it carries the moment's influence to other moments: an electron that has scattered off one moment leaves a weak spin polarisation in the sea, which the next moment feels. This indirect coupling is named after the four people who found it, Ruderman, Kittel, Kasuya and Yosida: RKKY. Screened moments make a heavy Fermi liquid; coupled moments order. Which one wins is the question of this chapter. It is asked where it is smallest, with two moments, and answered exactly on a short chain of atoms; then the two energy scales are compared as Doniach compared them in 1977.

## Two moments on a chain

The model is the simplest that contains both effects. A chain of six atoms carries six conduction electrons, one per site, which hop between neighbouring sites with amplitude t. Two of the sites carry in addition a magnetic moment, a spin ½, coupled to the spin of the conduction electrons on its own site with strength J_K. Nothing else enters. The problem is small enough to be solved exactly, with every state of the electrons and both moments kept: the code writes the Hamiltonian as a matrix of about 1250 rows for each value of the total spin projection and diagonalises it.

The quantity to watch is the correlation of the two moments, ⟨S₁ · S₂⟩. If they form a singlet, it is −¾; a triplet gives +¼; two moments that do not see each other give zero.

<!-- c6-output -->
```text
Two Kondo spins on an open chain of 6 sites at half filling, J_K = 0.02 t
  sites   distance   ground spin   <S1.S2>    E_T - E_S     J_RKKY       ratio
  (1,2)      1           0         -0.7500   +5.7234e-06   +5.6813e-06   1.0074
  (1,3)      2           1         +0.2500   -2.9796e-06   -2.9455e-06   1.0116
  (1,4)      3           0         -0.7500   +5.1283e-07   +5.0757e-07   1.0104
  (0,5)      5           0         -0.7499   +1.9167e-05   +1.8667e-05   1.0268

Kondo screening: <S1.S2> against J_K / t
  sites        0.05      0.5        1        2        4       10
  (1,2)     -0.7499  -0.7343  -0.6723  -0.4058  -0.0846  -0.0092
  (1,3)     +0.2500  +0.2463  +0.2309  +0.1563  +0.0388  +0.0014
  (1,4)     -0.7499  -0.7399  -0.7005  -0.4929  -0.0870  -0.0021
  J_K = 100 t, sites (0,5): E_0 / J_K = -1.5450  (two local singlets: -1.5)

Doniach's crossing T_K = D exp(-1/g) = T_RKKY = c D g^2:  g_c = -1/(2 W(-sqrt(c)/2))
  c        g_c (W_-1)   g_c (bisection)   second crossing (W_0)
  0.0001   0.068644     0.068644          99.4987
  0.01     0.111117     0.111117          9.4866
  0.1      0.171588     0.171588          2.6112
  0.5      0.381990     0.381990          0.6721
  no crossing for c > 4/e^2 = 0.5413

wrote c6-kondo-against-rkky-fig1.png, c6-kondo-against-rkky-fig2.png, c6-kondo-against-rkky-fig3.png
```

## Weak coupling: the RKKY pair

The first block of the printout is at weak coupling, J_K = 0.02 t. Here the sea does not screen the moments; it only couples them. For neighbouring moments, and for moments three or five sites apart, the ground state is a singlet: the moments align antiparallel. For moments two sites apart it is a triplet: they align parallel. The sign alternates with the distance.

This follows from second-order perturbation theory in J_K. One moment excites an electron of the sea from an occupied to an empty orbital; the other moment sees the excitation. The result is an effective coupling J_RKKY S₁ · S₂, with J_RKKY a sum over the orbitals of the chain:

J_RKKY = −J_K² Σ φ_n(r₁) φ_m(r₁) φ_n(r₂) φ_m(r₂) / (e_m − e_n),  n occupied, m empty.

On a chain whose sites split into two alternating sublattices, at one electron per site, every term of the sum has the sign of (−1) to the power of the distance. So J_RKKY is antiferromagnetic at odd distance and ferromagnetic at even distance. On a lattice in three dimensions the same alternation becomes the RKKY oscillation in space, with the period set by the Fermi wavelength.

The printout compares the exact splitting between the triplet and the singlet, E_T − E_S, with J_RKKY computed from the orbitals. The ratio is 1 to within one to three per cent at J_K = 0.02 t, and the tests show that the remaining deviation is linear in J_K: it is the next order of perturbation theory. The second figure shows the same over three decades of J_K: the exact splitting (points) follows J_RKKY (lines), which grows as J_K², until J_K approaches t.

![The singlet-triplet splitting of the pair against the RKKY coupling](figures/c6-kondo-against-rkky-fig2.png)

## Strong coupling: two screened moments

The second block of the printout increases J_K. At first the correlation stays near −¾ or +¼. Then, between J_K ≈ t and J_K ≈ 4t, it falls to nearly zero, for every distance. Each moment has bound a conduction electron of its own site into a local singlet, and two singlets have no spin left with which to see each other. At J_K = 100 t the ground-state energy is close to that of two local singlets, −¾ J_K each; the rest, −0.045 J_K here, is the energy of the remaining electrons, which move on the chain with the two bound sites taken out.

![The correlation of the two moments against J_K, for three distances](figures/c6-kondo-against-rkky-fig1.png)

The first figure shows the crossover. A chain of six sites has no phase transition, so the change is continuous. On a chain this short the scale at which screening takes over is the spacing of the electron levels, of order t. In an infinite metal the levels are continuous, and that scale becomes the Kondo temperature of chapter 3, exponentially small at weak coupling.

## Doniach's comparison

In an infinite metal the two scales can be compared directly. With g = ρJ_K, ρ being the density of states, the Kondo temperature at weak coupling is that of chapter 3,

T_K = D e^(−1/g),

and the RKKY coupling, of second order in J_K, sets a scale

T_RKKY = c D g²,

with a constant c that depends on the lattice and on the distance between moments. Doniach compared the two. At small g the power law wins over the exponential: T_RKKY ≫ T_K, the moments couple and order before the sea can screen them. At larger g the exponential catches up and overtakes: T_K ≫ T_RKKY, the moments are screened, and the lattice becomes the heavy Fermi liquid of chapter 5. The two scales cross where e^(−1/g) = c g². With u = 1/(2g) this is −u e^(−u) = −√c/2, an equation whose solution has a name, Lambert's W function:

g_c = −1 / (2 W(−√c/2)).

W has two real branches on the interval needed here. The lower one, W₋₁, gives g_c < ½: Doniach's point. The upper one, W₀, gives a second crossing at g > ½, where neither formula holds. A real solution exists only for c ≤ 4/e² ≈ 0.54; for larger c the RKKY scale exceeds the Kondo scale at every coupling. The last block of the printout gives g_c for four values of c, computed from W and independently by bisection; the third figure shows the diagram for c = 0.1, and g_c against c.

![Doniach's diagram: the two scales against the coupling, and the crossing against the constant c](figures/c6-kondo-against-rkky-fig3.png)

The diagram explains why heavy-fermion compounds are found on both sides, and why some can be moved across: pressure changes the overlap of the f states with the conduction band, and so moves g along the horizontal axis.

## What is proved, and what is measured

Nothing in this chapter is proved in Lean. The exact diagonalisation is checked against the orbitals of the free chain at weak coupling, against two local singlets at strong coupling, and against the symmetry of the Hamiltonian; the splitting is checked against J_RKKY with the first correction extrapolated away, to 2·10⁻³. The crossing from Lambert's W agrees with bisection to 10⁻¹². The Fortran and Pascal programs reproduce the Python reference for six chains and four values of c, the 32-bit build included.

The chain shows both mechanisms and the crossover between them, but not what happens at the crossover in an infinite metal. For two moments, Jones and Varma (1987) found with Wilson's method a critical value of the RKKY coupling at which the RKKY singlet and the two Kondo singlets meet: a quantum critical point. Reaching it needs the numerical renormalisation group of chapter 4, extended to two impurities. The constant c is here a parameter; computing it for a given lattice is a later step.

## What to take from this chapter

- The sea couples two moments at second order in J_K (RKKY), with a sign that alternates with their distance; the exact splitting of the pair tends to it.
- At larger J_K each moment is screened in a local singlet, and the two stop seeing each other.
- In an infinite metal the RKKY scale grows as g², the Kondo scale as e^(−1/g); they cross at g_c = −1/(2 W₋₁(−√c/2)), which exists for c ≤ 4/e².
- Below g_c the moments order; above it they form a heavy Fermi liquid. Doniach's diagram is the map on which the compounds of chapter 5 are placed.

The rigorous version: [HF-L5-1 … 5](../../shared/canonical-equations/hf-l5-two-impurities.md). How the code computes it: [engineer 07](../engineer/en/07-level-l5-two-impurities.md).
