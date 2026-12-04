# Chapter 5 — Heavy bands

*Just Shad's Guide to the Heavy-Fermion Galaxy · chapter 05 · License: CC-BY-SA-4.0*

## From one impurity to a lattice

Chapters 1 to 4 placed one f level in a sea of conduction electrons, and chapter 4 watched its moment vanish below T_K, bound into a singlet with the sea. A heavy-fermion metal such as CeCu₂Si₂ has an f level on every site. Every one of them is screened, but they are no longer separate impurities. Their screening clouds share one sea, and the f electrons become part of it: they move from site to site, through the conduction electrons, as quasiparticles of one Fermi liquid. This chapter shows what that liquid looks like in the simplest calculation that produces it, and why its quasiparticles are heavy.

## A boson that keeps the level single

The model is the periodic Anderson model: a conduction band, an f level ε_f on every site, a hybridisation V between them, and U so large that an f level never holds two electrons. That last condition is what makes the problem hard; without it the f states would just mix with the band. Coleman (1984) and Read and Newns (1983) kept it with a bookkeeping device. Every empty f level is given a boson, and on every site the count "f electrons plus bosons" is held at exactly one by a Lagrange multiplier λ. The simplest approximation then replaces the boson by a number r, the same on every site. What remains is a problem of free electrons, with two changes: the f level is shifted to ε̃_f = ε_f + λ, and the hybridisation is reduced to Ṽ = rV. Two equations fix r and λ. One says that f electrons and bosons add up to one, n_f + r² = 1. The other says that the energy does not change when r is varied.

The approximation is exact when the f level has many degenerate states (the limit of large N), and used here for the two spin states of a real electron. For a flat band every quantity it produces is a closed formula, and the code checks each one against a direct numerical integral.

## Two bands and a gap

At each wave vector the conduction state and the shifted f level mix into two bands. The printout starts with one case in the Kondo regime: ε_f = −0.8, deep below the Fermi level, V = 0.3, and 1.8 electrons per site.

<!-- c5-output -->
```text
Band structure at eps_f = -0.8: eps_f~ - mu = 9.240e-04, direct gap 0.0605, indirect gap 1.898e-03

From mixed valence to the Kondo limit, V = 0.3, n = 1.8 (T_K^lat = (D + mu_0) exp(-(mu_0 - eps_f)/(2 rho V^2)))
  eps_f    n_f       r        T* / D       m*/m        m*/m T*   T*/T_K^lat
   -0.3   0.77268   0.4768   2.5829e-02        31.67   0.8179    0.0981
   -0.5   0.89632   0.3220   1.0294e-02        89.07   0.9168    0.3607
   -0.8   0.98983   0.1009   9.2400e-04         1073   0.9919    0.9076
   -1.0   0.99879   0.0348   1.0907e-04         9160   0.9990    0.9886
   -1.2   0.99987   0.0115   1.1941e-05    8.373e+04   0.9999    0.9987

Lattice against one impurity in the same mean field, deep level (Delta~ = pi rho V~^2 of the impurity)
  n_c    eps_f   T* (lattice)   Delta~ (impurity)   T*/Delta~   sqrt(n_c/(2 - n_c))
  0.9    -1.7   1.7118e-08     1.8925e-08          0.9045      0.9045
  0.7    -1.7   1.2286e-07     1.6743e-07          0.7338      0.7338
  0.5    -1.7   8.0974e-07     1.4026e-06          0.5773      0.5774
  0.3    -1.7   4.4825e-06     1.0675e-05          0.4199      0.4201

wrote c5-heavy-bands-fig1.png, c5-heavy-bands-fig2.png, c5-heavy-bands-fig3.png
```

The first figure shows the bands. On the scale of the band nothing seems to happen except an avoided crossing near the shifted f level, which sits just above the Fermi level, 9.2·10⁻⁴ of the half-bandwidth away. Close to the Fermi level (right) the picture changes. The lower band, which holds all the electrons, is almost flat where it crosses the Fermi level; the upper band starts just above it. Between the top of the lower band and the bottom of the upper one lies an indirect gap of 1.9·10⁻³: the hybridisation gap. At the same wave vector the two bands never come closer than 2Ṽ = 0.06.

![The two hybridised bands, on the scale of the band and near the Fermi level](figures/c5-heavy-bands-fig1.png)

## How heavy

The mass of a quasiparticle is set by the slope of its band at the Fermi level: a flat band means slow electrons and a large effective mass. Here the slope is reduced by the factor m*/m = 1 + Ṽ²/T*², where T* = ε̃_f − μ is the distance of the shifted f level above the Fermi level. As the f level is made deeper (the middle block of the printout), the f occupation approaches one per site, r falls toward zero, T* falls exponentially, and the mass rises as 1/T*: m*/m · T* tends to 1. At ε_f = −1.2 the quasiparticles are 8·10⁴ times heavier than a band electron.

T* tends to a Kondo scale of the lattice, T_K^lat = (D + μ₀) exp(−(μ₀ − ε_f)/(2ρV²)), with μ₀ the Fermi level of the conduction electrons alone; the last column of the printout approaches 1. The exponent is that of the Kondo scale of one impurity with two spin states. The quasiparticles are heavy because the energy scale on which the f moments are screened is small.

![n_f, the coherence scale and the mass against the depth of the f level](figures/c5-heavy-bands-fig2.png)

At ε_f = −0.3 the level is not deep enough: n_f = 0.77, the mass is 32, and the Kondo formula overestimates T* tenfold. This is the mixed-valence regime, where charge as well as spin fluctuates.

## The Fermi surface counts the f electrons

Where the lower band crosses the Fermi level is fixed by a count. With n electrons per site in a flat band, the crossing lies at the bare band energy ε* = D(n − 1): where n free electrons would put it, including the f electrons. The f electrons are inside the Fermi surface, as if they were conduction electrons of their own. This is Luttinger's theorem for the heavy Fermi liquid, and it is why the Fermi surface of a heavy-fermion metal is called large. The code checks that the Fermi level is not where the n_c conduction electrons alone would put it.

## The lattice and the impurity

Does a lattice of f moments order its quasiparticles at the same scale as one impurity would? The code also solves one f level in the same band and the same approximation, and the last block of the printout compares the two, deep in the Kondo regime. The impurity's scale is the width of its resonance at the Fermi level. Both have the same exponent, but different prefactors. The impurity mixes with every state of the band, empty ones included, and its scale carries the geometric mean √((D + μ₀)(D − μ₀)) of the distances to both band edges. The lattice mixes each f state with the band state of the same wave vector only, and only the occupied states below the Fermi level enter its scale, so it carries the distance D + μ₀ to the lower edge alone. The ratio follows:

T*/T_K^imp = √(n_c/(2 − n_c)),

with n_c the number of conduction electrons per site. The computed points lie on the curve (third figure). With a half-filled conduction band the two scales are equal; with fewer conduction electrons the lattice scale is lower. The ratio was first seen in the numbers, 1.22476 against √1.5 = 1.22474 for the impurity, and then derived.

![The lattice scale over the impurity scale against the conduction-electron count](figures/c5-heavy-bands-fig3.png)

The mean field gives this reduction as a square root. Nozières argued that with few conduction electrons there are not enough of them to screen every moment, and that the lattice scale should then fall much further. That question lies outside this approximation, and outside this chapter.

## What is proved, and what is measured

Nothing in this chapter is proved in Lean. Every closed formula is checked against a direct numerical integral over the band: the occupations to 10⁻¹² or better, the saddle point against the energy itself, the mass three independent ways. The single impurity is computed twice, on the imaginary and on the real axis, and the two agree to 10⁻¹³. The Fortran and Pascal programs reproduce the Python reference to rounding, the 32-bit build included. That build found two places where the reference subtracted two nearly equal numbers and lost four digits in the Kondo limit; both are now computed directly.

## What to take from this chapter

- In the lattice, the screened f moments join the conduction electrons in one Fermi liquid: two bands, a hybridisation gap, and a Fermi surface that counts the f electrons.
- The band at the Fermi level is flat; the mass is enhanced by the inverse of the coherence scale, m*/m ≈ D/T*.
- T* has the exponent of the Kondo scale; in this approximation it lies below the impurity's scale by √(n_c/(2 − n_c)).
- The approximation is a mean field: it shows the heavy Fermi liquid, not the fluctuations that may limit it.

The rigorous version: [HF-L4-1 … 8](../../shared/canonical-equations/hf-l4-pam.md). How the code computes it: [engineer 06](../engineer/en/06-level-l4-pam.md).
