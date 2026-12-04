# Chapter 3 — The Kondo logarithm

*Just Shad's Guide to the Heavy-Fermion Galaxy · chapter 03 · License: CC-BY-SA-4.0*

## The half that was missing

Chapter 2 ended with a debt. The mean field found a magnetic moment and kept half of the exchange between the impurity and its sea; the exact two-site solution had no moment and all of the exchange. This chapter follows the exchange: where it comes from, what it does when the sea is infinite, and why it grows without limit as the temperature falls. The answer has a name, a logarithm, and an energy scale with a name of its own: the Kondo temperature.

## From charge to spin

Put one electron on the impurity, deep below the Fermi level (at ε_d) and with a large cost U for a second one. At low energy the electron cannot leave and nothing can join it; only its spin is free. But it can make a brief excursion: hop into the sea and come back, or let an electron of the sea visit and leave. Each excursion costs energy, −ε_d or ε_d + U, and each is possible only if the spins agree to it. Summed to second order in the hybridisation V, these excursions leave behind a pure spin interaction, J **S**·**s**, with

J = 2V² (1/(−ε_d) + 1/(ε_d + U)).

Schrieffer and Wolff wrote this down in 1966. It is antiferromagnetic: the impurity prefers to point against the electrons around it. At the symmetric point it is 8V²/U, the number chapter 1 found as the singlet–triplet splitting of two sites.

<!-- c3-output -->
```text
Two sites against Schrieffer-Wolff: J = 2V^2 (1/(-eps_d) + 1/(eps_d + U))
  eps_d     U      V        E_T - E_S (exact)   J (Schrieffer-Wolff)   1 - exact/J
   -1.0    2.0   0.20    0.1403124237       0.1600000000         1.230e-01
   -1.0    2.0   0.10    0.0385164807       0.0400000000         3.709e-02
   -1.0    2.0   0.05    0.0099019514       0.0100000000         9.805e-03
   -0.5    4.0   0.20    0.1458170468       0.1828571429         2.026e-01
   -0.5    4.0   0.10    0.0425113037       0.0457142857         7.007e-02
   -0.5    4.0   0.05    0.0112048279       0.0114285714         1.958e-02
   -3.0    4.0   0.20    0.0986354211       0.1066666667         7.529e-02
   -3.0    4.0   0.10    0.0261004353       0.0266666667         2.123e-02
   -3.0    4.0   0.05    0.0066300595       0.0066666667         5.491e-03

Scaling of the coupling, g0 = rho0 J = 0.1, l = ln(D0/D)
     l    one loop g     two loops g    Kondo series g0 + g0^2 l + g0^3 l^2
   1.0    0.11111111     0.11046633     0.11100000
   3.0    0.14285714     0.13934642     0.13900000
   5.0    0.20000000     0.18735532     0.17500000
   8.0    0.50000000     0.36688811     0.24400000
   9.5    2.00000000     0.63095409     0.28525000
  one loop diverges at l = 1/g0 = 10.0; two loops end at the truncation fixed point g = 2
  T_K (one loop) = D0 exp(-1/g0) = 4.5400e-05 D0; two loops: 1.0415e-05 D0

From the Anderson parameters, symmetric point, flat band D = 1.0, Delta = 0.1
  U/Delta   g = 8 Delta/(pi U)   T_K/D (one loop)   T_K/D (two loops)   exponent pi U/(8 Delta)
     4.0    0.636620             2.0788e-01         1.4205e-01          1.5708
     8.0    0.318310             4.3214e-02         1.8801e-02          3.1416
    12.0    0.212207             8.9833e-03         3.0950e-03          4.7124
    16.0    0.159155             1.8674e-03         5.4910e-04          6.2832
    20.0    0.127324             3.8820e-04         1.0122e-04          7.8540

wrote c3-kondo-logarithm-fig1.png, c3-kondo-logarithm-fig2.png, c3-kondo-logarithm-fig3.png
```

The first block of the printout checks the formula against the exact two-site model away from the symmetric point. The exact splitting approaches J from below, and halving V divides the remaining error by four: the transformation is right to the order it claims and no further.

![Relative error of Schrieffer-Wolff against the exact two-site splitting](figures/c3-kondo-logarithm-fig1.png)

## A coupling that grows

In a metal the sea has a band of width D, and the impurity spin can scatter electrons anywhere in it. Anderson's "poor man's" argument of 1970 asks what happens when the band is narrowed a little, from D to D − δD. The states at the edges are removed, but their virtual effect is not lost: it is folded into the coupling of the states that remain. The result, in the dimensionless coupling g = ρ₀J, is

dg/dl = g²,  l = ln(D₀/D).

The coupling grows as the band shrinks, and it grows faster the larger it already is. Its solution is g(l) = g₀/(1 − g₀l). It runs off to infinity at l = 1/g₀, that is, at the energy

T_K = D₀ exp(−1/g₀).

This is the Kondo temperature. Every stage of the scaling agrees on it: the combination D exp(−1/g) is the same before and after any step. Below T_K the coupling is no longer small and the perturbative argument stops; what happens there is the subject of chapter 4.

![The coupling against the scaling variable: one loop, two loops, Kondo's series](figures/c3-kondo-logarithm-fig2.png)

## Kondo's logarithm

Expanded in g₀, the solution reads g₀ + g₀² l + g₀³ l² + …. The second term is the one Kondo found in 1964, in third-order perturbation theory, as a correction to the resistivity of a dilute magnetic alloy: a scattering rate of order g² acquires the factor 1 + 2g₀ ln(D/T). As the temperature falls the logarithm grows, the resistivity rises, and a metal that should conduct better when cold conducts worse. That was the resistance minimum, a puzzle from the 1930s. The scaling argument shows that Kondo's term is the first step of a flow, and the dotted curve in the figure shows where the first step stops being enough.

## Two loops, and an honest artefact

Carried to the next order, the flow becomes dg/dl = g² − g³/2. The second block of the printout shows it rising more slowly than the one-loop flow. It never diverges: it stops at g = 2, where the truncated right-hand side vanishes. That stopping point is not physics. It is the place where a series in g has been asked to speak about g of order one. The two-loop flow still improves T_K: it multiplies the one-loop value by √(g/(2 − g)), the prefactor √(ρ₀J) of the textbooks. At g₀ = 0.1 that factor is 0.23, so the one-loop estimate is too high by more than a factor of four.

## From the Anderson model to T_K

With the parameters of chapter 2 (a flat band of half-width D, Δ = πρ₀V², the symmetric point) the coupling is g = 8Δ/(πU), and the one-loop Kondo temperature is D exp(−πU/(8Δ)). The third block of the printout and the last figure follow it as U grows. The exponent πU/(8Δ) is exactly the leading term of Haldane's Kondo temperature for the Anderson model. The rest of Haldane's formula needs charge fluctuations beyond second order in V, and this level does not claim it.

![The Kondo temperature against U/Delta](figures/c3-kondo-logarithm-fig3.png)

## What is proved, and what is measured

Every step of this chapter is listed in a derivation ledger in the canonical tier, together with what secures it. The perturbative inputs (Schrieffer–Wolff to second order in V, the scaling equation to second or third order in g) are premises, with their sources. The algebra and the analysis are proved in Lean, including the steps with logarithms and derivatives: that g₀/(1 − g₀l) is the only positive solution, and that T_K is the same at every stage, at one and at two loops. The rest is numerics with stated bounds: the Runge–Kutta flow of the Fortran and Pascal code against the exact solution, to 10⁻¹¹.

## What to take from this chapter

- The exchange of chapter 1 is Schrieffer–Wolff's J, second order in V and checked to that order.
- Narrowing the band makes an antiferromagnetic coupling grow; it becomes large at T_K = D exp(−1/(ρ₀J)).
- Kondo's logarithm is the first correction of that growth.
- The perturbative flow ends where it should: it cannot say what happens below T_K.

The rigorous version: [HF-L2-1 … 7](../../shared/canonical-equations/hf-l2-kondo-scaling.md). How the code computes it: [engineer 04](../engineer/en/04-level-l2-kondo-scaling.md).
