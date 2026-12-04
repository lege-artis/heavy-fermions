# Chapter 4 — Below the Kondo temperature

*Just Shad's Guide to the Heavy-Fermion Galaxy · chapter 04 · License: CC-BY-SA-4.0*

## Where perturbation theory stops

Chapter 3 ended at T_K. The coupling between the impurity spin and the sea grows as the band is narrowed, and at T_K it is no longer small; every argument that expands in it stops there. This chapter goes below T_K without expanding in anything. It uses the method Wilson invented for exactly this problem in 1975, the numerical renormalisation group, and finds two things that no earlier chapter could produce. The moment disappears, bound into a singlet with the sea. A narrow peak of states appears at the Fermi level, at the energy where the electrons of the sea live.

## A chain of energy shells

Wilson's idea is to stop treating the band as one object. Cut it into shells of energy, each a factor Λ narrower than the one before (Λ = 3 here), and keep one state per shell. A change of basis turns these shells into a chain: the impurity talks to the first site, the first site to the second, and so on, with hoppings that fall by √Λ per site. Site N carries the energy scale Λ^(−N/2). Adding one site to the chain therefore refines the spectrum by one factor of √Λ, and nothing at the new, smaller scale disturbs what was already found at the larger ones.

The calculation follows the chain: diagonalise the impurity with the first site, add the second, diagonalise again, and so on. The number of states grows by a factor 4 per site, so after each step only the low-lying ones are kept. The ones below an energy cutoff survive, the ones above it are dropped. The cutoff has to be an energy, not a count. The first version of this code kept a fixed number of states and got the free moment wrong, 0.217 instead of 1/4, because a free spin doubles every level and a fixed count then reaches less far in energy.

## The moment disappears

The impurity's contribution to the magnetic susceptibility, multiplied by T, counts its free moments: 1/8 for an empty-or-full orbital at high temperature, where all four states are equally likely, and 1/4 for one free spin ½. The printout and the first figure follow it down nine decades of temperature.

<!-- c4-output -->
```text
Symmetric Anderson model, U = 0.3, flat band D = 1, Lambda = 3, E_max = 8
  U/Gamma   Gamma     T_K (Wilson)   T_H (Haldane)   T_K/T_H   T chi_imp at T = 1e-1, 1e-2, 10 T_K, 1e-2 T_K
      6    0.0500    4.215e-03      1.066e-02       0.395     0.1522  0.1050  0.1475  0.0012
     10    0.0300    6.166e-04      1.547e-03       0.399     0.1708  0.1637  0.1523  0.0010
     14    0.0214    1.028e-04      2.598e-04       0.396     0.1797  0.1918  0.1522  0.0012

Spectral function at T = 0 (pi Gamma A(omega), A of one spin); Friedel: pi Gamma A(0) = sin^2(pi n_d/2)
  U/Gamma   n_d      pi Gamma A(0)   sin^2(pi n_d/2)   half-width / T_H   total weight
      6    1.0000   1.0000          1.0000            1.63              0.968
     10    1.0000   1.0000          1.0000            1.63              0.952
     14    1.0000   1.0000          1.0000            1.74              0.940

wrote c4-below-the-kondo-temperature-fig1.png, c4-below-the-kondo-temperature-fig2.png, c4-below-the-kondo-temperature-fig3.png
```

At high temperature all three curves start near 1/8. As T falls below U they rise toward the moment's 1/4; the larger U/Γ, the longer and closer the approach. Then, around T_K, they fall to zero: the spin is screened. The dot on each curve is Wilson's definition of T_K, the temperature at which T χ_imp = 0.0701.

![T chi_imp against temperature for three hybridisation widths](figures/c4-below-the-kondo-temperature-fig1.png)

T_K falls by a factor 40 between U/Γ = 6 and 14. Divided by Haldane's formula, √(UΓ/2) exp(−πU/(8Γ) + πΓ/(2U)), it is the same number every time, 0.395–0.399 in this printout. The exponent πU/(8Γ) is the one chapter 3 found from the scaling of the coupling. The correction +πΓ/(2U), which chapter 3 could not claim, is in the data.

## One curve

Plotted against T/T_K instead of T, the three curves become one below the moment's plateau. The details of the impurity (how deep the level, how strong U) decide where T_K lies and how high the plateau gets, and nothing else. At 10 T_K the three agree on T χ_imp ≈ 0.15, at 10⁻² T_K on 0.001. This is what it means for T_K to be the only scale of the problem.

![The same curves against T/T_K](figures/c4-below-the-kondo-temperature-fig2.png)

## The resonance at the Fermi level

The second block of the printout is about the impurity's spectral function A(ω): the probability of adding or removing an electron at the impurity with energy ω. In the mean field of chapter 2 the weight sat in two peaks, near ε_d and ε_d + U, and nothing at the Fermi level. Here a third peak appears, exactly at ω = 0, with width of order T_K (1.6–1.7 times Haldane's T_H for all three).

Its height is not free. For any Fermi liquid, the impurity's spectral function at the Fermi level is fixed by its occupation alone, π Γ A(0) = sin²(π n_d/2) (Friedel's sum rule, as Langreth proved it for this model in 1966). At the symmetric point n_d = 1, and the height must be 1/(πΓ), whatever U. The printout gives 1.0000 for all three. The peak is narrow but its height is the full height of a non-interacting resonance: the electrons at the Fermi level scatter off the screened impurity as strongly as they can.

![The spectral function: the Kondo resonance and the satellites](figures/c4-below-the-kondo-temperature-fig3.png)

The satellites at ±U/2 are there too, but the logarithmic broadening that makes the narrow resonance visible smears them at high energy; the figure shows them only as shoulders. The total weight printed in the last column is not exactly 1. Each step contributes the poles of its own ground state, and 3–6 % of the weight, far above T_K, is lost in stitching the steps together. It does not touch the resonance.

## What is proved, and what is measured

Nothing in this chapter is proved in Lean. The iteration is linear algebra on matrices of thousands of rows, and its errors are bounded by tests, which the derivation ledger of the canonical tier lists step by step. While nothing is truncated, the code agrees with the exact diagonalisation of chapter 1 to 10⁻¹², spectral function included. T_K converges with the cutoff to 0.1 %. It does not depend on Λ once the known correction for the discretisation is applied (13 % apart without it). Friedel's rule holds to 0.1 % at Λ = 2, 2.5 and 3 alike. Fortran and Pascal reproduce every step of the Python reference within tolerances measured under a model of rounding, including on the 32-bit build whose extended-precision arithmetic first showed that the truncation had to be made independent of rounding.

## What to take from this chapter

- Below T_K the impurity's moment is screened: T χ_imp falls from near 1/4 to 0.
- T_K is the only scale: below the plateau all curves are one curve in T/T_K.
- T_K has Haldane's form, whose leading exponent is the one-loop coupling of chapter 3.
- At T = 0 a resonance of width ~T_K sits at the Fermi level, with the height Friedel's sum rule demands.

The rigorous version: [HF-L3-1 … 10](../../shared/canonical-equations/hf-l3-nrg.md). How the code computes it: [engineer 05](../engineer/en/05-level-l3-nrg.md).
