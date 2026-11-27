# Chapter 2 — The mean-field moment

*Just Shad's Guide to the Heavy-Fermion Galaxy · chapter 02 · License: CC-BY-SA-4.0*

## Anderson's question

In 1961 Philip Anderson asked when an impurity atom dissolved in a metal keeps a magnetic moment of its own. Iron in copper does, at least at room temperature; iron in aluminium does not. His model is the cast of chapter 1 with an infinite sea: one level ε_d, a repulsion U, and a hybridisation that broadens the level into a resonance of half-width Δ = πρ₀V². His method was the most natural one available: let each spin see the average of the other. The up electron's level is raised by U times the down occupation, and vice versa. If the two occupations can differ self-consistently, the impurity has a moment.

That is unrestricted Hartree–Fock, level L1 of the ladder. It gives a clean answer. At the symmetric point the moment appears when U exceeds πΔ: repulsion has to beat the width of the resonance.

<!-- c2-output -->
```text
Wide band, Delta = 0.5, symmetric point: U_c = pi Delta = 1.570796
  U/U_c    m (self-consistent)   U(m) closed form / U
    0.9   0 (one solution, non-magnetic)
    1.2   0.4427371878         1.000000000000
    2.0   0.7420192964         1.000000000000
    4.0   0.8869699092         1.000000000000
   10.0   0.9577456263         1.000000000000

Finite band of half-width D: the threshold
  D/Delta   U_c/(pi Delta)   first order 1 - 2Delta/(pi D)
       2    0.797511         0.681690
      10    0.943895         0.936338
     100    0.993729         0.993634

Flat band D = 1, Delta = 0.5, U = 2 (symmetric point)
  n_up = 0.872736, n_down = 0.127264, levels E_up = -0.745472, E_down = +0.745472
  up   below the band: omega = -1 - 1.598e-01, weight 0.5203; above: omega = 1 + 3.451e-05, weight 0.0002
  down below the band: omega = -1 - 3.451e-05, weight 0.0002; above: omega = 1 + 1.598e-01, weight 0.5203

Two sites, V = 0.5: triplet, Hartree-Fock, exact singlet
     U    E_T       E_UHF       E_exact     (E_T - E_UHF)/(E_T - E_exact)
    3.0    -1.500   -1.833333   -2.000000  0.6667
    8.0    -4.000   -4.125000   -4.236068  0.5295
   20.0   -10.000  -10.050000  -10.099020  0.5050
   60.0   -30.000  -30.016667  -30.033296  0.5006

wrote c2-mean-field-moment-fig1.png, c2-mean-field-moment-fig2.png, c2-mean-field-moment-fig3.png
```

## The moment switches on

The first block of the printout solves the self-consistency at five values of U. Below πΔ there is one solution, without a moment. Above it there are three: no moment, and a moment of either sign. For an infinitely wide band the moment has an inverse in closed form, U(m) = 2Δ tan(πm/2)/m. The last column puts each computed m back into it and recovers U to twelve digits.

![The moment against U/(πΔ): closed form and computed points](figures/c2-mean-field-moment-fig1.png)

The same block shows what the textbook criterion quietly assumes: a band much wider than Δ. For a band of half-width D the threshold falls below πΔ, by 20 % when D is only twice Δ, by less than 1 % when D is a hundred times Δ. To first order, U_c = πΔ(1 − 2Δ/(πD)). The flat-band points of the figure switch on earlier than the curve.

## A moment outside the band

A narrow band does something less obvious too. Its edges bind a state on either side, outside the continuum, for any hybridisation at all. The second block shows the solution at D = 1, Δ = 0.5, U = 2. The majority spin's level has moved down to −0.745, and its state below the band carries 52 % of its weight. The moment lives largely outside the band. In the figure the continuum is the shaded region and the split-off states are the bars outside it.

![Spectral density of both spins and the split-off states](figures/c2-mean-field-moment-fig2.png)

## What the mean field gets wrong

Chapter 1 can judge chapter 2, because two sites can be solved both ways. The third block compares them:

- **The triplet.** A single determinant: Hartree–Fock gets it exactly, −U/2.
- **The singlet.** The exact ground state lies 8V²/U below the triplet. Hartree–Fock finds a broken-symmetry state only 4V²/U below it. The share of the exchange it recovers is 0.667 at U = 3 and falls to 0.501 at U = 60: half.
- **The moment.** The mean field has one; the exact ground state does not. It is a singlet, with no preferred spin direction at all. Hartree–Fock gains its energy by breaking the symmetry, and the moment is the receipt.

![Two sites: exact singlet, Hartree–Fock, triplet](figures/c2-mean-field-moment-fig3.png)

The moment is wrong, but the local moment is not. The quantity ⟨m_z²⟩, how strongly the impurity's spin fluctuates, is large in both pictures. What the exact solution does is keep that spin from pointing anywhere in particular, by binding it into a singlet with the sea. In an infinite sea that binding is the Kondo effect, and the half of the exchange that Hartree–Fock misses is where it begins. The rest of the ladder repairs that half. Level L2 derives the exchange and its logarithm, and level L3 builds the resonance that chapter 1 could only point at.

## What to take from this chapter

- Anderson's criterion U > πΔ, computed and checked against its closed form.
- The criterion assumes a wide band. A finite band lowers the threshold, and a narrow one moves the moment outside the band.
- The mean field keeps half of the exchange, exactly in the limit. The bound holds at every U and is machine-checked ([engineer 03](../engineer/en/03-formal-layer.md)).
- Its moment is an artefact of broken symmetry; the local moment is real.

The rigorous version: [HF-L1-1 … 9](../../shared/canonical-equations/hf-l1-anderson-hartree-fock.md).
