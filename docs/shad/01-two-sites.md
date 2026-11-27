# Chapter 1 — Two sites

*Just Shad's Guide to the Heavy-Fermion Galaxy · chapter 01 · License: CC-BY-SA-4.0*

## The smallest cluster that can hold the problem

A heavy-fermion metal has, in every unit cell, an atom with a partly filled f shell: an electron that sits tightly on its atom, where a second electron would cost a large repulsion U. Around it moves the sea of conduction electrons, which can hop onto the f orbital and off again with an amplitude V. That is the whole cast. The puzzle is what the cast does together.

The smallest stage on which it can perform has two sites: the f orbital, and one orbital standing in for the sea. Two electrons, one of each spin. The Hilbert space of that problem has four states, and four states can be written down and diagonalised exactly. That is level L0 of the ladder, and its point is not realism. Its point is that every number it produces is known in closed form, so the code that produces them can be checked to the last digit.

## A relative, first: the Hubbard dimer

Two identical sites, hopping t, repulsion U on each. At U = 0 the two electrons share the bonding orbital and the energy is −2t. Switch on U and putting both electrons on the same site starts to cost. The ground state moves towards one electron per site, spins opposite. It never gets there completely, because a short visit to the neighbour lowers the kinetic energy. The price of the visit is U, its gain is of order t, and second-order perturbation theory sets the balance: the singlet lies 4t²/U below the triplet. That is the antiferromagnetic exchange, born out of nothing but hopping and repulsion.

<!-- c1-output -->
```text
Hubbard dimer, t = 1, half filling
     U    E0 (ED)          E0 (closed form)   J = -E0     4t^2/U
    0.0  -2.000000000000  -2.000000000000     2.0000        inf
    2.0  -1.236067977500  -1.236067977500     1.2361     2.0000
    8.0  -0.472135955000  -0.472135955000     0.4721     0.5000
   20.0  -0.198039027186  -0.198039027186     0.1980     0.2000

Two-site Anderson model, V = 0.5, symmetric point
     U    E_T - E_0 (ED)   8V^2/U     ratio
    2.0    0.6180339887   1.000000  0.618034
    8.0    0.2360679775   0.250000  0.944272
   20.0    0.0990195136   0.100000  0.990195
   40.0    0.0498756211   0.050000  0.997512

Impurity spectral weight, U = 40, V = 0.5 (poles of the Green's function)
  omega =  -20.0624   weight = 0.4972
  omega =   -0.0374   weight = 0.0028
  omega =   +0.0374   weight = 0.0028
  omega =  +20.0624   weight = 0.4972
  in the two satellites: 99.4 %, near omega = 0: 0.6 %

Without the fermion sign: 11 of 12 reference clusters unchanged
  changed: hubbard-ring4-U4   E0 -2.102748 -> -2.720566

wrote c1-two-sites-fig1.png, c1-two-sites-fig2.png, c1-two-sites-fig3.png
```

The first block shows the dimer: the code and the closed form (U − (U² + 16t²)^{1/2})/2 agree to every printed digit, and −E₀, the splitting, approaches 4t²/U from below (0.1980 against 0.2000 at U = 20).

![The four levels of the dimer's two-electron sector against U](figures/c1-two-sites-fig1.png)

## The impurity and its sea

Now make the sites different. Site 0 is the f orbital: level ε_d = −U/2, repulsion U. Site 1 is the sea: level 0, no repulsion. This is the two-site Anderson model, and the second block of the printout is its singlet-triplet splitting. As U grows it approaches 8V²/U. That is not a coincidence that happens to fit. 8V²/U is the exchange constant that Schrieffer and Wolff derived in 1966 for an impurity in an infinite sea, the constant of the Kondo problem. The two-site model already contains it, at 0.9975 of the limit for U = 40.

![Singlet-triplet splitting against 8V²/U, log scales](figures/c1-two-sites-fig2.png)

## What two sites cannot do

The third block is the impurity's spectral weight: where an electron added to or removed from the f orbital would find itself. At U = 40, 99.4 % sits in two satellites at ±U/2, the costly atomic levels. The remaining 0.6 % sits in a pair of poles at ±0.037, the scale of the exchange. In a real metal the equivalent of that small pair is the famous Kondo resonance, pinned at the Fermi level and carrying the heavy quasiparticles. With one bath orbital it cannot be a resonance: there is no continuum to broaden it into one. The two sites show where the resonance will be and how small its scale is; it takes an infinite sea (level L3) or a self-consistent one (L6) to make it.

![Pole weights at U = 40](figures/c1-two-sites-fig3.png)

## The sign that only a ring can see

Electrons are fermions. Exchanging two of them flips the sign of the state, and a program has to track that sign whenever an electron hops past another. The last block of the printout is an experiment: the sign removed on purpose, and the twelve reference clusters of the test suite recomputed. Eleven do not notice. On a chain with open ends the signs can be absorbed into the definition of the basis states, and the energies are blind to them. Only the four-site ring changes, from −2.102748 to −2.720566. There an electron can travel round the others and come back, and the sign becomes physical.

A test suite without a closed loop would have certified a wrong program. The general lesson is older than this code: a test sees only what its cases can distinguish. The suite therefore keeps the ring, and every later level must keep a case of the same kind.

## What to take from this chapter

- Exact diagonalisation of two sites reproduces the closed forms to every digit. That is what makes it the first rung.
- The exchange 4t²/U (dimer) and 8V²/U (impurity and sea) appear without being put in: hopping plus repulsion is enough.
- Two sites show where the Kondo resonance must form and how small it is, but cannot form it.
- The fermion sign is invisible until the geometry has a loop.

The rigorous version: [HF-L0-1 … 9](../../shared/canonical-equations/hf-l0-two-site-models.md). The algebra behind the closed forms is also machine-checked: [engineer 03](../engineer/en/03-formal-layer.md).
