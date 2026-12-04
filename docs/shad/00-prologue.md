# Just Shad's Guide to the Heavy-Fermion Galaxy

> *placeholder for the heavy-fermions icon — one electron, visibly overweight, refusing to move faster than the lattice it sits in*

*License: CC-BY-SA-4.0 (text); the example scripts are Apache-2.0.*

## What this is

There are metals in which the electrons behave as though they were several hundred times heavier than an electron is. Nobody has added anything to them. The electrons have the same charge and the same mass they have everywhere else. What has changed is the company they keep: a lattice of atoms each carrying a small, stubborn magnetic moment, and conduction electrons that cannot pass one of those moments without being briefly caught by it. Caught often enough, an electron moves as if it were dragging something. Specific heat, magnetic susceptibility and resistivity all say the same thing: heavy.

The full theory of how this happens is not finished. It is one of the places in physics where a well-posed model, written down in 1961, still has a frontier sixty years later. This guide does not try to reach the frontier in one jump. It climbs towards it the way the code does: from models small enough to solve exactly, one rung at a time, with every number checked before the next rung is trusted.

**Don't panic** if "Hamiltonian" and "Green's function" are not yet words you own. Each chapter introduces what it uses, and the rigorous statement is always one link away in the [canonical tier](../../shared/canonical-equations/).

What you need to bring:

- curiosity about why an electron can act heavy;
- willingness to read a plot of energy levels;
- a Python interpreter with NumPy and Matplotlib, if you want to run the code (optional, and more fun);
- about 20 minutes per chapter;
- no quantum many-body course.

## What this is *not*

It is not the canonical reference: anywhere this guide says "the model does X", the derivation is in the canonical tier. It is not the engineer's manual: building, running and checking the code is the [engineer tier](../engineer/en/00-quick-start.md). And it is not yet about real materials. The first rungs of the ladder have two sites, or one impurity in an idealised band. They are chosen because their answers are known exactly, so that the code can be checked against them before it is pointed at anything unknown.

## How to use this guide

| Chapter | Status | The new thing |
|---|---|---|
| [1 — Two sites](01-two-sites.md) | v0.1.0 | The smallest cluster with a magnetic moment and a sea to screen it; the exchange appears; the fermion sign that only a ring can see |
| [2 — The mean-field moment](02-the-mean-field-moment.md) | v0.1.0 | Anderson's 1961 criterion for a local moment, what a finite band does to it, and the half of the story that the mean field gets wrong |
| [3 — The Kondo logarithm](03-the-kondo-logarithm.md) | v0.2.0 | Where the exchange of chapter 1 goes when the sea is infinite, and the temperature at which it becomes strong |
| [4 — Below the Kondo temperature](04-below-the-kondo-temperature.md) | v0.2.0 | Wilson's chain of energy shells; the moment screened, T_K as the only scale, the resonance at the Fermi level |
| 5 onward — The lattice | queued | Many impurities in one sea: the heavy bands |

Each chapter has three figures and a script under [`../../examples/shad/`](../../examples/shad/) that renders them and prints the numbers the chapter quotes. The test suite runs the scripts and compares the printout with the chapter, line by line.

## One idea to carry through

A model earns trust by hitting a number that was known before the code was run. Every chapter here ends with such a number, and with the place where the model stops being right. In this subject the second part matters as much as the first. The mean field of chapter 2 produces a magnetic moment with confidence, and the exact solution of chapter 1 says that moment is not there.
