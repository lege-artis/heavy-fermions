# Just Shad's Guide to the Heavy-Fermion Galaxy

The story-first documentation tier of lege-artis/heavy-fermions. It tells the physics of heavy electrons as a story, for readers who want to see why an electron can act several hundred times heavier than it is, and how a calculation earns the right to be believed. Every "the model does X" is one link away from its rigorous statement in the canonical tier.

## Chapters

| # | Title | Status | Adds |
|---|---|---|---|
| 00 | [Prologue](00-prologue.md) | v0.1.0 | What this is and is not, how to read it |
| 01 | [Two sites](01-two-sites.md) | v0.1.0 | Exact solution of the smallest clusters; the exchange 8V²/U appears; the fermion sign that only a ring can see |
| 02 | [The mean-field moment](02-the-mean-field-moment.md) | v0.1.0 | Anderson's criterion, what a finite band does to it, and the half of the exchange the mean field misses |
| 03 | [The Kondo logarithm](03-the-kondo-logarithm.md) | v0.2.0 | Schrieffer–Wolff's exchange, the coupling that grows as the band is narrowed, Kondo's logarithm and the Kondo temperature |
| 04 | [Below the Kondo temperature](04-below-the-kondo-temperature.md) | v0.2.0 | Wilson's numerical renormalisation group: the moment screened, T_K as the only scale, the Kondo resonance and Friedel's sum rule |
| 05 | [Heavy bands](05-heavy-bands.md) | v0.3.0 | The periodic Anderson model in the slave-boson mean field: two bands and the hybridisation gap, the large Fermi surface, the mass as the inverse of the coherence scale, the lattice scale against the impurity's |
| 06 | [Kondo against RKKY](06-kondo-against-rkky.md) | v0.4.0 | Two moments on a chain: the RKKY pair and its sign, Kondo screening of both, and Doniach's crossing of the two scales by Lambert's W |
| 07+ | The lattice in dynamical mean field | queued | Level L6 |

## Example scripts

The figures of each chapter are rendered by a script in [`../../examples/shad/`](../../examples/shad/):

- [`c1-two-sites/main.py`](../../examples/shad/c1-two-sites/main.py) → `figures/c1-two-sites-fig{1,2,3}.png`
- [`c2-mean-field-moment/main.py`](../../examples/shad/c2-mean-field-moment/main.py) → `figures/c2-mean-field-moment-fig{1,2,3}.png`
- [`c3-kondo-logarithm/main.py`](../../examples/shad/c3-kondo-logarithm/main.py) → `figures/c3-kondo-logarithm-fig{1,2,3}.png`
- [`c4-below-the-kondo-temperature/main.py`](../../examples/shad/c4-below-the-kondo-temperature/main.py) → `figures/c4-below-the-kondo-temperature-fig{1,2,3}.png`
- [`c5-heavy-bands/main.py`](../../examples/shad/c5-heavy-bands/main.py) → `figures/c5-heavy-bands-fig{1,2,3}.png`
- [`c6-kondo-against-rkky/main.py`](../../examples/shad/c6-kondo-against-rkky/main.py) → `figures/c6-kondo-against-rkky-fig{1,2,3}.png`

Each runs on its own with `python main.py` (Python 3.11+, NumPy, Matplotlib; a few seconds, chapters 04 and 05 about ten, chapter 06 under a minute) and computes everything with the Python reference in [`shared/physics/`](../../shared/physics/).

## License

This tier is **CC-BY-SA-4.0**, like the rest of `docs/`. The example scripts in `examples/shad/` are **Apache-2.0**, like the code.

## Cross-references

- Engineer tier (how to run it, what it computes, how): [`../engineer/en/`](../engineer/en/00-quick-start.md)
- Canonical tier (the equations): [`../../shared/canonical-equations/`](../../shared/canonical-equations/)
