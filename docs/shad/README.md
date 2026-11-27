# Just Shad's Guide to the Heavy-Fermion Galaxy

The story-first documentation tier of lege-artis/heavy-fermions. It tells the physics of heavy electrons as a story, for readers who want to see why an electron can act several hundred times heavier than it is, and how a calculation earns the right to be believed. Every "the model does X" is one link away from its rigorous statement in the canonical tier.

## Chapters

| # | Title | Status | Adds |
|---|---|---|---|
| 00 | [Prologue](00-prologue.md) | v0.1.0 | What this is and is not, how to read it |
| 01 | [Two sites](01-two-sites.md) | v0.1.0 | Exact solution of the smallest clusters; the exchange 8V²/U appears; the fermion sign that only a ring can see |
| 02 | [The mean-field moment](02-the-mean-field-moment.md) | v0.1.0 | Anderson's criterion, what a finite band does to it, and the half of the exchange the mean field misses |
| 03+ | The Kondo logarithm | queued | Where the exchange goes when the sea is infinite |

## Example scripts

The figures of each chapter are rendered by a script in [`../../examples/shad/`](../../examples/shad/):

- [`c1-two-sites/main.py`](../../examples/shad/c1-two-sites/main.py) → `figures/c1-two-sites-fig{1,2,3}.png`
- [`c2-mean-field-moment/main.py`](../../examples/shad/c2-mean-field-moment/main.py) → `figures/c2-mean-field-moment-fig{1,2,3}.png`

Each runs on its own with `python main.py` (Python 3.11+, NumPy, Matplotlib; a few seconds) and computes everything with the Python reference in [`shared/physics/`](../../shared/physics/).

## License

This tier is **CC-BY-SA-4.0**, like the rest of `docs/`. The example scripts in `examples/shad/` are **Apache-2.0**, like the code.

## Cross-references

- Engineer tier (how to run it, what it computes, how): [`../engineer/en/`](../engineer/en/00-quick-start.md)
- Canonical tier (the equations): [`../../shared/canonical-equations/`](../../shared/canonical-equations/)
