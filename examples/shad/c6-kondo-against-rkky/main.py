"""c6-kondo-against-rkky/main.py -- the figures and numbers of shad chapter 06, "Kondo against RKKY".

Computed with the level-L5 oracle shared/physics/hf_two_imp.py (two Kondo spins on an open tight-binding chain of
six sites at half filling, exact diagonalisation; the RKKY coupling of the same chain at second order in J_K;
Doniach's comparison of the two scales):
  1. the spin correlation <S_1 . S_2> of the two moments against J_K, for odd and even distance;
  2. the singlet-triplet splitting of the pair against the RKKY coupling at weak J_K;
  3. Doniach's diagram: T_K and T_RKKY against g = rho J_K, and the crossing g_c against the constant c.

    python main.py [--outdir DIR]      (default: docs/shad/figures)

License: Apache-2.0. ASCII-only source.
"""

import argparse
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "shared" / "physics"))
import hf_two_imp as ti  # noqa: E402

NAME = "c6-kondo-against-rkky"
L, T = 6, 1.0                                       # chain sites, hopping
PAIRS = ((1, 2), (1, 3), (1, 4))                    # distance 1, 2, 3
WEAK = 0.02                                         # J_K of the first printout
SCREEN = (0.05, 0.5, 1.0, 2.0, 4.0, 10.0)           # J_K of the second printout
C_SHOW = 0.1                                        # the constant of the Doniach figure
C_TABLE = (1e-4, 1e-2, 0.1, 0.5)


def sign_rule():
    print(f"Two Kondo spins on an open chain of {L} sites at half filling, J_K = {WEAK} t")
    print("  sites   distance   ground spin   <S1.S2>    E_T - E_S     J_RKKY       ratio")
    for a, b in PAIRS + ((0, 5),):
        r = ti.two_impurity(L, T, WEAK, (a, b))
        j = ti.rkky_chain(L, T, WEAK, (a, b))
        split = r.e_triplet - r.e_singlet
        print(f"  ({a},{b})      {b - a}           {r.spin}         {r.s1s2:+.4f}   {split:+.4e}   {j:+.4e}   "
              f"{split / j:.4f}")


def screening(outdir):
    print()
    print("Kondo screening: <S1.S2> against J_K / t")
    print("  sites   " + "".join(f"{j:>9g}" for j in SCREEN))
    for a, b in PAIRS:
        vals = [ti.two_impurity(L, T, j, (a, b)).s1s2 for j in SCREEN]
        print(f"  ({a},{b})   " + "".join(f"{v:+9.4f}" for v in vals))
    r = ti.two_impurity(L, T, 100.0, (0, 5))
    print(f"  J_K = 100 t, sites (0,5): E_0 / J_K = {r.e0 / 100.0:.4f}  (two local singlets: -1.5)")
    grid = np.logspace(-1.3, 1.3, 14)
    fig, ax = plt.subplots(figsize=(6.0, 4.2))
    for (a, b), col in zip(PAIRS, ("C0", "C1", "C2")):
        ax.semilogx(grid, [ti.two_impurity(L, T, j, (a, b)).s1s2 for j in grid], "o-", ms=3, color=col,
                    label=f"sites ({a},{b}), distance {b - a}")
    ax.axhline(-0.75, color="grey", lw=0.6, ls=":")
    ax.axhline(0.25, color="grey", lw=0.6, ls=":")
    ax.axhline(0.0, color="grey", lw=0.6)
    ax.text(0.055, -0.72, "singlet pair: -3/4", fontsize=7)
    ax.text(0.055, 0.27, "triplet pair: +1/4", fontsize=7)
    ax.set_xlabel("Kondo coupling J_K / t")
    ax.set_ylabel("<S1 . S2>")
    ax.set_ylim(-0.85, 0.4)
    ax.set_title(f"Two moments on {L} sites: RKKY pair, then Kondo screening")
    ax.legend(fontsize=7, loc="upper right")
    fig.tight_layout()
    fig.savefig(outdir / f"{NAME}-fig1.png", dpi=110)
    plt.close(fig)


def rkky_limit(outdir):
    grid = np.logspace(-2, 0.5, 8)
    fig, ax = plt.subplots(figsize=(6.0, 4.2))
    for (a, b), col in zip(PAIRS, ("C0", "C1", "C2")):
        split = []
        for j in grid:
            r = ti.two_impurity(L, T, j, (a, b))
            split.append(abs(r.e_triplet - r.e_singlet))
        fine = np.logspace(-2, 0.5, 60)
        ax.loglog(fine, [abs(ti.rkky_chain(L, T, j, (a, b))) for j in fine], color=col, lw=0.8)
        kind = "AF" if (b - a) % 2 else "FM"
        ax.loglog(grid, split, "o", ms=4, color=col, label=f"distance {b - a} ({kind}): exact |E_T - E_S|")
    ax.plot([], [], color="grey", lw=0.8, label="lines: |J_RKKY|, second order in J_K")
    ax.set_xlabel("Kondo coupling J_K / t")
    ax.set_ylabel("singlet-triplet splitting / t")
    ax.set_title("At weak coupling the splitting is the RKKY coupling")
    ax.legend(fontsize=7, loc="upper left")
    fig.tight_layout()
    fig.savefig(outdir / f"{NAME}-fig2.png", dpi=110)
    plt.close(fig)


def doniach(outdir):
    print()
    print("Doniach's crossing T_K = D exp(-1/g) = T_RKKY = c D g^2:  g_c = -1/(2 W(-sqrt(c)/2))")
    print("  c        g_c (W_-1)   g_c (bisection)   second crossing (W_0)")
    for c in C_TABLE:
        g = ti.doniach_crossing(c)
        print(f"  {c:<7g}  {g:.6f}     {ti.doniach_crossing_bisect(c, 1e-3, 0.5):.6f}          "
              f"{ti.doniach_crossing(c, branch=0):.4f}")
    print(f"  no crossing for c > 4/e^2 = {4 / math.e ** 2:.4f}")
    fig, axs = plt.subplots(1, 2, figsize=(8.8, 4.0))
    ax = axs[0]
    g = np.linspace(0.02, 0.6, 400)
    gc = ti.doniach_crossing(C_SHOW)
    ax.semilogy(g, ti.t_kondo(g), color="C0", label="T_K = D exp(-1/g)")
    ax.semilogy(g, ti.t_rkky(g, C_SHOW), color="C3", label=f"T_RKKY = c D g^2, c = {C_SHOW}")
    ax.axvline(gc, color="k", lw=0.8, ls="--")
    ax.axvspan(0.02, gc, color="C3", alpha=0.08, lw=0)
    ax.axvspan(gc, 0.5, color="C0", alpha=0.08, lw=0)
    ax.text(0.04, 3e-2, "moments order\n(RKKY wins)", fontsize=7)
    ax.text(gc + 0.02, 1e-6, "moments screened\n(Kondo wins)", fontsize=7)
    ax.set_xlim(0.02, 0.6)
    ax.set_ylim(1e-8, 1)
    ax.set_xlabel("dimensionless coupling g = rho J_K")
    ax.set_ylabel("energy scale / D")
    ax.set_title(f"Doniach's diagram: g_c = {gc:.4f}")
    ax.legend(fontsize=7, loc="lower right")
    ax = axs[1]
    cs = np.logspace(-6, math.log10(4 / math.e ** 2 * (1 - 1e-12)), 200)
    ax.semilogx(cs, [ti.doniach_crossing(c) for c in cs], color="C0", label="g_c, branch W_-1")
    ax.semilogx(cs, [ti.doniach_crossing(c, branch=0) for c in cs], color="grey", ls="--",
                label="second crossing, branch W_0")
    ax.axvline(4 / math.e ** 2, color="k", lw=0.6, ls=":")
    ax.axhline(0.5, color="grey", lw=0.5)
    ax.set_ylim(0, 2)
    ax.set_xlabel("constant c of the RKKY scale")
    ax.set_ylabel("crossing coupling g")
    ax.set_title("The crossing exists for c <= 4/e^2")
    ax.legend(fontsize=7, loc="upper left")
    fig.tight_layout()
    fig.savefig(outdir / f"{NAME}-fig3.png", dpi=110)
    plt.close(fig)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default=str(ROOT / "docs" / "shad" / "figures"))
    outdir = Path(ap.parse_args(argv).outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    sign_rule()
    screening(outdir)
    rkky_limit(outdir)
    doniach(outdir)
    print()
    print(f"wrote {NAME}-fig1.png, {NAME}-fig2.png, {NAME}-fig3.png")


if __name__ == "__main__":
    main()
