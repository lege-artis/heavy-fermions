"""c5-heavy-bands/main.py -- the figures and numbers of shad chapter 05, "Heavy bands".

Computed with the level-L4 oracle shared/physics/hf_pam.py (the periodic Anderson model in the slave-boson mean
field, U = infinity, two spin states, a flat band of half-width 1):
  1. the two hybridised bands, the renormalised f level, the Fermi level and the gap, for one case in the Kondo
     regime, on the scale of the band and close to the Fermi level;
  2. from mixed valence to the Kondo limit: n_f, the coherence scale T*, the mass m*/m, against eps_f;
  3. the lattice scale against the scale of a single impurity in the same mean field, against the number of
     conduction electrons per site.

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
import hf_pam as pm  # noqa: E402

NAME = "c5-heavy-bands"
V, N = 0.3, 1.8                            # hybridisation, electrons per site
EPS_F = (-0.3, -0.5, -0.8, -1.0, -1.2)     # the printout
SHOW = -0.8                                # the band structure of figure 1


def tk_lattice(ef0, v, n):
    mu0 = n - 2.0
    return (1 + mu0) * math.exp(-(mu0 - ef0) / v ** 2)


def bands(outdir):
    s = pm.solve(SHOW, V, N)
    eps = np.linspace(-1, 1, 4001)
    lo, hi = pm.bands(eps, s.ef, s.vt)
    direct, indirect = pm.gaps(s)
    fig, axs = plt.subplots(1, 2, figsize=(8.4, 4.0))
    for ax, zoom in zip(axs, (False, True)):
        ax.plot(eps, lo, color="C0", label="lower band E-")
        ax.plot(eps, hi, color="C1", label="upper band E+")
        ax.plot(eps, eps, color="grey", lw=0.6, ls=":", label="bare band")
        ax.axhline(s.ef, color="C3", lw=0.8, ls="--", label="renormalised f level")
        ax.axhline(s.mu, color="k", lw=0.8, label="Fermi level")
        ax.axvline(N - 1, color="grey", lw=0.5)                 # eps*: the Fermi level of the lower band
        ax.set_xlabel("bare band energy eps / D")
        if zoom:
            top, bottom = float(pm.bands(1.0, s.ef, s.vt)[0]), float(pm.bands(-1.0, s.ef, s.vt)[1])
            ax.axhspan(top, bottom, color="C3", alpha=0.12, lw=0, label="indirect gap")
            ax.set_ylim(s.mu - 1.5 * indirect, s.ef + 1.5 * indirect)
            ax.set_title("near the Fermi level: heavy band and gap")
            ax.legend(fontsize=7, loc="lower right")
        else:
            ax.set_ylabel("E / D")
            ax.set_title(f"eps_f = {SHOW}, V = {V}, n = {N}")
            ax.legend(fontsize=7, loc="upper left")
    fig.tight_layout()
    fig.savefig(outdir / f"{NAME}-fig1.png", dpi=110)
    plt.close(fig)
    print(f"Band structure at eps_f = {SHOW}: eps_f~ - mu = {s.ts:.3e}, direct gap {direct:.4f}, "
          f"indirect gap {indirect:.3e}")


def regimes(outdir):
    print()
    print(f"From mixed valence to the Kondo limit, V = {V}, n = {N} (T_K^lat = (D + mu_0) exp(-(mu_0 - eps_f)/(2 rho V^2)))")
    print("  eps_f    n_f       r        T* / D       m*/m        m*/m T*   T*/T_K^lat")
    for ef0 in EPS_F:
        s = pm.solve(ef0, V, N)
        m = pm.mass_ratio(s)
        print(f"  {ef0:5.1f}   {s.n_f:.5f}   {s.r:.4f}   {s.ts:.4e}   {m:10.4g}   {m * s.ts:.4f}    "
              f"{s.ts / tk_lattice(ef0, V, N):.4f}")
    grid = np.linspace(-1.4, 0.4, 91)
    sols = [pm.solve(e, V, N) for e in grid]
    fig, ax = plt.subplots(figsize=(6.0, 4.2))
    ax.semilogy(grid, [s.ts for s in sols], label="coherence scale T* / D")
    ax.semilogy(grid, [pm.mass_ratio(s) for s in sols], label="mass m*/m")
    ax.semilogy(grid, [tk_lattice(e, V, N) for e in grid], ls="--", color="grey", lw=0.8,
                label="Kondo limit T_K^lat")
    ax2 = ax.twinx()
    ax2.plot(grid, [s.n_f for s in sols], color="C2", lw=0.8)
    ax2.set_ylabel("n_f (green)")
    ax2.set_ylim(0, 1.05)
    ax.set_ylim(1e-7, 1e7)
    ax.set_xlabel("bare f level eps_f / D")
    ax.set_title("Deeper level: one f electron per site, heavier quasiparticles")
    ax.legend(fontsize=7, loc="upper right")
    fig.tight_layout()
    fig.savefig(outdir / f"{NAME}-fig2.png", dpi=110)
    plt.close(fig)


def lattice_against_impurity(outdir):
    print()
    print("Lattice against one impurity in the same mean field, deep level (Delta~ = pi rho V~^2 of the impurity)")
    print("  n_c    eps_f   T* (lattice)   Delta~ (impurity)   T*/Delta~   sqrt(n_c/(2 - n_c))")
    rows = []
    for nc, ef0 in ((0.9, -1.7), (0.7, -1.7), (0.5, -1.7), (0.3, -1.7)):
        n = nc + 1.0
        t = pm.solve(ef0, V, n).ts
        dt = pm.impurity_solve(ef0, V, n - 2.0)[3]
        rows.append((nc, t / dt))
        print(f"  {nc:.1f}   {ef0:5.1f}   {t:.4e}     {dt:.4e}          {t / dt:.4f}      "
              f"{math.sqrt(nc / (2 - nc)):.4f}")
    x = np.linspace(0.02, 1.98, 200)
    fig, ax = plt.subplots(figsize=(6.0, 4.2))
    ax.plot(x, np.sqrt(x / (2 - x)), color="grey", label="sqrt(n_c/(2 - n_c))")
    ax.plot([r[0] for r in rows], [r[1] for r in rows], "o", color="C0", label="computed, deep level")
    ax.axhline(1.0, color="grey", lw=0.5, ls=":")
    ax.set_xlim(0, 2)
    ax.set_ylim(0, 3)
    ax.set_xlabel("conduction electrons per site n_c")
    ax.set_ylabel("T* (lattice) / T_K (impurity)")
    ax.set_title("The lattice scale lies below the impurity scale for n_c < 1")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(outdir / f"{NAME}-fig3.png", dpi=110)
    plt.close(fig)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default=str(ROOT / "docs" / "shad" / "figures"))
    outdir = Path(ap.parse_args(argv).outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    bands(outdir)
    regimes(outdir)
    lattice_against_impurity(outdir)
    print()
    print(f"wrote {NAME}-fig1.png, {NAME}-fig2.png, {NAME}-fig3.png")


if __name__ == "__main__":
    main()
