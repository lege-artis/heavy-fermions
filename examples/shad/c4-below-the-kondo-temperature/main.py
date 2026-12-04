"""c4-below-the-kondo-temperature/main.py -- the figures and numbers of shad chapter 04, "Below the Kondo
temperature".

Computed with the level-L3 oracle shared/physics/hf_nrg.py (Wilson's numerical renormalisation group), for the
symmetric Anderson model with U = 0.3 in a flat band of half-width 1 and three hybridisation widths Gamma:
  1. T chi_imp(T): free orbital (1/8), free moment (1/4), screened (0); Wilson's T_K against Haldane's form;
  2. the same curves against T/T_K: one curve below the moment's plateau;
  3. the spectral function at T = 0: the Kondo resonance at the Fermi level and the satellites at +-U/2;
     Friedel's sum rule.

    python main.py [--outdir DIR]      (default: docs/shad/figures)

License: Apache-2.0. ASCII-only source.
"""

import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "shared" / "physics"))
import hf_nrg as nrg  # noqa: E402

NAME = "c4-below-the-kondo-temperature"
LAM, EMAX, U = 3.0, 8.0, 0.3
RATIOS = (6, 10, 14)                 # U / Gamma
NMAX = 42


def haldane(u, g):
    return np.sqrt(u * g / 2) * np.exp(-np.pi * u / (8 * g) + np.pi * g / (2 * u))


def thermodynamics(outdir):
    print(f"Symmetric Anderson model, U = {U}, flat band D = 1, Lambda = {LAM:g}, E_max = {EMAX:g}")
    print("  U/Gamma   Gamma     T_K (Wilson)   T_H (Haldane)   T_K/T_H   T chi_imp at T = 1e-1, 1e-2, 10 T_K, 1e-2 T_K")
    curves = []
    for r in RATIOS:
        g = U / r
        ts, tc = nrg.impurity_susceptibility(-U / 2, U, g * nrg.a_lambda(LAM), lam=LAM, nmax=NMAX, emax=EMAX)
        t, c = nrg.averaged(ts, tc)
        tk = nrg.kondo_temperature_wilson(ts, tc)
        at = lambda x: float(np.interp(np.log(x), np.log(t[::-1]), c[::-1]))  # noqa: E731
        print(f"  {r:5d}    {g:.4f}    {tk:.3e}      {haldane(U, g):.3e}       {tk / haldane(U, g):.3f}     "
              f"{at(1e-1):.4f}  {at(1e-2):.4f}  {at(10 * tk):.4f}  {at(1e-2 * tk):.4f}")
        curves.append((r, t, c, tk))
    fig, ax = plt.subplots(figsize=(6.0, 4.2))
    for r, t, c, tk in curves:
        line, = ax.semilogx(t, c, label=f"U/Gamma = {r}")
        ax.plot([tk], [nrg.TK_LEVEL], "o", color=line.get_color(), ms=4)
    ax.axhline(0.25, color="grey", lw=0.6, ls="--")
    ax.axhline(0.125, color="grey", lw=0.6, ls=":")
    ax.set_xlim(1e-9, 1.0)
    ax.set_xlabel("temperature T / D")
    ax.set_ylabel("T chi_imp")
    ax.set_title("From the free orbital (1/8) toward the moment (1/4), screened below T_K")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(outdir / f"{NAME}-fig1.png", dpi=110)
    plt.close(fig)
    fig, ax = plt.subplots(figsize=(6.0, 4.2))
    for r, t, c, tk in curves:
        ax.semilogx(t / tk, c, label=f"U/Gamma = {r}")
    ax.set_xlim(1e-4, 1e3)
    ax.set_xlabel("T / T_K")
    ax.set_ylabel("T chi_imp")
    ax.set_title("Below the plateau, one curve: T_K is the only scale")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(outdir / f"{NAME}-fig2.png", dpi=110)
    plt.close(fig)


def spectral(outdir):
    print()
    print("Spectral function at T = 0 (pi Gamma A(omega), A of one spin); Friedel: pi Gamma A(0) = sin^2(pi n_d/2)")
    print("  U/Gamma   n_d      pi Gamma A(0)   sin^2(pi n_d/2)   half-width / T_H   total weight")
    fig, ax = plt.subplots(figsize=(6.0, 4.2))
    w = np.geomspace(1e-7, 1.0, 160)
    for r in RATIOS:
        g = U / r
        th = haldane(U, g)
        steps, om, wt = nrg.spectral_function(-U / 2, U, g * nrg.a_lambda(LAM), lam=LAM, nmax=NMAX, emax=EMAX)
        a = np.array([nrg.a_smoothed(om, wt, x, LAM) for x in w]) * np.pi * g
        a0 = np.pi * g * nrg.a_smoothed(om, wt, 1e-3 * th, LAM)
        half = w[np.argmax(a < a0 / 2)]
        nd = steps[-1].n_d
        print(f"  {r:5d}    {nd:.4f}   {a0:.4f}          {np.sin(np.pi * nd / 2) ** 2:.4f}            "
              f"{half / th:.2f}              {wt.sum():.3f}")
        ax.semilogx(w, a, label=f"U/Gamma = {r}")
    ax.axvline(U / 2, color="grey", lw=0.6, ls="--")
    ax.set_xlabel("omega / D (positive side; A is symmetric here)")
    ax.set_ylabel("pi Gamma A(omega)")
    ax.set_title("The Kondo resonance at the Fermi level; satellites near U/2")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(outdir / f"{NAME}-fig3.png", dpi=110)
    plt.close(fig)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default=str(ROOT / "docs" / "shad" / "figures"))
    outdir = Path(ap.parse_args(argv).outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    thermodynamics(outdir)
    spectral(outdir)
    print()
    print(f"wrote {NAME}-fig1.png, {NAME}-fig2.png, {NAME}-fig3.png")


if __name__ == "__main__":
    main()
