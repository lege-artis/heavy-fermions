"""c3-kondo-logarithm/main.py -- the figures and numbers of shad chapter 03, "The Kondo logarithm".

Computed with the level-L2 oracle shared/physics/hf_kondo.py and, for the exact two-site splitting, the
level-L0 oracle hf_ed.py:
  1. Schrieffer-Wolff against the two-site model: the exchange J, and the error that falls as V^2;
  2. the scaling flow of the coupling at one and two loops, and Kondo's logarithm as its first correction;
  3. the Kondo temperature from the Anderson parameters U and Delta.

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
import hf_kondo as kd  # noqa: E402

NAME = "c3-kondo-logarithm"


def exchange(outdir):
    print("Two sites against Schrieffer-Wolff: J = 2V^2 (1/(-eps_d) + 1/(eps_d + U))")
    print("  eps_d     U      V        E_T - E_S (exact)   J (Schrieffer-Wolff)   1 - exact/J")
    rows = [(-1.0, 2.0), (-0.5, 4.0), (-3.0, 4.0)]
    for e, u in rows:
        for v in (0.2, 0.1, 0.05):
            d, j = kd.two_site_splitting(e, u, v), kd.sw_exchange(e, u, v)
            print(f"  {e:5.1f}  {u:5.1f}  {v:5.2f}    {d:.10f}       {j:.10f}         {1 - d / j:.3e}")
    fig, ax = plt.subplots(figsize=(6.0, 4.2))
    vs = np.geomspace(0.005, 0.3, 30)
    for e, u in rows:
        err = [1 - kd.two_site_splitting(e, u, v) / kd.sw_exchange(e, u, v) for v in vs]
        ax.loglog(vs, err, marker=".", label=f"eps_d = {e:g}, U = {u:g}")
    ax.loglog(vs, 4 * vs ** 2, "k--", lw=0.8, label="slope 2 (error ~ V^2)")
    ax.set_xlabel("hybridisation V")
    ax.set_ylabel("1 - (E_T - E_S) / J_SW")
    ax.set_title("Schrieffer-Wolff is second order in V")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(outdir / f"{NAME}-fig1.png", dpi=110)
    plt.close(fig)


def flow(outdir):
    g0 = 0.1
    print()
    print(f"Scaling of the coupling, g0 = rho0 J = {g0}, l = ln(D0/D)")
    print("     l    one loop g     two loops g    Kondo series g0 + g0^2 l + g0^3 l^2")
    for l in (1.0, 3.0, 5.0, 8.0, 9.5):
        print(f"  {l:4.1f}    {kd.flow_exact(g0, l, 1):.8f}     {kd.flow_exact(g0, l, 2):.8f}     "
              f"{kd.kondo_series(g0, l, 1):.8f}")
    print(f"  one loop diverges at l = 1/g0 = {1 / g0:.1f}; two loops end at the truncation fixed point g = 2")
    print(f"  T_K (one loop) = D0 exp(-1/g0) = {kd.kondo_temperature(1.0, g0, 1):.4e} D0;"
          f" two loops: {kd.kondo_temperature(1.0, g0, 2):.4e} D0")
    ls = np.linspace(0.0, 9.8, 400)
    fig, ax = plt.subplots(figsize=(6.0, 4.2))
    ax.semilogy(ls, [kd.flow_exact(g0, l, 1) for l in ls], label="one loop: g0/(1 - g0 l)")
    ls2 = np.linspace(0.0, 40.0, 400)
    ax.semilogy(ls2, [kd.flow_exact(g0, l, 2) for l in ls2], label="two loops: stops at g = 2")
    ax.semilogy(ls, [kd.kondo_series(g0, l, 1) for l in ls], "k:", label="Kondo series to g0^3")
    ax.axvline(1 / g0, color="grey", lw=0.6)
    ax.set_xlim(0, 40)
    ax.set_ylim(0.08, 30)
    ax.set_xlabel("l = ln(D0/D)")
    ax.set_ylabel("coupling g = rho0 J")
    ax.set_title("The coupling grows as the band is narrowed")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(outdir / f"{NAME}-fig2.png", dpi=110)
    plt.close(fig)


def temperature(outdir):
    d, delta = 1.0, 0.1
    print()
    print(f"From the Anderson parameters, symmetric point, flat band D = {d}, Delta = {delta}")
    print("  U/Delta   g = 8 Delta/(pi U)   T_K/D (one loop)   T_K/D (two loops)   exponent pi U/(8 Delta)")
    for r in (4.0, 8.0, 12.0, 16.0, 20.0):
        u = r * delta
        g = kd.anderson_coupling(u, delta, d)
        print(f"  {r:6.1f}    {g:.6f}             {kd.kondo_temperature(d, g, 1):.4e}         "
              f"{kd.kondo_temperature(d, g, 2):.4e}          {math.pi * u / (8 * delta):.4f}")
    rs = np.linspace(2.0, 24.0, 200)
    fig, ax = plt.subplots(figsize=(6.0, 4.2))
    for loops, style in ((1, "-"), (2, "--")):
        ax.semilogy(rs, [kd.kondo_temperature(d, kd.anderson_coupling(r * delta, delta, d), loops) for r in rs],
                    style, label=f"{'one loop' if loops == 1 else 'two loops'}")
    ax.set_xlabel("U / Delta")
    ax.set_ylabel("T_K / D")
    ax.set_title("T_K = D exp(-pi U / (8 Delta)) x prefactor")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(outdir / f"{NAME}-fig3.png", dpi=110)
    plt.close(fig)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default=str(ROOT / "docs" / "shad" / "figures"))
    outdir = Path(ap.parse_args(argv).outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    exchange(outdir)
    flow(outdir)
    temperature(outdir)
    print()
    print(f"wrote {NAME}-fig1.png, {NAME}-fig2.png, {NAME}-fig3.png")


if __name__ == "__main__":
    main()
