"""c2-mean-field-moment/main.py -- the figures and numbers of shad chapter 02, "The mean-field moment".

Computed with the level-L1 oracle shared/physics/hf_mf.py (unrestricted Hartree-Fock) and, for the exact
two-site energies, the level-L0 oracle hf_ed.py:
  1. the moment of the wide-band impurity against U/(pi Delta), and the closed form U(m);
  2. the threshold U_c for a band of finite half-width D;
  3. the spectral density of a narrow band: the moment that lives outside the band;
  4. two sites: Hartree-Fock against the exact energy, and the half of the exchange it keeps.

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
import hf_ed as ed  # noqa: E402
import hf_mf as mf  # noqa: E402

NAME = "c2-mean-field-moment"


def moment(outdir):
    delta = 0.5
    uc = np.pi * delta
    print(f"Wide band, Delta = {delta}, symmetric point: U_c = pi Delta = {uc:.6f}")
    print("  U/U_c    m (self-consistent)   U(m) closed form / U")
    for f in (0.9, 1.2, 2.0, 4.0, 10.0):
        u = f * uc
        sols = mf.continuum_roots(-u / 2, u, mf.Bath(delta))
        if len(sols) == 1:
            print(f"  {f:5.1f}   0 (one solution, non-magnetic)")
            continue
        m = sols[0].moment
        print(f"  {f:5.1f}   {m:.10f}         {mf.wide_u_of_moment(m, delta) / u:.12f}")
    print()
    print("Finite band of half-width D: the threshold")
    print("  D/Delta   U_c/(pi Delta)   first order 1 - 2Delta/(pi D)")
    for r in (2, 10, 100):
        print(f"  {r:6d}    {mf.critical_u(mf.Bath(delta, r * delta)) / uc:.6f}         {1 - 2 / (np.pi * r):.6f}")
    ms = np.linspace(0.01, 0.995, 120)
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    ax.plot(mf.wide_u_of_moment(ms, delta) / uc, ms, "-", lw=1.6, label="wide band, U(m) closed form")
    for d, mk in ((1.0, "s"), (5.0, "^")):
        b = mf.Bath(delta, d)
        xs, ys = [], []
        for f in np.linspace(0.7, 5.0, 18):
            u = f * uc
            xs.append(f)
            ys.append(mf.continuum_roots(-u / 2, u, b)[0].moment)
        ax.plot(xs, ys, mk, ms=4, label=f"flat band D/Delta = {d / delta:g}")
    ax.axvline(1.0, color="k", lw=0.6, ls=":")
    ax.set_xlim(0.0, 5.2)
    ax.set_xlabel("U / (pi Delta)")
    ax.set_ylabel("moment m = n_up - n_down")
    ax.set_title("The Hartree-Fock moment switches on")
    ax.legend(fontsize=8, loc="lower right")
    fig.tight_layout()
    fig.savefig(outdir / f"{NAME}-fig1.png", dpi=110)
    plt.close(fig)


def split_off(outdir):
    b = mf.Bath(0.5, 1.0)
    s = mf.continuum_roots(-1.0, 2.0, b)[0]
    e_up, e_dn = -1.0 + 2.0 * s.n_dn, -1.0 + 2.0 * s.n_up
    print()
    print("Flat band D = 1, Delta = 0.5, U = 2 (symmetric point)")
    print(f"  n_up = {s.n_up:.6f}, n_down = {s.n_dn:.6f}, levels E_up = {e_up:+.6f}, E_down = {e_dn:+.6f}")
    for label, e in (("up", e_up), ("down", e_dn)):
        sl, zl, sh, zh = mf.bound_states(e, b)
        print(f"  {label:4s} below the band: omega = -1 - {sl:.3e}, weight {zl:.4f};"
              f" above: omega = 1 + {sh:.3e}, weight {zh:.4f}")
    w = np.linspace(-0.999, 0.999, 801)
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    for label, e, col in (("up", e_up, "C0"), ("down", e_dn, "C3")):
        ax.plot(w, mf.spectral_density(w, e, b), color=col, lw=1.4, label=f"spin {label}, in the band")
        sl, zl, sh, zh = mf.bound_states(e, b)
        ax.vlines([-1 - sl - 0.02, 1 + sh + 0.02], 0, [zl, zh], color=col, lw=3, alpha=0.7)
    ax.axvspan(-1, 1, color="0.92", zorder=0)
    ax.set_xlim(-1.4, 1.4)
    ax.set_xlabel("omega (band from -D to D shaded)")
    ax.set_ylabel("spectral density;  bars: weight of the split-off states")
    ax.set_title("A narrow band: the majority weight leaves the band")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(outdir / f"{NAME}-fig2.png", dpi=110)
    plt.close(fig)


def two_sites(outdir):
    v = 0.5
    print()
    print("Two sites, V = 0.5: triplet, Hartree-Fock, exact singlet")
    print("     U    E_T       E_UHF       E_exact     (E_T - E_UHF)/(E_T - E_exact)")
    for u in (3.0, 8.0, 20.0, 60.0):
        et = -u / 2
        hb = mf.DiscreteBath([[0, v], [v, 0]], [-u / 2, 0.0], u, 1, 1)
        euhf = mf.discrete_solutions(hb)[0].energy
        eex = ed.anderson_symmetric_e0(u, v)
        print(f"  {u:5.1f}  {et:8.3f}  {euhf:10.6f}  {eex:10.6f}  {(et - euhf) / (et - eex):.4f}")
    us = np.linspace(0.2, 12.0, 60)
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    ax.plot(us, [ed.anderson_symmetric_e0(u, v) + u / 2 for u in us], lw=1.6, label="exact singlet")
    ax.plot(us, [mf.two_site_energy(u, v) + u / 2 for u in us], lw=1.6, label="unrestricted Hartree-Fock")
    ax.axhline(0.0, color="k", lw=1.0, label="triplet")
    ax.axvline(4 * v, color="k", lw=0.6, ls=":")
    ax.set_xlabel("U")
    ax.set_ylabel("energy + U/2")
    ax.set_title("Two sites: the mean field keeps half of the exchange")
    ax.legend(fontsize=8, loc="lower right")
    fig.tight_layout()
    fig.savefig(outdir / f"{NAME}-fig3.png", dpi=110)
    plt.close(fig)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default=str(ROOT / "docs" / "shad" / "figures"))
    outdir = Path(ap.parse_args(argv).outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    moment(outdir)
    split_off(outdir)
    two_sites(outdir)
    print()
    print(f"wrote {NAME}-fig1.png, {NAME}-fig2.png, {NAME}-fig3.png")


if __name__ == "__main__":
    main()
