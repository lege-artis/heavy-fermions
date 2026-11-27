"""c1-two-sites/main.py -- the figures and numbers of shad chapter 01, "Two sites".

Computed with the level-L0 oracle shared/physics/hf_ed.py (exact diagonalisation):
  1. the Hubbard dimer: ground-state energy against U, against the closed form, and the exchange 4t^2/U;
  2. the two-site Anderson model: singlet-triplet splitting against Schrieffer-Wolff's 8V^2/U;
  3. the impurity spectral weight at U = 40: two satellites and a pair of small poles;
  4. the fermion sign removed on purpose: which of the twelve reference clusters notice.

    python main.py [--outdir DIR]      (default: docs/shad/figures)

License: Apache-2.0. ASCII-only source.
"""

import argparse
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "shared" / "physics"))
import hf_ed as ed  # noqa: E402

NAME = "c1-two-sites"


def dimer(outdir):
    print("Hubbard dimer, t = 1, half filling")
    print("     U    E0 (ED)          E0 (closed form)   J = -E0     4t^2/U")
    for u in (0.0, 2.0, 8.0, 20.0):
        gs = ed.ground_state(ed.hubbard_dimer(1.0, u), 2, 0, green=False)
        cf = ed.hubbard_dimer_e0(1.0, u)
        lim = f"{4.0 / u:9.4f}" if u > 0 else "      inf"
        print(f"  {u:5.1f}  {gs.e0:15.12f}  {cf:15.12f}  {-gs.e0:9.4f}  {lim}")
    us = np.linspace(0.0, 20.0, 81)
    levels = [ed.diagonalise(ed.hubbard_dimer(1.0, u), 2, 0).energies for u in us]
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    for k in range(4):
        ax.plot(us, [lv[k] for lv in levels], lw=1.6)
    ax.plot(us, ed.hubbard_dimer_e0(1.0, us), "k:", lw=1.0, label="closed form, ground state")
    ax.set_xlabel("U / t")
    ax.set_ylabel("energy / t")
    ax.set_title("Hubbard dimer, two electrons, S_z = 0: four levels")
    ax.legend(loc="upper left", fontsize=8)
    fig.tight_layout()
    fig.savefig(outdir / f"{NAME}-fig1.png", dpi=110)
    plt.close(fig)


def anderson(outdir):
    v = 0.5
    print()
    print("Two-site Anderson model, V = 0.5, symmetric point")
    print("     U    E_T - E_0 (ED)   8V^2/U     ratio")
    us = np.array([2.0, 8.0, 20.0, 40.0])
    for u in us:
        m = ed.anderson_two_site(-u / 2, u, v)
        e0 = ed.ground_state(m, 2, 0, green=False).e0
        et = ed.diagonalise(m, 2, 2).energies[0]
        print(f"  {u:5.1f}  {et - e0:14.10f}  {8 * v * v / u:9.6f}  {(et - e0) / (8 * v * v / u):8.6f}")
    ug = np.geomspace(0.5, 200.0, 60)
    split = [ed.diagonalise(ed.anderson_two_site(-u / 2, u, v), 2, 2).energies[0]
             - ed.ground_state(ed.anderson_two_site(-u / 2, u, v), 2, 0, green=False).e0 for u in ug]
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    ax.loglog(ug, split, "o", ms=3, label="exact diagonalisation")
    ax.loglog(ug, 8 * v * v / ug, "-", lw=1.2, label="8V^2/U (Schrieffer-Wolff)")
    ax.set_xlabel("U")
    ax.set_ylabel("singlet-triplet splitting")
    ax.set_title("Two-site Anderson model: the exchange appears")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(outdir / f"{NAME}-fig2.png", dpi=110)
    plt.close(fig)


def poles(outdir):
    u, v = 40.0, 0.5
    gs = ed.ground_state(ed.anderson_two_site(-u / 2, u, v), 2, 0)
    print()
    print("Impurity spectral weight, U = 40, V = 0.5 (poles of the Green's function)")
    for w, a in gs.poles:
        print(f"  omega = {w:+9.4f}   weight = {a:.4f}")
    sat = sum(a for w, a in gs.poles if abs(w) > 1.0)
    print(f"  in the two satellites: {100 * sat:.1f} %, near omega = 0: {100 * (1 - sat):.1f} %")
    fig, ax = plt.subplots(figsize=(6.4, 3.6))
    for w, a in gs.poles:
        ax.vlines(w, 0, a, lw=2.0)
    ax.set_xlabel("omega")
    ax.set_ylabel("weight")
    ax.set_title("U = 40: almost everything sits at +-U/2")
    fig.tight_layout()
    fig.savefig(outdir / f"{NAME}-fig3.png", dpi=110)
    plt.close(fig)


def sign_experiment():
    doc = json.loads((ROOT / "shared" / "golden-vectors" / "l0-clusters.json").read_text(encoding="ascii"))
    keep = ed._sign_below
    ed._sign_below = lambda state, mode: 1.0          # the ordering sign, removed on purpose
    try:
        changed = []
        for c in doc["cases"]:
            m = ed.Model(h=c["model"]["h"], eps=c["model"]["eps"], u=c["model"]["u"])
            e0 = ed.diagonalise(m, c["nel"], c["twosz"]).energies[0]
            if abs(e0 - c["e0"]) > 1e-9:
                changed.append((c["name"], c["e0"], e0))
    finally:
        ed._sign_below = keep
    print()
    print(f"Without the fermion sign: {len(doc['cases']) - len(changed)} of {len(doc['cases'])} reference clusters unchanged")
    for name, ref, got in changed:
        print(f"  changed: {name}   E0 {ref:.6f} -> {got:.6f}")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default=str(ROOT / "docs" / "shad" / "figures"))
    outdir = Path(ap.parse_args(argv).outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    dimer(outdir)
    anderson(outdir)
    poles(outdir)
    sign_experiment()
    print()
    print(f"wrote {NAME}-fig1.png, {NAME}-fig2.png, {NAME}-fig3.png")


if __name__ == "__main__":
    main()
