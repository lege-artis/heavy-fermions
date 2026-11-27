"""make_golden.py -- the golden vectors of the heavy-fermions reference, levels L0 and L1.

Level L0: runs the oracle shared/physics/hf_ed.py on the L0 case list and writes

    shared/golden-vectors/l0-clusters.json   the cases and the oracle's numbers
    shared/golden-vectors/l0-clusters.dat    the same, as plain numbers for the
                                              Fortran and Pascal tests

The .dat layout (whitespace-separated, one item group per line):

    HF-L0-GOLDEN 1
    ncase
    per case:
      name                                  (one line, no blanks)
      L nel twosz
      h(1,1) .. h(1,L)   ... one row per line
      eps(1) .. eps(L)
      u(1) .. u(L)
      e0 gap
      ndim   then the ndim levels of the sector, ascending (one line)
      docc(1) .. docc(L)
      szsz(1,1) .. szsz(1,L)   ... one row per line
      npole  then npole lines: omega weight

Every case is checked for what the comparison needs: a non-degenerate ground state,
distinct poles at least 1e-6 apart, and no pole weight in the band [1e-13, 1e-8]
where the POLE_DROP threshold could decide differently in another implementation.

Level L1: runs shared/physics/hf_mf.py (unrestricted Hartree-Fock, continuum and discrete
baths) and writes l1-hartree-fock.json / .dat; the .dat layout is documented in
write_l1 below. The L0 files are not changed by the L1 part.

    python tools/make_golden.py          (from the heavy-fermions directory)

License: Apache-2.0. ASCII-only source.
"""

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "shared" / "physics"))
import hf_ed as ed  # noqa: E402
import hf_mf as mf  # noqa: E402
import numpy as np  # noqa: E402

OUT = ROOT / "shared" / "golden-vectors"


def cases():
    out = []
    for u in (0.0, 1.0, 4.0, 8.0, 20.0):
        out.append((f"hubbard-dimer-U{u:g}", ed.hubbard_dimer(1.0, u), 2, 0))
    for u in (0.0, 2.0, 8.0, 40.0):
        out.append((f"anderson-symmetric-U{u:g}", ed.anderson_two_site(-u / 2, u, 0.5), 2, 0))
    out.append(("anderson-asymmetric", ed.anderson_two_site(-1.0, 3.0, 0.4, eps_c=0.3), 2, 0))
    out.append(("hubbard-chain3-U4", ed.hubbard_chain(3, 1.0, 4.0), 3, 1))
    out.append(("hubbard-ring4-U4", ed.hubbard_chain(4, 1.0, 4.0, periodic=True), 4, 0))
    return out


def check(name, gs):
    assert gs.gap > 1e-6, f"{name}: ground-state gap {gs.gap:.2e}"
    w = [p[0] for p in gs.poles]
    assert all(b - a > 1e-6 for a, b in zip(w, w[1:])), f"{name}: poles closer than 1e-6"
    raw_weights = [a for _, a in gs.poles]
    assert not any(1e-13 <= a <= 1e-8 for a in raw_weights), f"{name}: pole weight near the drop threshold"
    assert abs(sum(raw_weights) - 1.0) < 1e-12, f"{name}: sum rule {sum(raw_weights)}"


def fmt(x):
    return repr(float(x))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    js, dat = [], ["HF-L0-GOLDEN 1"]
    cl = cases()
    dat.append(str(len(cl)))
    for name, m, nel, twosz in cl:
        gs = ed.ground_state(m, nel, twosz)
        check(name, gs)
        L = m.nsite
        js.append({"name": name, "model": {"h": m.h.tolist(), "eps": m.eps.tolist(), "u": m.u.tolist()},
                   "nel": nel, "twosz": twosz, "e0": gs.e0, "gap": gs.gap,
                   "spectrum": gs.spectrum.tolist(), "docc": gs.docc.tolist(),
                   "szsz": gs.szsz.tolist(), "poles": [list(p) for p in gs.poles]})
        dat.append(name)
        dat.append(f"{L} {nel} {twosz}")
        dat += [" ".join(fmt(x) for x in row) for row in m.h]
        dat.append(" ".join(fmt(x) for x in m.eps))
        dat.append(" ".join(fmt(x) for x in m.u))
        dat.append(f"{fmt(gs.e0)} {fmt(gs.gap)}")
        dat.append(f"{len(gs.spectrum)} " + " ".join(fmt(x) for x in gs.spectrum))
        dat.append(" ".join(fmt(x) for x in gs.docc))
        dat += [" ".join(fmt(x) for x in row) for row in gs.szsz]
        dat.append(str(len(gs.poles)))
        dat += [f"{fmt(w)} {fmt(a)}" for w, a in gs.poles]
    doc = {"schema": "hf-l0-golden/1",
           "generator": "tools/make_golden.py with shared/physics/hf_ed.py (numpy.linalg.eigh)",
           "conventions": {"mode": "2*site + spin (0 up, 1 down)", "green_mode": 0,
                           "pole_merge": ed.POLE_MERGE, "pole_drop": ed.POLE_DROP},
           "cases": js}
    (OUT / "l0-clusters.json").write_text(json.dumps(doc, indent=1) + "\n", encoding="ascii")
    (OUT / "l0-clusters.dat").write_text("\n".join(dat) + "\n", encoding="ascii")
    print(f"wrote {len(cl)} cases to {OUT / 'l0-clusters.json'} and l0-clusters.dat")


# -- level L1 ---------------------------------------------------------------------------

L1_ENERGIES = (-2.0, -0.5, 0.1, 1.5)          # F(E) is reported at these levels
L1_OMEGA = (-0.75, -0.25, 0.0, 0.25, 0.75)    # rho is reported at omega = w D (flat), w (wide)


def l1_continuum_cases():
    """(name, eps_d, U, Delta, D); D = 0: wide band."""
    return [
        ("wide-sym-U1", -0.5, 1.0, 0.5, 0.0),             # below U_c = pi Delta: non-magnetic
        ("wide-sym-U3", -1.5, 3.0, 0.5, 0.0),             # magnetic, three solutions
        ("wide-asym", -1.2, 3.0, 0.5, 0.0),
        ("wide-mixed-valence", -0.3, 1.0, 0.4, 0.0),
        ("flat-sym-U1", -0.5, 1.0, 0.5, 1.0),             # U_c(D = 1) = 1.2527 > 1: non-magnetic
        ("flat-sym-U2", -1.0, 2.0, 0.5, 1.0),
        ("flat-asym", -1.5, 2.5, 0.3, 1.0),
        ("flat-narrow-hyb", -0.5, 0.5, 0.2, 1.0),
        ("flat-wide-band", -2.0, 4.0, 0.4, 3.0),
    ]


def l1_discrete_cases():
    """(name, h, eps, U, n_up, n_dn); site 0 is the impurity."""
    v = 0.5
    star = [[0, 0.5, 0.3], [0.5, 0, 0], [0.3, 0, 0]]
    chain = [[0, 0.6, 0, 0], [0.6, 0, 0.4, 0], [0, 0.4, 0, 0.5], [0, 0, 0.5, 0]]
    return [
        ("two-site-U1", [[0, v], [v, 0]], [-0.5, 0.0], 1.0, 1, 1),      # restricted (U < 4V)
        ("two-site-U3", [[0, v], [v, 0]], [-1.5, 0.0], 3.0, 1, 1),      # m = sqrt(1 - 16V^2/U^2)
        ("two-site-U8", [[0, v], [v, 0]], [-4.0, 0.0], 8.0, 1, 1),
        ("star3-N3", star, [-2.0, -0.3, 0.4], 4.0, 2, 1),
        ("chain4-N4", chain, [-1.5, 0.2, -0.1, 0.3], 3.0, 2, 2),
        ("chain4-N3", chain, [-1.0, 0.2, -0.1, 0.3], 2.5, 2, 1),
    ]


def write_l1():
    """.dat layout (whitespace-separated):

    HF-L1-GOLDEN 1
    nq nscan
    nE  then the nE levels E (one line)
    nomega  then the nomega factors w (one line)
    ncont
    per continuum case:
      name
      eps_d U Delta D                 (D = 0: wide band)
      F(E_1) .. F(E_nE)
      U_c
      nroot
      per root: n_up n_dn gp
                then 8 numbers: s_low Z_low s_high Z_high for the up level, the same for the
                down level (zeros for the wide band)
                then nomega values rho_up(omega_k), then nomega values rho_dn(omega_k)
    ndisc
    per discrete case:
      name
      L n_up n_dn U
      h(1,1) .. h(1,L)   ... one row per line
      eps(1) .. eps(L)
      E_exact ndim        (exact ground state of the sector, level L0)
      nroot
      per root: n_up n_dn E_HF gp fgap
    """
    js_c, js_d = [], []
    dat = ["HF-L1-GOLDEN 1", f"{mf.NQ} {mf.NSCAN}",
           f"{len(L1_ENERGIES)} " + " ".join(fmt(e) for e in L1_ENERGIES),
           f"{len(L1_OMEGA)} " + " ".join(fmt(w) for w in L1_OMEGA)]
    cc = l1_continuum_cases()
    dat.append(str(len(cc)))
    for name, eps_d, u, delta, d in cc:
        b = mf.Bath(delta, d)
        sols = mf.continuum_roots(eps_d, u, b)
        assert sols and all(s.gp > 0.05 for s in sols), f"{name}: {[s.gp for s in sols]}"
        fe = [mf.occupation(e, b) for e in L1_ENERGIES]
        uc = mf.critical_u(b)
        roots = []
        dat += [name, f"{fmt(eps_d)} {fmt(u)} {fmt(delta)} {fmt(d)}", " ".join(fmt(x) for x in fe), fmt(uc), str(len(sols))]
        for s in sols:
            levels = (eps_d + u * s.n_dn, eps_d + u * s.n_up)          # E_up, E_dn
            bound = []
            for e in levels:
                if b.wide:
                    bound += [0.0, 0.0, 0.0, 0.0]
                else:
                    sl, zl, sh, zh = mf.bound_states(e, b)
                    assert min(sl, sh) > 1e-200 and min(zl, zh) > 1e-200, f"{name}: split-off state at the edge"
                    bound += [sl, zl, sh, zh]
            scale = b.d if not b.wide else 1.0
            rho = [[float(mf.spectral_density(w * scale, e, b)) for w in L1_OMEGA] for e in levels]
            roots.append({"n_up": s.n_up, "n_dn": s.n_dn, "gp": s.gp, "bound": bound, "rho_up": rho[0], "rho_dn": rho[1]})
            dat.append(f"{fmt(s.n_up)} {fmt(s.n_dn)} {fmt(s.gp)}")
            dat.append(" ".join(fmt(x) for x in bound))
            dat.append(" ".join(fmt(x) for x in rho[0] + rho[1]))
        js_c.append({"name": name, "eps_d": eps_d, "u": u, "delta": delta, "d": d, "f": fe, "u_c": uc, "roots": roots})
    dc = l1_discrete_cases()
    dat.append(str(len(dc)))
    for name, h, eps, u, n_up, n_dn in dc:
        hb = mf.DiscreteBath(h, eps, u, n_up, n_dn)
        sols = mf.discrete_solutions(hb)
        model = ed.Model(h=h, eps=eps, u=[u] + [0.0] * (len(eps) - 1))
        sec = ed.diagonalise(model, n_up + n_dn, n_up - n_dn)
        e_exact, ndim = float(sec.energies[0]), len(sec.energies)
        roots = []
        for s in sols:
            fgap = min(hb.fermi_gap(eps[0] + u * s.n_dn, n_up), hb.fermi_gap(eps[0] + u * s.n_up, n_dn))
            assert s.gp > 0.05 and fgap > 1e-3, f"{name}: gp {s.gp}, Fermi gap {fgap}"
            assert s.energy >= e_exact - 1e-12, f"{name}: HF below the exact energy"
            roots.append({"n_up": s.n_up, "n_dn": s.n_dn, "energy": s.energy, "gp": s.gp, "fgap": fgap})
        L = len(eps)
        dat += [name, f"{L} {n_up} {n_dn} {fmt(u)}"]
        dat += [" ".join(fmt(x) for x in row) for row in hb.h]
        dat.append(" ".join(fmt(x) for x in hb.eps))
        dat.append(f"{fmt(e_exact)} {ndim}")
        dat.append(str(len(roots)))
        dat += [f"{fmt(r['n_up'])} {fmt(r['n_dn'])} {fmt(r['energy'])} {fmt(r['gp'])} {fmt(r['fgap'])}" for r in roots]
        js_d.append({"name": name, "h": hb.h.tolist(), "eps": hb.eps.tolist(), "u": u, "n_up": n_up, "n_dn": n_dn,
                     "e_exact": e_exact, "ndim": ndim, "roots": roots})
    doc = {"schema": "hf-l1-golden/1",
           "generator": "tools/make_golden.py with shared/physics/hf_mf.py (numpy leggauss, numpy.linalg.eigh) and hf_ed.py",
           "nq": mf.NQ, "nscan": mf.NSCAN, "energies": list(L1_ENERGIES), "omega": list(L1_OMEGA),
           "continuum": js_c, "discrete": js_d}
    (OUT / "l1-hartree-fock.json").write_text(json.dumps(doc, indent=1) + "\n", encoding="ascii")
    (OUT / "l1-hartree-fock.dat").write_text("\n".join(dat) + "\n", encoding="ascii")
    print(f"wrote {len(cc)} continuum and {len(dc)} discrete cases to {OUT / 'l1-hartree-fock.json'} and .dat")
    for c in js_c:
        print(f"  {c['name']:22s} roots {len(c['roots'])}  m = {[round(r['n_up'] - r['n_dn'], 6) for r in c['roots']]}  gp {[round(r['gp'], 3) for r in c['roots']]}")
    for c in js_d:
        print(f"  {c['name']:22s} roots {len(c['roots'])}  E_HF {[round(r['energy'], 6) for r in c['roots']]}  E_exact {c['e_exact']:.6f}")


if __name__ == "__main__":
    main()
    write_l1()
