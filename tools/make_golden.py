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

Level L2: runs shared/physics/hf_kondo.py (Schrieffer-Wolff, the scaling flow, T_K) and writes
l2-kondo.json / .dat; layout in write_l2 below.

Level L3: runs shared/physics/hf_nrg.py (the NRG iteration, T chi_imp, Wilson's T_K) and writes
l3-nrg.json / .dat; layout and the measured tolerances in write_l3 below. The dynamics (the impurity spectral
function) go to l3-spectral.json / .dat, write_l3_spectral below.

Level L3 with the spin SU(2) symmetry: runs shared/physics/hf_nrg_su2.py and writes l3-su2.json / .dat
(write_l3_su2 below).

Level L4: runs shared/physics/hf_pam.py (the periodic Anderson model in the slave-boson mean field) and writes
l4-pam.json / .dat; layout and tolerances in write_l4 below.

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
import hf_kondo as kd  # noqa: E402
import hf_nrg as nrg  # noqa: E402
import hf_pam as pm  # noqa: E402
import hf_nrg_su2 as su  # noqa: E402
import hf_two_imp as ti  # noqa: E402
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


# -- level L2 ---------------------------------------------------------------------------

L2_SW = [("sw-symmetric-U2", -1.0, 2.0, 0.1), ("sw-symmetric-U1", -0.5, 1.0, 0.05),
         ("sw-near-empty", -0.5, 4.0, 0.1), ("sw-near-full", -3.0, 4.0, 0.1),
         ("sw-strong-U10", -1.0, 10.0, 0.15), ("sw-shallow", -0.2, 1.0, 0.02)]
L2_FLOW = [("flow1-g0.1", 0.1, 1, (1.0, 3.0, 5.0, 8.0)), ("flow1-g0.2", 0.2, 1, (0.5, 2.0, 4.0)),
           ("flow1-g0.05", 0.05, 1, (5.0, 10.0, 15.0)), ("flow2-g0.1", 0.1, 2, (2.0, 5.0, 10.0, 20.0)),
           ("flow2-g0.3", 0.3, 2, (1.0, 3.0, 10.0)), ("flow2-g0.05", 0.05, 2, (10.0, 20.0, 30.0))]
L2_G1 = 1.0                                   # the scaling length is reported from g0 to g1
L2_ANDERSON = [("and-U4-D0.25", 4.0, 0.25, 1.0), ("and-U10-D0.5", 10.0, 0.5, 5.0), ("and-U1-D0.05", 1.0, 0.05, 1.0)]


def write_l2():
    """.dat layout (whitespace-separated):

    HF-L2-GOLDEN 1
    nrk nq
    nsw
    per Schrieffer-Wolff case:
      name
      eps_d U V
      J  E_T-E_S  ndim        (two-site splitting by exact diagonalisation, level L0;
                               ndim = dimension of the 2Sz = 0 sector)
    nflow
    per flow case:
      name
      g0 loops nl
      l_1 .. l_nl
      g(l_1) .. g(l_nl)       (RK4, nrk steps from l = 0 for each l)
      g1 L(g0 -> g1)          (scaling length, nq-point Gauss-Legendre)
      T_K(D = 1, g0)
    nand
    per Anderson case:
      name
      U Delta D
      g  T_K1  T_K2
    """
    dat = ["HF-L2-GOLDEN 1", f"{kd.NRK} {kd.NQ}", str(len(L2_SW))]
    js_sw, js_fl, js_an = [], [], []
    for name, e, u, v in L2_SW:
        j, split = kd.sw_exchange(e, u, v), kd.two_site_splitting(e, u, v)
        ndim = len(ed.diagonalise(ed.anderson_two_site(e, u, v), 2, 0).energies)
        assert abs(split / j - 1.0) < 0.1, name
        dat += [name, f"{fmt(e)} {fmt(u)} {fmt(v)}", f"{fmt(j)} {fmt(split)} {ndim}"]
        js_sw.append({"name": name, "eps_d": e, "u": u, "v": v, "j": j, "splitting": split, "ndim": ndim})
    dat.append(str(len(L2_FLOW)))
    for name, g0, loops, ls in L2_FLOW:
        gs = [kd.flow_rk4(g0, l, loops) for l in ls]
        for l, g in zip(ls, gs):
            assert abs(g - kd.flow_exact(g0, l, loops)) < 1e-10 * g, (name, l)
        sl, tk = kd.scaling_length(g0, L2_G1, loops), kd.kondo_temperature(1.0, g0, loops)
        dat += [name, f"{fmt(g0)} {loops} {len(ls)}", " ".join(fmt(l) for l in ls), " ".join(fmt(g) for g in gs),
                f"{fmt(L2_G1)} {fmt(sl)}", fmt(tk)]
        js_fl.append({"name": name, "g0": g0, "loops": loops, "l": list(ls), "g": gs, "g1": L2_G1,
                      "scaling_length": sl, "t_k": tk})
    dat.append(str(len(L2_ANDERSON)))
    for name, u, delta, d in L2_ANDERSON:
        g = kd.anderson_coupling(u, delta, d)
        t1, t2 = kd.kondo_temperature(d, g, 1), kd.kondo_temperature(d, g, 2)
        dat += [name, f"{fmt(u)} {fmt(delta)} {fmt(d)}", f"{fmt(g)} {fmt(t1)} {fmt(t2)}"]
        js_an.append({"name": name, "u": u, "delta": delta, "d": d, "g": g, "t_k1": t1, "t_k2": t2})
    doc = {"schema": "hf-l2-golden/1",
           "generator": "tools/make_golden.py with shared/physics/hf_kondo.py (RK4, numpy leggauss) and hf_ed.py",
           "conventions": {"coupling": "J S.s, s = (1/2) c+ sigma c; g = rho0 J; l = ln(D0/D)",
                           "beta_1": "g^2", "beta_2": "g^2 - g^3/2"},
           "nrk": kd.NRK, "nq": kd.NQ, "schrieffer_wolff": js_sw, "flow": js_fl, "anderson": js_an}
    (OUT / "l2-kondo.json").write_text(json.dumps(doc, indent=1) + "\n", encoding="ascii")
    (OUT / "l2-kondo.dat").write_text("\n".join(dat) + "\n", encoding="ascii")
    print(f"wrote {len(js_sw)} Schrieffer-Wolff, {len(js_fl)} flow and {len(js_an)} Anderson cases to l2-kondo.json and .dat")


# name, eps_d, U, Gamma (on the chain), Lambda, nmax, E_max; cap NRG_CAP; small enough for the Pascal backend
L3_CASES = [
    ("kondo-symmetric", -0.15, 0.3, 0.05, 3.0, 24, 6.0),
    ("kondo-asymmetric", -0.1, 0.4, 0.04, 2.5, 22, 5.5),
    ("mixed-valence", -0.05, 0.2, 0.08, 3.0, 18, 6.0),
    ("resonant-level-U0", 0.05, 0.0, 0.1, 3.0, 16, 6.0),
]
NRG_CAP = 4000
NRG_NLOW = 8
NRG_TOL_FACTOR = 64          # tolerance = this times the largest change caused by the rounding model
NRG_SEEDS = (1, 2, 3)


def _check_cut(name, steps, emax, cap):
    """The truncation must not depend on rounding: at every step the energies next to E_max are at least 1e-6
    away from it, and no gap next to the cut is within 1e-11 of DEGEN_TOL = 1e-8 (rounding is ~1e-14 here)."""
    for st in steps:
        e, k = st.all_energies, len(st.energies)
        if k == len(e):
            continue
        assert k < cap, (name, st.n, "the cap decides")
        near = e[max(0, k - 40):min(len(e), k + 40)]
        assert np.all(np.abs(near - emax) > 1e-6), (name, st.n, "an energy within 1e-6 of E_max")
        gaps = np.diff(near)
        assert not np.any(np.abs(gaps - nrg.DEGEN_TOL) < 1e-11), (name, st.n, "a gap near DEGEN_TOL")


def _l3_numbers(c):
    name, e, u, g, lam, nmax, emax = c
    imp = nrg.run(e, u, g, lam=lam, nmax=nmax, emax=emax, cap=NRG_CAP)
    free = nrg.run(0.0, 0.0, 0.0, lam=lam, nmax=nmax, emax=emax, cap=NRG_CAP, impurity=False)
    ts, tc = nrg.impurity_susceptibility(e, u, g, lam=lam, nmax=nmax, emax=emax, cap=NRG_CAP)
    try:
        tk = nrg.kondo_temperature_wilson(ts, tc)
    except ValueError:
        tk = None
    low = [np.pad(st.all_energies[:NRG_NLOW], (0, max(0, NRG_NLOW - len(st.all_energies)))) for st in imp]
    return imp, free, ts, tc, tk, low


def write_l3():
    """.dat layout (whitespace-separated):

    HF-L3-GOLDEN 1
    ncase nlow
    per case:
      name
      eps_d U Gamma Lambda nmax E_max cap
      tol_e tol_c tol_tk        (absolute on energies, absolute on T chi_imp, relative on T_K)
      nmax + 1 lines:  n  nstates  nkept  T chi_imp(n)  E_1 .. E_nlow   (lowest energies of H_n, ground state 0)
      has_tk  T_K               (has_tk 0: T chi_imp does not cross 0.0701, T_K written as 0)

    Tolerances (doctrine C2) are measured, not assumed: the oracle is rerun with the rounding model of
    hf_nrg.ROUNDING_NOISE (each block perturbed by its backward rounding error before diagonalisation) for three
    seeds; the tolerance of a quantity is NRG_TOL_FACTOR times the largest change seen, floored at 64 eps times
    its scale. The state counts must not change under the rounding model (checked), and are compared exactly.
    """
    eps = np.finfo(float).eps
    dat = ["HF-L3-GOLDEN 1", f"{len(L3_CASES)} {NRG_NLOW}"]
    js = []
    for c in L3_CASES:
        name, e, u, g, lam, nmax, emax = c
        imp, free, ts, tc, tk, low = _l3_numbers(c)
        _check_cut(name, imp, emax, NRG_CAP)
        _check_cut(name + "/free", free, emax, NRG_CAP)
        de = dc = dt = 0.0
        for seed in NRG_SEEDS:
            nrg.ROUNDING_NOISE = np.random.default_rng(seed)
            try:
                imp2, _, _, tc2, tk2, low2 = _l3_numbers(c)
            finally:
                nrg.ROUNDING_NOISE = None
            assert [len(a.energies) for a in imp] == [len(b.energies) for b in imp2], (name, "counts move")
            de = max(de, max(np.abs(a - b).max() for a, b in zip(low, low2)))
            dc = max(dc, np.abs(tc - tc2).max())
            if tk is not None:
                dt = max(dt, abs(tk2 / tk - 1))
        tol_e = max(NRG_TOL_FACTOR * de, 64 * eps * max(emax, 1.0))
        tol_c = max(NRG_TOL_FACTOR * dc, 64 * eps)
        tol_tk = max(NRG_TOL_FACTOR * dt, 64 * eps) if tk is not None else 0.0
        dat += [name, f"{fmt(e)} {fmt(u)} {fmt(g)} {fmt(lam)} {nmax} {fmt(emax)} {NRG_CAP}",
                f"{fmt(tol_e)} {fmt(tol_c)} {fmt(tol_tk)}"]
        for st, x, lo in zip(imp, tc, low):
            dat.append(f"{st.n} {st.nstates} {len(st.energies)} {fmt(x)} " + " ".join(fmt(v) for v in lo))
        dat.append(f"{0 if tk is None else 1} {fmt(0.0 if tk is None else tk)}")
        js.append({"name": name, "eps_d": e, "u": u, "gamma": g, "lam": lam, "nmax": nmax, "emax": emax,
                   "cap": NRG_CAP, "tol_e": tol_e, "tol_c": tol_c, "tol_tk": tol_tk,
                   "sensitivity": {"energies": de, "t_chi_imp": dc, "t_k_rel": dt},
                   "nstates": [st.nstates for st in imp], "nkept": [len(st.energies) for st in imp],
                   "t_chi_imp": [float(x) for x in tc], "lowest": [[float(v) for v in lo] for lo in low],
                   "t_k": tk})
        print(f"  {name}: tol_e {tol_e:.1e} tol_c {tol_c:.1e} tol_tk {tol_tk:.1e} (sensitivities {de:.1e} {dc:.1e} {dt:.1e})")
    doc = {"schema": "hf-l3-golden/1",
           "generator": "tools/make_golden.py with shared/physics/hf_nrg.py (numpy eigh, block by block)",
           "conventions": {"chain": "Bulla et al. 2008 eqs. 32-36, flat band D = 1, V0 = sqrt(2 Gamma/pi)",
                           "scaling": "H_N = L^((N-1)/2) H, energies of H_N with ground state 0",
                           "thermodynamics": "beta_bar 0.6, all states of H_N, free chain subtracted",
                           "t_k": "Wilson: T chi_imp(T_K) = 0.0701 on the even-odd averaged curve"},
           "nlow": NRG_NLOW, "tol_factor": NRG_TOL_FACTOR, "cases": js}
    (OUT / "l3-nrg.json").write_text(json.dumps(doc, indent=1) + "\n", encoding="ascii")
    (OUT / "l3-nrg.dat").write_text("\n".join(dat) + "\n", encoding="ascii")
    print(f"wrote {len(js)} NRG cases to l3-nrg.json and .dat")


# name, eps_d, U, Gamma (on the chain), Lambda, nmax (even), E_max; the frequencies at which A is compared
L3S_CASES = [
    ("kondo-symmetric", -0.15, 0.3, 0.05, 3.0, 24, 6.0),
    ("mixed-valence", -0.05, 0.2, 0.08, 3.0, 18, 6.0),
    ("resonant-level-U0", 0.05, 0.0, 0.1, 3.0, 16, 6.0),
]
L3S_FREQ = (3e-5, 1e-3, 3e-2, 0.15)


def _l3s_numbers(c):
    name, e, u, g, lam, nmax, emax = c
    steps, om, wt = nrg.spectral_function(e, u, g, lam=lam, nmax=nmax, emax=emax, cap=NRG_CAP)
    per = [[st.ground, st.n_d] + nrg.window_sums(st, lam) for st in steps]
    a = [nrg.a_smoothed(om, wt, w, lam) for w in L3S_FREQ]
    return steps, per, float(wt.sum()), a


def _check_windows(name, steps, lam):
    """Window sums must not depend on rounding: no pole within 1e-6 of x0 or x0 L, and the ground multiplet
    separated from the next state by more than 1e-6 (its internal spread is at rounding)."""
    x0 = nrg.X_WINDOW
    for st in steps:
        for e, w in (st.particle, st.hole):
            for edge in (x0, x0 * lam):
                assert np.all(np.abs(e[w > 1e-14] - edge) > 1e-6), (name, st.n, "a pole at a window edge")
        e = st.all_energies
        assert e[st.ground - 1] < 1e-11 and (st.ground == len(e) or e[st.ground] > 1e-6), (name, st.n, "ground multiplet")


def write_l3_spectral():
    """.dat layout (whitespace-separated):

    HF-L3S-GOLDEN 1
    ncase nfreq x0 b
    per case:
      name
      eps_d U Gamma Lambda nmax E_max cap
      tol_w tol_nd tol_a        (absolute on window weights and moments, on n_d, relative on A)
      nmax + 1 lines:  n  ground  n_d  W_particle  M_particle  W_hole  M_hole
                       (ground: size of the ground multiplet; W, M: weight and first moment, in the step's units,
                        of the poles from the ground multiplet with E in [x0, x0 L))
      W_total                   (all poles of spectral_poles)
      nfreq lines:  omega  A_smoothed(omega)   (hf_nrg.a_smoothed: broadened with b, log-period average,
                                                 divided by exp(-b^2/4))

    Tolerances measured as in write_l3: NRG_TOL_FACTOR times the largest change under the rounding model, floored at
    64 eps (64 eps relative for A).
    """
    eps = np.finfo(float).eps
    dat = ["HF-L3S-GOLDEN 1", f"{len(L3S_CASES)} {len(L3S_FREQ)} {fmt(nrg.X_WINDOW)} {fmt(nrg.B_BROAD)}"]
    js = []
    for c in L3S_CASES:
        name, e, u, g, lam, nmax, emax = c
        assert nmax % 2 == 0
        steps, per, wtot, a = _l3s_numbers(c)
        _check_cut(name, steps, emax, NRG_CAP)
        _check_windows(name, steps, lam)
        dw = dn = da = 0.0
        for seed in NRG_SEEDS:
            nrg.ROUNDING_NOISE = np.random.default_rng(seed)
            try:
                steps2, per2, wtot2, a2 = _l3s_numbers(c)
            finally:
                nrg.ROUNDING_NOISE = None
            assert [x[0] for x in per] == [x[0] for x in per2], (name, "ground multiplets move")
            assert [len(s.energies) for s in steps] == [len(s.energies) for s in steps2], (name, "counts move")
            dn = max(dn, max(abs(x[1] - y[1]) for x, y in zip(per, per2)))
            dw = max(dw, max(abs(p - q) for x, y in zip(per, per2) for p, q in zip(x[2:], y[2:])), abs(wtot - wtot2))
            da = max(da, max(abs(p / q - 1) for p, q in zip(a2, a)))
        tol_w = max(NRG_TOL_FACTOR * dw, 64 * eps)
        tol_nd = max(NRG_TOL_FACTOR * dn, 64 * eps)
        tol_a = max(NRG_TOL_FACTOR * da, 64 * eps)
        dat += [name, f"{fmt(e)} {fmt(u)} {fmt(g)} {fmt(lam)} {nmax} {fmt(emax)} {NRG_CAP}",
                f"{fmt(tol_w)} {fmt(tol_nd)} {fmt(tol_a)}"]
        for st, x in zip(steps, per):
            dat.append(f"{st.n} {x[0]} " + " ".join(fmt(v) for v in x[1:]))
        dat.append(fmt(wtot))
        dat += [f"{fmt(w)} {fmt(v)}" for w, v in zip(L3S_FREQ, a)]
        js.append({"name": name, "eps_d": e, "u": u, "gamma": g, "lam": lam, "nmax": nmax, "emax": emax, "cap": NRG_CAP,
                   "tol_w": tol_w, "tol_nd": tol_nd, "tol_a": tol_a,
                   "sensitivity": {"weights": dw, "n_d": dn, "a_rel": da},
                   "steps": [{"n": st.n, "ground": x[0], "n_d": x[1], "w_particle": x[2], "m_particle": x[3],
                              "w_hole": x[4], "m_hole": x[5]} for st, x in zip(steps, per)],
                   "w_total": wtot, "a": [{"omega": w, "a": v} for w, v in zip(L3S_FREQ, a)]})
        print(f"  {name}: tol_w {tol_w:.1e} tol_nd {tol_nd:.1e} tol_a {tol_a:.1e} (sensitivities {dw:.1e} {dn:.1e} {da:.1e})")
    doc = {"schema": "hf-l3-spectral-golden/1",
           "generator": "tools/make_golden.py with shared/physics/hf_nrg.py (dynamics=True)",
           "conventions": {"poles": "from the ground multiplet of each step, averaged over it; A of spin up",
                           "patching": "steps of the last step's parity, windows [x0, x0 L) in the step's units",
                           "broadening": "logarithmic Gaussian, b; a_smoothed divides by exp(-b^2/4)"},
           "x0": nrg.X_WINDOW, "b": nrg.B_BROAD, "frequencies": list(L3S_FREQ), "cases": js}
    (OUT / "l3-spectral.json").write_text(json.dumps(doc, indent=1) + "\n", encoding="ascii")
    (OUT / "l3-spectral.dat").write_text("\n".join(dat) + "\n", encoding="ascii")
    print(f"wrote {len(js)} spectral cases to l3-spectral.json and .dat")


# name, eps_d, U, Gamma (on the chain), Lambda, nmax, E_max; cap su.NKEEP_CAP multiplets
L3SU2_CASES = [
    ("kondo-symmetric", -0.15, 0.3, 0.05, 3.0, 24, 8.0),
    ("kondo-asymmetric", -0.1, 0.4, 0.04, 2.5, 22, 7.0),
    ("mixed-valence", -0.05, 0.2, 0.08, 3.0, 18, 6.0),
    ("lambda-2", -0.15, 0.3, 0.05, 2.0, 30, 6.0),
]


def _l3su2_numbers(c):
    name, e, u, g, lam, nmax, emax = c
    imp = su.run(e, u, g, lam=lam, nmax=nmax, emax=emax)
    free = su.run(0.0, 0.0, 0.0, lam=lam, nmax=nmax, emax=emax, impurity=False)
    ts, tc = su.impurity_susceptibility(e, u, g, lam=lam, nmax=nmax, emax=emax)
    try:
        tk = nrg.kondo_temperature_wilson(ts, tc)
    except ValueError:
        tk = None
    low = [np.pad(st.all_energies[:NRG_NLOW], (0, max(0, NRG_NLOW - len(st.all_energies)))) for st in imp]
    return imp, free, ts, tc, tk, low


def write_l3_su2():
    """.dat layout (whitespace-separated):

    HF-L3SU2-GOLDEN 1
    ncase nlow cap
    per case:
      name
      eps_d U Gamma Lambda nmax E_max
      tol_e tol_c tol_tk        (absolute on energies, absolute on T chi_imp, relative on T_K)
      nmax + 1 lines:  n  nmult  nstates  nkept  T chi_imp(n)  E_1 .. E_nlow
                       (multiplets of H_n, states = sum of 2S + 1, multiplets kept; the lowest multiplet energies,
                       ground state 0, padded with 0)
      has_tk  T_K

    Tolerances as write_l3: the oracle is rerun under the rounding model of hf_nrg.ROUNDING_NOISE (which
    hf_nrg_su2 reads too) for three seeds; NRG_TOL_FACTOR times the largest change, floored at 64 eps. The
    multiplet counts must not move under the model, and are compared exactly.
    """
    eps = np.finfo(float).eps
    dat = ["HF-L3SU2-GOLDEN 1", f"{len(L3SU2_CASES)} {NRG_NLOW} {su.NKEEP_CAP}"]
    js = []
    for c in L3SU2_CASES:
        name, e, u, g, lam, nmax, emax = c
        imp, free, ts, tc, tk, low = _l3su2_numbers(c)
        _check_cut(name, imp, emax, su.NKEEP_CAP)
        _check_cut(name + "/free", free, emax, su.NKEEP_CAP)
        de = dc = dt = 0.0
        for seed in NRG_SEEDS:
            nrg.ROUNDING_NOISE = np.random.default_rng(seed)
            try:
                imp2, _, _, tc2, tk2, low2 = _l3su2_numbers(c)
            finally:
                nrg.ROUNDING_NOISE = None
            assert [len(a.energies) for a in imp] == [len(b.energies) for b in imp2], (name, "counts move")
            de = max(de, max(np.abs(a - b).max() for a, b in zip(low, low2)))
            dc = max(dc, np.abs(tc - tc2).max())
            if tk is not None:
                dt = max(dt, abs(tk2 / tk - 1))
        tol_e = max(NRG_TOL_FACTOR * de, 64 * eps * max(emax, 1.0))
        tol_c = max(NRG_TOL_FACTOR * dc, 64 * eps)
        tol_tk = max(NRG_TOL_FACTOR * dt, 64 * eps) if tk is not None else 0.0
        dat += [name, f"{fmt(e)} {fmt(u)} {fmt(g)} {fmt(lam)} {nmax} {fmt(emax)}",
                f"{fmt(tol_e)} {fmt(tol_c)} {fmt(tol_tk)}"]
        for st, x, lo in zip(imp, tc, low):
            dat.append(f"{st.n} {st.nmult} {st.nstates} {len(st.energies)} {fmt(x)} " + " ".join(fmt(v) for v in lo))
        dat.append(f"{0 if tk is None else 1} {fmt(0.0 if tk is None else tk)}")
        js.append({"name": name, "eps_d": e, "u": u, "gamma": g, "lam": lam, "nmax": nmax, "emax": emax,
                   "cap": su.NKEEP_CAP, "tol_e": tol_e, "tol_c": tol_c, "tol_tk": tol_tk,
                   "sensitivity": {"energies": de, "t_chi_imp": dc, "t_k_rel": dt},
                   "nmult": [st.nmult for st in imp], "nstates": [st.nstates for st in imp],
                   "nkept": [len(st.energies) for st in imp], "t_chi_imp": [float(x) for x in tc],
                   "lowest": [[float(v) for v in lo] for lo in low], "t_k": tk})
        print(f"  {name}: tol_e {tol_e:.1e} tol_c {tol_c:.1e} tol_tk {tol_tk:.1e} (sensitivities {de:.1e} {dc:.1e} {dt:.1e})")
    doc = {"schema": "hf-l3su2-golden/1",
           "generator": "tools/make_golden.py with shared/physics/hf_nrg_su2.py (numpy eigh, block by block)",
           "conventions": {"blocks": "charge Q and total spin S; one entry per multiplet; reduced matrix elements",
                           "chain": "as l3-nrg", "thermodynamics": "beta_bar 0.6, all multiplets of H_N weighted by 2S+1",
                           "t_k": "Wilson: T chi_imp(T_K) = 0.0701 on the even-odd averaged curve"},
           "nlow": NRG_NLOW, "tol_factor": NRG_TOL_FACTOR, "cases": js}
    (OUT / "l3-su2.json").write_text(json.dumps(doc, indent=1) + "\n", encoding="ascii")
    (OUT / "l3-su2.dat").write_text("\n".join(dat) + "\n", encoding="ascii")
    print(f"wrote {len(js)} SU(2) NRG cases to l3-su2.json and .dat")


# name, eps_f, V, n (electrons per site); D = 1
L4_CASES = [
    ("mixed-valence", -0.3, 0.3, 1.8),
    ("intermediate", -0.5, 0.4, 1.6),
    ("kondo", -0.8, 0.3, 1.8),
    ("deep-kondo", -1.2, 0.3, 1.8),
    ("kondo-low-density", -1.0, 0.25, 1.6),
    ("near-empty", 0.8, 0.2, 1.2),
]
L4_PERTURB = 4          # relative perturbation of the inputs, in units of eps, for the measured tolerances


def _l4_numbers(ef0, v, n):
    s = pm.solve(ef0, v, n)
    direct, indirect = pm.gaps(s)
    return [s.r, s.ef, s.mu, s.lam, s.n_f, pm.coherence_scale(s), pm.mass_ratio(s), direct, indirect]


L4_NAMES = ["r", "eps_f_tilde", "mu", "lambda", "n_f", "t_star", "mass_ratio", "gap_direct", "gap_indirect"]


def write_l4():
    """.dat layout (whitespace-separated):

    HF-L4-GOLDEN 1
    ncase nquantity
    per case:
      name
      eps_f V n
      r  eps_f~  mu  lambda  n_f  T*  m*/m  gap_direct  gap_indirect
      the same nine relative tolerances

    Tolerances (doctrine C2): the oracle is rerun with eps_f, V and n perturbed by up to L4_PERTURB eps (three
    seeds); the tolerance of each quantity is 64 times its largest relative change, floored at 64 eps. They carry
    the conditioning of each quantity at the solution (m*/m and T* in the deep Kondo case most).
    """
    eps = np.finfo(float).eps
    dat = ["HF-L4-GOLDEN 1", f"{len(L4_CASES)} {len(L4_NAMES)}"]
    js = []
    for name, ef0, v, n in L4_CASES:
        ref = _l4_numbers(ef0, v, n)
        worst = [0.0] * len(ref)
        for seed in NRG_SEEDS:
            rng = np.random.default_rng(seed)
            k = 1 + L4_PERTURB * eps * rng.uniform(-1, 1, 3)
            got = _l4_numbers(ef0 * k[0], v * k[1], n * k[2])
            worst = [max(w, abs(g / r - 1)) for w, g, r in zip(worst, got, ref)]
        tol = [max(64 * w, 64 * eps) for w in worst]
        dat += [name, f"{fmt(ef0)} {fmt(v)} {fmt(n)}", " ".join(fmt(x) for x in ref), " ".join(fmt(t) for t in tol)]
        js.append({"name": name, "eps_f": ef0, "v": v, "n": n, **dict(zip(L4_NAMES, ref)),
                   "tolerance_rel": dict(zip(L4_NAMES, tol))})
        print(f"  {name}: n_f {ref[4]:.6f} T* {ref[5]:.3e} m*/m {ref[6]:.3g}; worst tolerance {max(tol):.1e}")
    doc = {"schema": "hf-l4-golden/1", "generator": "tools/make_golden.py with shared/physics/hf_pam.py",
           "conventions": {"model": "periodic Anderson, U = infinity, N = 2, flat band D = 1, local V",
                           "mean_field": "slave boson b -> r, constraint n_f + r^2 = 1, lambda; fixed n per site"},
           "quantities": L4_NAMES, "cases": js}
    (OUT / "l4-pam.json").write_text(json.dumps(doc, indent=1) + "\n", encoding="ascii")
    (OUT / "l4-pam.dat").write_text("\n".join(dat) + "\n", encoding="ascii")
    print(f"wrote {len(js)} cases to l4-pam.json and .dat")


# -- level L5: two Kondo spins on a chain, the RKKY coupling, Doniach's crossing ----------------------------------

L5_CASES = [            # (name, chain length, sites, J_K); t = 1, half filling
    ("odd-1-weak", 4, (0, 1), 0.3),
    ("odd-1-strong", 4, (0, 1), 1.0),
    ("even-2-weak", 4, (0, 2), 0.3),
    ("even-2-screened", 4, (0, 2), 3.0),
    ("odd-3-mid", 4, (0, 3), 1.0),
    ("odd-3-screened", 4, (0, 3), 3.0),
]
L5_NAMES = ["e0", "spin", "s1s2", "e_singlet", "e_triplet", "j_rkky"]
L5_DONIACH = [1e-4, 1e-2, 0.1, 0.5]     # values of c; the crossing on both real branches of W
L5_PERTURB = 4


def _l5_numbers(nchain, sites, t, jk):
    r = ti.two_impurity(nchain, t, jk, sites)
    jr, jr1 = ti.rkky_chain(nchain, t, jk, sites, l1=True)
    return [r.e0, float(r.spin), r.s1s2, r.e_singlet, r.e_triplet, jr], r, jr1


def write_l5():
    """.dat layout (whitespace-separated):

    HF-L5-GOLDEN 1
    ncase nquantity
    per case:
      name
      nchain r1 r2 t J_K            (sites 0-based)
      e0  spin  s1s2  e_singlet  e_triplet  j_rkky
      the same six relative tolerances (spin: 0, compared exactly)
    ndoniach
    per Doniach case:
      c  g_c(W_-1)  g_c(W_0)  tol_rel(W_-1)  tol_rel(W_0)

    Tolerances (doctrine C2): the oracle is rerun with t and J_K perturbed by up to L5_PERTURB eps (three seeds);
    the tolerance is 64 times the largest relative change, floored by the rounding scale of each quantity divided by
    its modulus: 64 eps S sqrt(n) for the energies (S = 2t + J_K, n the dimension of the 2Sz = 0 sector, the bound of
    an eigenvalue computed by rotations), the same over the gap to the next level for <S_1 . S_2> (an eigenvector),
    and 64 eps times the sum of the moduli of the terms of J_RKKY. The Doniach crossings: 64 times the relative change
    under c perturbed by L5_PERTURB eps, floored at 64 eps.
    """
    eps = np.finfo(float).eps
    t = 1.0
    dat = ["HF-L5-GOLDEN 1", f"{len(L5_CASES)} {len(L5_NAMES)}"]
    js = []
    for name, nchain, sites, jk in L5_CASES:
        ref, r, jr1 = _l5_numbers(nchain, sites, t, jk)
        worst = [0.0] * len(ref)
        for seed in NRG_SEEDS:
            rng = np.random.default_rng(seed)
            k = 1 + L5_PERTURB * eps * rng.uniform(-1, 1, 2)
            got, _, _ = _l5_numbers(nchain, sites, t * k[0], jk * k[1])
            worst = [max(w, abs(g - x) / abs(x)) if x != 0 else max(w, abs(g)) for w, g, x in zip(worst, got, ref)]
        scale = 64 * eps * (2 * t + jk) * np.sqrt(r.ndim0)
        floors = [scale / abs(ref[0]), 0.0, scale / r.gap0 / abs(ref[2]), scale / abs(ref[3]), scale / abs(ref[4]),
                  64 * eps * jr1 / abs(ref[5])]
        tol = [0.0 if i == 1 else max(64 * w, f, 64 * eps) for i, (w, f) in enumerate(zip(worst, floors))]
        dat += [name, f"{nchain} {sites[0]} {sites[1]} {fmt(t)} {fmt(jk)}",
                " ".join(fmt(x) for x in ref), " ".join(fmt(x) for x in tol)]
        js.append({"name": name, "nchain": nchain, "sites": list(sites), "t": t, "j_k": jk,
                   **dict(zip(L5_NAMES, ref)), "tolerance_rel": dict(zip(L5_NAMES, tol))})
        print(f"  {name}: S={int(ref[1])} <S1.S2>={ref[2]:+.4f} J_RKKY={ref[5]:+.3e}; worst tolerance {max(tol):.1e}")
    dat.append(str(len(L5_DONIACH)))
    jd = []
    for c in L5_DONIACH:
        g = [ti.doniach_crossing(c, -1), ti.doniach_crossing(c, 0)]
        worst = [0.0, 0.0]
        for seed in NRG_SEEDS:
            rng = np.random.default_rng(seed)
            cc = c * (1 + L5_PERTURB * eps * rng.uniform(-1, 1))
            got = [ti.doniach_crossing(cc, -1), ti.doniach_crossing(cc, 0)]
            worst = [max(w, abs(a / b - 1)) for w, a, b in zip(worst, got, g)]
        tol = [max(64 * w, 64 * eps) for w in worst]
        dat.append(" ".join(fmt(x) for x in [c, *g, *tol]))
        jd.append({"c": c, "g_c": g[0], "g_c_second": g[1], "tolerance_rel": tol})
    doc = {"schema": "hf-l5-golden/1", "generator": "tools/make_golden.py with shared/physics/hf_two_imp.py",
           "conventions": {"model": "two Kondo spins on an open tight-binding chain, half filling, t = 1",
                           "rkky": "second order in J_K from the orbitals of the chain (HF-L5-2)",
                           "doniach": "T_K = D exp(-1/g) against T_RKKY = c D g^2 (HF-L5-4)"},
           "quantities": L5_NAMES, "cases": js, "doniach": jd}
    (OUT / "l5-two-impurities.json").write_text(json.dumps(doc, indent=1) + "\n", encoding="ascii")
    (OUT / "l5-two-impurities.dat").write_text("\n".join(dat) + "\n", encoding="ascii")
    print(f"wrote {len(js)} cases and {len(jd)} Doniach crossings to l5-two-impurities.json and .dat")


if __name__ == "__main__":
    main()
    write_l1()
    write_l2()
    write_l3()
    write_l3_spectral()
    write_l3_su2()
    write_l4()
    write_l5()
