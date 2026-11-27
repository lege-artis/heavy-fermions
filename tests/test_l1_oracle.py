"""test_l1_oracle.py -- the Python oracle of level L1 (hf_mf.py) against closed forms,
against independent routes to the same numbers, and against the exact results of L0.

Canonical tier: shared/canonical-equations/hf-l1-anderson-hartree-fock.md.
  HF-L1-3  wide band: F(E) = 1/2 - arctan(E/Delta)/pi, from the quadrature
  HF-L1-5  symmetric point: U_c = pi Delta; U(m) = 2 Delta tan(pi m/2)/m; the limits;
           Anderson's phase boundary U = pi Delta/sin^2(pi n0)
  HF-L1-6  flat band: sum rule, real-axis occupation = imaginary-axis occupation,
           split-off states, D -> infinity limit
  HF-L1-7  finite-band critical U: U_c(D) = pi Delta (1 - 2 Delta/(pi D)) + O((Delta/D)^2 ln(D/Delta))
  HF-L1-8  discrete bath: variational bound E_UHF >= E_exact (L0), equality at U = 0
  HF-L1-9  two-site closed forms: U_c = 4V, m = sqrt(1 - 16V^2/U^2), E = -U/2 - 4V^2/U;
           HF recovers half of the exchange 8V^2/U; the moment is an artefact of the
           broken symmetry, the local moment <m_z^2> is not

License: Apache-2.0. ASCII-only source.
"""

import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "shared" / "physics"))
import hf_ed as ed  # noqa: E402
import hf_mf as mf  # noqa: E402

integrate = pytest.importorskip("scipy.integrate")
pytestmark = pytest.mark.filterwarnings("ignore::scipy.integrate.IntegrationWarning")

TOL = 1e-12


# -- HF-L1-3: the quadrature against the closed form ------------------------------------------

@pytest.mark.parametrize("delta", [0.02, 0.2, 0.5, 3.0])
def test_wide_band_occupation_closed_form(delta):
    for e in np.linspace(-40.0, 40.0, 161):
        assert mf.occupation(e, mf.Bath(delta)) == pytest.approx(mf.wide_occupation(e, delta), abs=4e-15)
        h = 1e-5 * max(1.0, abs(e))
        fd = (mf.wide_occupation(e + h, delta) - mf.wide_occupation(e - h, delta)) / (2 * h)
        assert mf.occupation_slope(e, mf.Bath(delta)) == pytest.approx(fd, rel=1e-7, abs=1e-12)


@pytest.mark.parametrize("d", [0.5, 1.0, 4.0, 30.0])
def test_flat_band_quadrature_against_adaptive(d):
    """The NQ-point rule against scipy's adaptive quadrature of the same integral, up to
    D/Delta = 600 (NQ = 160: below 1e-15 there; NQ = 96 would give 1.5e-12)."""
    for delta in (0.05, 0.3, 1.0):
        b = mf.Bath(delta, d)
        for e in (-3.0, -0.7, -0.05, 0.2, 1.1, 6.0):
            f = lambda nu: 1.0 / ((nu + (2 * delta / np.pi) * np.arctan(d / nu)) ** 2 + e * e)  # noqa: E731
            pts = [0.0, 1.0, d / 10, d, 10 * d, np.inf]
            ref = 0.5 - (e / np.pi) * sum(integrate.quad(f, lo, hi, epsabs=1e-17, epsrel=1e-15, limit=500)[0]
                                          for lo, hi in zip(pts, pts[1:]))
            assert mf.occupation(e, b) == pytest.approx(ref, abs=1e-14)


# -- HF-L1-5: the symmetric point and the phase boundary, wide band ---------------------------

@pytest.mark.parametrize("delta", [0.1, 0.5, 2.0])
def test_wide_critical_u_is_pi_delta(delta):
    assert mf.critical_u(mf.Bath(delta)) == pytest.approx(np.pi * delta, rel=1e-14)


@pytest.mark.parametrize("m", [0.1, 0.3, 0.5, 0.7, 0.9, 0.99])
def test_wide_symmetric_moment_parametric(m):
    """At U = U(m) the self-consistency returns m: three solutions, the up one first."""
    delta = 0.4
    u = mf.wide_u_of_moment(m, delta)
    sols = mf.continuum_roots(-u / 2, u, mf.Bath(delta))
    assert len(sols) == 3
    assert sols[0].moment == pytest.approx(m, abs=TOL)
    assert sols[1].moment == pytest.approx(0.0, abs=TOL) and sols[1].n_up == pytest.approx(0.5, abs=TOL)
    assert sols[2].moment == pytest.approx(-m, abs=TOL)
    assert sols[0].n_up + sols[0].n_dn == pytest.approx(1.0, abs=TOL)


def test_wide_symmetric_limits():
    delta = 0.5
    uc = np.pi * delta
    assert len(mf.continuum_roots(-0.49 * uc, 0.98 * uc, mf.Bath(delta))) == 1
    for eta in (1e-2, 1e-3):              # near U_c: m^2 = 3 (u - 1) pi^2/(... )
        u = uc * (1 + eta)
        m = mf.continuum_roots(-u / 2, u, mf.Bath(delta))[0].moment
        x = u / (2 * delta)                    # m = (2/pi) arctan(x m) -> m^2 ~ 3 (2x/pi - 1) pi/(2 x^3)
        approx = np.sqrt(3 * (2 * x / np.pi - 1) * np.pi / (2 * x ** 3))
        assert m == pytest.approx(approx, rel=2 * eta)
    for u in (30.0, 100.0):                 # large U: m = 1 - 4 Delta/(pi U) + O(1/U^2)
        m = mf.continuum_roots(-u / 2, u, mf.Bath(delta))[0].moment
        assert abs(m - (1 - 4 * delta / (np.pi * u))) < 4 * (delta / u) ** 2


@pytest.mark.parametrize("n0", [0.2, 0.35, 0.5, 0.65, 0.8])
def test_wide_phase_boundary(n0):
    """Anderson's boundary: one solution just below it, three just above, and on it the
    non-magnetic occupation is n0."""
    delta = 0.5
    uc, eps_d = mf.wide_phase_boundary(n0, delta)
    assert mf.wide_occupation(eps_d + uc * n0, delta) == pytest.approx(n0, abs=TOL)
    assert len(mf.continuum_roots(eps_d, 0.98 * uc, mf.Bath(delta))) == 1
    assert len(mf.continuum_roots(eps_d, 1.02 * uc, mf.Bath(delta))) == 3


# -- HF-L1-6: flat band ------------------------------------------------------------------------

@pytest.mark.parametrize("delta,d", [(0.1, 1.0), (0.3, 1.0), (0.8, 1.0), (0.5, 3.0)])
def test_flat_band_sum_rule_and_two_routes(delta, d):
    """Total weight 1 = in-band continuum + two split-off states; the occupation from the
    real axis (continuum below 0 + the lower split-off state) equals the imaginary-axis F(E)."""
    b = mf.Bath(delta, d)
    for e in (-0.9 * d, -0.3, 0.0, 0.25, 0.9 * d):
        sl, zl, sh, zh = mf.bound_states(e, b)
        assert sl > 0 and sh > 0 and 0 < zl < 1 and 0 < zh < 1
        lo, hi = _in_band_weight(e, b)
        assert lo + hi + zl + zh == pytest.approx(1.0, abs=1e-11)
        assert lo + zl == pytest.approx(mf.occupation(e, b), abs=1e-11)


def _in_band_weight(e, b):
    """Weight of the in-band continuum below and above 0. Near the band edges rho falls
    off only like 1/ln^2: the edges are integrated in the variable y = -ln(D - |omega|)."""
    rho = lambda w: mf.spectral_density(w, e, b)  # noqa: E731
    cut = 1e-3 * b.d
    q = lambda f, a, z: integrate.quad(f, a, z, epsabs=1e-16, epsrel=1e-14, limit=500)[0]  # noqa: E731
    edge_hi = lambda y: rho(b.d - np.exp(-y)) * np.exp(-y)     # noqa: E731
    edge_lo = lambda y: rho(-b.d + np.exp(-y)) * np.exp(-y)    # noqa: E731
    y0, y1 = -np.log(cut), -np.log(4 * np.finfo(float).eps * b.d)   # beyond y1, D - e^-y rounds to D
    lo = q(edge_lo, y0, y1) + q(rho, -b.d + cut, 0.0)
    hi = q(rho, 0.0, b.d - cut) + q(edge_hi, y0, y1)
    return lo, hi


def test_bound_state_is_a_pole():
    """omega_b = D + s solves omega - E - Lambda(omega) = 0 outside the band;
    Z = 1/(1 - Lambda'(omega_b))."""
    b = mf.Bath(0.4, 1.0)
    for e in (-1.5, -0.2, 0.3, 2.0):
        _, _, s, z = mf.bound_states(e, b)
        lam = lambda s_: (b.delta / np.pi) * np.log((2 * b.d + s_) / s_)  # noqa: E731
        assert (b.d + s) - e - lam(s) == pytest.approx(0.0, abs=1e-12 * max(1, abs(e)))
        h = 1e-6 * s
        dlam = (lam(s + h) - lam(s - h)) / (2 * h)
        assert z == pytest.approx(1.0 / (1.0 - dlam), rel=1e-8)


def test_flat_band_tends_to_wide_band():
    delta, e = 0.3, 0.4
    errs = [abs(mf.occupation(e, mf.Bath(delta, d)) - mf.wide_occupation(e, delta)) for d in (10.0, 100.0, 1000.0)]
    assert errs[0] > errs[1] > errs[2] and errs[2] < 2e-4
    assert errs[1] / errs[2] == pytest.approx(10.0, rel=0.05)      # first order in Delta/D


# -- HF-L1-7: finite-band critical U --------------------------------------------------------------

def test_finite_band_critical_u():
    delta = 0.5
    prev = 0.0
    for r in (2.0, 10.0, 100.0, 1000.0):
        uc = mf.critical_u(mf.Bath(delta, r * delta))
        assert prev < uc < np.pi * delta                   # below Anderson's value, rising with D
        prev = uc
        rest = uc - np.pi * delta * (1 - 2 / (np.pi * r))
        if r >= 100:
            assert abs(rest) < 2 * np.pi * delta * np.log(r) / r ** 2


@pytest.mark.parametrize("delta,d", [(0.5, 1.0), (0.3, 1.0)])
def test_finite_band_critical_u_is_the_threshold(delta, d):
    b = mf.Bath(delta, d)
    uc = mf.critical_u(b)
    assert len(mf.continuum_roots(-0.49 * uc, 0.98 * uc, b)) == 1
    assert len(mf.continuum_roots(-0.51 * uc, 1.02 * uc, b)) == 3


# -- HF-L1-8: discrete bath against the exact ground state of L0 -------------------------------

def _discrete(h, eps, u, n_up, n_dn):
    return mf.DiscreteBath(h, eps, u, n_up, n_dn), ed.Model(h=h, eps=eps, u=[u] + [0.0] * (len(eps) - 1))


def _random_cases():
    rng = np.random.default_rng(20261120)
    out = []
    for _ in range(12):
        nsite = int(rng.integers(2, 5))
        h = np.zeros((nsite, nsite))
        for j in range(1, nsite):
            h[0, j] = h[j, 0] = rng.uniform(0.2, 0.8)
        for j in range(1, nsite - 1):
            h[j, j + 1] = h[j + 1, j] = rng.uniform(0.0, 0.6)
        u = rng.uniform(0.0, 6.0)
        eps = np.concatenate([[rng.uniform(-u, 0.5)], rng.uniform(-1.0, 1.0, nsite - 1)])
        n_up = int(rng.integers(1, nsite + 1))
        n_dn = int(rng.integers(max(0, n_up - 1), n_up + 1))
        out.append(_discrete(h, eps, u, n_up, n_dn))
    return out


@pytest.mark.parametrize("case", _random_cases())
def test_discrete_hf_is_a_variational_bound(case):
    """Every UHF solution is a Slater determinant in the sector (N, 2Sz): its energy is
    not below the exact ground state of that sector."""
    hb, model = case
    exact = ed.diagonalise(model, hb.n_up + hb.n_dn, hb.n_up - hb.n_dn).energies[0]
    sols = mf.discrete_solutions(hb)
    assert sols
    for s in sols:
        assert s.energy >= exact - 1e-12


def test_discrete_hf_is_exact_at_u0():
    h = [[0, 0.5, 0.3], [0.5, 0, 0.4], [0.3, 0.4, 0]]
    hb, model = _discrete(h, [-0.2, 0.1, -0.4], 0.0, 2, 1)
    exact = ed.diagonalise(model, 3, 1).energies[0]
    (s,) = mf.discrete_solutions(hb)
    assert s.energy == pytest.approx(exact, abs=TOL)


# -- HF-L1-9: two sites in closed form; what Hartree-Fock gets right and wrong --------------------

@pytest.mark.parametrize("u", [0.5, 1.0, 1.5, 2.5, 4.0, 8.0, 20.0, 60.0])
def test_two_site_closed_forms(u):
    v = 0.5
    hb = mf.DiscreteBath([[0, v], [v, 0]], [-u / 2, 0.0], u, 1, 1)
    sols = mf.discrete_solutions(hb)
    assert sols[0].moment == pytest.approx(mf.two_site_moment(u, v), abs=1e-11)
    assert sols[0].energy == pytest.approx(mf.two_site_energy(u, v), abs=TOL * max(1, u))
    assert len(sols) == (3 if u > mf.two_site_critical_u(v) else 1)


@pytest.mark.parametrize("u", [8.0, 20.0, 60.0])
def test_two_site_half_the_exchange(u):
    """Triplet -U/2 (one determinant: HF exact); UHF -U/2 - 4V^2/U; exact singlet
    -U/2 - 8V^2/U + O(V^4/U^3): Hartree-Fock recovers half of the exchange J = 8V^2/U."""
    v = 0.5
    triplet = ed.diagonalise(ed.anderson_two_site(-u / 2, u, v), 2, 2).energies[0]
    singlet = ed.anderson_symmetric_e0(u, v)
    uhf = mf.two_site_energy(u, v)
    assert triplet == pytest.approx(-u / 2, abs=TOL * u)
    assert (triplet - uhf) / (triplet - singlet) == pytest.approx(0.5, abs=8 * (v / u) ** 2)


@pytest.mark.parametrize("u", [3.0, 8.0, 40.0, 200.0])
def test_two_site_moment_is_an_artefact(u):
    """The exact ground state is a non-degenerate singlet, so <Sz_d> = 0 by symmetry
    (S^2 = 0); UHF breaks the symmetry (m > 0). The local moment <m_z^2> = 4 <Sz_d^2> is
    real in both. At large U Hartree-Fock overestimates it: exact 1 - <m_z^2> -> 16 V^2/U^2,
    UHF 8 V^2/U^2 (it keeps half of the charge fluctuation, as it keeps half of the exchange);
    just above U_c = 4V it underestimates it (U = 3: 0.778 against 0.800)."""
    v = 0.5
    model = ed.anderson_two_site(-u / 2, u, v)
    gs = ed.ground_state(model, 2, 0, green=False)
    triplet = ed.diagonalise(model, 2, 2).energies[0]
    assert gs.gap > 1e-9 and gs.e0 < triplet - 1e-9               # singlet below the triplet
    assert gs.szsz[0, 1] == pytest.approx(-gs.szsz[0, 0], abs=1e-12)   # total Sz^2 = 0 in this state
    s = mf.discrete_solutions(mf.DiscreteBath([[0, v], [v, 0]], [-u / 2, 0.0], u, 1, 1))[0]
    assert s.moment > 0.7
    m2_exact = 4.0 * gs.szsz[0, 0]
    m2_hf = mf.hf_local_moment_sq(s.n_up, s.n_dn)
    if u >= 8.0:
        assert m2_hf > m2_exact
    if u >= 40.0:
        assert (1 - m2_exact) / (16 * v * v / u ** 2) == pytest.approx(1.0, abs=100 * (v / u) ** 2)
        assert (1 - m2_hf) / (8 * v * v / u ** 2) == pytest.approx(1.0, abs=1e-12)


# -- golden vectors: the oracle reproduces what it wrote -----------------------------------------

def test_golden_l1_regression():
    path = ROOT / "shared" / "golden-vectors" / "l1-hartree-fock.json"
    doc = json.loads(path.read_text(encoding="ascii"))
    assert doc["nq"] == mf.NQ and doc["nscan"] == mf.NSCAN
    for c in doc["continuum"]:
        b = mf.Bath(c["delta"], c["d"])
        sols = mf.continuum_roots(c["eps_d"], c["u"], b)
        assert len(sols) == len(c["roots"])
        for s, r in zip(sols, c["roots"]):
            assert s.n_up == pytest.approx(r["n_up"], abs=1e-13) and s.n_dn == pytest.approx(r["n_dn"], abs=1e-13)
        assert mf.critical_u(b) == pytest.approx(c["u_c"], rel=1e-14)
    for c in doc["discrete"]:
        hb = mf.DiscreteBath(c["h"], c["eps"], c["u"], c["n_up"], c["n_dn"])
        sols = mf.discrete_solutions(hb)
        assert [s.energy for s in sols] == pytest.approx([r["energy"] for r in c["roots"]], abs=1e-13)
