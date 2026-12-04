"""test_l4_oracle.py -- level L4 of the heavy-fermions reference: the periodic Anderson model in the slave-boson
mean field (shared/physics/hf_pam.py), against what can be computed independently.

Canonical tier: shared/canonical-equations/hf-l4-pam.md (HF-L4-1 .. 8).

  * the closed forms in the band energy E against Gauss-Legendre in eps with the 2 x 2 eigenvectors at each node;
  * the saddle point against the mean-field energy E(r, lambda), differentiated numerically;
  * Luttinger's theorem: the Fermi surface counts the f electrons;
  * the mass m*/m three ways: the closed form, the slope of the dispersion, 1/(1 - f weight);
  * the Kondo limit: T* -> (D + mu_0) exp(-(mu_0 - eps_f)/(2 rho V^2)), m*/m -> D/T*;
  * the single impurity in the same mean field (occupations on the imaginary axis against the real axis), its
    Kondo scale sqrt(D^2 - mu^2) exp(...), and the ratio of the lattice to the impurity scale, sqrt(n_c/(2 - n_c)).

Measured (2026-11-30): closed forms against quadrature to 1e-14 (5e-13 in the deep Kondo case, 1000 nodes); T*/T_K^lat = 0.908, 0.989, 0.9987, 0.99995 for
eps_f = -0.8, -1.0, -1.2, -1.5 (V = 0.3, n = 1.8); m*/m up to 10^7. Impurity: the two routes agree to 1e-13 (n_f) and
4e-14 (hybridisation) once the tails are added; Delta~/T_K^imp = 1.00003 at eps_f = -1.2 (V = 0.25, n = 1.6);
T*/Delta~ = 0.81645 against sqrt(0.8/1.2) = 0.81650 at eps_f = -1.5 (V = 0.3, n = 1.8).

License: Apache-2.0. ASCII-only source.
"""

import math
import random
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "shared" / "physics"))
import hf_pam as pm  # noqa: E402

CASES = [(-0.5, 0.4, 1.6), (-0.3, 0.3, 1.8), (-0.7, 0.5, 1.5), (-0.4, 0.3, 1.9), (-1.0, 0.3, 1.8), (0.1, 0.3, 1.4)]


def test_bands_solve_the_two_by_two_problem():
    rng = random.Random(3)
    for _ in range(50):
        eps, ef, vt = rng.uniform(-1, 1), rng.uniform(-1, 1), rng.uniform(1e-3, 0.5)
        lo, hi = pm.bands(eps, ef, vt)
        ref = np.linalg.eigvalsh(np.array([[eps, vt], [vt, ef]]))
        assert (lo, hi) == pytest.approx(tuple(ref), abs=1e-14)
        for e in (lo, hi):                                        # the inverted dispersion
            assert e - vt * vt / (e - ef) == pytest.approx(eps, abs=1e-12)
        assert pm.above(ef, vt, eps) == pytest.approx(ef - lo, rel=1e-13)


@pytest.mark.parametrize("ef0,v,n", CASES)
def test_closed_forms_equal_quadrature(ef0, v, n):
    s = pm.solve(ef0, v, n)
    ntot, nf, nc, cf = pm.quadrature(s.mu, s.ef, s.vt)
    nf2, cf2 = pm.occupations(s.mu, s.ef, s.vt)
    assert ntot == pytest.approx(n, abs=1e-12)
    assert nf == pytest.approx(nf2, abs=1e-11) and cf == pytest.approx(cf2, abs=1e-11)
    assert nc == pytest.approx(s.n_c, abs=1e-11)


@pytest.mark.parametrize("ef0,v,n", CASES)
def test_saddle_point_equations_hold(ef0, v, n):
    s = pm.solve(ef0, v, n)
    nf, cf = pm.occupations_t(pm.tstar(s.ef, s.vt, n), s.ef, s.vt)
    assert nf + s.r ** 2 == pytest.approx(1.0, abs=1e-12)                 # d/d lambda
    assert s.lam * s.r + 0.5 * v * cf == pytest.approx(0.0, abs=1e-12)    # d/d r
    assert s.mu < s.ef                                                  # the heavy Fermi liquid


@pytest.mark.parametrize("ef0,v,n", CASES[:4])
def test_saddle_point_is_stationary_in_the_energy(ef0, v, n):
    """E(r, lambda) by quadrature in eps: both derivatives vanish at the solution, not away from it."""
    s = pm.solve(ef0, v, n)
    h = 1e-5
    d_r = (pm.energy(s.r + h, s.lam, ef0, v, n) - pm.energy(s.r - h, s.lam, ef0, v, n)) / (2 * h)
    d_l = (pm.energy(s.r, s.lam + h, ef0, v, n) - pm.energy(s.r, s.lam - h, ef0, v, n)) / (2 * h)
    assert abs(d_r) < 1e-8 and abs(d_l) < 1e-8
    off = (pm.energy(1.1 * s.r + h, s.lam, ef0, v, n) - pm.energy(1.1 * s.r - h, s.lam, ef0, v, n)) / (2 * h)
    assert abs(off) > 1e-3


@pytest.mark.parametrize("ef0,v,n", CASES)
def test_luttinger_the_fermi_surface_counts_the_f_electrons(ef0, v, n):
    """The Fermi level sits where n free electrons would put it: eps* = D (n - 1), with n = n_c + n_f, not where
    the n_c conduction electrons alone would (D (n_c - 1))."""
    s = pm.solve(ef0, v, n)
    lo, _ = pm.bands(n - 1.0, s.ef, s.vt)
    assert lo == pytest.approx(s.mu, abs=1e-13)
    assert s.n_c + s.n_f == pytest.approx(n, abs=1e-14)
    small = pm.bands(s.n_c - 1.0, s.ef, s.vt)[0]
    assert abs(small - s.mu) > 1e-3


@pytest.mark.parametrize("ef0,v,n", CASES)
def test_mass_ratio_three_ways(ef0, v, n):
    s = pm.solve(ef0, v, n)
    m = pm.mass_ratio(s)
    h = 1e-6 * (s.ef - s.mu)
    eps = lambda e: e - s.vt ** 2 / (e - s.ef)                          # noqa: E731 (inverted dispersion)
    assert (eps(s.mu + h) - eps(s.mu - h)) / (2 * h) == pytest.approx(m, rel=1e-7)   # d eps / dE at the Fermi level
    de = 1e-4 * (s.ef - s.mu) * m                                       # the slope of the band itself, central
    e1, e0 = pm.bands(n - 1.0 + de, s.ef, s.vt)[0], pm.bands(n - 1.0 - de, s.ef, s.vt)[0]
    assert 2 * de / (e1 - e0) == pytest.approx(m, rel=1e-6)
    _, vec = np.linalg.eigh(np.array([[n - 1.0, s.vt], [s.vt, s.ef]]))
    wf = vec[1, 0] ** 2
    assert 1 / (1 - wf) == pytest.approx(m, rel=1e-10)


@pytest.mark.parametrize("ef0,v,n", CASES)
def test_hybridisation_gaps(ef0, v, n):
    s = pm.solve(ef0, v, n)
    direct, indirect = pm.gaps(s)
    eps = np.linspace(-1, 1, 20001)
    lo, hi = pm.bands(eps, s.ef, s.vt)
    assert np.min(hi - lo) == pytest.approx(direct, rel=1e-6)
    assert hi.min() - lo.max() == pytest.approx(indirect, rel=1e-12)
    assert 0 < indirect < direct


@pytest.mark.parametrize("v,n", [(0.3, 1.8), (0.25, 1.6)])
def test_kondo_limit(v, n):
    """Deep f level: n_f -> 1, mu -> mu_0 = D (n - 2) (the n - 1 conduction electrons alone),
    T* -> T_K = (D + mu_0) exp(-(mu_0 - eps_f)/(2 rho V^2)) -- the exponent pi |eps_f - mu_0|/(N Delta) of the
    large-N Kondo scale, N = 2, Delta = pi rho V^2 -- and m*/m -> D/T*."""
    rho, mu0, ratio = 0.5, n - 2.0, []
    for ef0 in (-1.0, -1.2, -1.5):
        s = pm.solve(ef0, v, n)
        t = pm.coherence_scale(s)
        ratio.append(t / ((1 + mu0) * math.exp(-(mu0 - ef0) / (2 * rho * v * v))))
        assert pm.mass_ratio(s) * t == pytest.approx(1.0, rel=0.02)
    assert abs(ratio[-1] - 1) < 1e-4 and abs(ratio[-1] - 1) < abs(ratio[0] - 1)


def test_empty_level_limit():
    """An f level far above the Fermi energy stays empty: n_f -> 0, r -> 1, no mass enhancement."""
    nf = [pm.solve(e, 0.2, 1.2).n_f for e in (0.8, 1.2, 2.0)]
    assert nf[0] > nf[1] > nf[2]
    s = pm.solve(2.0, 0.2, 1.2)
    assert s.n_f < 0.01 and s.r > 0.995 and pm.mass_ratio(s) < 1.02


def test_coherence_scale_identity():
    """The lambda equation in closed form: T* = (eps_f~ - E_lo) exp(-(eps_f~ - eps_f)/(2 rho V^2))."""
    for ef0, v, n in CASES:
        s = pm.solve(ef0, v, n)
        top = pm.above(s.ef, s.vt, -1.0)
        assert pm.coherence_scale(s) == pytest.approx(top * math.exp(-s.lam / (2 * 0.5 * v * v)), rel=1e-10)


# -- the single impurity in the same mean field (HF-L4-8) ---------------------------------------------------

@pytest.mark.parametrize("mu,ef,vt", [(0.0, 0.01, 0.1), (-0.2, -0.19, 0.02), (0.3, 0.5, 0.2), (-0.4, -0.6, 0.3),
                                      (0.6, 0.2, 0.4), (-0.2, -0.1999, 0.003)])
def test_impurity_occupations_two_routes(mu, ef, vt):
    """Imaginary axis (Gauss-Legendre in ln nu) against the real axis (adaptive quadrature of the band part plus
    the bound state below the band)."""
    nf, cf = pm.impurity_occupations(mu, ef, vt)
    nf2, cf2 = pm.impurity_occupations_real_axis(mu, ef, vt)
    assert nf == pytest.approx(nf2, abs=1e-13) and cf == pytest.approx(cf2, abs=1e-12)


@pytest.mark.parametrize("ef0,v,n", [(-0.5, 0.3, 1.8), (-1.0, 0.3, 1.8), (-1.0, 0.25, 1.6)])
def test_impurity_saddle_point_equations_hold(ef0, v, n):
    mu = n - 2.0
    r, ef, nf, _ = pm.impurity_solve(ef0, v, mu)
    _, cf = pm.impurity_occupations(mu, ef, r * v)
    assert nf + r * r == pytest.approx(1.0, abs=1e-11)                  # the quadrature's own accuracy, ~1e-12
    assert (ef - ef0) * r + 0.5 * v * cf == pytest.approx(0.0, abs=1e-11)
    assert ef > mu                                       # the Kondo root, above the Fermi level


def test_impurity_kondo_scale():
    """Deep level: Delta~ -> T_K^imp = sqrt((D + mu)(D - mu)) exp(-(mu - eps_f)/(2 rho V^2)); both band edges enter,
    through the real part of G_c."""
    ratio = []
    for ef0, v, n in [(-1.0, 0.25, 1.6), (-1.2, 0.25, 1.6), (-1.5, 0.3, 1.8)]:
        mu = n - 2.0
        dt = pm.impurity_solve(ef0, v, mu)[3]
        ratio.append(dt / (math.sqrt((1 + mu) * (1 - mu)) * math.exp(-(mu - ef0) / v ** 2)))
    assert abs(ratio[1] - 1) < 1e-4 and abs(ratio[2] - 1) < 1e-4 and abs(ratio[1] - 1) < abs(ratio[0] - 1)


def test_lattice_scale_against_impurity_scale():
    """In the Kondo limit T*/T_K^imp -> (D + mu_0)/sqrt(D^2 - mu_0^2) = sqrt(n_c/(2 - n_c)), n_c = n - 1: the lattice
    scale sees only the lower band edge, the impurity both. Equal at half filling of the conduction band, below it
    for fewer conduction electrons."""
    for ef0, v, n, tol in [(-1.5, 0.3, 1.8, 1e-3), (-1.2, 0.25, 1.6, 1e-3), (-1.3, 0.3, 1.4, 2e-2)]:
        nc = n - 1.0
        ratio = pm.solve(ef0, v, n).ts / pm.impurity_solve(ef0, v, n - 2.0)[3]
        assert ratio == pytest.approx(math.sqrt(nc / (2 - nc)), rel=tol)
