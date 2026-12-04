"""hf_pam.py -- heavy-fermions reference oracle, level L4: the periodic Anderson model in the slave-boson mean
field (U = infinity, spin degeneracy N = 2; Coleman 1984; Read and Newns 1983; Hewson 1993, ch. 7).

Canonical tier: shared/canonical-equations/hf-l4-pam.md (HF-L4-1 .. 8).

Model, per site i and spin s: a flat conduction band eps_k in [-D, D] (density of states rho = 1/(2D) per spin),
an f level eps_f with U = infinity, a local hybridisation V. The constraint n_f <= 1 is imposed with a slave boson,
f_is -> b_i+ f_is, Q_i = sum_s f+_is f_is + b+_i b_i = 1, and a Lagrange multiplier lambda. At the saddle point
b -> r (real), and every k carries the 2 x 2 problem

    H_k = [[eps_k, rV], [rV, eps_f~]],   eps_f~ = eps_f + lambda,   V~ = r V,

with the hybridised bands E_+-(eps) = ((eps + eps_f~) +- sqrt((eps - eps_f~)^2 + 4 V~^2)) / 2. The dispersion is
inverted exactly, eps(E) = E - V~^2/(E - eps_f~), and for a flat band every integral over the occupied states
becomes elementary in E (the f weight of a state is w_f = V~^2/(V~^2 + (E - eps_f~)^2), and
w_f d eps = V~^2/(E - eps_f~)^2 dE). With the chemical potential mu in the lower band below eps_f~:

    n     = (eps* + D)/D,              eps* = mu - V~^2/(mu - eps_f~)          (HF-L4-3, Luttinger)
    n_f   = 2 rho V~^2 (1/(eps_f~ - mu) - 1/(eps_f~ - E_lo)),  E_lo = E_-(-D)  (HF-L4-4)
    <c+f + f+c> = 4 rho V~ ln((eps_f~ - mu)/(eps_f~ - E_lo))                    (HF-L4-4)

and the saddle-point equations at fixed electron density n per site are

    n_f + r^2 = 1                                   (d/d lambda)
    lambda r + (V/2) <c+f + f+c> = 0, i.e.
    eps_f~ - eps_f = 2 rho V^2 ln((eps_f~ - E_lo)/(eps_f~ - mu))                (d/d r)          (HF-L4-5)

solved by nested bisection: for given r, eps_f~ from the second equation (mu follows from n), then r from the first.
Only the lower band is occupied (n < 2) and mu < eps_f~: the heavy Fermi liquid. T = 0.

License: Apache-2.0. ASCII-only source.
"""

import math
from dataclasses import dataclass

import numpy as np

NBIS = 200          # bisection steps (interval halved to below rounding long before)


@dataclass
class Solution:
    r: float            # slave-boson amplitude; r^2 = 1 - n_f
    ef: float           # renormalised f level eps_f~ = eps_f + lambda
    mu: float           # chemical potential
    lam: float          # lambda
    n_f: float
    n_c: float
    vt: float           # V~ = r V
    ts: float           # T* = eps_f~ - mu, computed directly (not as the difference of ef and mu)


def bands(eps, ef, vt):
    """E_-(eps), E_+(eps)."""
    root = np.sqrt((eps - ef) ** 2 + 4 * vt * vt)
    return 0.5 * (eps + ef - root), 0.5 * (eps + ef + root)


def above(ef, vt, eps):
    """eps_f~ - E_-(eps) = ((eps_f~ - eps) + sqrt((eps_f~ - eps)^2 + 4 V~^2)) / 2 > 0, without cancellation:
    for eps_f~ < eps it is written 2 V~^2 / (sqrt(...) - (eps_f~ - eps))."""
    a = ef - eps
    root = math.sqrt(a * a + 4 * vt * vt)
    return 0.5 * (a + root) if a >= 0 else 2 * vt * vt / (root - a)


def tstar(ef, vt, n, d=1.0):
    """T* = eps_f~ - mu for n electrons per site: mu = E_-(eps*), eps* = D (n - 1) (HF-L4-3)."""
    return above(ef, vt, d * (n - 1.0))


def mu_of_n(n, ef, vt, d=1.0):
    """The chemical potential for n electrons per site (0 < n < 2), in the lower band."""
    return ef - tstar(ef, vt, n, d)


def occupations_t(ts, ef, vt, d=1.0):
    """n_f and <c+f + f+c> per site (both spins) from T* = eps_f~ - mu, closed forms (HF-L4-4)."""
    rho = 0.5 / d
    top = above(ef, vt, -d)                            # eps_f~ - E_lo
    return 2 * rho * vt * vt * (1.0 / ts - 1.0 / top), 4 * rho * vt * math.log(ts / top)


def occupations(mu, ef, vt, d=1.0):
    """As occupations_t, from mu (mu < eps_f~)."""
    return occupations_t(ef - mu, ef, vt, d)


def _bisect(f, a, b):
    fa = f(a)
    for _ in range(NBIS):
        m = 0.5 * (a + b)
        if m == a or m == b:
            break
        fm = f(m)
        if (fm > 0) == (fa > 0):
            a, fa = m, fm
        else:
            b = m
    return 0.5 * (a + b)


def _ef_of_r(r, eps_f, v, n, d):
    """The renormalised level for a given r: the root of g(ef) = ef - eps_f - 2 rho V^2 ln((ef - E_lo)/(ef - mu)),
    mu = mu_of_n(n, ef, rV). g -> -inf as ef - mu -> 0+, g > 0 for large ef."""
    rho, vt = 0.5 / d, r * v

    def g(ef):
        return ef - eps_f - 2 * rho * v * v * math.log(above(ef, vt, -d) / tstar(ef, vt, n, d))

    # g -> -inf as ef -> -inf (ef - mu -> 0+), g -> +inf as ef -> +inf: widen a bracket around eps* until it holds
    lo, hi, step = d * (n - 1.0) - d, d * (n - 1.0) + d, d
    while g(lo) > 0:
        lo -= step
        step *= 2
    step = d
    while g(hi) < 0:
        hi += step
        step *= 2
    return _bisect(g, lo, hi)


def solve(eps_f, v, n, d=1.0):
    """The saddle point at fixed n: r from h(r) = n_f(r) + r^2 - 1 = 0, bisected on (0, 1]; h(1) = n_f > 0."""
    def h(r):
        ef = _ef_of_r(r, eps_f, v, n, d)
        nf, _ = occupations_t(tstar(ef, r * v, n, d), ef, r * v, d)
        return nf + r * r - 1.0

    r = _bisect(h, 1e-8, 1.0)
    ef = _ef_of_r(r, eps_f, v, n, d)
    vt = r * v
    nf, _ = occupations_t(tstar(ef, vt, n, d), ef, vt, d)
    ts = tstar(ef, vt, n, d)
    return Solution(r, ef, ef - ts, ef - eps_f, nf, n - nf, vt, ts)


# -- what the heavy Fermi liquid shows -------------------------------------------------------------------

def mass_ratio(sol):
    """m*/m = d eps/dE at the Fermi level = 1 + V~^2/(mu - eps_f~)^2 = 1/(1 - w_f(mu)) (HF-L4-6)."""
    return 1.0 + sol.vt * sol.vt / (sol.ts * sol.ts)


def coherence_scale(sol):
    """T* = eps_f~ - mu: the distance of the renormalised level above the Fermi energy (HF-L4-5). Taken from the
    solution, where it is computed without cancellation; ef - mu would lose |mu|/T* ulps in the Kondo limit."""
    return sol.ts


def gaps(sol, d=1.0):
    """Direct gap 2 V~ (at eps = eps_f~) and the indirect gap E_+(-D) - E_-(D) (HF-L4-2), written as the sum of
    two positive distances, (E_+(-D) - eps_f~) + (eps_f~ - E_-(D)): the difference of the band edges cancels to
    the gap ~ V~^2/D in the Kondo limit, and an x87 build then differs from the oracle by ~10^4 ulp."""
    return 2 * sol.vt, above(-d, sol.vt, sol.ef) + above(sol.ef, sol.vt, d)


# -- an independent route: quadrature in eps, and the energy -------------------------------------------------

def quadrature(mu, ef, vt, d=1.0, npts=1000):
    """n, n_f, n_c, <c+f + f+c> by Gauss-Legendre in eps over the occupied part of the lower band, from the
    eigenvectors of the 2 x 2 problem at each node (no use of the inverted dispersion)."""
    rho = 0.5 / d
    # eps* from bisection of E_-(eps) = mu (E_- is increasing)
    a, b = -d, d
    for _ in range(NBIS):
        m = 0.5 * (a + b)
        if bands(m, ef, vt)[0] < mu:
            a = m
        else:
            b = m
    estar = 0.5 * (a + b)
    x, w = np.polynomial.legendre.leggauss(npts)
    eps = 0.5 * (estar + d) * x + 0.5 * (estar - d)
    w = 0.5 * (estar + d) * w
    nf = cf = 0.0
    for e, wt in zip(eps, w):
        val, vec = np.linalg.eigh(np.array([[e, vt], [vt, ef]]))
        c, f = vec[0, 0], vec[1, 0]                     # the lower band
        nf += wt * f * f
        cf += wt * 2 * c * f
    return 2 * rho * (estar + d), 2 * rho * nf, 2 * rho * (estar + d) - 2 * rho * nf, 2 * rho * cf


def energy(r, lam, eps_f, v, n, d=1.0, npts=1000):
    """The mean-field ground-state energy per site at fixed n, E(r, lambda) = band energy + lambda (r^2 - 1),
    by Gauss-Legendre in eps (eps* fixed by n). The saddle point is where both derivatives vanish."""
    rho = 0.5 / d
    ef, vt = eps_f + lam, r * v
    estar = d * (n - 1.0)
    x, w = np.polynomial.legendre.leggauss(npts)
    eps = 0.5 * (estar + d) * x + 0.5 * (estar - d)
    w = 0.5 * (estar + d) * w
    eb = float(np.sum(w * bands(eps, ef, vt)[0]))
    return 2 * rho * eb + lam * (r * r - 1.0)


# -- the single impurity in the same mean field (HF-L4-8) ---------------------------------------------------
#
# One f level (U = infinity, N = 2) in the same flat band, with the Fermi level mu fixed by the host. The slave
# boson again gives eps_f~ = eps_f + lambda and V~ = r V; the f Green's function per spin is
#
#     G_f(z) = 1 / (z - eps_f~ - V~^2 G_c(z)),   G_c(z) = rho ln((z + D)/(z - D)),
#
# and the saddle point is n_f + r^2 = 1, lambda r + (V/2) <c0+f + f+c0> = 0, as for the lattice. The occupations
# are integrals on the imaginary axis, z = mu + i nu, where every integrand is smooth:
#
#     n_f/2 = 1/2 + (1/pi) int_0^inf Re G_f dnu,   <c0+f + f+c0>/2 = (2/pi) int_0^inf Re(V~ G_c G_f) dnu.
#
# The Kondo scale of the impurity is the width of its resonance, Delta~ = pi rho V~^2.

NU_PANELS = np.linspace(np.log(1e-17), np.log(1e8), 61)     # ln nu, 60 panels
NU_NODES = 32


def _nu_grid():
    x, w = np.polynomial.legendre.leggauss(NU_NODES)
    a, b = NU_PANELS[:-1, None], NU_PANELS[1:, None]
    t = (0.5 * (b - a) * x + 0.5 * (b + a)).ravel()
    wt = (0.5 * (b - a) * w).ravel()
    nu = np.exp(t)
    return nu, wt * nu                                         # d nu = nu dt


_NU, _WNU = _nu_grid()
NU_MAX = float(np.exp(NU_PANELS[-1]))


def impurity_occupations(mu, ef, vt, d=1.0):
    """n_f (both spins) and <c0+f + f+c0> (both spins) of the impurity, on the imaginary axis. The tails beyond
    NU_MAX are added in their leading order: Re G_f ~ (mu - eps_f~)/nu^2, Re(V~ G_c G_f) ~ -2 rho D V~/nu^2."""
    rho = 0.5 / d
    z = mu + 1j * _NU
    gc = rho * np.log((z + d) / (z - d))
    gf = 1.0 / (z - ef - vt * vt * gc)
    nf = 2 * (0.5 + (np.sum(_WNU * gf.real) + (mu - ef) / NU_MAX) / np.pi)
    cf = 4 * (float(np.sum(_WNU * (vt * gc * gf).real)) - 2 * rho * d * vt / NU_MAX) / np.pi
    return float(nf), cf


def impurity_occupations_real_axis(mu, ef, vt, d=1.0):
    """The same two numbers on the real axis, as an independent route: the band part of the spectral function
    from -D to mu by adaptive quadrature, plus the bound state below the band (the flat band's logarithmic edge
    always binds one). Used by the tests only."""
    from scipy.integrate import quad
    rho = 0.5 / d
    dt = np.pi * rho * vt * vt

    def re_gc(w):
        return rho * np.log(abs((d + w) / (d - w)))

    def a_f(w):
        return dt / np.pi / ((w - ef - vt * vt * re_gc(w)) ** 2 + dt * dt)

    def a_cf(w):                                   # -(1/pi) Im(V~ G_c G_f) at w + i0
        gc = re_gc(w) - 1j * np.pi * rho
        gf = 1.0 / (w - ef - vt * vt * gc)
        return -(vt * gc * gf).imag / np.pi

    pts = sorted(p for p in (ef, mu - 1e-3 * (d + mu), 0.5 * (mu - d)) if -d < p < mu)
    opts = dict(points=pts, limit=400, epsabs=1e-14, epsrel=1e-12)
    nf = quad(a_f, -d, mu, **opts)[0]
    cf = quad(a_cf, -d, mu, **opts)[0]
    # bound state below -D, at w = -D - delta: ln(delta/(2D + delta)) = -(D + delta + eps_f~)/(rho V~^2). It lies
    # exponentially close to the edge; solved for ln delta by bisection, and dropped once delta underflows.
    def k(x):
        dl = math.exp(x)
        return x - math.log(2 * d + dl) + (d + dl + ef) / (rho * vt * vt)

    lo, hi = -745.0, math.log(4 * d + 4 * abs(ef))
    if k(lo) < 0:
        delta = math.exp(_bisect(k, lo, hi))
        z = delta * (2 * d + delta) / (delta * (2 * d + delta) + 2 * d * rho * vt * vt)   # its f weight
        nf += z
        cf += z * (-d - delta - ef) / vt                  # residue of V~ G_c G_f: Z V~ G_c(w_b), V~^2 G_c = w_b - eps_f~
    return 2 * nf, 4 * cf


def impurity_solve(eps_f, v, mu, d=1.0):
    """The impurity saddle point at fixed Fermi level mu: r from n_f(r) + r^2 = 1 (bisection on (0, 1]); for given
    r, eps_f~ from g(eps_f~) = eps_f~ - eps_f + V <c0+f + f+c0>/(2r) = 0. g has up to three roots: a level near
    eps_f below mu (doubly occupied), one between, and the Kondo root above mu, where the hybridisation term is
    largest. The bracket [mu, ...) is taken when g(mu) < 0, which picks the Kondo root; otherwise [eps_f, mu]
    (g(eps_f) <= 0 because <c0+f + f+c0> <= 0). Returns (r, eps_f~, n_f, Delta~)."""
    rho = 0.5 / d

    def ef_of_r(r):
        vt = r * v

        def g(ef):
            return ef - eps_f + v * impurity_occupations(mu, ef, vt, d)[1] / (2 * r)

        if g(mu) >= 0:
            return _bisect(g, min(eps_f, mu), mu)
        hi, step = mu + d, d
        while g(hi) < 0:
            hi += step
            step *= 2
        return _bisect(g, mu, hi)

    def h(r):
        return impurity_occupations(mu, ef_of_r(r), r * v, d)[0] + r * r - 1.0

    r = _bisect(h, 1e-8, 1.0)
    ef = ef_of_r(r)
    nf, _ = impurity_occupations(mu, ef, r * v, d)
    return r, ef, nf, np.pi * rho * (r * v) ** 2
