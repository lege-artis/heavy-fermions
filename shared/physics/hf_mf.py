"""hf_mf.py -- heavy-fermions reference oracle, level L1: the Anderson impurity in
unrestricted Hartree-Fock (Anderson 1961).

The oracle defines the canonical numbers every compiled implementation (Fortran,
Pascal) must reproduce. Canonical tier: shared/canonical-equations/hf-l1-anderson-hartree-fock.md
(HF-L1-1 .. HF-L1-9).

Model (HF-L1-1). One interacting level d coupled by V to a band of conduction states:

    H = sum_k,s eps_k n_ks + eps_d sum_s n_ds + U n_du n_dd + V sum_k,s (d+_s c_ks + h.c.)

Hartree-Fock replaces U n_du n_dd by U <n_dd> n_du + U <n_du> n_dd - U <n_du><n_dd>:
each spin sees the level E_s = eps_d + U n_(-s). The impurity occupation of spin s is
a function F of its own level only, so the self-consistency is

    n_u = F(eps_d + U n_d),   n_d = F(eps_d + U n_u).

Three baths, one code path:

  * wide band   (D = 0 in the case data means D = infinity): hybridisation width
                Delta = pi rho0 V^2, independent of energy (HF-L1-3, closed forms);
  * flat band   of half-width D, rho0 = 1/(2D) (HF-L1-6): split-off bound states
                above and below the band, finite-D critical U;
  * discrete    bath of L-1 orbitals (HF-L1-8): the same Hartree-Fock on a matrix,
                compared with the exact diagonalisation of level L0 (hf_ed.py).

Numerical conventions shared with the backends, so that every intermediate quantity is
comparable:

  * F(E) for the continuum baths on the imaginary axis (HF-L1-4):
        F(E) = 1/2 - (E/pi) int_0^inf dnu / ((nu + g(nu))^2 + E^2),
        g(nu) = Delta (wide), (2 Delta/pi) arctan(D/nu) (flat);
    the integral is mapped by nu = c t/(1-t), c = sqrt(Delta^2 + E^2), onto (0, 1)
    and summed with NQ-point Gauss-Legendre nodes (oracle: numpy leggauss; backends:
    Newton on the Legendre polynomial, Press et al. 1986 S4.5);
  * roots of the self-consistency: x = n_d, g(x) = F(eps_d + U F(eps_d + U x)) - x on
    [0, 1], scanned at x_j = j/NSCAN (NSCAN odd, so that x = 1/2 is never a node),
    each sign change refined by bisection to adjacent doubles (at most 200 halvings);
  * bound states by bisection in y = ln s, s = distance from the band edge, between
    s = 1e-300 D and s = D + |E| + 2 Delta (the root is always inside, HF-L1-6).

License: Apache-2.0. ASCII-only source.
"""

from dataclasses import dataclass, field

import numpy as np

NQ = 160            # Gauss-Legendre points for the imaginary-axis integrals
NSCAN = 1001        # scan points for the roots of the self-consistency (odd)
NBISECT = 200       # bisection limit (stops earlier when the interval cannot shrink)
S_MIN = 1e-300      # lower end of the bound-state search, in units of D
END_TOL = 64 * 2.0 ** -52   # an end of [0, 1] is a root when |g| <= END_TOL there (see scan_roots)

_T, _W = np.polynomial.legendre.leggauss(NQ)
_T = 0.5 * (_T + 1.0)
_W = 0.5 * _W


# -- bath ------------------------------------------------------------------------------

@dataclass
class Bath:
    """Continuum bath: hybridisation width delta = pi rho0 V^2 and band half-width d
    (d = 0 means an infinitely wide band)."""
    delta: float
    d: float = 0.0

    @property
    def wide(self):
        return self.d == 0.0

    def g(self, nu):
        """|Im Gamma(i nu)|: Delta for the wide band, (2 Delta/pi) arctan(D/nu) for the flat band."""
        if self.wide:
            return np.full_like(nu, self.delta)
        return (2.0 * self.delta / np.pi) * np.arctan(self.d / nu)


def _nodes(e, bath):
    c = np.sqrt(bath.delta ** 2 + e * e)
    nu = c * _T / (1.0 - _T)
    jac = _W * c / (1.0 - _T) ** 2
    return nu, jac


def occupation(e, bath):
    """F(E): occupation of one spin of a level at E (HF-L1-4)."""
    if e == 0.0:
        return 0.5
    nu, jac = _nodes(e, bath)
    a = nu + bath.g(nu)
    return 0.5 - (e / np.pi) * float(np.sum(jac / (a * a + e * e)))


def occupation_slope(e, bath):
    """F'(E) = -(1/pi) int dnu (a^2 - E^2) / (a^2 + E^2)^2, a = nu + g(nu)."""
    nu, jac = _nodes(e, bath)
    a = nu + bath.g(nu)
    a2 = a * a
    return -float(np.sum(jac * (a2 - e * e) / (a2 + e * e) ** 2)) / np.pi


def critical_u(bath):
    """Symmetric-point instability of the non-magnetic solution: U_c = 1/|F'(0)| (HF-L1-5, HF-L1-7)."""
    return -1.0 / occupation_slope(0.0, bath)


# -- closed forms, wide band (HF-L1-3, HF-L1-5) -------------------------------------------

def wide_occupation(e, delta):
    """HF-L1-3: n = 1/2 - arctan(E/Delta)/pi."""
    return 0.5 - np.arctan(e / delta) / np.pi


def wide_u_of_moment(m, delta):
    """HF-L1-5: at the symmetric point the moment m solves m = (2/pi) arctan(U m / (2 Delta));
    inverted, U(m) = 2 Delta tan(pi m / 2) / m for 0 < m < 1."""
    return 2.0 * delta * np.tan(0.5 * np.pi * m) / m


def wide_phase_boundary(n0, delta):
    """HF-L1-5 (Anderson 1961): the boundary of the magnetic region, parametric in the
    non-magnetic occupation n0: U = pi Delta / sin^2(pi n0), eps_d = Delta cot(pi n0) - U n0."""
    u = np.pi * delta / np.sin(np.pi * n0) ** 2
    return u, delta / np.tan(np.pi * n0) - u * n0


# -- self-consistency ---------------------------------------------------------------------

@dataclass
class Solution:
    n_up: float
    n_dn: float
    gp: float             # |g'(x*)|: the condition of the root (tolerances)

    @property
    def moment(self):
        return self.n_up - self.n_dn


def _bisect(fun, a, b, fa):
    """Bisection to adjacent doubles; fun(a) has the sign of fa, fun(b) the other."""
    for _ in range(NBISECT):
        m = 0.5 * (a + b)
        if m <= a or m >= b:
            break
        fm = fun(m)
        if (fm < 0.0) == (fa < 0.0):
            a, fa = m, fm
        else:
            b = m
    return 0.5 * (a + b)


def scan_roots(gfun):
    """Roots of gfun on [0, 1]: sign changes on the scan grid, each refined by bisection.
    g(0) >= 0 and g(1) <= 0 always (occupations lie in [0, 1]). At an end (an empty or a full
    spin species) |g| <= END_TOL is a root: such an occupation is a sum of squared eigenvector
    components, 0 or 1 only to a few ulp, and which side of zero the rounding falls on differs
    between LAPACK builds. An exact zero inside is refused."""
    xs = np.arange(NSCAN + 1) / NSCAN
    gs = [gfun(x) for x in xs]
    out = []
    if abs(gs[0]) <= END_TOL:
        out.append(0.0)
        gs[0] = 1.0                       # the root is taken; the next interval starts positive
    for j in range(NSCAN):
        if j + 1 == NSCAN and abs(gs[j + 1]) <= END_TOL:
            out.append(1.0)
            break
        if gs[j + 1] == 0.0:
            raise ValueError(f"scan node {xs[j + 1]} is a root: choose another case")
        if (gs[j] < 0.0) != (gs[j + 1] < 0.0):
            out.append(_bisect(gfun, xs[j], xs[j + 1], gs[j]))
    return out


def scf_roots(eps_d, u, occ_up, occ_dn, slope_up, slope_dn):
    """All solutions of n_u = occ_up(eps_d + U n_d), n_d = occ_dn(eps_d + U n_u), ascending
    in n_d: the up-polarised magnetic solution first (if any), the non-magnetic one, its
    mirror. The root variable is x = n_d: g(x) = occ_dn(eps_d + U occ_up(eps_d + U x)) - x;
    g'(x) = U^2 occ_up'(E_u) occ_dn'(E_d) - 1 at the root gives its condition."""
    out = []
    for x in scan_roots(lambda x: occ_dn(eps_d + u * occ_up(eps_d + u * x)) - x):
        e_up = eps_d + u * x
        n_up = occ_up(e_up)
        e_dn = eps_d + u * n_up
        gp = abs(u * u * slope_up(e_up) * slope_dn(e_dn) - 1.0)
        out.append(Solution(n_up, x, gp))
    return out


def continuum_roots(eps_d, u, bath):
    occ = lambda e: occupation(e, bath)        # noqa: E731
    slope = lambda e: occupation_slope(e, bath)  # noqa: E731
    return scf_roots(eps_d, u, occ, occ, slope, slope)


# -- flat band: spectral function and split-off states (HF-L1-6) ---------------------------

def _upper_f(s, e, bath):
    return (bath.d + s) - e - (bath.delta / np.pi) * np.log((2.0 * bath.d + s) / s)


def bound_state_upper(e, bath):
    """Split-off state above the band: (s, Z), at omega_b = D + s. The distance s is the
    reported quantity: it can lie below the resolution of D + s in double precision."""
    a = np.log(S_MIN * bath.d)
    b = np.log(bath.d + abs(e) + 2.0 * bath.delta)
    fa = _upper_f(np.exp(a), e, bath)
    assert fa < 0.0, "bound state closer to the band edge than the search resolves"
    y = _bisect(lambda y: _upper_f(np.exp(y), e, bath), a, b, fa)
    s = np.exp(y)
    z = 1.0 / (1.0 + (bath.delta / np.pi) * 2.0 * bath.d / (s * (2.0 * bath.d + s)))
    return s, z


def bound_states(e, bath):
    """(s_low, Z_low, s_high, Z_high): the states at omega = -D - s_low and D + s_high;
    the lower one is the mirror image of the upper state of the level -E."""
    sl, zl = bound_state_upper(-e, bath)
    sh, zh = bound_state_upper(e, bath)
    return sl, zl, sh, zh


def in_band_lambda(w, bath):
    """Re Gamma(omega + i0) inside the band: (Delta/pi) ln((D + omega)/(D - omega))."""
    if bath.wide:
        return 0.0 * w
    return (bath.delta / np.pi) * np.log((bath.d + w) / (bath.d - w))


def spectral_density(w, e, bath):
    """rho(omega) = (1/pi) Delta / ((omega - E - Lambda(omega))^2 + Delta^2), |omega| < D."""
    x = w - e - in_band_lambda(w, bath)
    return bath.delta / (np.pi * (x * x + bath.delta ** 2))


# -- discrete bath (HF-L1-8) ----------------------------------------------------------------

@dataclass
class DiscreteBath:
    """Site 0 = impurity d (eps_d, U), sites 1 .. L-1 the bath; h as in hf_ed.Model
    (real symmetric, zero diagonal), eps the on-site energies (eps[0] = eps_d)."""
    h: np.ndarray
    eps: np.ndarray
    u: float
    n_up: int
    n_dn: int

    def __post_init__(self):
        self.h = np.asarray(self.h, dtype=float)
        self.eps = np.asarray(self.eps, dtype=float)

    @property
    def nsite(self):
        return len(self.eps)

    def matrix(self, e_d):
        a = self.h.copy()
        np.fill_diagonal(a, self.eps)
        a[0, 0] = e_d
        return a

    def levels(self, e_d, nel):
        """Occupation of d and the sum of the nel lowest levels of the single-particle
        matrix with the impurity level at e_d."""
        lam, vec = np.linalg.eigh(self.matrix(e_d))
        return float(np.sum(vec[0, :nel] ** 2)), float(np.sum(lam[:nel]))

    def occ(self, e_d, nel):
        return self.levels(e_d, nel)[0]

    def slope(self, e_d, nel, h=1e-6):
        return (self.occ(e_d + h, nel) - self.occ(e_d - h, nel)) / (2.0 * h)

    def fermi_gap(self, e_d, nel):
        """lambda_(nel+1) - lambda_nel: the occupation is a smooth function of e_d only
        where this is positive."""
        lam = np.linalg.eigvalsh(self.matrix(e_d))
        return float(lam[nel] - lam[nel - 1]) if 0 < nel < len(lam) else float("inf")


@dataclass
class DiscreteSolution:
    n_up: float
    n_dn: float
    energy: float
    gp: float

    @property
    def moment(self):
        return self.n_up - self.n_dn


def discrete_solutions(bath):
    """All UHF solutions of the discrete bath, ascending in n_d, with their energies
    E_HF = (sum of the occupied levels of both spins) - U n_u n_d."""
    eps_d, u = bath.eps[0], bath.u
    out = []
    for s in scf_roots(eps_d, u, lambda e: bath.occ(e, bath.n_up), lambda e: bath.occ(e, bath.n_dn),
                       lambda e: bath.slope(e, bath.n_up), lambda e: bath.slope(e, bath.n_dn)):
        n_up, e_up_sum = bath.levels(eps_d + u * s.n_dn, bath.n_up)
        _, e_dn_sum = bath.levels(eps_d + u * n_up, bath.n_dn)
        out.append(DiscreteSolution(n_up, s.n_dn, e_up_sum + e_dn_sum - u * n_up * s.n_dn, s.gp))
    return out


def hf_local_moment_sq(n_up, n_dn):
    """<(n_u - n_d)^2> in a Hartree-Fock determinant: n_u + n_d - 2 n_u n_d."""
    return n_up + n_dn - 2.0 * n_up * n_dn


# -- two-site closed forms (HF-L1-9) ------------------------------------------------------

def two_site_critical_u(v):
    """Symmetric two-site Anderson model (eps_d = -U/2, eps_c = 0, one up and one down
    electron): the UHF moment appears at U = 4V."""
    return 4.0 * v


def two_site_moment(u, v):
    return np.sqrt(max(0.0, 1.0 - 16.0 * v * v / (u * u)))


def two_site_energy(u, v):
    """E_UHF = -2V - U/4 below U = 4V (restricted), -U/2 - 4 V^2/U above."""
    if u <= 4.0 * v:
        return -2.0 * v - 0.25 * u
    return -0.5 * u - 4.0 * v * v / u


if __name__ == "__main__":
    b = Bath(0.5)
    print(f"wide band, Delta = 0.5: U_c = {critical_u(b):.15f} (pi Delta = {np.pi * 0.5:.15f})")
    for d in (1.0, 2.0, 5.0):
        print(f"flat band D = {d:g}, Delta = 0.5: U_c = {critical_u(Bath(0.5, d)):.12f}")
