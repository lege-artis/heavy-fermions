"""hf_kondo.py -- heavy-fermions reference oracle, level L2: from the Anderson impurity to the
Kondo model, and the scaling of the Kondo coupling.

Canonical tier: shared/canonical-equations/hf-l2-kondo-scaling.md (HF-L2-1 .. 7).

Conventions (stated once, used everywhere in L2):

  * Kondo coupling J in H_K = J S . s_0, with S the impurity spin-1/2 and s_0 the conduction
    spin density at the impurity, s_0 = (1/2) sum_{kk'} c+_k sigma c_k' (Pauli matrices sigma).
    In this convention two spins coupled by J split into singlet and triplet by exactly J, so
    J is the number that the two-site model of level L0 measures. Texts that write
    H_K = J' S . sigma use J' = J/2 (Hewson 1993 ch. 3; Kondo 1964).
  * Schrieffer-Wolff (1966), Fermi level at 0, local-moment regime -U < eps_d < 0:
        J = 2 V^2 (1/(-eps_d) + 1/(eps_d + U))          (HF-L2-1)
    at the symmetric point eps_d = -U/2 this is 8 V^2/U.
  * Dimensionless coupling g = rho0 J (rho0 the conduction density of states per spin at the
    Fermi level; flat band of half-width D: rho0 = 1/(2D)); scaling variable l = ln(D0/D).
    Poor man's scaling (Anderson 1970), in this convention:
        one loop:   dg/dl = g^2                          (HF-L2-3)
        two loops:  dg/dl = g^2 - g^3/2                  (HF-L2-5)
    (Pauli convention g' = g/2: dg'/dl = 2 g'^2 - 2 g'^3.)
  * Kondo temperature, the scale invariants of the two flows:
        T_K1 = D exp(-1/g)                               (HF-L2-4)
        T_K2 = D exp(-1/g) sqrt(g/(2 - g))               (HF-L2-6)

Three routes to the flow g(l), used against each other by the tests:
  flow_rk4        classical RK4 in l with NRK equal steps (Press et al. 1986, s. 15.1) --
                  the algorithm the Fortran and Pascal backends implement;
  flow_exact      the closed forms: one loop g/(1 - g l); two loops by bisection on the
                  invariant 1/g - (1/2) ln(g/(2 - g)) = const;
  scaling_length  the inverse, l(g0 -> g1) = int dg / beta(g), by NQ-point Gauss-Legendre in ln g.

License: Apache-2.0. ASCII-only source.
"""

import math

import numpy as np

import hf_ed as ed

NRK = 2000          # RK4 steps per flow evaluation, from l = 0 to the requested l
NQ = 160            # Gauss-Legendre points for the scaling length (as level L1)
NBISECT = 200


# -- HF-L2-1, 2: Schrieffer-Wolff, and the two-site model of level L0 -----------------------

def sw_exchange(eps_d, u, v):
    """Schrieffer-Wolff Kondo coupling J (convention J S.s); requires -U < eps_d < 0."""
    if not (-u < eps_d < 0.0):
        raise ValueError("Schrieffer-Wolff needs the local-moment regime -U < eps_d < 0")
    return 2.0 * v * v * (1.0 / (-eps_d) + 1.0 / (eps_d + u))


def two_site_splitting(eps_d, u, v, eps_c=0.0):
    """E_triplet - E_singlet of the two-site Anderson model with two electrons (level L0):
    the lowest level of the sector 2Sz = 2 minus the lowest of 2Sz = 0."""
    m = ed.anderson_two_site(eps_d, u, v, eps_c)
    e_t = ed.diagonalise(m, 2, 2).energies[0]
    e_s = ed.diagonalise(m, 2, 0).energies[0]
    return e_t - e_s


# -- HF-L2-3 .. 6: the scaling flow -------------------------------------------------------

def beta(g, loops=1):
    """dg/dl."""
    if loops == 1:
        return g * g
    if loops == 2:
        return g * g - 0.5 * g * g * g
    raise ValueError("loops must be 1 or 2")


def flow_rk4(g0, l, loops=1, nrk=NRK):
    """g(l) by classical RK4 with nrk equal steps from l = 0."""
    h = l / nrk
    g = g0
    for _ in range(nrk):
        k1 = beta(g, loops)
        k2 = beta(g + 0.5 * h * k1, loops)
        k3 = beta(g + 0.5 * h * k2, loops)
        k4 = beta(g + h * k3, loops)
        g = g + h * (k1 + 2.0 * k2 + 2.0 * k3 + k4) / 6.0
    return g


def invariant2(g):
    """The two-loop invariant: 1/g - (1/2) ln(g/(2 - g)) + l is constant along the flow."""
    return 1.0 / g - 0.5 * math.log(g / (2.0 - g))


def flow_exact(g0, l, loops=1):
    """g(l) from the closed forms (one loop: below the divergence at l = 1/g0)."""
    if loops == 1:
        if g0 * l >= 1.0:
            raise ValueError("one-loop flow diverges at l = 1/g0")
        return g0 / (1.0 - g0 * l)
    target = invariant2(g0) - l
    lo, hi = 0.0, 2.0                      # invariant2 decreases from +inf to -inf on (0, 2)
    for _ in range(NBISECT):
        mid = 0.5 * (lo + hi)
        if mid == lo or mid == hi:
            break
        if invariant2(mid) > target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


_GL = np.polynomial.legendre.leggauss(NQ)


def scaling_length(g0, g1, loops=1):
    """l(g0 -> g1) = int_{g0}^{g1} dg / beta(g), Gauss-Legendre with NQ points in the
    variable s = ln g: l = int g / beta(g) ds. In g the integrand has a double pole at g = 0
    just outside the interval; in ln g it is smooth (one loop: e^-s)."""
    x, w = _GL
    s0, s1 = math.log(g0), math.log(g1)
    g = np.exp(0.5 * (s1 - s0) * x + 0.5 * (s1 + s0))
    return float(0.5 * (s1 - s0) * np.sum(w * g / beta(g, loops)))


def scaling_length_exact(g0, g1, loops=1):
    if loops == 1:
        return 1.0 / g0 - 1.0 / g1
    return invariant2(g0) - invariant2(g1)


def kondo_temperature(d, g, loops=1):
    """The flow invariant T_K at bandwidth d and coupling g (HF-L2-4, 6)."""
    t = d * math.exp(-1.0 / g)
    if loops == 2:
        t *= math.sqrt(g / (2.0 - g))
    return t


# -- HF-L2-7: from the Anderson parameters to T_K ------------------------------------------

def anderson_coupling(u, delta, d):
    """g = rho0 J at the symmetric point, flat band of half-width d: rho0 = 1/(2d),
    Delta = pi rho0 V^2, J = 8 V^2/U  ->  g = 8 Delta/(pi U)."""
    rho0 = 1.0 / (2.0 * d)
    v2 = delta / (math.pi * rho0)
    return rho0 * 8.0 * v2 / u


def kondo_series(g0, l, loops=1):
    """g(l) to third order in g0: Kondo's logarithm and its square (HF-L2-4).
    one loop: g0 + g0^2 l + g0^3 l^2; two loops: g0 + g0^2 l + g0^3 (l^2 - l/2)."""
    if loops == 1:
        return g0 + g0 ** 2 * l + g0 ** 3 * l * l
    return g0 + g0 ** 2 * l + g0 ** 3 * (l * l - 0.5 * l)
