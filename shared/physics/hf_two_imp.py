"""hf_two_imp.py -- heavy-fermions reference oracle, level L5 (first increment): two Kondo impurities,
the RKKY interaction against the Kondo effect, and the Doniach comparison of the two scales.

Three parts, each with its own check:

  1. Exact diagonalisation of two Kondo spins on an open tight-binding chain (HF-L5-1):

         H = -t sum_{i, s} (c+_{i s} c_{i+1 s} + h.c.)  +  J_K (S_1 . s(r_1) + S_2 . s(r_2)),
         s(r) = 1/2 sum_{a b} c+_{r a} sigma_{a b} c_{r b}

     at half filling, by sectors of total S_z; the spin correlation <S_1 . S_2> and the spin of the ground state.

  2. The RKKY coupling of the same finite chain at second order in J_K (HF-L5-2):

         H_eff = J_RKKY S_1 . S_2,
         J_RKKY(r_1, r_2) = - J_K^2 sum_{n occ, m empty} phi_n(r_1) phi_m(r_1) phi_n(r_2) phi_m(r_2) / (e_m - e_n)

     with the real orbitals phi_n and levels e_n of the chain. For J_K -> 0 the singlet-triplet splitting of the
     impurity pair in part 1 tends to J_RKKY; the test fixes the convergence.

  3. Doniach's comparison (HF-L5-3): the Kondo scale of L2 at one loop, T_K = D exp(-1/g), against the RKKY scale
     T_RKKY = c D g^2, g = rho J_K. They cross at

         g_c = -1 / (2 W_{-1}(-sqrt(c) / 2)),

     W_{-1} the lower real branch of Lambert's W; a crossing exists for c <= 4 / e^2 (the other branch, W_0, gives
     a second crossing at g > 1/2, outside the weak-coupling range of both scales).

Conventions: Fock states of the chain as in hf_ed (mode 2 i + s, Jordan-Wigner signs); the two impurity spins are
two bits above the chain modes (bit set = spin up) and carry no fermion sign.

License: Apache-2.0. ASCII-only source.
"""

from dataclasses import dataclass

import numpy as np
from scipy.special import lambertw

import hf_ed

DEGEN = 1e-9      # levels closer than this are one multiplet


# -- part 1: two Kondo spins on a chain, exact -----------------------------------------

def chain_hopping(nchain, t):
    h = np.zeros((nchain, nchain))
    for i in range(nchain - 1):
        h[i, i + 1] = h[i + 1, i] = -t
    return h


def sector_basis(nchain, nel, twosz):
    """(chain Fock state, impurity bits) with nel chain electrons and total 2Sz = twosz."""
    basis = []
    for imp in range(4):
        twosz_imp = (1 if imp & 1 else -1) + (1 if imp & 2 else -1)
        twosz_c = twosz - twosz_imp
        for st in hf_ed.sector_states(nchain, nel, twosz_c):
            basis.append((st, imp))
    return basis


def _flip(state, mode_from, mode_to):
    """c+_{mode_to} c_{mode_from} |state>, or (None, 0)."""
    sign1, s1 = hf_ed.apply_annihilate(state, mode_from)
    if s1 is None:
        return None, 0
    sign2, s2 = hf_ed.apply_create(s1, mode_to)
    if s2 is None:
        return None, 0
    return s2, sign1 * sign2


def hamiltonian(nchain, t, jk, sites, basis):
    """Dense H in the given sector basis; sites = (r_1, r_2) on the chain."""
    index = {b: k for k, b in enumerate(basis)}
    n = len(basis)
    H = np.zeros((n, n))
    h = chain_hopping(nchain, t)
    for k, (st, imp) in enumerate(basis):
        # hopping
        for i in range(nchain):
            for j in range(nchain):
                if h[i, j] == 0.0:
                    continue
                for s in (0, 1):
                    st2, sg = _flip(st, 2 * j + s, 2 * i + s)
                    if st2 is not None:
                        H[index[(st2, imp)], k] += h[i, j] * sg
        # Kondo exchange J_K S_a . s(r_a)
        for a, r in enumerate(sites):
            up_imp = 1 if (imp >> a) & 1 else 0
            nu, nd = (st >> (2 * r)) & 1, (st >> (2 * r + 1)) & 1
            H[k, k] += jk * (0.5 if up_imp else -0.5) * 0.5 * (nu - nd)
            # 1/2 (S+ s- + S- s+): S+ s- needs impurity down and a conduction up electron flipped down
            if not up_imp:
                st2, sg = _flip(st, 2 * r, 2 * r + 1)          # c+_{r dn} c_{r up} = s-
                if st2 is not None:
                    H[index[(st2, imp | (1 << a))], k] += 0.5 * jk * sg
            else:
                st2, sg = _flip(st, 2 * r + 1, 2 * r)          # c+_{r up} c_{r dn} = s+
                if st2 is not None:
                    H[index[(st2, imp & ~(1 << a))], k] += 0.5 * jk * sg
    return H


def imp_spin_correlation(vec, basis):
    """<S_1 . S_2> of a normalised state in the sector basis."""
    index = {b: k for k, b in enumerate(basis)}
    val = 0.0
    for k, (st, imp) in enumerate(basis):
        c = vec[k]
        if c == 0.0:
            continue
        s1 = 0.5 if imp & 1 else -0.5
        s2 = 0.5 if imp & 2 else -0.5
        val += c * c * s1 * s2
        if (imp & 1) != ((imp >> 1) & 1):      # 1/2 (S1+ S2- + S1- S2+) swaps the two impurity spins
            sw = (imp & ~3) | (((imp & 1) << 1) | ((imp >> 1) & 1))
            val += 0.5 * c * vec[index[(st, sw)]]
    return val


@dataclass
class TwoImpResult:
    e0: float                 # ground-state energy
    spin: int                 # total spin S of the ground state (0, 1, 2)
    s1s2: float               # <S_1 . S_2> in the ground state
    e_singlet: float          # lowest S = 0 level
    e_triplet: float          # lowest S = 1 level (lowest level of 2Sz = 2 that is not in 2Sz = 4)
    gap0: float               # distance of the ground level to the next level of 2Sz = 0 (conditions <S_1 . S_2>)
    ndim0: int                # dimension of the 2Sz = 0 sector


def two_impurity(nchain, t, jk, sites, nel=None):
    """Ground state of two Kondo spins on an open chain of nchain sites (nel defaults to half filling)."""
    if nel is None:
        nel = nchain
    lev = {}
    sec0 = None
    for twosz in (0, 2, 4):
        basis = sector_basis(nchain, nel, twosz)
        e, v = np.linalg.eigh(hamiltonian(nchain, t, jk, sites, basis))
        lev[twosz] = e
        if twosz == 0:
            sec0 = (basis, e, v)
    # multiplets: a level of 2Sz = 0 that also appears in 2Sz = 2 has S >= 1, and so on
    def lowest_with_spin(s):
        base = lev[2 * s] if s > 0 else lev[0]
        for x in base:
            if s < 2 and np.min(np.abs(lev[2 * s + 2] - x)) < DEGEN:
                continue
            return float(x)
        return float("inf")
    e_s, e_t, e_q = lowest_with_spin(0), lowest_with_spin(1), lowest_with_spin(2)
    e0 = min(e_s, e_t, e_q)
    spin = int(np.argmin([e_s, e_t, e_q]))
    basis, e, v = sec0
    # the ground multiplet's 2Sz = 0 member: the lowest 2Sz = 0 level equals e0 (every multiplet has an Sz = 0 member)
    k = int(np.argmin(np.abs(e - e0)))
    if np.sum(np.abs(e - e0) < DEGEN) != 1:
        raise ValueError("ground multiplet appears more than once in 2Sz = 0")
    gap0 = float(e[k + 1] - e[k]) if k + 1 < len(e) else float("inf")
    return TwoImpResult(e0, spin, imp_spin_correlation(v[:, k], basis), e_s, e_t, gap0, len(basis))


# -- part 2: RKKY at second order on the same chain ------------------------------------

def chain_orbitals(nchain, t):
    e, v = np.linalg.eigh(chain_hopping(nchain, t))
    return e, v                       # columns are the real orbitals phi_n


def rkky_chain(nchain, t, jk, sites, nel=None, l1=False):
    """J_RKKY of HF-L5-2 for a closed-shell filling (nel/2 orbitals doubly occupied); with l1=True also the sum of
    the moduli of its terms (the scale of its rounding error)."""
    if nel is None:
        nel = nchain
    if nel % 2:
        raise ValueError("closed shell needs an even electron number")
    e, phi = chain_orbitals(nchain, t)
    nocc = nel // 2
    if nocc < nchain and abs(e[nocc] - e[nocc - 1]) < DEGEN:
        raise ValueError("open shell: the Fermi level is degenerate")
    a, b = sites
    j = 0.0
    j1 = 0.0
    for n in range(nocc):
        for m in range(nocc, nchain):
            term = phi[a, n] * phi[a, m] * phi[b, n] * phi[b, m] / (e[m] - e[n])
            j -= term
            j1 += abs(term)
    return (jk * jk * j, jk * jk * j1) if l1 else jk * jk * j


# -- part 3: Doniach's comparison of the two scales ------------------------------------

def t_kondo(g, d=1.0):
    """One-loop Kondo scale of L2, T_K = D exp(-1/g)."""
    return d * np.exp(-1.0 / g)


def t_rkky(g, c, d=1.0):
    """RKKY scale T_RKKY = c D g^2."""
    return c * d * g * g


def doniach_crossing(c, branch=-1):
    """g at which T_K = T_RKKY; branch -1 is Doniach's point (g < 1/2), branch 0 the second crossing."""
    z = -np.sqrt(c) / 2.0
    if z < -np.exp(-1.0):
        raise ValueError("no crossing: c > 4/e^2")
    w = lambertw(z, branch)
    return float(-1.0 / (2.0 * w.real))


def doniach_crossing_bisect(c, lo, hi, tol=1e-15):
    """The same crossing by bisection of ln T_K - ln T_RKKY on [lo, hi] (an independent check)."""
    f = lambda g: -1.0 / g - np.log(c * g * g)
    flo, fhi = f(lo), f(hi)
    if flo * fhi > 0:
        raise ValueError("no sign change")
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        fm = f(mid)
        if fm * flo <= 0:
            hi = mid
        else:
            lo, flo = mid, fm
        if hi - lo < tol:
            break
    return 0.5 * (lo + hi)
