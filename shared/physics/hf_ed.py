"""hf_ed.py -- heavy-fermions reference oracle, level L0: exact diagonalisation of
small fermionic clusters (Hubbard and Anderson models on a few sites).

The oracle defines the canonical numbers every compiled implementation (Fortran,
Pascal) must reproduce. It is the shortest path from the Hamiltonian to the
numbers; the eigensolver is LAPACK through numpy.linalg.eigh, independent of the
hand-rolled Jacobi rotations of the compiled backends.

Model (shared/canonical-equations/hf-l0-two-site-models.md, HF-L0-1):

    H = sum_{i != j, s} h_ij c+_is c_js  +  sum_{i, s} eps_i n_is  +  sum_i U_i n_iu n_id

on L sites, h real symmetric with zero diagonal. Conventions shared with the
backends, so that every intermediate quantity is comparable:

  * mode index m = 2 i + s  (site i = 0 .. L-1, spin s = 0 up, 1 down);
  * a Fock state is the bit mask of its occupied modes; the ordering sign of
    c_m and c+_m is (-1)^(number of occupied modes below m) (Jordan-Wigner);
  * a sector (N, 2Sz) holds the states with N electrons and N_up - N_down = 2Sz,
    in increasing bit-mask order;
  * the single-particle Green's function of mode 0 (site 0, spin up) is reported
    as its Lehmann poles: addition poles at E_n(N+1) - E_0 with weight
    |<n|c+_0|0>|^2, removal poles at E_0 - E_m(N-1) with weight |<m|c_0|0>|^2;
    poles closer than POLE_MERGE are merged (weights summed), poles of weight
    below POLE_DROP are dropped.

License: Apache-2.0. ASCII-only source.
"""

from dataclasses import dataclass, field

import numpy as np

POLE_MERGE = 1e-8      # poles closer than this are one pole (degenerate levels)
POLE_DROP = 1e-10      # poles of smaller weight are zero by symmetry, not physics


# -- models ------------------------------------------------------------------------

@dataclass
class Model:
    """L sites: hopping h (L x L, symmetric, zero diagonal), on-site energies eps,
    on-site repulsions u."""
    h: np.ndarray
    eps: np.ndarray
    u: np.ndarray
    name: str = ""

    def __post_init__(self):
        self.h = np.asarray(self.h, dtype=float)
        self.eps = np.asarray(self.eps, dtype=float)
        self.u = np.asarray(self.u, dtype=float)
        n = len(self.eps)
        assert self.h.shape == (n, n) and len(self.u) == n
        assert np.allclose(self.h, self.h.T) and not np.any(np.diag(self.h))

    @property
    def nsite(self):
        return len(self.eps)


def hubbard_dimer(t, u, mu=0.0):
    """Two sites, H = -t sum_s (c+_1s c_2s + h.c.) + U sum_i n_iu n_id - mu N."""
    return Model(h=[[0.0, -t], [-t, 0.0]], eps=[-mu, -mu], u=[u, u],
                 name=f"hubbard-dimer t={t:g} U={u:g}")


def anderson_two_site(eps_d, u, v, eps_c=0.0):
    """Site 0 = impurity d (eps_d, U), site 1 = one bath orbital c (eps_c), hybridised
    by V: H = eps_d n_d + U n_du n_dd + eps_c n_c + V sum_s (d+_s c_s + h.c.)."""
    return Model(h=[[0.0, v], [v, 0.0]], eps=[eps_d, eps_c], u=[u, 0.0],
                 name=f"anderson-2site eps_d={eps_d:g} U={u:g} V={v:g} eps_c={eps_c:g}")


def hubbard_chain(nsite, t, u, periodic=False):
    """Open (or periodic) chain of L sites, nearest-neighbour hopping -t."""
    h = np.zeros((nsite, nsite))
    for i in range(nsite - 1):
        h[i, i + 1] = h[i + 1, i] = -t
    if periodic and nsite > 2:
        h[0, -1] = h[-1, 0] = -t
    return Model(h=h, eps=np.zeros(nsite), u=np.full(nsite, float(u)),
                 name=f"hubbard-chain L={nsite} t={t:g} U={u:g}")


# -- Fock space ----------------------------------------------------------------------

def _popcount(x):
    return bin(x).count("1")


def _nup(state):
    return _popcount(state & 0x5555555555555555)


def sector_states(nsite, nel, twosz):
    """States with nel electrons and N_up - N_down = twosz, increasing bit mask."""
    out = []
    for s in range(1 << (2 * nsite)):
        if _popcount(s) == nel:
            nu = _nup(s)
            if nu - (nel - nu) == twosz:
                out.append(s)
    return out


def _sign_below(state, mode):
    """(-1)^(number of occupied modes below `mode`)."""
    return -1.0 if _popcount(state & ((1 << mode) - 1)) & 1 else 1.0


def apply_annihilate(state, mode):
    """c_mode |state> = sign |state'>, or (0, None)."""
    if not (state >> mode) & 1:
        return 0.0, None
    return _sign_below(state, mode), state ^ (1 << mode)


def apply_create(state, mode):
    """c+_mode |state> = sign |state'>, or (0, None)."""
    if (state >> mode) & 1:
        return 0.0, None
    return _sign_below(state, mode), state | (1 << mode)


def hamiltonian(model, states):
    """Dense Hamiltonian of one sector, in the order of `states`."""
    index = {s: k for k, s in enumerate(states)}
    dim = len(states)
    H = np.zeros((dim, dim))
    L = model.nsite
    for k, s in enumerate(states):
        diag = 0.0
        for i in range(L):
            nu = (s >> (2 * i)) & 1
            nd = (s >> (2 * i + 1)) & 1
            diag += model.eps[i] * (nu + nd) + model.u[i] * nu * nd
        H[k, k] = diag
        for i in range(L):
            for j in range(L):
                if i == j or model.h[i, j] == 0.0:
                    continue
                for spin in (0, 1):
                    s1, st1 = apply_annihilate(s, 2 * j + spin)
                    if st1 is None:
                        continue
                    s2, st2 = apply_create(st1, 2 * i + spin)
                    if st2 is None:
                        continue
                    H[index[st2], k] += model.h[i, j] * s1 * s2
    return H


# -- results -------------------------------------------------------------------------

@dataclass
class Sector:
    nel: int
    twosz: int
    states: list
    energies: np.ndarray
    vectors: np.ndarray          # columns are eigenvectors


@dataclass
class GroundState:
    """Ground state of one sector and its observables."""
    model: Model
    nel: int
    twosz: int
    e0: float
    gap: float                   # to the next level of the same sector
    spectrum: np.ndarray         # all levels of the sector, ascending
    docc: np.ndarray             # <n_iu n_id>
    szsz: np.ndarray             # <Sz_i Sz_j>
    poles: list = field(default_factory=list)   # [(omega, weight)], ascending


def diagonalise(model, nel, twosz):
    states = sector_states(model.nsite, nel, twosz)
    if not states:
        return Sector(nel, twosz, [], np.zeros(0), np.zeros((0, 0)))
    e, v = np.linalg.eigh(hamiltonian(model, states))
    return Sector(nel, twosz, states, e, v)


def _site_numbers(state, i):
    return (state >> (2 * i)) & 1, (state >> (2 * i + 1)) & 1


def ground_state(model, nel, twosz, green=True):
    """Ground state of sector (nel, twosz); it must be non-degenerate in the sector."""
    sec = diagonalise(model, nel, twosz)
    if len(sec.energies) == 0:
        raise ValueError("empty sector")
    gap = float(sec.energies[1] - sec.energies[0]) if len(sec.energies) > 1 else float("inf")
    if gap < 1e-8:
        raise ValueError(f"degenerate ground state in sector N={nel}, 2Sz={twosz}: gap {gap:.2e}")
    c = sec.vectors[:, 0]
    L = model.nsite
    prob = c * c
    docc = np.zeros(L)
    sz = np.zeros((len(sec.states), L))
    for k, s in enumerate(sec.states):
        for i in range(L):
            nu, nd = _site_numbers(s, i)
            docc[i] += prob[k] * nu * nd
            sz[k, i] = 0.5 * (nu - nd)
    szsz = np.einsum("k,ki,kj->ij", prob, sz, sz)
    gs = GroundState(model, nel, twosz, float(sec.energies[0]), gap, sec.energies.copy(), docc, szsz)
    if green:
        gs.poles = green_poles(model, sec)
    return gs


def green_poles(model, sec, mode=0):
    """Lehmann poles of G_mode(omega) from the ground state (column 0) of `sec`."""
    e0 = sec.energies[0]
    c = sec.vectors[:, 0]
    spin = mode % 2
    dsz = 1 if spin == 0 else -1
    raw = []
    for dn, op, sign_w in ((+1, apply_create, +1.0), (-1, apply_annihilate, -1.0)):
        tgt = diagonalise(model, sec.nel + dn, sec.twosz + dn * dsz)
        if len(tgt.states) == 0:
            continue
        index = {s: k for k, s in enumerate(tgt.states)}
        phi = np.zeros(len(tgt.states))          # op |0> in the target basis
        for k, s in enumerate(sec.states):
            sg, s2 = op(s, mode)
            if s2 is not None:
                phi[index[s2]] += sg * c[k]
        amp = tgt.vectors.T @ phi
        for n in range(len(tgt.energies)):
            omega = (tgt.energies[n] - e0) if dn > 0 else (e0 - tgt.energies[n])
            raw.append((float(omega), float(amp[n] ** 2)))
    return merge_poles(raw)


def merge_poles(raw):
    raw = sorted(raw)
    out = []
    for w, a in raw:
        if out and w - out[-1][0] < POLE_MERGE:
            out[-1][1] += a
        else:
            out.append([w, a])
    return [(w, a) for w, a in out if a >= POLE_DROP]


# -- closed forms (shared/canonical-equations/hf-l0-two-site-models.md) --------------

def hubbard_dimer_e0(t, u):
    """HF-L0-3: half-filled singlet ground state, E0 = (U - sqrt(U^2 + 16 t^2)) / 2."""
    return 0.5 * (u - np.sqrt(u * u + 16.0 * t * t))


def hubbard_dimer_docc(t, u):
    """HF-L0-4: total double occupancy dE0/dU = (1 - U / sqrt(U^2 + 16 t^2)) / 2."""
    return 0.5 * (1.0 - u / np.sqrt(u * u + 16.0 * t * t))


def anderson_symmetric_e0(u, v):
    """HF-L0-6: eps_d = -U/2, eps_c = 0, two electrons: E0 = -U/4 - sqrt(U^2/16 + 4 V^2)."""
    return -0.25 * u - np.sqrt(u * u / 16.0 + 4.0 * v * v)


def anderson_symmetric_exchange(u, v):
    """HF-L0-7: singlet-triplet splitting E_T - E_0, triplet at -U/2; -> 8 V^2 / U."""
    return -0.25 * u + np.sqrt(u * u / 16.0 + 4.0 * v * v)


def anderson_symmetric_docc(u, v):
    """HF-L0-8: impurity double occupancy 1/4 - (U/16) / sqrt(U^2/16 + 4 V^2)."""
    return 0.25 - (u / 16.0) / np.sqrt(u * u / 16.0 + 4.0 * v * v)


if __name__ == "__main__":
    gs = ground_state(hubbard_dimer(1.0, 4.0), 2, 0)
    print(f"Hubbard dimer t = 1, U = 4: E0 = {gs.e0:.12f} (closed form {hubbard_dimer_e0(1, 4):.12f})")
    gs = ground_state(anderson_two_site(-2.0, 4.0, 0.5), 2, 0)
    print(f"Anderson two-site U = 4, V = 0.5: E0 = {gs.e0:.12f} (closed form {anderson_symmetric_e0(4, 0.5):.12f})")
