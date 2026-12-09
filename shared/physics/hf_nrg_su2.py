"""hf_nrg_su2.py -- heavy-fermions reference oracle, level L3: the numerical renormalisation group with the spin
SU(2) symmetry used (Wilson 1975; Krishna-murthy, Wilkins and Wilson 1980), for the single-impurity Anderson model.

The same chain and the same iteration as hf_nrg.py, but a block is labelled by the charge Q and the total spin S, and
holds one entry per multiplet (2S + 1 states). Operators are stored as reduced matrix elements (Wigner-Eckart,
Condon-Shortley phases):
    <r' S' m'| f+_sigma |r S m> = <S m; 1/2 sigma | S' m'> <r'|| f+ ||r>.
A new multiplet of step N+1 couples a kept multiplet r of step N with the new site s = 0, the doublet, or the pair
(updown = c+_up c+_dn |0>); the doublet couples to S_r + 1/2 ("p") or S_r - 1/2 ("m"). The matrix elements of the
hopping and of the new site's f+ are computed from the highest-weight states, expanded in the product basis
|r, m_r> x |s> with Clebsch-Gordan coefficients; the fermion sign is that of hf_nrg.py: the new site's operators
stand to the left, <r' s'| f+_N f_N+1 |r s> = (-1)^n(s') <s'|c|s> <r'|f+_N|r>.

What this buys: blocks smaller by about the multiplicity, and fewer entries to keep: Lambda = 2 and E_max = 15 come
within reach. What it must reproduce: hf_nrg.py, state for state, wherever both keep the same states
(tests/test_l3_su2.py).

Spins are stored doubled (s2 = 2S, an integer).

License: Apache-2.0. ASCII-only source.
"""

import math
from dataclasses import dataclass

import numpy as np

import hf_nrg as _nrg
from hf_nrg import (BETA_BAR, DEGEN_TOL, EMAX, impurity_coupling, wilson_hopping)

NKEEP_CAP = 4000        # multiplets
SITE = {0: (0, 0), 1: (1, 1), 2: (1, 1), 3: (2, 0)}   # site state -> (charge, 2Sz); 1 = up, 2 = dn, 3 = updown
C = {+1: {(0, 1): 1.0, (2, 3): 1.0},                  # <s'|c_up|s>: c_up |up> = |0>, c_up |ud> = |dn>
     -1: {(0, 2): 1.0, (1, 3): -1.0}}                 # <s'|c_dn|s>: c_dn |dn> = |0>, c_dn |ud> = -|up>
PAR = {0: 1, 1: -1, 2: -1, 3: 1}


def cg_half(j2, m2, sig, J2, M2):
    """<j m; 1/2 sigma | J M> (all doubled; sigma = +-1), Condon-Shortley."""
    if M2 != m2 + sig or abs(m2) > j2 or abs(M2) > J2:
        return 0.0
    if J2 == j2 + 1:
        return math.sqrt((j2 + sig * m2 + 2) / (2 * (j2 + 1)))
    if J2 == j2 - 1:
        return -sig * math.sqrt((j2 - sig * m2) / (2 * (j2 + 1)))
    return 0.0


def _expand(s2_new, s2_r, c):
    """The highest-weight state |S S> of a new multiplet built from (r with spin S_r) and site configuration c,
    in the product basis: list of (m2_r, site state, coefficient)."""
    if c == 0:
        return [(s2_r, 0, 1.0)]
    if c == 3:
        return [(s2_r, 3, 1.0)]
    out = []
    for sig, s in ((+1, 1), (-1, 2)):
        m2 = s2_new - sig
        k = cg_half(s2_r, m2, sig, s2_new, s2_new)
        if k != 0.0:
            out.append((m2, s, k))
    return out


def _new_config(q, s2, c):
    """The old block (Q_r, 2S_r) feeding new block (Q, 2S) through site configuration c ('p'/'m' = the doublet
    coupled to S_r + 1/2 / S_r - 1/2)."""
    if c == 0:
        return (q, s2)
    if c == 3:
        return (q - 2, s2)
    if c == "p":
        return (q - 1, s2 - 1)
    return (q - 1, s2 + 1)


CONFIGS = (0, "p", "m", 3)


def _site_code(c):
    return {0: 0, "p": 1, "m": 1, 3: 3}[c]


_KH, _KF = {}, {}


def _k_hop(s2, s2r_p, cp, s2r, c):
    """sum over the expansions of <a'| f+_N f_N+1 (both spins) |a> per unit reduced element <r'||f+||r>: the
    coefficient of the hopping between segment (r, c) and segment (r', c') of the new block of spin S."""
    key = (s2, s2r_p, cp, s2r, c)
    if key in _KH:
        return _KH[key]
    tot = 0.0
    for m2p, sp, kp in _expand(s2, s2r_p, cp):
        for m2, s, k in _expand(s2, s2r, c):
            for sig in (+1, -1):
                v = C[sig].get((sp, s))
                if v is None:
                    continue
                cg = cg_half(s2r, m2, sig, s2r_p, m2p)
                if cg != 0.0:
                    tot += kp * k * PAR[sp] * v * cg
    _KH[key] = tot
    return tot


def _k_newsite(s2p, cp, s2, c, s2r):
    """<a' S' S'| f+_{N+1,sigma} |a S S> for a, a' built on the same old multiplet r (spin S_r): the new site's
    creator, no sign; sigma = +1 if S' = S + 1/2, -1 otherwise."""
    key = (s2p, cp, s2, c, s2r)
    if key in _KF:
        return _KF[key]
    sig = 1 if s2p == s2 + 1 else -1
    tot = 0.0
    for m2p, sp, kp in _expand(s2p, s2r, cp):
        for m2, s, k in _expand(s2, s2r, c):
            if m2p != m2:
                continue
            v = C[sig].get((s, sp))                      # <sp|c+_sig|s> = <s|c_sig|sp>
            if v is not None:
                tot += kp * k * v
    _KF[key] = tot
    return tot


def _initial(eps_d, u, lam, impurity):
    e = lam ** (-1.0) * np.array([0.0, eps_d, 2 * eps_d + u]) if impurity else np.zeros(3)
    blocks = {(0, 0): np.array([e[0]]), (1, 1): np.array([e[1]]), (2, 0): np.array([e[2]])}
    red = {(0, 0): np.ones((1, 1)),                       # <1/2|| d+ ||0> = 1
           (1, 1): -math.sqrt(2.0) * np.ones((1, 1))}     # <2|| d+ ||1/2> = -sqrt(2): <ud|d+_dn|up> = -1
    return blocks, red


@dataclass
class StepSU2:
    n: int
    energies: np.ndarray          # kept multiplets, ascending
    s2: np.ndarray
    q: np.ndarray
    shift: float
    nmult: int                    # multiplets of H_N
    nstates: int                  # states of H_N (sum of 2S + 1)
    all_energies: np.ndarray
    all_s2: np.ndarray
    all_q: np.ndarray


def _add_site(blocks, red, hop, scale):
    keys = set()
    for (q, s2) in blocks:
        keys |= {(q, s2), (q + 2, s2), (q + 1, s2 + 1)}
        if s2 >= 1:
            keys.add((q + 1, s2 - 1))
    new = {}
    for key in sorted(keys):
        q, s2 = key
        segs, off = {}, 0
        for c in CONFIGS:
            ok = _new_config(q, s2, c)
            if ok in blocks and ok[1] >= 0:
                segs[c] = (ok, off, len(blocks[ok]))
                off += len(blocks[ok])
        if off == 0:
            continue
        h = np.zeros((off, off))
        for c, (ok, o, m) in segs.items():
            h[o:o + m, o:o + m] = np.diag(scale * blocks[ok])
        for cp, (okp, op, mp) in segs.items():
            for c, (ok, o, m) in segs.items():
                if okp[0] != ok[0] + 1 or ok not in red or (okp[0], okp[1]) not in _targets(ok):
                    continue
                r = red[ok].get(okp[1]) if isinstance(red[ok], dict) else None
                if r is None:
                    continue
                k = _k_hop(s2, okp[1], cp, ok[1], c)
                if k != 0.0:
                    h[op:op + mp, o:o + m] += hop * k * r
                    h[o:o + m, op:op + mp] += hop * k * r.T
        if _nrg.ROUNDING_NOISE is not None:            # the rounding model of hf_nrg.py, for the golden tolerances
            x = _nrg.ROUNDING_NOISE.uniform(-1.0, 1.0, h.shape) * np.finfo(float).eps * np.abs(h).max()
            h = h + (x + x.T) / 2
        e, v = np.linalg.eigh(h)
        if _nrg.ROUNDING_NOISE is not None:
            v = v + _nrg.ROUNDING_NOISE.uniform(-1.0, 1.0, v.shape) * np.finfo(float).eps * np.sqrt(len(e))
        new[key] = (e, v, segs)
    # reduced elements of the new site's f+ in the new eigenbasis
    nred = {}
    for key, (e, v, segs) in new.items():
        q, s2 = key
        for s2p in (s2 + 1, s2 - 1):
            kt = (q + 1, s2p)
            if s2p < 0 or kt not in new:
                continue
            et, vt, segt = new[kt]
            sig = 1 if s2p == s2 + 1 else -1
            cg = cg_half(s2, s2, sig, s2p, s2p)
            m = np.zeros((len(et), len(e)))
            for cp, (okp, op, mp) in segt.items():
                for c, (ok, o, ml) in segs.items():
                    if okp != ok:
                        continue
                    k = _k_newsite(s2p, cp, s2, c, ok[1])
                    if k != 0.0:
                        m += k * (vt[op:op + mp, :].T @ v[o:o + ml, :])
            nred.setdefault(key, {})[s2p] = m / cg
    return new, nred


def _targets(ok):
    q, s2 = ok
    return {(q + 1, s2 + 1), (q + 1, s2 - 1)}


def run(eps_d, u, gamma, lam=2.0, nmax=40, impurity=True, emax=None, cap=NKEEP_CAP):
    """Iterate to step nmax, truncating to the multiplets with E <= emax (default EMAX), at most cap multiplets,
    whole degenerate sets. Returns the list of StepSU2 (N = 0 .. nmax)."""
    emax = EMAX if emax is None else emax
    blocks, red0 = _initial(eps_d, u, lam, impurity)
    red = {(0, 0): {1: red0[(0, 0)]}, (1, 1): {0: red0[(1, 1)]}}   # red[(Q, 2S)][2S'] = <(Q+1, S')|| f+ ||(Q, S)>
    steps = []
    if not impurity:
        e = np.zeros(3)
        steps.append(StepSU2(0, e, np.array([0, 1, 0]), np.array([0, 1, 2]), 0.0, 3, 4, e.copy(),
                             np.array([0, 1, 0]), np.array([0, 1, 2])))
    for n in range(0 if impurity else 1, nmax + 1):
        hop = impurity_coupling(gamma) if (impurity and n == 0) else wilson_hopping(n - 1, lam)
        new, nred = _add_site(blocks, red, lam ** ((n - 1) / 2) * hop, np.sqrt(lam))
        alle = np.concatenate([new[k][0] for k in new])
        alls = np.concatenate([np.full(len(new[k][0]), k[1]) for k in new])
        allq = np.concatenate([np.full(len(new[k][0]), k[0]) for k in new])
        order = np.argsort(alle, kind="stable")
        shift = alle[order[0]]
        es = alle[order] - shift
        k = int(np.searchsorted(es, emax, side="right"))
        if cap:
            k = min(k, cap)
        k = max(k, 1)
        while k < len(es) and es[k] - es[k - 1] < DEGEN_TOL:
            k += 1
        ecut = es[k - 1]
        blocks, keep = {}, {}
        for key, (e, v, segs) in new.items():
            nk = int(np.count_nonzero(e - shift <= ecut + 0.5 * DEGEN_TOL))
            if nk:
                blocks[key] = e[:nk] - shift
                keep[key] = nk
        red = {}
        for key, d in nred.items():
            if key not in keep:
                continue
            for s2p, m in d.items():
                kt = (key[0] + 1, s2p)
                if kt in keep:
                    red.setdefault(key, {})[s2p] = m[:keep[kt], :keep[key]]
        mult = alls[order] + 1
        steps.append(StepSU2(n, es[:k].copy(), alls[order][:k].copy(), allq[order][:k].copy(), float(shift),
                             len(es), int(mult.sum()), es.copy(), alls[order].copy(), allq[order].copy()))
    return steps


def expanded(st, kept_only=False):
    """The multiplet energies repeated 2S + 1 times: the spectrum as hf_nrg.py would list it."""
    e, s2 = (st.energies, st.s2) if kept_only else (st.all_energies, st.all_s2)
    return np.sort(np.repeat(e, s2 + 1))


def t_chi(st, lam, beta_bar=BETA_BAR):
    """T chi from all multiplets of H_N: <S_z^2> = sum (2S+1) S(S+1)/3 w / Z (<S_z> = 0)."""
    w = np.exp(-beta_bar * st.all_energies) * (st.all_s2 + 1)
    s = st.all_s2 / 2.0
    return lam ** (-(st.n - 1) / 2) / beta_bar, float((w * s * (s + 1) / 3).sum() / w.sum())


def impurity_susceptibility(eps_d, u, gamma, lam=2.0, nmax=60, emax=None, cap=NKEEP_CAP, beta_bar=BETA_BAR):
    """As hf_nrg.impurity_susceptibility (free chain by the same NRG), with the SU(2) iteration."""
    full = run(eps_d, u, gamma, lam=lam, nmax=nmax, emax=emax, cap=cap)
    free = run(0.0, 0.0, 0.0, lam=lam, nmax=nmax, emax=emax, cap=cap, impurity=False)
    ts, tc = [], []
    for a, b in zip(full, free):
        t, ca = t_chi(a, lam, beta_bar)
        tc.append(ca - t_chi(b, lam, beta_bar)[1])
        ts.append(t)
    return np.array(ts), np.array(tc)
