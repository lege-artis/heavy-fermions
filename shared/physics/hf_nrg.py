"""hf_nrg.py -- heavy-fermions reference oracle, level L3: Wilson's numerical renormalisation group for the
single-impurity Anderson model (Wilson 1975; Krishna-murthy, Wilkins and Wilson 1980).

Canonical tier: shared/canonical-equations/hf-l3-nrg.md (HF-L3-1 .. 10).

Model: H = eps_d n_d + U n_du n_dd + sum_k eps_k c+_k c_k + V sum_k (d+ c_k + h.c.), flat band of half-width
D = 1, hybridisation width Gamma = pi rho0 V^2 (= Delta of level L1).

Logarithmic discretisation and the Wilson chain (Bulla, Costi and Pruschke 2008, eqs. 32-36, flat band):
    xi0 = 2 Gamma,  impurity-chain coupling  V0 = sqrt(xi0 / pi),
    t_n = (1 + 1/L) (1 - L^-(n+1)) / (2 sqrt(1 - L^-(2n+1)) sqrt(1 - L^-(2n+3))) * L^(-n/2),
    H_N = L^((N-1)/2) [ H_imp + V0 sum_s (f+_0s d_s + h.c.) + sum_{n<N} t_n sum_s (f+_ns f_n+1,s + h.c.) ],
    H_N+1 = sqrt(L) H_N + L^(N/2) t_N sum_s (f+_Ns f_N+1,s + h.c.).
The energies of H_N are those of the original chain times L^((N-1)/2): O(1) at every step.

Iterative diagonalisation in blocks of the conserved charge Q (electrons) and 2Sz:
  * a state of step N+1 is |r, s> = S+_s |r>, with |r> a kept eigenstate of H_N and S+_s the creation string of
    the new site (s = 0, up, down, updown = c+_up c+_dn |0>): the new site's operators stand to the left;
  * hence <r', s'| f+_N f_N+1 |r, s> = (-1)^n(s') <s'|c|s> <r'|f+_N|r>, and f_N+1 acts on s alone;
  * after each step the states with energy <= EMAX are kept (at most NKEEP_CAP; all of a degenerate multiplet:
    the cut is moved up to the next gap larger than DEGEN_TOL), energies are shifted so that the ground state is 0;
  * H_N+1 is built and diagonalised block by block in (Q, 2Sz), never as one dense matrix.

Thermodynamics: T chi_imp at T_N from every eigenstate of H_N before truncation (the discarded states are exact
eigenstates of H_N), the free chain truncated alike subtracted, even-odd averaged; Wilson's T_K. The chain with
Gamma describes the continuum with Gamma / A_Lambda (a_lambda). Measured convergence and the acceptance of
increment 3: tests/test_l3_oracle.py; canonical tier HF-L3-1 .. 10.

Dynamics (dynamics=True): d+_up and n_d are carried through the iteration as operators of the old sites; at each
step the ground multiplet's poles of the impurity Green's function are recorded; spectral_poles patches the
steps of one parity together, broaden and a_smoothed give A_up(omega), and n_d gives Friedel's sum rule.

Step N = 0 is the impurity together with chain site 0 (16 states, nothing truncated); the impurity enters as the
"site -1" with f_-1 = d and coupling V0 in place of t.

License: Apache-2.0. ASCII-only source.
"""

from dataclasses import dataclass, field

import numpy as np

EMAX = 15.0             # default truncation: keep the states of H_N with energy <= EMAX (ground state 0)
NKEEP_CAP = 6000        # and never more than this many (memory); None/0 = no cap
DEGEN_TOL = 1e-8

# The four states of one site and the annihilators c_up, c_dn in the basis (0, up, dn, updown = c+_up c+_dn |0>).
SITE_Q = np.array([0, 1, 1, 2])
SITE_SZ = np.array([0, 1, -1, 0])                 # 2 Sz
C_UP = np.zeros((4, 4))
C_DN = np.zeros((4, 4))
C_UP[0, 1] = 1.0                                  # c_up |up> = |0>
C_UP[2, 3] = 1.0                                  # c_up c+_up c+_dn |0> = c+_dn |0> = |dn>
C_DN[0, 2] = 1.0                                  # c_dn |dn> = |0>
C_DN[1, 3] = -1.0                                 # c_dn c+_up c+_dn |0> = -c+_up |0> = -|up>
SITE_PARITY = np.diag((-1.0) ** SITE_Q)
SPINS = (("up", C_UP, 1), ("dn", C_DN, -1))       # name, annihilator, change of 2Sz by its creator

# Rounding model for tools/make_golden.py: when set to a numpy Generator, every block is perturbed before its
# diagonalisation by a symmetric matrix of elements uniform in +- eps max|H| -- the backward error of a stable
# eigensolver -- and its eigenvectors afterwards by elements uniform in +- sqrt(n) eps (the loss of orthogonality
# of Householder + QL, which LAPACK's eigh does not show), so that the golden tolerances can be measured as the
# oracle's own sensitivity to rounding.
ROUNDING_NOISE = None


def wilson_hopping(n, lam):
    """t_n of the flat band (D = 1), Bulla et al. 2008 eq. 33."""
    return ((1 + 1 / lam) * (1 - lam ** (-n - 1))
            / (2 * np.sqrt(1 - lam ** (-2 * n - 1)) * np.sqrt(1 - lam ** (-2 * n - 3))) * lam ** (-n / 2))


def impurity_coupling(gamma):
    """V0 = sqrt(xi0/pi), xi0 = 2 Gamma (flat band of half-width 1)."""
    return np.sqrt(2 * gamma / np.pi)


def a_lambda(lam):
    """A_Lambda = (1/2) ln L (1 + 1/L)/(1 - 1/L): the factor by which the logarithmic discretisation reduces the
    density of states at the Fermi level (Krishna-murthy et al. 1980; Bulla et al. 2008 eq. 21). The discrete chain
    with Gamma describes the continuum with Gamma / A_Lambda."""
    return 0.5 * np.log(lam) * (1 + 1 / lam) / (1 - 1 / lam)


@dataclass
class Step:
    """One step N of the iteration. energies, q, sz: the kept states (ascending, ground state 0); all_energies,
    all_q, all_sz: every eigenstate of H_N before truncation (for the thermodynamics at T_N); shift: the ground
    energy removed; nstates: dimension of H_N; fdag (last step only): the blocks <w'| f+_N,s |w>."""
    n: int
    energies: np.ndarray
    q: np.ndarray
    sz: np.ndarray
    shift: float
    fdag: dict = field(default_factory=dict)
    nstates: int = 0
    all_energies: np.ndarray = None
    all_q: np.ndarray = None
    all_sz: np.ndarray = None
    # dynamics (run with dynamics=True): the ground multiplet of H_N and the impurity poles from it, energies of
    # H_N (ground state 0, units of step N): particle = (E_r, <|<r|d+_up|g>|^2>_g), hole = (E_r, <|<r|d_up|g>|^2>_g)
    ground: int = 0
    n_d: float = None
    particle: tuple = None
    hole: tuple = None


# The iteration works on blocks of fixed (Q, 2Sz): a block holds its energies (ascending) and, between steps,
# the matrices F[spin][(Q, Sz)] = <w'| f+_N,spin |w> from the block (Q, Sz) to (Q + 1, Sz +- 1).

def _initial(impurity, eps_d, u, lam):
    """The single site before the first step: the impurity (as step -1, energies L^-1 H_imp) or f_0 (H_0 = 0)."""
    e = lam ** (-1.0) * np.array([0.0, eps_d, eps_d, 2 * eps_d + u]) if impurity else np.zeros(4)
    blocks = {(int(q), int(z)): np.array([ei]) for q, z, ei in zip(SITE_Q, SITE_SZ, e)}
    fdag = {"up": {(0, 0): np.ones((1, 1)), (1, -1): np.ones((1, 1))},     # c+_up |0> = |up>, c+_up |dn> = |ud>
            "dn": {(0, 0): np.ones((1, 1)), (1, 1): -np.ones((1, 1))}}     # c+_dn |up> = -|ud>
    return blocks, fdag


def _add_site(blocks, fdag, hop, scale):
    """Add one site to the kept blocks: H' = scale * E_r + hop * sum_s (f+_old,s f_new,s + h.c.) on |r, s> = S+_s |r>,
    block by block in (Q, 2Sz). Returns the new blocks {key: (energies, vectors, segments)} and the new
    F[spin][key] = <w'| f+_new,spin |w>."""
    new = {}
    keys = sorted({(q + int(SITE_Q[s]), z + int(SITE_SZ[s])) for (q, z) in blocks for s in range(4)})
    for key in keys:
        segs, off = {}, 0                       # site state s -> (old key, offset, length) in the new block
        for s in range(4):
            ok = (key[0] - int(SITE_Q[s]), key[1] - int(SITE_SZ[s]))
            if ok in blocks:
                segs[s] = (ok, off, len(blocks[ok]))
                off += len(blocks[ok])
        h = np.zeros((off, off))
        for s, (ok, o, m) in segs.items():
            h[o:o + m, o:o + m] = np.diag(scale * blocks[ok])
        for name, c, dz in SPINS:
            # <r', s'| f+_old f_new |r, s> = (-1)^n(s') <s'|c|s> <r'|f+_old|r>
            for sp, s in zip(*np.nonzero(c)):
                if s not in segs or sp not in segs:
                    continue
                ok, o, m = segs[s]
                okp, op, mp = segs[sp]
                f = fdag[name].get(ok)
                if f is None:
                    continue
                t = hop * SITE_PARITY[sp, sp] * c[sp, s] * f
                h[op:op + mp, o:o + m] += t
                h[o:o + m, op:op + mp] += t.T
        if ROUNDING_NOISE is not None:
            x = ROUNDING_NOISE.uniform(-1.0, 1.0, h.shape) * np.finfo(float).eps * np.abs(h).max()
            h = h + (x + x.T) / 2
        e, v = np.linalg.eigh(h)
        if ROUNDING_NOISE is not None:
            # and the eigenvectors by a loss of orthogonality of sqrt(n) eps, that of Householder + QL solvers
            v = v + ROUNDING_NOISE.uniform(-1.0, 1.0, v.shape) * np.finfo(float).eps * np.sqrt(len(e))
        new[key] = (e, v, segs)
    new_fdag = {"up": {}, "dn": {}}
    for name, c, dz in SPINS:
        cd = c.T                                    # c+ on the new site; f+_new stands left of S+_s: no sign
        for key, (e, v, segs) in new.items():
            kt = (key[0] + 1, key[1] + dz)
            if kt not in new:
                continue
            et, vt, segt = new[kt]
            m = np.zeros((len(et), len(e)))
            for sp, s in zip(*np.nonzero(cd)):
                if s in segs and sp in segt:
                    _, o, ln = segs[s]
                    _, op, lnp = segt[sp]
                    m += cd[sp, s] * (vt[op:op + lnp, :].T @ v[o:o + ln, :])
            new_fdag[name][key] = m
    return new, new_fdag


def _transform_impurity(new, dop, nop):
    """The impurity operators of the old sites in the new eigenbasis. d+_up and n_d act on the old part of
    |r, s> = S+_s |r>: moving d+ past S+_s costs (-1)^n(s), n_d is even:
        <r', s'| d+ |r, s> = delta_ss' (-1)^n(s) <r'|d+|r>,   <r', s'| n_d |r, s> = delta_ss' <r'|n_d|r>.
    dop[key]: <w'|d+_up|w> from (Q, 2Sz) to (Q + 1, 2Sz + 1); nop[key]: <w'|n_d|w> within (Q, 2Sz)."""
    nd, nn = {}, {}
    for key, (e, v, segs) in new.items():
        m = np.zeros((len(e), len(e)))
        for s, (ok, o, ln) in segs.items():
            m += v[o:o + ln, :].T @ nop[ok] @ v[o:o + ln, :]
        nn[key] = m
        kt = (key[0] + 1, key[1] + 1)
        if kt not in new:
            continue
        et, vt, segt = new[kt]
        m = np.zeros((len(et), len(e)))
        for s, (ok, o, ln) in segs.items():
            if s in segt and ok in dop:
                _, op, lnp = segt[s]
                m += SITE_PARITY[s, s] * (vt[op:op + lnp, :].T @ dop[ok] @ v[o:o + ln, :])
        nd[key] = m
    return nd, nn


def _poles(new, nd, nn, shift):
    """The ground multiplet (E - E_0 <= DEGEN_TOL/2) and the impurity poles from it, averaged over the multiplet."""
    ground = [(key, i) for key, (e, _, _) in new.items() for i in range(len(e)) if e[i] - shift <= 0.5 * DEGEN_TOL]
    pe, pw, he, hw, ndv = [], [], [], [], 0.0
    for key, i in ground:
        ndv += nn[key][i, i]
        kt = (key[0] + 1, key[1] + 1)
        if key in nd:                                      # d+ |g>: into (Q + 1, 2Sz + 1)
            pe.append(new[kt][0] - shift)
            pw.append(nd[key][:, i] ** 2)
        kf = (key[0] - 1, key[1] - 1)
        if kf in nd:                                       # d |g>: <r|d|g> = <g|d+|r>, from (Q - 1, 2Sz - 1)
            he.append(new[kf][0] - shift)
            hw.append(nd[kf][i, :] ** 2)
    g = len(ground)
    cat = lambda xs: np.concatenate(xs) if xs else np.zeros(0)  # noqa: E731
    return g, ndv / g, (cat(pe), cat(pw) / g), (cat(he), cat(hw) / g)


def _cut(e_sorted, emax, nkeep):
    """Number of states kept from the ascending energies: those <= emax, at most nkeep; the cut is moved up
    to the next gap larger than DEGEN_TOL, so that no multiplet is split."""
    k = len(e_sorted)
    if emax is not None:
        k = int(np.searchsorted(e_sorted, emax, side="right"))
    if nkeep:
        k = min(k, nkeep)
    k = max(k, 1)
    while k < len(e_sorted) and e_sorted[k] - e_sorted[k - 1] < DEGEN_TOL:
        k += 1
    return k


def run(eps_d, u, gamma, lam=2.0, nmax=40, nkeep=None, impurity=True, emax=None, cap=NKEEP_CAP, dynamics=False):
    """Iterate the NRG to step nmax. Returns the list of Step (N = 0 .. nmax).
    Truncation after each step: by number (nkeep given: the lowest nkeep states, the increment-1 rule) or by energy
    (otherwise: E <= emax, default EMAX, at most cap states). impurity=False: the free Wilson chain f_0 .. f_N
    alone (eps_d, u, gamma ignored), for the subtraction in impurity_susceptibility. dynamics=True (impurity chain):
    carry d+_up and n_d through the iteration and record the ground multiplet's impurity poles at every step."""
    if nkeep is None:
        emax, nkeep = (EMAX if emax is None else emax), cap
    steps = []
    blocks, fdag = _initial(impurity, eps_d, u, lam)
    dynamics = dynamics and impurity
    if dynamics:
        dop = {k: m.copy() for k, m in fdag["up"].items()}             # d+_up on the impurity alone
        nop = {k: np.full((1, 1), float(k[0])) for k in blocks}         # n_d = Q of the impurity alone
    if not impurity:
        e = np.zeros(4)
        steps.append(Step(0, e, SITE_Q.copy(), SITE_SZ.copy(), 0.0, {}, 4, e.copy(), SITE_Q.copy(), SITE_SZ.copy()))
    first = 0 if impurity else 1
    for n in range(first, nmax + 1):
        hop = impurity_coupling(gamma) if (impurity and n == 0) else wilson_hopping(n - 1, lam)
        # H_n = sqrt(L) H_{n-1} + L^((n-1)/2) * hop * (...)
        new, nf = _add_site(blocks, fdag, lam ** ((n - 1) / 2) * hop, np.sqrt(lam))
        if dynamics:
            nd, nn = _transform_impurity(new, dop, nop)
        alle = np.concatenate([new[key][0] for key in new])
        allq = np.concatenate([np.full(len(new[key][0]), key[0]) for key in new])
        allz = np.concatenate([np.full(len(new[key][0]), key[1]) for key in new])
        order = np.argsort(alle, kind="stable")
        shift = alle[order[0]]
        es = alle[order] - shift
        k = _cut(es, emax, nkeep)
        ecut = es[k - 1]
        blocks, keep = {}, {}
        for key, (e, v, segs) in new.items():
            # the cut lies in a gap of at least DEGEN_TOL: half of it as margin makes the count independent of how
            # e - shift is rounded (x87 extended precision on the i386 Pascal build kept one ulp more, 2026-11-28)
            nk = int(np.count_nonzero(e - shift <= ecut + 0.5 * DEGEN_TOL))
            if nk:
                blocks[key] = e[:nk] - shift
                keep[key] = nk
        fdag = {name: {key: m[:keep[(key[0] + 1, key[1] + dz)], :keep[key]]
                       for key, m in nf[name].items() if key in keep and (key[0] + 1, key[1] + dz) in keep}
                for name, _, dz in SPINS}
        kq = allq[order][:k]
        kz = allz[order][:k]
        steps.append(Step(n, es[:k].copy(), kq.copy(), kz.copy(), float(shift), {}, len(alle),
                          es.copy(), allq[order].copy(), allz[order].copy()))
        if dynamics:
            st = steps[-1]
            st.ground, st.n_d, st.particle, st.hole = _poles(new, nd, nn, shift)
            dop = {key: m[:keep[(key[0] + 1, key[1] + 1)], :keep[key]]
                   for key, m in nd.items() if key in keep and (key[0] + 1, key[1] + 1) in keep}
            nop = {key: m[:keep[key], :keep[key]] for key, m in nn.items() if key in keep}
    steps[-1].fdag = fdag
    return steps


# -- the U = 0 reference: a quadratic chain --------------------------------------------------------------

def single_particle_levels(eps_d, gamma, lam, n):
    """One-particle levels of H_n at U = 0 (same scaling): the (n + 2) x (n + 2) tridiagonal chain d, f_0 .. f_n."""
    m = n + 2
    h = np.zeros((m, m))
    h[0, 0] = eps_d
    h[0, 1] = h[1, 0] = impurity_coupling(gamma)
    for k in range(n):
        h[k + 1, k + 2] = h[k + 2, k + 1] = wilson_hopping(k, lam)
    return np.linalg.eigvalsh(h) * lam ** ((n - 1) / 2)


# -- thermodynamics (Krishna-murthy, Wilkins and Wilson 1980) ----------------------------------------------

BETA_BAR = 0.6          # step N describes the temperature T_N = L^(-(N-1)/2) / BETA_BAR (units of D)
TK_LEVEL = 0.0701       # Wilson's definition of the Kondo temperature: T_K chi_imp(T_K) = 0.0701


def t_chi(step, lam, beta_bar=BETA_BAR, kept_only=False):
    """(T_N, T chi(T_N)) of one step: <(S_z)^2> - <S_z>^2 at beta_bar (g mu_B = k_B = 1), from every eigenstate of
    H_N before truncation (the states discarded at step N are still exact eigenstates of H_N; Krishna-murthy et
    al. 1980), or from the kept states alone (kept_only, the increment-2 estimate)."""
    e, z2 = (step.energies, step.sz) if kept_only or step.all_energies is None else (step.all_energies, step.all_sz)
    w = np.exp(-beta_bar * e)
    sz = z2 / 2.0
    z = w.sum()
    return lam ** (-(step.n - 1) / 2) / beta_bar, float((w * sz * sz).sum() / z - ((w * sz).sum() / z) ** 2)


def free_chain_t_chi(lam, n, beta_bar=BETA_BAR):
    """T chi of the free chain f_0 .. f_n exactly (no truncation): a sum over its one-particle levels e,
    each spin-degenerate level contributing f (1 - f) / 2, f = 1/(exp(beta_bar e) + 1), in the units of H_n."""
    h = np.zeros((n + 1, n + 1))
    for k in range(n):
        h[k, k + 1] = h[k + 1, k] = wilson_hopping(k, lam)
    eps = np.linalg.eigvalsh(h) * lam ** ((n - 1) / 2)
    f = 1.0 / (np.exp(np.clip(beta_bar * eps, -700, 700)) + 1.0)
    return float(np.sum(f * (1 - f)) / 2)


def impurity_susceptibility(eps_d, u, gamma, lam=2.0, nmax=60, nkeep=None, emax=None, beta_bar=BETA_BAR,
                            subtract="nrg", kept_only=False, cap=NKEEP_CAP):
    """T chi_imp(T) = T chi(chain with impurity) - T chi(free chain), step by step.
    The two chains differ by one site, so the free chain of step N is taken with N + 1 sites (f_0 .. f_N)
    against the impurity chain d, f_0 .. f_N: the same temperature T_N, the same scaling. subtract="nrg": the
    free chain by the same NRG and truncation (errors common to both cancel); "exact": by free_chain_t_chi.
    Returns arrays T (descending) and T chi_imp."""
    full = run(eps_d, u, gamma, lam=lam, nmax=nmax, nkeep=nkeep, emax=emax, cap=cap)
    if subtract == "nrg":
        free = [t_chi(b, lam, beta_bar, kept_only)[1]
                for b in run(0.0, 0.0, 0.0, lam=lam, nmax=nmax, nkeep=nkeep, emax=emax, cap=cap, impurity=False)]
    else:
        free = [free_chain_t_chi(lam, n, beta_bar) for n in range(nmax + 1)]
    ts, tc = [], []
    for a, cb in zip(full, free):
        t, ca = t_chi(a, lam, beta_bar, kept_only)
        ts.append(t)
        tc.append(ca - cb)
    return np.array(ts), np.array(tc)


def averaged(ts, tchi):
    """Even and odd steps oscillate about each other (the two chains differ by one site, so for one parity
    only one of them has a zero mode): the mean of consecutive steps, at the geometric mean temperature."""
    return np.sqrt(ts[:-1] * ts[1:]), (tchi[:-1] + tchi[1:]) / 2


def kondo_temperature_wilson(ts, tchi, level=TK_LEVEL):
    """T_K from T chi_imp(T_K) = level on the averaged curve, interpolated linearly in ln T (Wilson 1975)."""
    t, c = averaged(ts, tchi)
    for k in range(len(t) - 1, 0, -1):                       # from low T upwards: the last crossing
        if c[k] < level <= c[k - 1]:
            x = (c[k - 1] - level) / (c[k - 1] - c[k])
            return float(np.exp(np.log(t[k - 1]) + x * (np.log(t[k]) - np.log(t[k - 1]))))
    raise ValueError("T chi_imp does not cross the level within the steps computed")


# -- dynamics: the impurity spectral function (Sakai, Shimizu and Kasuya 1989; Costi, Hewson and Zlatic 1994;
#    Bulla, Costi and Vollhardt 2001) ----------------------------------------------------------------------

X_WINDOW = 2.0          # step N contributes the poles with E in [X_WINDOW, X_WINDOW L) (its own energies)
B_BROAD = 0.6           # width of the logarithmic Gaussian


def spectral_poles(steps, lam, x0=X_WINDOW):
    """The poles of A_up(omega) at T = 0. Even and odd steps have different spectra (the chain ends on a site with or
    without a zero mode), so only the steps of the last step's parity are used, two steps apart: their units differ
    by L, and step N contributes its poles with E in [x0, x0 L) in its own units (the first step used everything
    above x0, the last everything below x0 L). The windows then tile the frequency axis. Physical frequency
    omega = E L^(-(N-1)/2); hole poles at -omega. Returns arrays omega, weight."""
    use = [st for st in steps if (st.n - steps[-1].n) % 2 == 0]
    om, wt = [], []
    for k, st in enumerate(use):
        scale = lam ** (-(st.n - 1) / 2)
        a = 0.5 * DEGEN_TOL if k == len(use) - 1 else x0
        b = np.inf if k == 0 else x0 * lam
        for sign, (e, w) in ((1.0, st.particle), (-1.0, st.hole)):
            sel = (e >= a) & (e < b)
            om.append(sign * e[sel] * scale)
            wt.append(w[sel])
    return np.concatenate(om), np.concatenate(wt)


def broaden(omega, poles, weights, b=B_BROAD):
    """A(omega) = sum_p w_p P(omega, omega_p), the logarithmic Gaussian (Bulla et al. 2001, eq. 21):
    P = exp(-b^2/4) / (b |omega_p| sqrt(pi)) exp(-(ln(omega/omega_p)/b)^2) for omega omega_p > 0, else 0.
    It conserves the weight of each pole and keeps the poles' logarithmic spacing; omega must not be 0."""
    omega = np.atleast_1d(np.asarray(omega, dtype=float))
    out = np.zeros_like(omega)
    for x in (1.0, -1.0):
        m, sel = omega * x > 0, poles * x > 0
        if not m.any() or not sel.any():
            continue
        wo, po, pw = np.abs(omega[m])[:, None], np.abs(poles[sel])[None, :], weights[sel][None, :]
        out[m] = (pw * np.exp(-b * b / 4) / (b * po * np.sqrt(np.pi)) * np.exp(-(np.log(wo / po) / b) ** 2)).sum(axis=1)
    return out


def spectral_function(eps_d, u, gamma, lam=2.0, nmax=40, emax=None, cap=NKEEP_CAP, x0=X_WINDOW):
    """Steps (with dynamics), and the discrete poles of A_up(omega) assembled from them."""
    steps = run(eps_d, u, gamma, lam=lam, nmax=nmax, emax=emax, cap=cap, dynamics=True)
    om, wt = spectral_poles(steps, lam, x0)
    return steps, om, wt


def a_smoothed(om, wt, w0, lam, b=B_BROAD, npts=120):
    """The broadened A_up averaged over one log-period of the poles (a factor L^2 in omega: the steps of one parity
    are two apart) around +-w0, divided by exp(-b^2/4): the logarithmic Gaussian conserves the weight of each pole,
    so a constant density comes out multiplied by exp(-b^2/4) (int exp(x) exp(-x^2/b^2) dx = b sqrt(pi) e^(b^2/4)).
    This is the estimator of A(0) (w0 well below T_K) and of the smooth line shape."""
    w = w0 * np.exp(np.linspace(-np.log(lam), np.log(lam), npts, endpoint=False))
    return float(0.5 * (broaden(w, om, wt, b) + broaden(-w, om, wt, b)).mean() * np.exp(b * b / 4))


def window_sums(st, lam, x0=X_WINDOW):
    """Basis-independent summary of one step's poles for the golden vectors: particle and hole weight and first
    moment (in the step's units) of the poles with E in [x0, x0 L)."""
    out = []
    for e, w in (st.particle, st.hole):
        sel = (e >= x0) & (e < x0 * lam)
        out += [float(w[sel].sum()), float((w[sel] * e[sel]).sum())]
    return out
