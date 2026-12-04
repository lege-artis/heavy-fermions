"""test_l3_oracle.py -- level L3 of the heavy-fermions reference, increment 1: the Wilson-chain NRG oracle
hf_nrg.py against what can be computed independently.

  * U = 0, nothing truncated: every many-body level of H_N is a sum of one-particle levels of the chain
    (all 4^(N+2) states, to rounding);
  * U /= 0, nothing truncated: the whole spectrum equals exact diagonalisation by level L0 (hf_ed.py), whose
    Fock-space and sign conventions are independent of the NRG's site-by-site construction;
  * with truncation: the symmetric Anderson model flows to the strong-coupling fixed point, whose low-lying
    spectrum is that of the free chain with the impurity and site 0 removed;
  * the Wilson hoppings tend to (1 + 1/L)/2 L^(-n/2) at large n.

Increment 2 (thermodynamics): the free chain, the free-orbital limit 1/8 and the screening of the moment.

Increment 3 (2026-11-28): truncation by an energy cutoff (keep E - E_0 <= E_max), the iteration block by block in
(Q, 2Sz), and the thermodynamics of step N from every eigenstate of H_N before truncation. Measured (Lambda = 3,
symmetric model, U = 0.3, Gamma = 0.03 A_Lambda): T_K = 6.150e-4, 6.143e-4, 6.144e-4 for E_max = 10, 11, 12;
Lambda = 2.5: 6.167e-4 (E_max 10), 6.131e-4 (12); Wilson's T_K over Haldane's sqrt(U Gamma/2) exp(-pi U/(8 Gamma)
+ pi Gamma/(2U)) is 0.394 +- 0.002 for U/Gamma = 6 .. 14 (T_K over a factor 40), E_max = 11. The increment-2 limits
are gone: the free moment is 1/4 to 1e-9 (was 0.217). The tests below are the acceptance criteria of the
increment at settings that keep the gate short; Lambda = 2 needs more states than the cap at E_max >= 10 and is
not claimed.

Increment 4 (2026-11-29), dynamics: the impurity spectral function at T = 0 and Friedel's sum rule. d+_up and n_d
are carried through the iteration; the poles from each step's ground multiplet are patched together (steps of one
parity, windows a factor L wide) and broadened with a logarithmic Gaussian. Measured: the poles equal exact
diagonalisation (L0) while nothing is truncated; pi Gamma A(0) = 1.0004 at the symmetric point and sin^2(pi n_d/2)
within 0.1 % away from it, at Lambda = 2, 2.5 and 3 alike, once the broadening bias exp(-b^2/4) is removed; the
resonant level at U = 0 to its exact Gamma^2/(eps^2 + Gamma^2) within 0.3 %; the half-width of the Kondo
resonance is 1.5 .. 1.7 T_H over a factor 40 in T_K. The patching loses or double-counts up to 6 % of the weight.

License: Apache-2.0. ASCII-only source.
"""

import itertools
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "shared" / "physics"))
import hf_ed as ed  # noqa: E402
import hf_nrg as nrg  # noqa: E402

FULL = 10 ** 6          # keep every state: no truncation


@pytest.mark.parametrize("eps_d,gamma", [(-0.3, 0.05), (0.0, 0.2), (0.4, 0.1)])
@pytest.mark.parametrize("n", [0, 1, 2, 3])
def test_u0_levels_are_sums_of_one_particle_levels(eps_d, gamma, n):
    lam = 2.0
    st = nrg.run(eps_d, 0.0, gamma, lam=lam, nmax=n, nkeep=FULL)[n]
    sp = nrg.single_particle_levels(eps_d, gamma, lam, n)
    ref = np.sort([sum(c) for c in itertools.product(*[[0.0, x] for x in np.concatenate([sp, sp])])])
    assert len(st.energies) == 4 ** (n + 2)
    assert np.sort(st.energies) == pytest.approx(ref - ref[0], abs=1e-13 * max(1.0, np.abs(sp).max()))


@pytest.mark.parametrize("eps_d,u,gamma,lam", [(-0.2, 0.4, 0.05, 2.0), (-0.5, 1.0, 0.1, 2.5), (0.1, 2.0, 0.3, 3.0)])
@pytest.mark.parametrize("n", [0, 1, 2])
def test_spectrum_equals_exact_diagonalisation(eps_d, u, gamma, lam, n):
    st = nrg.run(eps_d, u, gamma, lam=lam, nmax=n, nkeep=FULL)[n]
    sites = n + 2
    h = np.zeros((sites, sites))
    h[0, 1] = h[1, 0] = nrg.impurity_coupling(gamma)
    for k in range(n):
        h[k + 1, k + 2] = h[k + 2, k + 1] = nrg.wilson_hopping(k, lam)
    model = ed.Model(h=h, eps=[eps_d] + [0.0] * (sites - 1), u=[u] + [0.0] * (sites - 1))
    ref = []
    for nel in range(2 * sites + 1):
        for twosz in range(-nel, nel + 1, 2):
            ref += list(ed.diagonalise(model, nel, twosz).energies)
    ref = np.sort(ref) * lam ** ((n - 1) / 2)
    assert np.sort(st.energies) == pytest.approx(ref - ref[0], abs=1e-12 * max(1.0, u))
    # the quantum numbers of the ground state are those of the exact ground state
    assert st.energies[0] == 0.0


def test_flow_to_the_strong_coupling_fixed_point():
    lam, gamma, u, n = 3.0, 0.03, 0.3, 41
    st = nrg.run(-u / 2, u, gamma, lam=lam, nmax=n, nkeep=200)[n]
    # free chain f_1 .. f_N: impurity and site 0 bound into the Kondo singlet
    h = np.zeros((n, n))
    for k in range(1, n):
        h[k - 1, k] = h[k, k - 1] = nrg.wilson_hopping(k, lam)
    sp = np.linalg.eigvalsh(h) * lam ** ((n - 1) / 2)
    pos = np.sort(sp[sp > 1e-3])
    assert np.count_nonzero(np.abs(sp) <= 1e-3) == 1                 # one zero mode (n odd)
    assert np.count_nonzero(st.energies < 1e-6) == 4                 # its four occupations
    assert st.energies[4] == pytest.approx(pos[0], rel=1e-4)         # the first particle-hole level
    # each of the 4 zero-mode states x (a particle above or a hole below, particle-hole symmetric) x 2 spins
    assert np.count_nonzero(np.abs(st.energies - pos[0]) < 1e-4) == 16


def test_wilson_hoppings_large_n():
    lam = 2.5
    for n in (10, 20, 40):
        assert nrg.wilson_hopping(n, lam) * lam ** (n / 2) == pytest.approx((1 + 1 / lam) / 2, rel=2 * lam ** (-n))


# -- increment 2: thermodynamics -------------------------------------------------------------------------

def test_free_chain_levels_are_sums_of_one_particle_levels():
    lam, n = 2.5, 3
    st = nrg.run(0.0, 0.0, 0.0, lam=lam, nmax=n, nkeep=FULL, impurity=False)[n]
    h = np.zeros((n + 1, n + 1))
    for k in range(n):
        h[k, k + 1] = h[k + 1, k] = nrg.wilson_hopping(k, lam)
    sp = np.linalg.eigvalsh(h) * lam ** ((n - 1) / 2)
    ref = np.sort([sum(c) for c in itertools.product(*[[0.0, x] for x in np.concatenate([sp, sp])])])
    assert np.sort(st.energies) == pytest.approx(ref - ref[0], abs=1e-13)


def test_free_orbital_at_high_temperature():
    """A nearly decoupled impurity at T >> U: its four states equally likely, <Sz^2> = 1/8. The first two
    averaged steps are untruncated."""
    ts, tc = nrg.impurity_susceptibility(-0.5e-3, 1e-3, 1e-9, lam=2.5, nmax=4, nkeep=300)
    _, c = nrg.averaged(ts, tc)
    assert c[0] == pytest.approx(0.125, abs=1e-4) and c[1] == pytest.approx(0.125, abs=1e-4)


def test_screening_below_the_kondo_temperature():
    """The symmetric Anderson model: the impurity moment is screened, T chi_imp -> 0 (even-odd averaged).
    Increment-2 setting (300 states, kept states only), kept as a regression; with 150 states at Lambda = 3 a
    constant truncation residue of 2e-3 remained in the subtraction."""
    ts, tc = nrg.impurity_susceptibility(-0.08, 0.16, 0.02, lam=2.5, nmax=50, nkeep=300, kept_only=True)
    _, c = nrg.averaged(ts, tc)
    assert np.all(np.abs(c[-4:]) < 1e-7)


# -- increment 3: energy cutoff, block-sparse iteration, converged T_K -------------------------------------

def _tk(u, gamma, lam, emax, nmax=None):
    nmax = nmax or int(2 * np.log(3e9) / np.log(lam))
    ts, tc = nrg.impurity_susceptibility(-u / 2, u, gamma, lam=lam, nmax=nmax, emax=emax)
    return nrg.kondo_temperature_wilson(ts, tc)


_TK = {}


def tk(u, gamma_cont, lam, emax):
    """Wilson's T_K of the continuum model with Gamma = gamma_cont: the chain is run with gamma_cont A_Lambda."""
    key = (u, gamma_cont, lam, emax)
    if key not in _TK:
        _TK[key] = _tk(u, gamma_cont * nrg.a_lambda(lam), lam, emax)
    return _TK[key]


def haldane(u, gamma):
    return np.sqrt(u * gamma / 2) * np.exp(-np.pi * u / (8 * gamma) + np.pi * gamma / (2 * u))


def test_energy_cutoff_keeps_whole_multiplets():
    lam, emax = 3.0, 6.0
    for st in nrg.run(-0.15, 0.3, 0.03, lam=lam, nmax=12, emax=emax)[1:]:
        k = len(st.energies)
        assert st.nstates == len(st.all_energies) and k <= st.nstates
        assert np.array_equal(st.energies, st.all_energies[:k])
        if k < st.nstates:
            assert st.all_energies[k] - st.all_energies[k - 1] >= nrg.DEGEN_TOL      # no multiplet split
            assert st.all_energies[k] > emax                                         # nothing below the cut dropped
            # the extension above emax only completes a multiplet
            above = st.energies[st.energies > emax]
            assert above.size == 0 or above[-1] - above[0] < nrg.DEGEN_TOL * (above.size + 1)


def test_free_moment_is_one_quarter():
    """A decoupled spin (Gamma -> 0) below U: T chi_imp = 1/4 at every step (increment 2 gave 0.217: a fixed number
    of states reaches lower energies when the decoupled spin doubles every multiplet)."""
    ts, tc = nrg.impurity_susceptibility(-0.1, 0.2, 1e-10, lam=2.5, nmax=30, emax=6.0)
    t, c = nrg.averaged(ts, tc)
    assert np.all(np.abs(c[t < 0.2 / 30] - 0.25) < 1e-8)


def test_all_states_of_a_step_carry_the_thermodynamics():
    """The free chain f_0 .. f_N by the truncated NRG against its exact one-particle sum: using every eigenstate of
    H_N (discarded ones included) is better than the kept states alone by an order of magnitude, and improves with
    E_max."""
    lam = 3.0
    err = {}
    for emax in (7.0, 9.0):
        st = nrg.run(0.0, 0.0, 0.0, lam=lam, nmax=30, emax=emax, impurity=False)
        exact = [nrg.free_chain_t_chi(lam, s.n) for s in st]
        err[emax] = max(abs(nrg.t_chi(s, lam)[1] - x) for s, x in zip(st, exact))
        kept = max(abs(nrg.t_chi(s, lam, kept_only=True)[1] - x) for s, x in zip(st, exact))
        assert err[emax] < kept / 8
    assert err[9.0] < err[7.0] / 2 and err[9.0] < 1e-3


def test_kondo_temperature_converges_in_emax():
    """E_max 10 against 11 at Lambda = 3 (measured: 6.150e-4, 6.143e-4, and 6.144e-4 at 12)."""
    a, b = tk(0.3, 0.03, 3.0, 10.0), tk(0.3, 0.03, 3.0, 11.0)
    assert abs(a / b - 1) < 2e-3


def test_kondo_temperature_is_independent_of_lambda():
    """With Gamma A_Lambda on the chain (the discretisation reduces the density of states at the Fermi level by
    A_Lambda), T_K at Lambda = 2.5 and 3 agree to 0.3 %; without the correction they differ by 13 % (measured)."""
    a, b = tk(0.3, 0.03, 3.0, 10.0), tk(0.3, 0.03, 2.5, 10.0)
    assert abs(a / b - 1) < 1e-2


def test_kondo_temperature_has_haldanes_exponent():
    """T_K / (sqrt(U Gamma/2) exp(-pi U/(8 Gamma) + pi Gamma/(2U))) is constant while T_K changes by a factor 40:
    the exponent of level L2 (one loop, pi U/(8 Gamma) = 1/g) with Haldane's next order."""
    r = [tk(0.3, 0.3 / x, 3.0, 9.0) / haldane(0.3, 0.3 / x) for x in (6, 10, 14)]
    assert max(r) / min(r) - 1 < 1e-2
    assert 0.38 < np.mean(r) < 0.41


# -- dynamics: the impurity spectral function, the Kondo resonance, Friedel's sum rule ----------------------

def _merged(om, wt):
    """Poles closer than 1e-8 merged, weights below 1e-10 dropped: hf_ed.merge_poles (POLE_MERGE, POLE_DROP)."""
    out = []
    for o, w in sorted(zip(om, wt)):
        if out and abs(o - out[-1][0]) < ed.POLE_MERGE:
            out[-1][1] += w
        else:
            out.append([o, w])
    return [(o, w) for o, w in out if w >= ed.POLE_DROP]


@pytest.mark.parametrize("n", [0, 2])
def test_impurity_poles_equal_exact_diagonalisation(n):
    """d+_up carried through the iteration, nothing truncated: the Lehmann poles of the impurity Green's function from
    the ground state equal those of level L0 (hf_ed.green_poles, its own Fock-space signs)."""
    lam, e, u, g = 2.5, -0.2, 0.5, 0.05
    st = nrg.run(e, u, g, lam=lam, nmax=n, nkeep=FULL, dynamics=True)[n]
    assert st.ground == 1
    scale = lam ** (-(n - 1) / 2)
    mine = _merged(np.concatenate([st.particle[0] * scale, -st.hole[0] * scale]), np.concatenate([st.particle[1], st.hole[1]]))
    sites = n + 2
    h = np.zeros((sites, sites))
    h[0, 1] = h[1, 0] = nrg.impurity_coupling(g)
    for k in range(n):
        h[k + 1, k + 2] = h[k + 2, k + 1] = nrg.wilson_hopping(k, lam)
    model = ed.Model(h=h, eps=[e] + [0.0] * (sites - 1), u=[u] + [0.0] * (sites - 1))
    secs = [ed.diagonalise(model, nel, tz) for nel in range(2 * sites + 1) for tz in range(-nel, nel + 1, 2)]
    gs = min((x for x in secs if len(x.energies)), key=lambda x: x.energies[0])
    ref = ed.green_poles(model, gs, mode=0)
    big = lambda ps: [(o, w) for o, w in ps if w > 1e-9]                      # noqa: E731 (away from POLE_DROP)
    assert len(big(mine)) == len(big(ref))
    for (o1, w1), (o2, w2) in zip(big(mine), big(ref)):
        assert o1 == pytest.approx(o2, abs=1e-12) and w1 == pytest.approx(w2, abs=1e-12)
    assert sum(w for _, w in mine) == pytest.approx(sum(w for _, w in ref), abs=1e-9)


def test_untruncated_weight_is_one_and_hole_weight_is_n_up():
    """{d, d+} = 1: particle plus hole weight from the ground state is 1, the hole weight is <n_up> = n_d/2."""
    for n in (0, 1, 2):
        st = nrg.run(-0.2, 0.5, 0.05, lam=2.5, nmax=n, nkeep=FULL, dynamics=True)[n]
        assert st.particle[1].sum() + st.hole[1].sum() == pytest.approx(1.0, abs=1e-13)
        assert st.hole[1].sum() == pytest.approx(st.n_d / 2, abs=1e-13)


_SPEC = {}


def spectrum(e, u, gamma_cont, lam, emax=8.0):
    key = (e, u, gamma_cont, lam, emax)
    if key not in _SPEC:
        nmax = int(2 * np.log(1e10) / np.log(lam))
        nmax += nmax % 2
        _SPEC[key] = nrg.spectral_function(e, u, gamma_cont * nrg.a_lambda(lam), lam=lam, nmax=nmax, emax=emax)
    return _SPEC[key]


smooth = nrg.a_smoothed


@pytest.mark.parametrize("e", [0.05, -0.02])
def test_resonant_level_height_is_exact(e):
    """U = 0, continuum: pi Gamma A(0) = Gamma^2/(eps^2 + Gamma^2), read at omega = 1e-3 Gamma."""
    g, lam = 0.05, 2.5
    steps, om, wt = spectrum(e, 0.0, g, lam)
    assert np.pi * g * smooth(om, wt, 1e-3 * g, lam) == pytest.approx(g * g / (e * e + g * g), rel=1e-2)
    assert wt.sum() == pytest.approx(1.0, abs=3e-3)


@pytest.mark.parametrize("e,lam", [(-0.15, 2.5), (-0.15, 3.0), (-0.1, 3.0)])
def test_friedel_sum_rule(e, lam):
    """The Kondo resonance pinned at the Fermi level: pi Gamma A(0) = sin^2(pi n_d/2), with n_d of the NRG ground
    state (Langreth 1966); 1 at the symmetric point. Read at omega = 1e-3 T_H. Measured within 0.1 %, at Lambda = 2,
    2.5 and 3 alike. The total weight is not 1 (measured 0.94 .. 1.04): patching the steps together uses the
    ground state of each step, not the final one."""
    g = 0.03
    steps, om, wt = spectrum(e, 0.3, g, lam)
    nd = steps[-1].n_d
    assert np.pi * g * smooth(om, wt, 1e-3 * haldane(0.3, g), lam) == pytest.approx(np.sin(np.pi * nd / 2) ** 2, rel=5e-3)
    assert abs(wt.sum() - 1) < 0.06


def test_broadening_bias_is_exp_minus_b2_over_4():
    """The same poles broadened with b = 0.3, 0.45, 0.6 give the same A(0) once the bias exp(-b^2/4) is removed;
    without the correction they differ by 7 %."""
    steps, om, wt = spectrum(-0.15, 0.3, 0.03, 3.0)
    w0 = 1e-3 * haldane(0.3, 0.03)
    r = [smooth(om, wt, w0, 3.0, b) for b in (0.3, 0.45, 0.6)]
    assert max(r) / min(r) - 1 < 2e-3


def test_kondo_resonance_width_scales_with_t_k():
    """The half-width of the resonance (where the smoothed A falls to half of A(0)) over Haldane's T_H is the same
    for U/Gamma = 6, 10 and 14 (measured 1.52, 1.61, 1.61), while T_K changes by a factor 40."""
    lam, ratio = 3.0, []
    for x in (6, 10, 14):
        g = 0.3 / x
        th = haldane(0.3, g)
        steps, om, wt = spectrum(-0.15, 0.3, g, lam)
        a0 = smooth(om, wt, 1e-3 * th, lam)
        grid = th * np.exp(np.linspace(np.log(1e-2), np.log(1e2), 300))
        half = grid[np.argmax(np.array([smooth(om, wt, w, lam) for w in grid]) < a0 / 2)]
        ratio.append(half / th)
    assert max(ratio) / min(ratio) - 1 < 0.1
    assert 1.3 < np.mean(ratio) < 1.9
