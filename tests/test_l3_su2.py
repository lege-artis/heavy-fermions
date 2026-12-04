"""test_l3_su2.py -- level L3 with the spin SU(2) symmetry used (shared/physics/hf_nrg_su2.py), against the U(1)
oracle hf_nrg.py and against itself.

The SU(2) iteration keeps one entry per multiplet and stores reduced matrix elements; it must reproduce hf_nrg.py
state for state wherever both keep the same states, and it does: untruncated to 10^-14, truncated at the same E_max
to rounding (T_K equal to ten digits), with blocks a factor 2-3 smaller and runs 3-4 times faster. Measured with it
(2026-11-29; Gamma = 0.03 A_Lambda, U = 0.3): T_K = 6.150e-4, 6.144e-4, 6.141e-4 at Lambda = 3 for E_max = 10, 12,
15; 6.167e-4, 6.131e-4, 6.122e-4 at Lambda = 2.5; 6.356e-4, 6.190e-4 at Lambda = 2 (E_max 10, 12; 16 700 states
kept, 4 minutes). Lambda = 2 converges more slowly in E_max but toward the same value.

License: Apache-2.0. ASCII-only source.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "shared" / "physics"))
import hf_nrg as nrg  # noqa: E402
import hf_nrg_su2 as su  # noqa: E402


def test_clebsch_gordan_with_spin_half_is_orthonormal():
    """sum over m, sigma of <j m; 1/2 sigma|J M>^2 = 1 for each J, M; the two J are orthogonal."""
    for j2 in range(0, 9):
        for J2 in (j2 + 1, j2 - 1):
            if J2 < 0:
                continue
            for M2 in range(-J2, J2 + 1, 2):
                tot = sum(su.cg_half(j2, M2 - s, s, J2, M2) ** 2 for s in (1, -1))
                assert tot == pytest.approx(1.0, abs=1e-15)
        if j2 >= 1:
            for M2 in range(-(j2 - 1), j2, 2):
                dot = sum(su.cg_half(j2, M2 - s, s, j2 + 1, M2) * su.cg_half(j2, M2 - s, s, j2 - 1, M2) for s in (1, -1))
                assert dot == pytest.approx(0.0, abs=1e-15)


@pytest.mark.parametrize("e,u,g", [(-0.2, 0.5, 0.05), (0.1, 0.0, 0.1), (-0.15, 0.3, 0.03)])
@pytest.mark.parametrize("n", [0, 1, 2, 3])
def test_su2_spectrum_equals_u1_untruncated(e, u, g, n):
    a = np.sort(nrg.run(e, u, g, lam=2.5, nmax=n, nkeep=10 ** 6)[n].all_energies)
    b = su.expanded(su.run(e, u, g, lam=2.5, nmax=n, emax=1e9, cap=None)[n])
    assert len(a) == len(b) == 4 ** (n + 2)
    assert np.abs(a - b).max() < 1e-13


@pytest.mark.parametrize("n", [1, 2, 3])
def test_su2_free_chain_equals_u1(n):
    a = np.sort(nrg.run(0, 0, 0, lam=2.5, nmax=n, nkeep=10 ** 6, impurity=False)[n].all_energies)
    b = su.expanded(su.run(0, 0, 0, lam=2.5, nmax=n, emax=1e9, cap=None, impurity=False)[n])
    assert np.abs(a - b).max() < 1e-13


def test_su2_truncated_run_equals_u1():
    """The same E_max: the same states kept at every step, the same T chi_imp and T_K to rounding."""
    lam, emax = 3.0, 8.0
    g = 0.03 * nrg.a_lambda(lam)
    nmax = int(2 * np.log(3e9) / np.log(lam))
    st1 = nrg.run(-0.15, 0.3, g, lam=lam, nmax=nmax, emax=emax, cap=10 ** 6)
    st2 = su.run(-0.15, 0.3, g, lam=lam, nmax=nmax, emax=emax, cap=None)
    assert [len(a.energies) for a in st1] == [int((b.s2 + 1).sum()) for b in st2]
    ts1, tc1 = nrg.impurity_susceptibility(-0.15, 0.3, g, lam=lam, nmax=nmax, emax=emax, cap=10 ** 6)
    ts2, tc2 = su.impurity_susceptibility(-0.15, 0.3, g, lam=lam, nmax=nmax, emax=emax, cap=None)
    assert np.abs(tc1 - tc2).max() < 1e-12
    assert nrg.kondo_temperature_wilson(ts2, tc2) == pytest.approx(nrg.kondo_temperature_wilson(ts1, tc1), rel=1e-10)


def test_su2_reaches_emax_15():
    """E_max 15 at Lambda = 3 (5 000 states kept) changes T_K by less than 0.1 % against E_max 12."""
    lam = 3.0
    g = 0.03 * nrg.a_lambda(lam)
    nmax = int(2 * np.log(3e9) / np.log(lam))
    tk = [nrg.kondo_temperature_wilson(*su.impurity_susceptibility(-0.15, 0.3, g, lam=lam, nmax=nmax, emax=x, cap=None))
          for x in (12.0, 15.0)]
    assert abs(tk[1] / tk[0] - 1) < 1e-3
