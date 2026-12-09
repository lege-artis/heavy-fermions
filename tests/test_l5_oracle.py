"""Level L5, first increment: two Kondo spins on a chain (exact), the RKKY coupling at second order, and
Doniach's comparison of the Kondo and RKKY scales (shared/physics/hf_two_imp.py)."""

import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "shared" / "physics"))
import hf_two_imp as T  # noqa: E402

T_HOP = 1.0
GEOMETRIES = [(4, (0, 1)), (4, (0, 2)), (4, (0, 3)), (6, (1, 2)), (6, (1, 3)), (6, (1, 4))]


# -- the exact two-impurity Hamiltonian ------------------------------------------------

def test_hamiltonian_symmetric_and_sector_dimension():
    basis = T.sector_basis(4, 4, 0)
    # impurities up-down or down-up: chain 2Sz = 0 (C(4,2)^2 = 36 states each); both up: chain 2Sz = -2
    # (C(4,1) C(4,3) = 16); both down: chain 2Sz = +2 (16)
    assert len(basis) == 2 * 36 + 16 + 16
    H = T.hamiltonian(4, T_HOP, 0.7, (0, 2), basis)
    assert np.allclose(H, H.T, atol=0.0)


def test_weak_coupling_energy_is_the_fermi_sea():
    """E_0 - E_FS is of second order in J_K (each spin's own polarisation cloud)."""
    e, _ = T.chain_orbitals(6, T_HOP)
    efs = 2.0 * e[:3].sum()
    d1 = T.two_impurity(6, T_HOP, 0.02, (1, 4)).e0 - efs
    d2 = T.two_impurity(6, T_HOP, 0.01, (1, 4)).e0 - efs
    assert d1 < 0 and d2 < 0
    assert abs(d1 / d2 - 4.0) < 0.05


@pytest.mark.parametrize("nchain,sites", GEOMETRIES)
def test_rkky_sign_rule_at_weak_coupling(nchain, sites):
    """Half filling on a bipartite chain: antiferromagnetic pair for odd distance, ferromagnetic for even."""
    r = T.two_impurity(nchain, T_HOP, 0.05, sites)
    odd = (sites[1] - sites[0]) % 2 == 1
    if odd:
        assert r.spin == 0 and abs(r.s1s2 + 0.75) < 2e-3
    else:
        assert r.spin == 1 and abs(r.s1s2 - 0.25) < 2e-3


@pytest.mark.parametrize("nchain,sites", GEOMETRIES)
def test_singlet_triplet_splitting_tends_to_rkky(nchain, sites):
    """(E_T - E_S) / J_RKKY = 1 + O(J_K): Richardson's extrapolation of two couplings removes the linear term."""
    def ratio(jk):
        r = T.two_impurity(nchain, T_HOP, jk, sites)
        return (r.e_triplet - r.e_singlet) / T.rkky_chain(nchain, T_HOP, jk, sites)
    r1, r2 = ratio(0.04), ratio(0.02)
    assert abs(r1 - 1) < 0.06 and abs(r2 - 1) < 0.03
    assert abs((r1 - 1) / (r2 - 1) - 2.0) < 0.1          # the deviation is linear in J_K
    assert abs(2 * r2 - r1 - 1) < 2e-3                   # extrapolated to J_K = 0


@pytest.mark.parametrize("nchain,sites", GEOMETRIES)
def test_kondo_screening_kills_the_pair_correlation(nchain, sites):
    """As J_K grows each spin binds a conduction electron: |<S_1 . S_2>| falls monotonically to zero."""
    vals = [abs(T.two_impurity(nchain, T_HOP, jk, sites).s1s2) for jk in (0.05, 0.3, 1.0, 3.0, 10.0)]
    assert all(b < a for a, b in zip(vals, vals[1:]))
    assert vals[-1] < 0.01


def test_strong_coupling_energy_two_local_singlets():
    """J_K -> infinity: two local Kondo singlets, E_0 / J_K -> -3/2 (corrections O(t^2 / J_K^2))."""
    for jk in (100.0, 400.0):
        r = T.two_impurity(4, T_HOP, jk, (0, 3))
        assert abs(r.e0 / jk + 1.5) < 4.0 / jk


# -- the RKKY coupling -------------------------------------------------------------------

def test_rkky_symmetry_and_scaling():
    j1 = T.rkky_chain(6, T_HOP, 0.3, (1, 4))
    assert j1 == pytest.approx(T.rkky_chain(6, T_HOP, 0.3, (4, 1)), rel=1e-14)
    assert T.rkky_chain(6, T_HOP, 0.6, (1, 4)) == pytest.approx(4 * j1, rel=1e-13)


def test_rkky_open_shell_refused():
    with pytest.raises(ValueError):
        T.rkky_chain(4, T_HOP, 0.3, (0, 1), nel=3)


# -- Doniach's comparison ------------------------------------------------------------------

@pytest.mark.parametrize("c", [1e-4, 1e-2, 0.1, 0.3, 0.5])
def test_doniach_crossing_closed_form(c):
    g = T.doniach_crossing(c)
    assert 0 < g < 0.5
    assert abs(math.log(T.t_kondo(g)) - math.log(T.t_rkky(g, c))) < 1e-12
    assert g == pytest.approx(T.doniach_crossing_bisect(c, 1e-3, 0.5), rel=1e-12)
    g2 = T.doniach_crossing(c, branch=0)
    assert g2 > 0.5
    assert abs(math.log(T.t_kondo(g2)) - math.log(T.t_rkky(g2, c))) < 1e-12


def test_doniach_no_crossing_above_threshold_and_touching_at_it():
    with pytest.raises(ValueError):
        T.doniach_crossing(4.0 / math.e ** 2 * 1.001)
    c = 4.0 / math.e ** 2 * (1 - 1e-12)
    assert T.doniach_crossing(c) == pytest.approx(0.5, abs=1e-5)
    assert T.doniach_crossing(c, branch=0) == pytest.approx(0.5, abs=1e-5)


def test_doniach_regimes():
    """Below g_c the RKKY scale wins (magnetic order), above it the Kondo scale (heavy Fermi liquid)."""
    c = 0.1
    g = T.doniach_crossing(c)
    assert T.t_rkky(0.9 * g, c) > T.t_kondo(0.9 * g)
    assert T.t_kondo(1.1 * g) > T.t_rkky(1.1 * g, c)
