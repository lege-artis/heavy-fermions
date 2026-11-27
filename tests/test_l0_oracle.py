"""test_l0_oracle.py -- the Python oracle of level L0 against closed forms and itself.

Closed forms (shared/canonical-equations/hf-l0-two-site-models.md):
  HF-L0-3/4  Hubbard dimer at half filling: E0 and the total double occupancy;
  HF-L0-5    the dimer's spin correlation <Sz_1 Sz_2> = -(1 - D) / 4;
  HF-L0-6..8 symmetric two-site Anderson model: E0, singlet-triplet splitting
             (-> 8 V^2 / U, the Schrieffer-Wolff exchange), impurity double occupancy;
  U = 0      any cluster: E0 = the sum of the lowest single-particle levels.
And the oracle's own consistency: Hermiticity, the spectral sum rule, particle-hole
symmetry of the symmetric Anderson poles, and the golden vectors it wrote.

License: Apache-2.0. ASCII-only source.
"""

import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "shared" / "physics"))
import hf_ed as ed  # noqa: E402

TOL = 1e-12


@pytest.mark.parametrize("u", [0.0, 0.5, 1.0, 4.0, 8.0, 20.0, 100.0])
def test_hubbard_dimer_closed_forms(u):
    gs = ed.ground_state(ed.hubbard_dimer(1.0, u), 2, 0)
    assert gs.e0 == pytest.approx(ed.hubbard_dimer_e0(1.0, u), abs=TOL * max(1, u))
    d = gs.docc.sum()
    assert d == pytest.approx(ed.hubbard_dimer_docc(1.0, u), abs=TOL * max(1, u))
    assert gs.szsz[0, 1] == pytest.approx(-(1.0 - d) / 4.0, abs=TOL * max(1, u))
    triplet = ed.diagonalise(ed.hubbard_dimer(1.0, u), 2, 2)
    assert triplet.energies == pytest.approx([0.0], abs=TOL)


def test_hubbard_dimer_exchange_limit():
    """E_T - E_0 = -E0 -> 4 t^2 / U at large U (the kinetic exchange J)."""
    for u in (50.0, 200.0, 1000.0):
        j = -ed.hubbard_dimer_e0(1.0, u)
        assert j * u / 4.0 == pytest.approx(1.0, abs=20.0 / u**2)


@pytest.mark.parametrize("u", [0.0, 1.0, 2.0, 8.0, 40.0])
@pytest.mark.parametrize("v", [0.25, 0.5, 1.0])
def test_anderson_symmetric_closed_forms(u, v):
    m = ed.anderson_two_site(-u / 2, u, v)
    gs = ed.ground_state(m, 2, 0)
    assert gs.e0 == pytest.approx(ed.anderson_symmetric_e0(u, v), abs=TOL * max(1, u))
    triplet = ed.diagonalise(m, 2, 2)
    assert triplet.energies[0] == pytest.approx(-u / 2, abs=TOL * max(1, u))
    assert triplet.energies[0] - gs.e0 == pytest.approx(ed.anderson_symmetric_exchange(u, v), abs=TOL * max(1, u))
    assert gs.docc[0] == pytest.approx(ed.anderson_symmetric_docc(u, v), abs=1e-11 * max(1, u))
    # particle-hole symmetry: poles at +-omega with equal weights
    w = np.array(gs.poles)
    assert w[:, 0] == pytest.approx(-w[::-1, 0], abs=1e-11 * max(1, u))
    assert w[:, 1] == pytest.approx(w[::-1, 1], abs=1e-10)


def test_anderson_exchange_is_schrieffer_wolff():
    """At U >> V the splitting tends to J = 8 V^2 / U (Schrieffer and Wolff 1966)."""
    v = 0.5
    for u in (40.0, 400.0, 4000.0):
        ratio = ed.anderson_symmetric_exchange(u, v) * u / (8 * v * v)
        assert ratio == pytest.approx(1.0, abs=100.0 * v**2 / u**2)


@pytest.mark.parametrize("model, nel, twosz", [
    (ed.hubbard_chain(3, 1.0, 0.0), 3, 1),
    (ed.hubbard_chain(4, 1.0, 0.0, periodic=True), 2, 0),
    (ed.anderson_two_site(-0.7, 0.0, 0.3, eps_c=0.2), 2, 0),
])
def test_noninteracting_limit(model, nel, twosz):
    """U = 0: the many-body ground state fills the lowest one-particle levels."""
    one = np.linalg.eigvalsh(model.h + np.diag(model.eps))
    nu = (nel + twosz) // 2
    nd = nel - nu
    expected = one[:nu].sum() + one[:nd].sum()
    sec = ed.diagonalise(model, nel, twosz)
    assert sec.energies[0] == pytest.approx(expected, abs=TOL)


def test_hamiltonian_symmetric_and_sum_rule():
    m = ed.hubbard_chain(4, 1.0, 3.0, periodic=True)
    for nel, twosz in ((4, 0), (3, 1), (5, -1)):
        states = ed.sector_states(4, nel, twosz)
        h = ed.hamiltonian(m, states)
        assert np.array_equal(h, h.T)
    gs = ed.ground_state(m, 4, 0)
    assert sum(a for _, a in gs.poles) == pytest.approx(1.0, abs=TOL)


def test_fermion_sign_matters_on_the_ring():
    """Two sites cannot see the ordering sign; a ring of four can (and the golden
    vector hubbard-ring4-U4 is the case that pins it)."""
    m = ed.hubbard_chain(4, 1.0, 4.0, periodic=True)
    good = ed.ground_state(m, 4, 0).e0
    saved = ed._sign_below
    try:
        ed._sign_below = lambda state, mode: 1.0
        bad = ed.diagonalise(m, 4, 0).energies[0]
        dimer = ed.ground_state(ed.hubbard_dimer(1.0, 4.0), 2, 0).e0
    finally:
        ed._sign_below = saved
    assert abs(bad - good) > 1e-3
    assert dimer == pytest.approx(ed.hubbard_dimer_e0(1.0, 4.0), abs=TOL)


def test_golden_vectors_reproduce():
    """The oracle reproduces the golden vectors it wrote (regression)."""
    doc = json.loads((ROOT / "shared" / "golden-vectors" / "l0-clusters.json").read_text())
    assert doc["schema"] == "hf-l0-golden/1"
    for c in doc["cases"]:
        m = ed.Model(**c["model"])
        gs = ed.ground_state(m, c["nel"], c["twosz"])
        assert gs.e0 == pytest.approx(c["e0"], abs=TOL * 40), c["name"]
        assert gs.spectrum == pytest.approx(c["spectrum"], abs=TOL * 40), c["name"]
        assert gs.docc == pytest.approx(c["docc"], abs=1e-11), c["name"]
        assert len(gs.poles) == len(c["poles"]), c["name"]
        assert np.array(gs.poles) == pytest.approx(np.array(c["poles"]), abs=1e-10), c["name"]
