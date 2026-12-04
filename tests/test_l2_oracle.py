"""test_l2_oracle.py -- level L2 of the heavy-fermions reference: the Python oracle hf_kondo.py
against closed forms, against level L0, and three routes to the scaling flow against each other.

Canonical tier: shared/canonical-equations/hf-l2-kondo-scaling.md (HF-L2-1 .. 7).

License: Apache-2.0. ASCII-only source.
"""

import json
import math
import random
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "shared" / "physics"))
import hf_kondo as kd  # noqa: E402

GOLDEN = ROOT / "shared" / "golden-vectors" / "l2-kondo.json"


# -- HF-L2-1, 2: Schrieffer-Wolff and the two-site model ----------------------------------

def test_sw_symmetric_point_is_8v2_over_u():
    for u, v in [(1.0, 0.1), (2.0, 0.3), (40.0, 0.5), (7.3, 1.1)]:
        assert kd.sw_exchange(-u / 2, u, v) == pytest.approx(8 * v * v / u, rel=1e-15)


def test_sw_needs_the_local_moment_regime():
    for e, u in [(0.1, 2.0), (-2.5, 2.0), (0.0, 1.0), (-1.0, 1.0)]:
        with pytest.raises(ValueError):
            kd.sw_exchange(e, u, 0.1)


def test_sw_is_the_two_site_splitting_to_second_order():
    """E_T - E_S of the two-site model (L0) -> J_SW as V -> 0, with a relative error O(V^2):
    halving V quarters the error. V is measured against the nearer excitation energy
    min(-eps_d, eps_d + U)."""
    for e, u in [(-1.0, 2.0), (-0.5, 4.0), (-3.0, 4.0), (-0.2, 1.0), (-1.0, 10.0)]:
        m = min(-e, e + u)
        err = [1.0 - kd.two_site_splitting(e, u, f * m) / kd.sw_exchange(e, u, f * m) for f in (0.04, 0.02, 0.01)]
        assert all(x > 0 for x in err), (e, u, err)                  # SW overestimates
        assert err[0] / err[1] == pytest.approx(4.0, rel=0.012)
        assert err[1] / err[2] == pytest.approx(4.0, rel=0.003)


def test_symmetric_two_site_sw_excess_identity():
    """At the symmetric point the exact splitting D obeys J - D = 2 D^2/U (Lean: sw_excess)."""
    rng = random.Random(7)
    for _ in range(40):
        u, v = rng.uniform(0.5, 20.0), rng.uniform(0.01, 2.0)
        j, d = kd.sw_exchange(-u / 2, u, v), kd.two_site_splitting(-u / 2, u, v)
        assert j - d == pytest.approx(2 * d * d / u, rel=1e-9, abs=1e-14 * j)
        assert 0 <= j - d <= 2 * j * j / u * (1 + 1e-12)


# -- HF-L2-3 .. 6: the flow ---------------------------------------------------------------

FLOWS = [(0.1, 1, 8.0), (0.2, 1, 4.0), (0.05, 1, 15.0), (0.1, 2, 20.0), (0.3, 2, 10.0), (0.05, 2, 30.0)]


@pytest.mark.parametrize("g0,loops,l", FLOWS)
def test_rk4_against_the_closed_form(g0, loops, l):
    g = kd.flow_rk4(g0, l, loops)
    assert g == pytest.approx(kd.flow_exact(g0, l, loops), rel=1e-11)


@pytest.mark.parametrize("g0,loops", [(0.1, 1), (0.05, 1), (0.1, 2), (0.3, 2)])
def test_scaling_length_by_quadrature(g0, loops):
    for g1 in (0.5, 1.0, 1.5) if loops == 2 else (0.5, 1.0, 5.0):
        assert kd.scaling_length(g0, g1, loops) == pytest.approx(kd.scaling_length_exact(g0, g1, loops), rel=1e-13)


def test_rk4_is_fourth_order():
    g0, l = 0.2, 4.0
    exact = kd.flow_exact(g0, l, 1)
    e1 = abs(kd.flow_rk4(g0, l, 1, nrk=40) - exact)
    e2 = abs(kd.flow_rk4(g0, l, 1, nrk=80) - exact)
    assert 13.0 < e1 / e2 < 19.0


@pytest.mark.parametrize("g0,loops,l", FLOWS)
def test_kondo_temperature_is_invariant_along_the_flow(g0, loops, l):
    """T_K computed at the start (D = 1, g0) equals T_K at D = e^-l with the flowed g."""
    g = kd.flow_exact(g0, l, loops)
    assert kd.kondo_temperature(math.exp(-l), g, loops) == pytest.approx(kd.kondo_temperature(1.0, g0, loops), rel=1e-12)


def test_one_loop_diverges_at_l_equal_1_over_g0():
    assert kd.scaling_length_exact(0.1, 1e300, 1) == pytest.approx(10.0)
    with pytest.raises(ValueError):
        kd.flow_exact(0.1, 10.0, 1)
    # one loop: the coupling reaches 1 at D = T_K e  (T_K = D0 exp(-1/g0))
    assert math.exp(-kd.scaling_length_exact(0.1, 1.0, 1)) == pytest.approx(math.e * kd.kondo_temperature(1.0, 0.1, 1))


def test_two_loop_flow_stops_at_the_truncation_fixed_point():
    """The two-loop beta function has a zero at g = 2: an artefact of the truncation, not
    physics (the exact flow goes to strong coupling)."""
    assert kd.flow_exact(0.1, 200.0, 2) == pytest.approx(2.0, abs=1e-9)
    assert kd.beta(2.0, 2) == 0.0


@pytest.mark.parametrize("loops", [1, 2])
def test_kondo_logarithm_is_the_third_order_of_the_flow(loops):
    """g(l) = g0 + g0^2 l + g0^3 (l^2 [- l/2]) + O(g0^4): halving g0 at fixed l divides the
    remainder by 16. The g0^2 l term is Kondo's logarithm; squared in a rate it gives
    g0^2 (1 + 2 g0 ln(D/T)), Kondo's third-order resistivity in this convention."""
    l = 2.0
    r = [abs(kd.flow_exact(g0, l, loops) - kd.kondo_series(g0, l, loops)) for g0 in (0.02, 0.01, 0.005)]
    assert r[0] / r[1] == pytest.approx(16.0, rel=0.05)
    assert r[1] / r[2] == pytest.approx(16.0, rel=0.03)


def test_beta_rejects_other_orders():
    with pytest.raises(ValueError):
        kd.beta(0.1, 3)


# -- HF-L2-7: from the Anderson parameters to T_K -----------------------------------------

def test_anderson_coupling_and_haldane_exponent():
    """g = 8 Delta/(pi U); one loop: ln(T_K/D) = -pi U/(8 Delta), the leading exponent of
    Haldane's T_K for the symmetric Anderson model."""
    for u, delta, d in [(4.0, 0.25, 1.0), (10.0, 0.5, 5.0), (1.0, 0.05, 1.0)]:
        g = kd.anderson_coupling(u, delta, d)
        assert g == pytest.approx(8 * delta / (math.pi * u), rel=1e-15)
        assert math.log(kd.kondo_temperature(d, g, 1) / d) == pytest.approx(-math.pi * u / (8 * delta), rel=1e-14)


# -- golden vectors -----------------------------------------------------------------------

# Bit-equal only where the oracle is pure IEEE arithmetic (J, g, the RK4 flows): the same on every platform.
# Values through exp and log (numpy's or the platform libm's) differ between platforms by an ulp or two; the
# station's gate found 9.000000000000014 against 9.000000000000009 for a scaling length (2026-11-27). Those are
# compared at the rounding level.
ROUNDING = 1e-14


def test_golden_vectors_are_the_oracle():
    doc = json.loads(GOLDEN.read_text(encoding="ascii"))
    assert doc["nrk"] == kd.NRK and doc["nq"] == kd.NQ
    for c in doc["schrieffer_wolff"]:
        assert c["j"] == kd.sw_exchange(c["eps_d"], c["u"], c["v"])
        assert c["splitting"] == pytest.approx(kd.two_site_splitting(c["eps_d"], c["u"], c["v"]), rel=1e-13)
    for c in doc["flow"]:
        assert c["g"] == [kd.flow_rk4(c["g0"], l, c["loops"]) for l in c["l"]]
        assert c["scaling_length"] == pytest.approx(kd.scaling_length(c["g0"], c["g1"], c["loops"]), rel=ROUNDING)
        assert c["t_k"] == pytest.approx(kd.kondo_temperature(1.0, c["g0"], c["loops"]), rel=ROUNDING)
    for c in doc["anderson"]:
        g = kd.anderson_coupling(c["u"], c["delta"], c["d"])
        assert c["g"] == g
        assert (c["t_k1"], c["t_k2"]) == pytest.approx((kd.kondo_temperature(c["d"], g, 1), kd.kondo_temperature(c["d"], g, 2)),
                                                       rel=ROUNDING)
