"""test_formal.py -- the formal layer (shared/formal, Lean 4) and what ties it to the code.

  * the verification record matches the Lean file (hash) and lists only standard axioms;
  * the source has no escape hatch (sorry, axiom, native_decide, unsafe, implemented_by);
  * the premise of Part A of HfTwoSite.lean, the 4 x 4 sector matrix written out in Lean, is the matrix the
    oracle hf_ed.py builds (entry by entry, random parameters): a proof checks that the conclusions follow
    from the premises; this test checks that the premise is the code's;
  * the proved statements as floating-point instances against the oracle (exchange bounds, UHF);
  * with Lean available (PATH, LEAN=... or ~/.elan): the file compiles to the record, and each of five false
    statements (mutants) fails to compile. Without Lean those tests are skipped and say so.

License: Apache-2.0. ASCII-only source.
"""

import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "shared" / "physics"))
sys.path.insert(0, str(ROOT / "tools"))
import formal_build as fb  # noqa: E402
import hf_ed as ed  # noqa: E402
import hf_mf as mf  # noqa: E402

LEAN = fb.lean_bin()
needs_lean = pytest.mark.skipif(LEAN is None, reason="Lean not available on this machine")
FILE, REC, NAMES = fb.FILES[0]

# The four rows of the sector matrix exactly as HfTwoSite.lean (A1) writes them.
LEAN_ROWS = [
    "def hm0 (w e0 _e1 U0 _U1 : K) (x0 x1 x2 _x3 : K) : K := (2 * e0 + U0) * x0 - w * x1 + w * x2",
    "def hm1 (w e0 e1 _U0 _U1 : K) (x0 x1 _x2 x3 : K) : K := -w * x0 + (e0 + e1) * x1 - w * x3",
    "def hm2 (w e0 e1 _U0 _U1 : K) (x0 _x1 x2 x3 : K) : K := w * x0 + (e0 + e1) * x2 + w * x3",
    "def hm3 (w _e0 e1 _U0 U1 : K) (_x0 x1 x2 x3 : K) : K := -w * x1 + w * x2 + (2 * e1 + U1) * x3",
]


def lean_matrix(w, e0, e1, u0, u1):
    """The matrix of LEAN_ROWS, as numbers."""
    return np.array([[2 * e0 + u0, -w, w, 0.0],
                     [-w, e0 + e1, 0.0, -w],
                     [w, 0.0, e0 + e1, w],
                     [0.0, -w, w, 2 * e1 + u1]])


def test_record_matches_the_file():
    rec = json.loads(REC.read_text(encoding="utf-8"))
    assert rec["verified"] and rec["standard_axioms_only"] and rec["mathlib"] is False
    assert rec["sha256"] == fb.sha(FILE), "the Lean file changed after it was verified"
    assert [t["name"] for t in rec["theorems"]] == NAMES
    for t in rec["theorems"]:
        assert set(t["axioms"]) <= fb.STD_AXIOMS, t


def test_source_has_no_escape_hatch():
    for f, _, _ in fb.FILES:
        assert fb.source_clean(f), f.name


def test_lean_premise_is_the_oracle_matrix():
    src = FILE.read_text(encoding="utf-8")
    for row in LEAN_ROWS:
        assert src.count(row) == 1, f"premise changed in the Lean file: {row}"
    assert ed.sector_states(2, 2, 0) == [3, 6, 9, 12]
    rng = np.random.default_rng(20261123)
    for _ in range(50):
        w, e0, e1, u0, u1 = rng.uniform(-3, 3, 5)
        model = ed.Model(h=[[0, w], [w, 0]], eps=[e0, e1], u=[u0, u1])
        assert np.array_equal(ed.hamiltonian(model, [3, 6, 9, 12]), lean_matrix(w, e0, e1, u0, u1))


def test_proved_statements_as_numbers():
    """Floating-point instances: the eigenpairs of A2/A4 against numpy, the bounds of A5 and B3, the UHF
    energy of B2 against the oracle hf_mf."""
    for t, u in ((1.0, 0.0), (1.0, 4.0), (0.3, 20.0), (1.0, -2.0)):
        s = np.sqrt(u * u + 16 * t * t)
        e = (u - s) / 2
        lam = np.linalg.eigvalsh(lean_matrix(-t, 0, 0, u, u))
        assert lam == pytest.approx(sorted([e, (u + s) / 2, 0.0, u]), abs=1e-12)
        assert lam[0] == pytest.approx(e, abs=1e-12)               # A2 dimer_lowest, also for U < 0
    for v, u in ((0.5, 0.0), (0.5, 3.0), (0.5, 40.0), (1.0, -5.0)):
        r = np.sqrt(u * u / 16 + 4 * v * v)
        d = r - u / 4
        lam = np.linalg.eigvalsh(lean_matrix(v, -u / 2, 0, u, 0))
        assert lam[0] == pytest.approx(-u / 4 - r, abs=1e-12)
        assert 8 * v * v - u * d == pytest.approx(2 * d * d, abs=1e-12)
        assert u * d <= 8 * v * v + 1e-12 and 8 * v * v * u <= d * (u * u + 16 * v * v) + 1e-12
    for u in (3.0, 8.0, 60.0):
        v = 0.5
        hb = mf.DiscreteBath([[0, v], [v, 0]], [-u / 2, 0.0], u, 1, 1)
        assert mf.discrete_solutions(hb)[0].energy == pytest.approx(-u / 2 - 4 * v * v / u, abs=1e-12)


@needs_lean
def test_lean_compiles_and_matches_record():
    rec = fb.verify(FILE, NAMES)
    assert rec["verified"]
    assert rec["theorems"] == json.loads(REC.read_text(encoding="utf-8"))["theorems"]


MUTANTS = [
    # the ground vector with the triplet's sign: (E, 2t, 2t, E) is not an eigenvector
    ("    IsEigen (-t) 0 0 U U E E (2 * t) (-2 * t) E := by\n  simp only [IsEigen, hm0, hm1, hm2, hm3]\n  refine ⟨?_, ?_, ?_, ?_⟩ <;> grind\n\n/-- A2: the upper",
     "    IsEigen (-t) 0 0 U U E E (2 * t) (2 * t) E := by\n  simp only [IsEigen, hm0, hm1, hm2, hm3]\n  refine ⟨?_, ?_, ?_, ?_⟩ <;> grind\n\n/-- A2: the upper"),
    # the exchange bound with Hartree-Fock's half: U D <= 4 V^2 is false
    ("    U * (r - U / 4) ≤ 8 * (V * V) ∧ 8 * (V * V) * U", "    U * (r - U / 4) ≤ 4 * (V * V) ∧ 8 * (V * V) * U"),
    # the UHF energy with the exact exchange 8 V^2/U
    ("    U * E = -(U * U) / 2 - 4 * (V * V) := by", "    U * E = -(U * U) / 2 - 8 * (V * V) := by"),
    # the self-consistency with the minority weight
    ("    (hl : 4 * lam = -U * (1 + m)) : 2 * (lam * lam) = (1 + m) * (lam * lam + V * V) := by",
     "    (hl : 4 * lam = -U * (1 + m)) : 2 * (lam * lam) = (1 - m) * (lam * lam + V * V) := by"),
    # the lowest eigenvalue without the positive root s >= 0
    ("theorem dimer_lowest (t U s E : K) (hs : s * s = U * U + 16 * (t * t)) (hs0 : 0 ≤ s)\n",
     "theorem dimer_lowest (t U s E : K) (hs : s * s = U * U + 16 * (t * t))\n"),
]


@needs_lean
@pytest.mark.parametrize("old,new", MUTANTS)
def test_false_statements_do_not_compile(tmp_path, old, new):
    src = FILE.read_text(encoding="utf-8")
    assert src.count(old) == 1, "mutation anchor not found exactly once"
    f = tmp_path / "Mutant.lean"
    f.write_text(src.replace(old, new), encoding="utf-8")
    pin = FILE.parent / "lean-toolchain"            # elan: the same pinned toolchain as the original
    if pin.exists():
        (tmp_path / "lean-toolchain").write_bytes(pin.read_bytes())
    r = subprocess.run([LEAN, str(f)], capture_output=True, text=True, encoding="utf-8", errors="replace",
                       cwd=tmp_path)
    assert r.returncode != 0 and "error" in (r.stdout + r.stderr)
