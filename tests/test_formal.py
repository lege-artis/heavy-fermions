"""test_formal.py -- the formal layer (shared/formal, Lean 4) and what ties it to the code.

  * the verification record matches the Lean file (hash) and lists only standard axioms;
  * the source has no escape hatch (sorry, axiom, native_decide, unsafe, implemented_by);
  * the premises of HfKondo.lean (level L2) are the oracle's formulas: the Schrieffer-Wolff coupling, the
    one-loop flow, the two-loop beta function, the Anderson coupling g = 8 Delta/(pi U);
  * the definitions and flow hypotheses of analytic/HfKondoAnalytic.lean (Mathlib) are the oracle's: the
    one-loop closed form, the two-loop invariant, both beta functions, the two-loop T_K;
  * with the Mathlib project of this machine (HF_MATHLIB_PROJECT, default ~/.na-lean/nagsr): the Mathlib
    file compiles to its record and two false variants of it fail. Without it those tests skip and say so;
    the record is then checked by hash only;
  * the premise of Part A of HfTwoSite.lean, the 4 x 4 sector matrix written out in Lean, is the matrix the
    oracle hf_ed.py builds (entry by entry, random parameters): a proof checks that the conclusions follow
    from the premises; this test checks that the premise is the code's;
  * the proved statements as floating-point instances against the oracle (exchange bounds, UHF);
  * with Lean available (PATH, LEAN=... or ~/.elan): each file compiles to its record, and each of nine false
    statements (mutants) fails to compile. Without Lean those tests are skipped and say so.

License: Apache-2.0. ASCII-only source.
"""

import json
import re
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
import hf_kondo as kd  # noqa: E402
import hf_mf as mf  # noqa: E402

LEAN = fb.lean_bin()
needs_lean = pytest.mark.skipif(LEAN is None, reason="Lean not available on this machine")
needs_mathlib = pytest.mark.skipif(fb.mathlib_project()[0] is None or fb.lake_bin() is None,
                                   reason="no Lake project with Mathlib built on this machine (HF_MATHLIB_PROJECT)")
AFILE, AREC, ANAMES = fb.MATHLIB_FILES[0]
FILE, REC, NAMES = fb.FILES[0]
KFILE = fb.FILES[1][0]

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


@pytest.mark.parametrize("f,rec_path,names", fb.FILES + fb.MATHLIB_FILES, ids=lambda x: getattr(x, "name", None))
def test_record_matches_the_file(f, rec_path, names):
    rec = json.loads(rec_path.read_text(encoding="utf-8"))
    assert rec["verified"] and rec["standard_axioms_only"]
    if (f, rec_path, names) in fb.MATHLIB_FILES:
        assert isinstance(rec["mathlib"], str) and rec["mathlib"].startswith("v4.36.0 ")   # the pinned Mathlib
    else:
        assert rec["mathlib"] is False
    assert rec["sha256"] == fb.sha(f), "the Lean file changed after it was verified"
    assert [t["name"] for t in rec["theorems"]] == names
    for t in rec["theorems"]:
        assert set(t["axioms"]) <= fb.STD_AXIOMS, t


def test_source_has_no_escape_hatch():
    for f, _, _ in fb.FILES + fb.MATHLIB_FILES:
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


# The premises of HfKondo.lean exactly as written there.
KONDO_PREMISES = [
    "(hJ : J * a * b = 2 * (V * V) * (a + b))",
    "(e1 : h1 * (1 - g * l1) = g)",
    "2 / (g * g * (2 - g)) = 1 / (g * g) + 1 / (2 * g) + 1 / (2 * (2 - g))",
    "(hD : Delta = pi * rho * (V * V))",
]


def test_kondo_premises_are_the_oracle():
    src = KFILE.read_text(encoding="utf-8")
    for p in KONDO_PREMISES:
        assert src.count(p) == 1, f"premise changed in the Lean file: {p}"
    rng = np.random.default_rng(20261124)
    for _ in range(50):
        u, v = rng.uniform(0.5, 10.0), rng.uniform(0.01, 1.0)
        e = -u * rng.uniform(0.05, 0.95)
        a, b, j = -e, e + u, kd.sw_exchange(e, u, v)
        assert j * a * b == pytest.approx(2 * v * v * (a + b), rel=1e-14)          # C1-C3 premise
        g0, l = rng.uniform(0.01, 0.5), rng.uniform(0.0, 1.0)
        l = l / g0 * 0.9
        h = kd.flow_exact(g0, l, 1)
        assert h * (1 - g0 * l) == pytest.approx(g0, rel=1e-13)                     # D1-D3 premise
        g = rng.uniform(0.01, 1.9)
        assert 1 / kd.beta(g, 2) == pytest.approx(2 / (g * g * (2 - g)), rel=1e-13)  # D4: 1/beta of the code
        delta, d = rng.uniform(0.01, 1.0), rng.uniform(0.5, 10.0)
        gg = kd.anderson_coupling(u, delta, d)                                       # E1: rho0 = 1/(2D)
        assert np.pi * u * gg == pytest.approx(8 * delta, rel=1e-14)


# The definitions and hypotheses of analytic/HfKondoAnalytic.lean exactly as written there.
ANALYTIC_PREMISES = [
    "noncomputable def flow1 (g0 l : ℝ) : ℝ := g0 / (1 - g0 * l)",
    "noncomputable def inv2 (g : ℝ) : ℝ := g⁻¹ - log (g / (2 - g)) / 2",
    "(hf : ∀ t ∈ Icc 0 L, HasDerivAt f (f t ^ 2) t)",
    "(hf : ∀ t ∈ Icc 0 L, HasDerivAt f (f t ^ 2 - f t ^ 3 / 2) t)",
    "D0 * exp (-t) * (exp (-(f t)⁻¹) * √(f t / (2 - f t)))",
]


def test_analytic_premises_are_the_oracle():
    src = AFILE.read_text(encoding="utf-8")
    for p in ANALYTIC_PREMISES:
        assert p in src, f"premise changed in the Lean file: {p}"
    rng = np.random.default_rng(20261125)
    for _ in range(50):
        g0 = rng.uniform(0.01, 0.5)
        l = rng.uniform(0.0, 0.9) / g0
        assert g0 / (1 - g0 * l) == pytest.approx(kd.flow_exact(g0, l, 1), rel=1e-13)            # flow1
        g = rng.uniform(0.01, 1.99)
        assert 1 / g - np.log(g / (2 - g)) / 2 == pytest.approx(kd.invariant2(g), rel=1e-13)    # inv2
        assert g ** 2 == kd.beta(g, 1) and g ** 2 - g ** 3 / 2 == pytest.approx(kd.beta(g, 2), rel=1e-15)
        d0, t = rng.uniform(0.5, 5.0), rng.uniform(0.0, 3.0)
        assert d0 * np.exp(-t) * (np.exp(-1 / g) * np.sqrt(g / (2 - g))) == pytest.approx(
            kd.kondo_temperature(d0 * np.exp(-t), g, 2), rel=1e-13)                               # T_K2


@needs_mathlib
def test_mathlib_file_compiles_and_matches_record():
    rec = fb.verify(AFILE, ANAMES)
    assert rec["verified"] and rec["mathlib"]
    old = json.loads(AREC.read_text(encoding="utf-8"))
    assert rec["theorems"] == old["theorems"] and rec["mathlib"] == old["mathlib"]


MATHLIB_MUTANTS = [
    # the one-loop closed form with the wrong sign: it does not solve dg/dl = g^2
    ("noncomputable def flow1 (g0 l : ℝ) : ℝ := g0 / (1 - g0 * l)", "noncomputable def flow1 (g0 l : ℝ) : ℝ := g0 / (1 + g0 * l)"),
    # the two-loop invariant with the logarithm's sign flipped: not constant along the flow
    ("noncomputable def inv2 (g : ℝ) : ℝ := g⁻¹ - log (g / (2 - g)) / 2", "noncomputable def inv2 (g : ℝ) : ℝ := g⁻¹ + log (g / (2 - g)) / 2"),
]


@needs_mathlib
@pytest.mark.parametrize("old,new", MATHLIB_MUTANTS)
def test_false_mathlib_statements_do_not_compile(tmp_path, old, new):
    src = AFILE.read_text(encoding="utf-8")
    assert src.count(old) == 1, "mutation anchor not found exactly once"
    f = tmp_path / "MutantAnalytic.lean"
    f.write_text(src.replace(old, new), encoding="utf-8")
    argv, cwd, _ = fb.compile_cmd(f)
    r = subprocess.run(argv, capture_output=True, text=True, cwd=cwd, encoding="utf-8", errors="replace", timeout=3600)
    assert r.returncode != 0 and "error" in (r.stdout + r.stderr)


@needs_lean
@pytest.mark.parametrize("f,rec_path,names", fb.FILES, ids=lambda x: getattr(x, "name", None))
def test_lean_compiles_and_matches_record(f, rec_path, names):
    rec = fb.verify(f, names)
    assert rec["verified"]
    assert rec["theorems"] == json.loads(rec_path.read_text(encoding="utf-8"))["theorems"]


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
    # L2: the semigroup with l1 - l2
    ("    h2 * (1 - g * (l1 + l2)) = g := by", "    h2 * (1 - g * (l1 - l2)) = g := by", KFILE),
    # L2: the two-loop partial fractions with 1/g in place of 1/(2g)
    ("= 1 / (g * g) + 1 / (2 * g) + 1 / (2 * (2 - g)) := by", "= 1 / (g * g) + 1 / g + 1 / (2 * (2 - g)) := by", KFILE),
    # L2: the remainder of Kondo's series one order too low
    ("= g * g * g * g * (l * l * l) := by", "= g * g * g * g * (l * l) := by", KFILE),
    # L2: J > 0 without V /= 0
    ("(hV : V ≠ 0) (hJ : J * a * b", "(hJ : J * a * b", KFILE),
]


@needs_lean
@pytest.mark.parametrize("old,new,target", [m if len(m) == 3 else (*m, FILE) for m in MUTANTS])
def test_false_statements_do_not_compile(tmp_path, old, new, target):
    src = target.read_text(encoding="utf-8")
    assert src.count(old) == 1, "mutation anchor not found exactly once"
    f = tmp_path / "Mutant.lean"
    f.write_text(src.replace(old, new), encoding="utf-8")
    pin = FILE.parent / "lean-toolchain"            # elan: the same pinned toolchain as the original
    if pin.exists():
        (tmp_path / "lean-toolchain").write_bytes(pin.read_bytes())
    r = subprocess.run([LEAN, str(f)], capture_output=True, text=True, encoding="utf-8", errors="replace",
                       cwd=tmp_path)
    assert r.returncode != 0 and "error" in (r.stdout + r.stderr)


LEDGERS = [ROOT / "shared" / "canonical-equations" / f for f in
           ("hf-l0-two-site-models.md", "hf-l1-anderson-hartree-fock.md", "hf-l2-kondo-scaling.md", "hf-l3-nrg.md",
            "hf-l4-pam.md", "hf-l5-two-impurities.md")]


@pytest.mark.parametrize("ledger", LEDGERS, ids=lambda p: p.stem)
def test_derivation_ledger_references_exist(ledger):
    """Every lean:/mathlib:/test: reference of a derivation ledger names a theorem of the records or a test
    function that exists, so that the ledger cannot drift from the code."""
    text = ledger.read_text(encoding="utf-8")
    part = text[text.index("## Derivation ledger"):text.index("## References")]
    core = {n.split(".")[-1] for _, _, names in fb.FILES for n in names}
    analytic = {n.split(".")[-1] for n in ANAMES}
    refs = re.findall(r"(lean|mathlib|test):`([^`]+)`", part)
    assert len(refs) >= 10
    for kind, name in refs:
        if kind == "lean":
            assert name in core, name
        elif kind == "mathlib":
            assert name in analytic, name
        else:
            fname, func = name.split("::")
            assert re.search(rf"^def {re.escape(func)}\(", (ROOT / "tests" / fname).read_text(encoding="utf-8"), flags=re.M), name
