"""test_l2_backends.py -- build the Fortran and Pascal backends of level L2 and run their
golden tests (backends/*/tests/test_l2_golden.*) against
shared/golden-vectors/l2-kondo.dat. Transformed from test_l1_backends.py.

Skipped, with the reason, when the compiler (gfortran, fpc) is not on PATH.

License: Apache-2.0. ASCII-only source.
"""

import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
GOLDEN = ROOT / "shared" / "golden-vectors" / "l2-kondo.dat"
EXE = ".exe" if sys.platform == "win32" else ""
NCASE = 15


def _run(cmd, cwd):
    r = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, timeout=600)
    return r.returncode, r.stdout + r.stderr


def _check(out_dir, exe):
    code, out = _run([str(out_dir / exe), str(GOLDEN)], out_dir)
    last = [ln for ln in out.splitlines() if ln.startswith("RESULT:")]
    assert code == 0 and last and last[-1].startswith(f"RESULT: PASS {NCASE}/{NCASE}"), out


@pytest.mark.skipif(shutil.which("gfortran") is None, reason="gfortran not on PATH")
def test_fortran_golden_l2(tmp_path):
    src = ROOT / "backends" / "fortran"
    code, out = _run(["gfortran", "-std=f2018", "-pedantic", "-Wall", "-O2", "-fcheck=bounds",
                      "-J", str(tmp_path), "-o", str(tmp_path / f"test_l2_golden{EXE}"),
                      str(src / "src" / "hf_ed.f90"), str(src / "src" / "hf_mf.f90"), str(src / "src" / "hf_kondo.f90"),
                      str(src / "tests" / "test_l2_golden.f90")], tmp_path)
    assert code == 0, out
    assert "Warning" not in out, out
    _check(tmp_path, f"test_l2_golden{EXE}")


@pytest.mark.skipif(shutil.which("fpc") is None, reason="fpc not on PATH")
def test_pascal_golden_l2(tmp_path):
    src = ROOT / "backends" / "pascal"
    code, out = _run(["fpc", "-B", "-O-", "-Cr", "-Co", "-Ci", "-Cs16777216", f"-Fu{src / 'src'}",
                      f"-FU{tmp_path}", f"-FE{tmp_path}", str(src / "tests" / "test_l2_golden.pas")], tmp_path)
    assert code == 0, out
    _check(tmp_path, f"test_l2_golden{EXE}")
