"""test_l3_backends.py -- build the Fortran and Pascal backends of level L3 (NRG) and run their
golden tests (backends/*/tests/test_l3_golden.*, test_l3_spectral_golden.*, test_l3_su2_golden.*) against
shared/golden-vectors/l3-nrg.dat, l3-spectral.dat and l3-su2.dat (the iteration with the spin SU(2) symmetry).
Transformed from test_l2_backends.py.

Skipped, with the reason, when the compiler (gfortran, fpc) is not on PATH.

License: Apache-2.0. ASCII-only source.
"""

import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
GOLDEN = ROOT / "shared" / "golden-vectors" / "l3-nrg.dat"
SPECTRAL = ROOT / "shared" / "golden-vectors" / "l3-spectral.dat"
SU2 = ROOT / "shared" / "golden-vectors" / "l3-su2.dat"
EXE = ".exe" if sys.platform == "win32" else ""
NCASE = {"test_l3_golden": 4, "test_l3_spectral_golden": 3, "test_l3_su2_golden": 4}


def _run(cmd, cwd):
    r = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, timeout=600)
    return r.returncode, r.stdout + r.stderr


def _check(out_dir, prog, golden=GOLDEN):
    code, out = _run([str(out_dir / f"{prog}{EXE}"), str(golden)], out_dir)
    last = [ln for ln in out.splitlines() if ln.startswith("RESULT:")]
    n = NCASE[prog]
    assert code == 0 and last and last[-1].startswith(f"RESULT: PASS {n}/{n}"), out


def _fortran(tmp_path, prog):
    src = ROOT / "backends" / "fortran"
    code, out = _run(["gfortran", "-std=f2018", "-pedantic", "-Wall", "-O2", "-fcheck=bounds",
                      "-J", str(tmp_path), "-o", str(tmp_path / f"{prog}{EXE}"),
                      str(src / "src" / "hf_ed.f90"), str(src / "src" / "hf_nrg.f90"),
                      str(src / "src" / "hf_nrg_su2.f90"), str(src / "tests" / f"{prog}.f90")], tmp_path)
    assert code == 0, out
    assert "Warning" not in out, out


def _pascal(tmp_path, prog):
    src = ROOT / "backends" / "pascal"
    code, out = _run(["fpc", "-B", "-O-", "-Cr", "-Co", "-Ci", "-Cs16777216", f"-Fu{src / 'src'}",
                      f"-FU{tmp_path}", f"-FE{tmp_path}", str(src / "tests" / f"{prog}.pas")], tmp_path)
    assert code == 0, out


@pytest.mark.skipif(shutil.which("gfortran") is None, reason="gfortran not on PATH")
def test_fortran_golden_l3(tmp_path):
    _fortran(tmp_path, "test_l3_golden")
    _check(tmp_path, "test_l3_golden")


@pytest.mark.skipif(shutil.which("fpc") is None, reason="fpc not on PATH")
def test_pascal_golden_l3(tmp_path):
    _pascal(tmp_path, "test_l3_golden")
    _check(tmp_path, "test_l3_golden")


@pytest.mark.skipif(shutil.which("gfortran") is None, reason="gfortran not on PATH")
def test_fortran_spectral_golden_l3(tmp_path):
    _fortran(tmp_path, "test_l3_spectral_golden")
    _check(tmp_path, "test_l3_spectral_golden", SPECTRAL)


@pytest.mark.skipif(shutil.which("fpc") is None, reason="fpc not on PATH")
def test_pascal_spectral_golden_l3(tmp_path):
    _pascal(tmp_path, "test_l3_spectral_golden")
    _check(tmp_path, "test_l3_spectral_golden", SPECTRAL)


@pytest.mark.skipif(shutil.which("gfortran") is None, reason="gfortran not on PATH")
def test_fortran_su2_golden_l3(tmp_path):
    _fortran(tmp_path, "test_l3_su2_golden")
    _check(tmp_path, "test_l3_su2_golden", SU2)


@pytest.mark.skipif(shutil.which("fpc") is None, reason="fpc not on PATH")
def test_pascal_su2_golden_l3(tmp_path):
    _pascal(tmp_path, "test_l3_su2_golden")
    _check(tmp_path, "test_l3_su2_golden", SU2)
