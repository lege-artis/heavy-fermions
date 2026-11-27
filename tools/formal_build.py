#!/usr/bin/env python3
"""formal_build.py -- the formal layer of the heavy-fermions reference: compile the Lean files, audit their
axioms, and write or check their verification records. Transformed from the formal-layer build of the
neuro-assessment programme (same rules, same record format).

  shared/formal/HfTwoSite.lean               levels L0 and L1 in closed form, Lean 4 core (no Mathlib)
  shared/formal/FORMAL-HFTWOSITE-v0.1.json   its record: Lean version, sha256 of the file (CRLF -> LF),
                                             theorems and the axioms each depends on

Modes
  (default)   compile every file with Lean and write its record
  --check     the committed records match the files (hash) and are verified records; with Lean on PATH
              (or LEAN=..., or the elan toolchain in the user's home) every file is compiled again and the
              theorem and axiom list must equal the record
Without Lean nothing is verified and no record is written: a proof is never reported as checked unless it was
compiled where the record was written.

Rules (tested by tests/test_formal.py): no sorry, no axiom, no native_decide in a formal file; every listed
theorem depends on the standard axioms only (propext, Classical.choice, Quot.sound).

License: Apache-2.0. ASCII-only source.
"""
from __future__ import annotations

import hashlib
import json
import os
import pathlib
import re
import shutil
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
FORMAL = ROOT / "shared" / "formal"
STD_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}
ESCAPE = re.compile(r"\bsorry\b|\baxiom\b|native_decide|\bunsafe\b|implemented_by")

TWOSITE = ["dimer_ground", "dimer_upper", "dimer_triplet", "dimer_ionic", "dimer_orthogonal", "dimer_roots",
           "dimer_lowest", "dimer_docc", "and_ground", "and_triplet", "and_exchange_identity",
           "and_exchange_nonneg", "and_exchange_bounds", "uhf_level", "uhf_selfconsistent", "uhf_energy",
           "half_exchange"]
# every formal file, its record, and the theorems that must be present with standard axioms only
FILES = [(FORMAL / "HfTwoSite.lean", FORMAL / "FORMAL-HFTWOSITE-v0.1.json",
          ["HF.TwoSite." + n for n in TWOSITE])]


def sha(p: pathlib.Path) -> str:
    return hashlib.sha256(p.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def lean_bin():
    """LEAN=..., else lean on PATH, else the elan toolchain in the user's home (Windows and Unix)."""
    if os.environ.get("LEAN"):
        return os.environ["LEAN"]
    found = shutil.which("lean")
    if found:
        return found
    for cand in (pathlib.Path.home() / ".elan" / "bin" / "lean.exe", pathlib.Path.home() / ".elan" / "bin" / "lean"):
        if cand.exists():
            return str(cand)
    return None


def source_clean(f: pathlib.Path) -> bool:
    code = re.sub(r"/-.*?-/", "", f.read_text(encoding="utf-8"), flags=re.S)
    code = re.sub(r"--[^\n]*", "", code)
    return not ESCAPE.search(code)


def verify(f: pathlib.Path, names: list[str]):
    """Compile f; return its record, or None when Lean is not available here."""
    lean = lean_bin()
    if not lean:
        return None
    ver = subprocess.run([lean, "--version"], capture_output=True, text=True).stdout.strip()
    r = subprocess.run([lean, str(f)], capture_output=True, text=True, cwd=f.parent, encoding="utf-8", errors="replace")
    out = r.stdout + r.stderr
    axioms = {m.group(1): sorted(a.strip() for a in m.group(2).split(","))
              for m in re.finditer(r"'([\w.]+)' depends on axioms: \[([^\]]*)\]", out)}
    ok = (r.returncode == 0 and "error" not in out and "sorry" not in out and source_clean(f)
          and all(n in axioms and set(axioms[n]) <= STD_AXIOMS for n in names))
    if not ok:
        print(out[-3000:])
    return {"version": "0.1", "file": f.relative_to(ROOT).as_posix(), "sha256": sha(f),
            "lean": re.sub(r", commit.*", ")", ver), "mathlib": False, "verified": bool(ok),
            "theorems": [{"name": n, "axioms": axioms.get(n)} for n in names],
            "standard_axioms_only": all(set(axioms.get(n) or ["?"]) <= STD_AXIOMS for n in names)}


def main(argv):
    check = "--check" in argv
    bad = []
    for f, rec_path, names in FILES:
        new = verify(f, names)
        if new is not None and not new["verified"]:
            print(f"[formal] {f.name}: errors, a sorry, a non-standard axiom or a missing theorem: NOT verified")
            return 1
        if check:
            if not rec_path.exists():
                bad.append(f"{f.name}: no verification record")
                continue
            old = json.loads(rec_path.read_text(encoding="utf-8"))
            if old["sha256"] != sha(f):
                bad.append(f"{f.name} changed after its record was written")
            if not old["verified"] or not old["standard_axioms_only"]:
                bad.append(f"{rec_path.name} is not a verified record")
            if new is not None and new["theorems"] != old["theorems"]:
                bad.append(f"{f.name}: theorem or axiom list differs from the record")
            continue
        if new is None:
            print("[formal] Lean not found (PATH, LEAN=... or ~/.elan): nothing verified, no record written")
            return 3
        rec_path.write_text(json.dumps(new, indent=1) + "\n", encoding="utf-8", newline="\n")
        print(f"[formal] {f.name}: verified with {new['lean']}, {len(names)} theorems - wrote {rec_path.name}")
    if check:
        how = ("compiled here with " + subprocess.run([lean_bin(), "--version"], capture_output=True, text=True).stdout.split(",")[0]
               if lean_bin() else "Lean not available here: records checked by hash only")
        print("[formal]", "OK" if not bad else "STALE: " + "; ".join(bad), "-", how)
        return 1 if bad else 0
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
