#!/usr/bin/env python3
"""formal_build.py -- the formal layer of the heavy-fermions reference: compile the Lean files, audit their
axioms, and write or check their verification records. Transformed from the formal-layer build of the
neuro-assessment programme (same rules, same record format).

  shared/formal/HfTwoSite.lean               levels L0 and L1 in closed form, Lean 4 core (no Mathlib)
  shared/formal/FORMAL-HFTWOSITE-v0.1.json   its record: Lean version, sha256 of the file (CRLF -> LF),
                                             theorems and the axioms each depends on

  shared/formal/analytic/*.lean             the analytic statements (exp, log, derivatives, integrals), Lean 4
                                             with Mathlib; compiled inside a Lake project that has Mathlib built
                                             (HF_MATHLIB_PROJECT, default ~/.na-lean/nagsr) by `lake env lean`.
                                             Their records also carry the Mathlib revision.

Modes
  (default)   compile every file with Lean and write its record
  --check     the committed records match the files (hash) and are verified records; with Lean on PATH
              (or LEAN=..., or the elan toolchain in the user's home) every file is compiled again and the
              theorem and axiom list must equal the record
  --write F   compile only the formal file named F (e.g. HfKondoAnalytic.lean) and write its record; the
              other records are left untouched (they keep the Lean build string of the machine that wrote them)
  --probe F [--out DIR]
              diagnostic compile of one file (with Mathlib if it imports Mathlib): the full compiler output,
              and a report <stem>.probe-report.json with each declaration's status and errors (by line), the
              axiom lines, the tool versions and the file hash. Never writes a record; exit 0 whatever the
              proofs do, 3 when Lean (or the Mathlib project) is missing.
Without Lean nothing is verified and no record is written: a proof is never reported as checked unless it was
compiled where the record was written. The same holds for Mathlib files without the Mathlib project: --check
then compares their hashes only, and says so.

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
ANALYTIC = ["flow1_hasDerivAt", "flow1_invariant", "flow1_unique", "tk1_invariant", "flow2_invariant",
            "tk2_form", "tk2_invariant", "scaling_length1", "scaling_length2"]
# every formal file, its record, and the theorems that must be present with standard axioms only
KONDO = ["sw_symmetric", "sw_pos", "sw_excess", "sw_excess_bounds", "rg_semigroup", "rg_invariant",
         "kondo_series", "twoloop_partial_fractions", "haldane_exponent"]
FILES = [(FORMAL / "HfTwoSite.lean", FORMAL / "FORMAL-HFTWOSITE-v0.1.json",
          ["HF.TwoSite." + n for n in TWOSITE]),
         (FORMAL / "HfKondo.lean", FORMAL / "FORMAL-HFKONDO-v0.1.json",
          ["HF.Kondo." + n for n in KONDO])]
# Mathlib files: same rules, compiled in the Mathlib project. Listed here once their record exists.
MATHLIB_FILES = [(FORMAL / "analytic" / "HfKondoAnalytic.lean", FORMAL / "analytic" / "FORMAL-HFKONDOANALYTIC-v0.1.json",
                  ["HF.KondoAnalytic." + n for n in ANALYTIC])]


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


def lake_bin():
    """LAKE=..., else lake on PATH, else the elan toolchain in the user's home."""
    if os.environ.get("LAKE"):
        return os.environ["LAKE"]
    found = shutil.which("lake")
    if found:
        return found
    for cand in (pathlib.Path.home() / ".elan" / "bin" / "lake.exe", pathlib.Path.home() / ".elan" / "bin" / "lake"):
        if cand.exists():
            return str(cand)
    return None


def mathlib_project():
    """(project directory, 'tag rev') of the Lake project with Mathlib built, or (None, None)."""
    d = pathlib.Path(os.environ.get("HF_MATHLIB_PROJECT", pathlib.Path.home() / ".na-lean" / "nagsr"))
    man = d / "lake-manifest.json"
    if not man.exists() or not (d / ".lake" / "packages" / "mathlib").exists():
        return None, None
    for pkg in json.loads(man.read_text(encoding="utf-8")).get("packages", []):
        if pkg.get("name") == "mathlib":
            return d, f"{pkg.get('inputRev', '?')} {pkg.get('rev', '?')}"
    return None, None


def uses_mathlib(f: pathlib.Path) -> bool:
    return bool(re.search(r"^\s*import\s+Mathlib", f.read_text(encoding="utf-8"), flags=re.M))


def compile_cmd(f: pathlib.Path):
    """(argv, cwd, mathlib rev or None) for compiling f, or None when the tools are missing."""
    if uses_mathlib(f):
        proj, rev = mathlib_project()
        lake = lake_bin()
        if not proj or not lake:
            return None
        return [lake, "env", "lean", str(f.resolve())], proj, rev
    lean = lean_bin()
    return ([lean, str(f.resolve())], f.resolve().parent, None) if lean else None


def source_clean(f: pathlib.Path) -> bool:
    code = re.sub(r"/-.*?-/", "", f.read_text(encoding="utf-8"), flags=re.S)
    code = re.sub(r"--[^\n]*", "", code)
    return not ESCAPE.search(code)


def verify(f: pathlib.Path, names: list[str]):
    """Compile f; return its record, or None when Lean is not available here."""
    cmd = compile_cmd(f)
    if cmd is None:
        return None
    argv, cwd, mrev = cmd
    ver = subprocess.run(argv[:-1] + ["--version"], capture_output=True, text=True, cwd=cwd).stdout.strip()
    r = subprocess.run(argv, capture_output=True, text=True, cwd=cwd, encoding="utf-8", errors="replace",
                       timeout=3600)
    out = r.stdout + r.stderr
    axioms = {m.group(1): sorted(a.strip() for a in m.group(2).split(","))
              for m in re.finditer(r"'([\w.]+)' depends on axioms: \[([^\]]*)\]", out)}
    ok = (r.returncode == 0 and "error" not in out and "sorry" not in out and source_clean(f)
          and all(n in axioms and set(axioms[n]) <= STD_AXIOMS for n in names))
    if not ok:
        print(out[-3000:])
    return {"version": "0.1", "file": f.relative_to(ROOT).as_posix(), "sha256": sha(f),
            "lean": re.sub(r", commit.*", ")", ver), "mathlib": mrev or False, "verified": bool(ok),
            "theorems": [{"name": n, "axioms": axioms.get(n)} for n in names],
            "standard_axioms_only": all(set(axioms.get(n) or ["?"]) <= STD_AXIOMS for n in names)}


DECL_LINE = re.compile(r"^\s*(?:@\[[^\]]*\]\s*)?(?:(?:private|protected|noncomputable)\s+)*"
                       r"(?:theorem|lemma|def|abbrev)\s+([\w'.]+)")
MSG = re.compile(r"^[^\n]*?:(\d+):(\d+): (error|warning)[^:\n]*: ", flags=re.M)


def probe(f: pathlib.Path, out: pathlib.Path) -> int:
    """Diagnostic compile: full output and a per-declaration report. Never writes a record."""
    import time
    cmd = compile_cmd(f)
    if cmd is None:
        print(f"[probe] {f.name}: Lean or the Mathlib project (HF_MATHLIB_PROJECT) not found")
        return 3
    argv, cwd, mrev = cmd
    out.mkdir(parents=True, exist_ok=True)
    ver = subprocess.run(argv[:-1] + ["--version"], capture_output=True, text=True, cwd=cwd).stdout.strip()
    t0 = time.time()
    r = subprocess.run(argv, capture_output=True, text=True, cwd=cwd, encoding="utf-8", errors="replace",
                       timeout=3600)
    elapsed = round(time.time() - t0, 1)
    log = r.stdout + r.stderr
    (out / (f.stem + ".log")).write_text(log, encoding="utf-8")
    heads = list(MSG.finditer(log))
    errors = []
    for k, m in enumerate(heads):
        end = heads[k + 1].start() if k + 1 < len(heads) else len(log)
        errors.append({"line": int(m.group(1)), "col": int(m.group(2)), "severity": m.group(3),
                       "message": log[m.end():end].strip()[:4000]})
    lines = f.read_text(encoding="utf-8").splitlines()
    decls = [(i + 1, m.group(1)) for i, ln in enumerate(lines) if (m := DECL_LINE.match(ln))]
    report = []
    for k, (start, name) in enumerate(decls):
        stop = decls[k + 1][0] - 1 if k + 1 < len(decls) else len(lines)
        errs = [e for e in errors if start <= e["line"] <= stop]
        report.append({"name": name, "lines": [start, stop],
                       "status": "error" if any(e["severity"] == "error" for e in errs) else "ok", "messages": errs})
    axioms = {m.group(1): sorted(a.strip() for a in m.group(2).split(","))
              for m in re.finditer(r"'([\w.]+)' depends on axioms: \[([^\]]*)\]", log)}
    doc = {"file": f.name, "sha256": sha(f), "lean": ver, "mathlib": mrev, "command": " ".join(argv[:-1]),
           "cwd": str(cwd), "returncode": r.returncode, "elapsed_s": elapsed, "declarations": report,
           "before_first_declaration": [e for e in errors if not decls or e["line"] < decls[0][0]],
           "axioms": axioms, "escape_hatch_free": source_clean(f)}
    (out / (f.stem + ".probe-report.json")).write_text(json.dumps(doc, indent=1) + "\n", encoding="utf-8")
    nerr = sum(d["status"] == "error" for d in report)
    print(f"[probe] {f.name}: {len(report) - nerr} of {len(report)} declarations without error, "
          f"exit {r.returncode}, {elapsed} s - {out / (f.stem + '.probe-report.json')}")
    return 0


def main(argv):
    if "--probe" in argv:
        f = pathlib.Path(argv[argv.index("--probe") + 1])
        out = pathlib.Path(argv[argv.index("--out") + 1]) if "--out" in argv else pathlib.Path.cwd()
        return probe(f, out)
    check = "--check" in argv
    only = argv[argv.index("--write") + 1] if "--write" in argv else None
    if only and only not in [f.name for f, _, _ in FILES + MATHLIB_FILES]:
        print(f"[formal] --write {only}: not a listed formal file")
        return 2
    bad = []
    for f, rec_path, names in FILES + MATHLIB_FILES:
        if only and f.name != only:
            continue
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
        if new is None and (f, rec_path, names) in MATHLIB_FILES and not only:
            print(f"[formal] {f.name}: Mathlib project not available here - skipped, record unchanged")
            continue
        if new is None:
            print("[formal] Lean (or the Mathlib project) not found: nothing verified, no record written")
            return 3
        rec_path.write_text(json.dumps(new, indent=1) + "\n", encoding="utf-8", newline="\n")
        print(f"[formal] {f.name}: verified with {new['lean']}, {len(names)} theorems - wrote {rec_path.name}")
    if check:
        how = ("compiled here with " + subprocess.run([lean_bin(), "--version"], capture_output=True, text=True).stdout.split(",")[0]
               if lean_bin() else "Lean not available here: records checked by hash only")
        if MATHLIB_FILES and mathlib_project()[0] is None:
            how += "; Mathlib project not available here: Mathlib records checked by hash only"
        print("[formal]", "OK" if not bad else "STALE: " + "; ".join(bad), "-", how)
        return 1 if bad else 0
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
