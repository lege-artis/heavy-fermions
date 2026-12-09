"""test_doc_tiers.py -- the engineer and shad documentation tiers (L0-L5).

Transformed from kh-sim/tests/docs/test_doc_tiers.py. What a reader of docs/ relies on, checked:
  * the chapters exist and carry their license line;
  * every relative link and image resolves inside the heavy-fermions tree, and none
    points into the private folders that the public mirror leaves out;
  * figures are present and at most 300 KB;
  * no forbidden identifier of the sanitisation policy appears in docs/ or
    examples/; the scripts are ASCII-only;
  * the code a chapter shows runs, and prints what the chapter says it prints
    (the Hello-World snippet of engineer 00, the example scripts of shad 01 to 06).

The two script runs take a few seconds each:  python -m pytest tests/docs -q
(-m "not slow" skips them). Needs NumPy and Matplotlib.

ASCII-only source.
"""

import re
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]          # .../heavy-fermions
DOCS = ROOT / "docs"
EXAMPLES = ROOT / "examples"

CHAPTERS = [
    DOCS / "engineer" / "en" / "00-quick-start.md",
    DOCS / "engineer" / "en" / "01-level-l0-exact-diagonalisation.md",
    DOCS / "engineer" / "en" / "02-level-l1-hartree-fock.md",
    DOCS / "engineer" / "en" / "03-formal-layer.md",
    DOCS / "engineer" / "en" / "04-level-l2-kondo-scaling.md",
    DOCS / "engineer" / "en" / "05-level-l3-nrg.md",
    DOCS / "engineer" / "en" / "06-level-l4-pam.md",
    DOCS / "engineer" / "en" / "07-level-l5-two-impurities.md",
    DOCS / "shad" / "00-prologue.md",
    DOCS / "shad" / "01-two-sites.md",
    DOCS / "shad" / "02-the-mean-field-moment.md",
    DOCS / "shad" / "03-the-kondo-logarithm.md",
    DOCS / "shad" / "04-below-the-kondo-temperature.md",
    DOCS / "shad" / "05-heavy-bands.md",
    DOCS / "shad" / "06-kondo-against-rkky.md",
]
MARKDOWN = CHAPTERS + [DOCS / "shad" / "README.md", ROOT / "README.md",
                       ROOT / "shared" / "formal" / "README.md"]
# shad chapter -> (example folder = figure stem, output marker, number of figures)
SHAD_EXAMPLES = {
    "01-two-sites.md": ("c1-two-sites", "c1-output", 3),
    "02-the-mean-field-moment.md": ("c2-mean-field-moment", "c2-output", 3),
    "03-the-kondo-logarithm.md": ("c3-kondo-logarithm", "c3-output", 3),
    "04-below-the-kondo-temperature.md": ("c4-below-the-kondo-temperature", "c4-output", 3),
    "05-heavy-bands.md": ("c5-heavy-bands", "c5-output", 3),
    "06-kondo-against-rkky.md": ("c6-kondo-against-rkky", "c6-output", 3),
}
SHAD_SCRIPTS = [EXAMPLES / "shad" / name / "main.py" for name, _, _ in SHAD_EXAMPLES.values()]

MAX_FIGURE_BYTES = 300 * 1024
# The sanitisation policy's forbidden identifiers (public-mirror context).
# the former surname is spelled in two parts, so that the published tree carries it nowhere
FORBIDDEN = re.compile("SUPIN|Boura(?:\u010d|c)ka|MI-M-T|MIM2000|" + "Yam" + "yang" + "|Improwave", re.I)
# Workspace folders that are not part of the public mirror.
PRIVATE_DIRS = ("_handoffs", "_corpus", "_audit", "_config", "_specs")
LINK = re.compile(r"!?\[[^\]]*\]\(([^)\s]+)\)")
TIMEOUT = 900


def _text(p):
    return p.read_text(encoding="utf-8")


def _links(md):
    """(target, is_image) for every inline markdown link outside code blocks."""
    out, in_code = [], False
    for line in _text(md).splitlines():
        if line.lstrip().startswith("```"):
            in_code = not in_code
            continue
        if in_code:
            continue
        for m in LINK.finditer(line):
            out.append((m.group(1), m.group(0).startswith("!")))
    return out


def _block_after(md, marker):
    """The fenced block that follows the HTML comment <!-- marker -->."""
    lines = _text(md).splitlines()
    i = lines.index(f"<!-- {marker} -->")
    assert lines[i + 1].startswith("```"), f"{md.name}: no fenced block after {marker}"
    j = i + 2
    while not lines[j].startswith("```"):
        j += 1
    return lines[i + 2:j]


def _run(args, stdin=None):
    r = subprocess.run([sys.executable] + args, input=stdin, capture_output=True, text=True,
                       cwd=ROOT, timeout=TIMEOUT)
    assert r.returncode == 0, f"exit {r.returncode}\n{r.stdout}\n{r.stderr}"
    return [ln.rstrip() for ln in r.stdout.splitlines()]


# -- structure ---------------------------------------------------------------------

def test_chapters_present_with_license():
    for md in MARKDOWN:
        assert md.is_file(), md
        head = "\n".join(_text(md).splitlines()[:12])
        assert "CC-BY-SA-4.0" in head or md.name == "README.md", f"{md.name}: no license line"
    assert "CC-BY-SA-4.0" in _text(ROOT / "README.md")
    assert "CC-BY-SA-4.0" in _text(DOCS / "shad" / "README.md")


def test_links_resolve_inside_the_public_tree():
    bad = []
    for md in MARKDOWN:
        for target, _ in _links(md):
            if re.match(r"[a-z]+:", target) or target.startswith("#"):
                continue
            path = target.split("#", 1)[0]
            dest = (md.parent / path).resolve()
            rel = dest.relative_to(ROOT) if dest.is_relative_to(ROOT) else None
            if rel is None:
                bad.append(f"{md.name}: {target} leaves the heavy-fermions tree")
            elif any(part in PRIVATE_DIRS for part in rel.parts):
                bad.append(f"{md.name}: {target} points into a workspace folder")
            elif not dest.exists():
                bad.append(f"{md.name}: {target} does not exist")
    assert not bad, "\n".join(bad)


def test_figures_present_and_small():
    images = [(md.parent / t).resolve() for md in MARKDOWN for t, img in _links(md) if img]
    assert len(images) == 18, images                   # shad 01-06: 3 each
    for p in images:
        assert p.is_file(), p
        assert p.stat().st_size <= MAX_FIGURE_BYTES, f"{p.name}: {p.stat().st_size} bytes"


def test_no_forbidden_identifiers():
    hits = []
    for base in (DOCS, EXAMPLES):
        for p in base.rglob("*"):
            if p.is_file() and p.suffix in (".md", ".py", ".txt", ".tex"):
                for n, line in enumerate(_text(p).splitlines(), 1):
                    if FORBIDDEN.search(line):
                        hits.append(f"{p.relative_to(ROOT)}:{n}")
    assert not hits, hits


def test_scripts_are_ascii():
    for p in [*SHAD_SCRIPTS, Path(__file__)]:
        p.read_bytes().decode("ascii")


# -- the code the chapters show ------------------------------------------------------

def test_snippet_prints_what_the_chapter_says():
    md = CHAPTERS[0]
    src = "\n".join(_block_after(md, "hello-world")) + "\n"
    assert _run(["-"], stdin=src) == [ln.rstrip() for ln in _block_after(md, "hello-world-output")]


@pytest.mark.slow
@pytest.mark.parametrize("chapter", sorted(SHAD_EXAMPLES))
def test_shad_example(chapter, tmp_path):
    name, marker, nfig = SHAD_EXAMPLES[chapter]
    got = _run([str(EXAMPLES / "shad" / name / "main.py"), "--outdir", str(tmp_path)])
    expected = [ln.rstrip() for ln in _block_after(DOCS / "shad" / chapter, marker)]
    strip = lambda lines: [ln for ln in lines if not ln.startswith("wrote ")]  # noqa: E731
    assert strip(got) == strip(expected)
    for i in range(1, nfig + 1):
        png = tmp_path / f"{name}-fig{i}.png"
        assert 0 < png.stat().st_size <= MAX_FIGURE_BYTES, png
