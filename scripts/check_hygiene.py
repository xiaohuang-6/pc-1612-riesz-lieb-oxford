#!/usr/bin/env python3
"""Repository hygiene, zero-leak, zero-PYC, zero-PDF, and Markdown math validator."""
from __future__ import annotations

import os
import pathlib
import re
import sys

if (not __debug__) or (os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0")):
    sys.stderr.write("ERROR: Optimized Python mode (-O / PYTHONOPTIMIZE) is refused.\n")
    raise SystemExit(2)

ROOT = pathlib.Path(__file__).resolve().parent.parent
FORBIDDEN_EXTS = {".pdf", ".tex", ".aux", ".bbl", ".dvi"}
LEAK_PATTERNS = [
    re.compile(r"/pscratch/sd/"),
    re.compile(r"/global/homes/"),
    re.compile(r"ghp_[A-Za-z0-9]{20,}"),
    re.compile(r"github_pat_[A-Za-z0-9_]{20,}"),
    re.compile(r"sk-[A-Za-z0-9]{20,}"),
    re.compile(r"answer_keys/"),
    re.compile(r"OPENPHYSICS-BENCH CANARY"),
]


def check_balanced_math(text: str, fname: str) -> None:
    lines = text.splitlines()
    in_code = False
    stripped_lines = []
    for ln in lines:
        if ln.strip().startswith("```"):
            assert not ln.strip().startswith("> ```math"), f"{fname}: forbidden > ```math"
            in_code = not in_code
            continue
        if in_code:
            continue
        # remove inline backtick code spans
        s = re.sub(r"`[^`]*`", "", ln)
        stripped_lines.append(s)
    joined = "\n".join(stripped_lines)
    # Count $$ first
    n_dd = joined.count("$$")
    assert n_dd % 2 == 0, f"{fname}: unbalanced $$ ({n_dd})"
    rem = joined.replace("$$", "")
    # Ignore escaped \$
    rem = rem.replace("\\$", "")
    n_d = rem.count("$")
    assert n_d % 2 == 0, f"{fname}: unbalanced $ ({n_d})"


def main() -> None:
    pyc_count = 0
    bad_ext = []
    leak_hits = []
    for p in sorted(ROOT.rglob("*")):
        if ".git" in p.relative_to(ROOT).parts:
            continue
        if p.is_file():
            if p.suffix == ".pyc" or "__pycache__" in p.parts:
                pyc_count += 1
            if p.suffix.lower() in FORBIDDEN_EXTS:
                bad_ext.append(p.relative_to(ROOT).as_posix())
            if p.name == "check_hygiene.py":
                continue
            if p.suffix in {".md", ".py", ".cpp", ".sh", ".json", ".jsonl", ".txt", ".yml", ".yaml"}:
                txt = p.read_text(errors="replace")
                for pat in LEAK_PATTERNS:
                    if pat.search(txt):
                        leak_hits.append((p.relative_to(ROOT).as_posix(), pat.pattern))
                if p.suffix == ".md":
                    check_balanced_math(txt, p.relative_to(ROOT).as_posix())
        elif p.is_dir() and p.name == "__pycache__":
            pyc_count += 1

    assert pyc_count == 0, f"PYC_COUNT={pyc_count}"
    assert not bad_ext, f"Forbidden redistributed files: {bad_ext}"
    assert not leak_hits, f"LEAK_HITS={leak_hits}"
    print(f"HYGIENE OK: PYC_COUNT=0 LEAK_HITS=0 FORBIDDEN_EXT=0")


if __name__ == "__main__":
    main()
