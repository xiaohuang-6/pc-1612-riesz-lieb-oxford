#!/usr/bin/env python3
"""Generate or verify deterministic SHA-256 manifest.json."""
from __future__ import annotations

import hashlib
import json
import os
import pathlib
import sys

if (not __debug__) or (os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0")):
    sys.stderr.write("ERROR: Optimized Python mode (-O / PYTHONOPTIMIZE) is refused.\n")
    raise SystemExit(2)

ROOT = pathlib.Path(__file__).resolve().parent.parent
MANIFEST_PATH = ROOT / "manifest.json"
EXCLUDE_DIRS = {".git", "__pycache__"}
EXCLUDE_FILES = {"manifest.json", "cpp/crosscheck", "data/tamper_report.json"}


def collect_files() -> dict[str, str]:
    files: dict[str, str] = {}
    for p in sorted(ROOT.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(ROOT).as_posix()
        parts = set(p.relative_to(ROOT).parts)
        if parts & EXCLUDE_DIRS:
            continue
        if rel in EXCLUDE_FILES or rel.endswith(".pyc"):
            continue
        files[rel] = hashlib.sha256(p.read_bytes()).hexdigest()
    return files


def main() -> None:
    mode = sys.argv[1] if len(sys.argv) > 1 else "verify"
    files = collect_files()
    if mode == "write":
        doc = {"schema": "pc-manifest/1", "file_count": len(files), "files": files}
        MANIFEST_PATH.write_text(json.dumps(doc, indent=2, sort_keys=True) + "\n")
        print(f"MANIFEST WRITTEN: {len(files)} files")
    elif mode == "verify":
        doc = json.loads(MANIFEST_PATH.read_text())
        expected = doc["files"]
        missing = sorted(set(expected) - set(files))
        extra = sorted(set(files) - set(expected))
        mismatch = sorted(k for k in set(expected) & set(files) if expected[k] != files[k])
        assert not missing and not extra and not mismatch, (
            f"Manifest mismatch: missing={missing}, extra={extra}, mismatch={mismatch}"
        )
        print(f"MANIFEST VERIFIED: {len(files)} files")
    else:
        raise SystemExit(f"Unknown mode: {mode}")


if __name__ == "__main__":
    main()
