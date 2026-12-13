#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Write the single repository manifest SHA256SUMS.txt (stdlib only).

Covers every file that is meant to be shipped with the repository:
src/, verify/, tools/, docs/, runs/02..06, top-level documents, the
machine-readable registers and requirements.txt.

Excluded on purpose:
  * SHA256SUMS.txt itself (a file cannot contain its own hash)
  * .gitignore
  * local-only trees: .git/, .workbuddy/, data/, runs/06_a_s5_repro/,
    runs_repro/, __pycache__/, *.pyc, .pytest_cache/

Output is always LF: CRLF makes `sha256sum -c` report every line as FAILED
(the filename picks up a trailing \\r).
"""
from __future__ import annotations

import hashlib
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "SHA256SUMS.txt"

EXCLUDE_FILES = {"SHA256SUMS.txt", ".gitignore"}
EXCLUDE_DIRS = {".git", ".workbuddy", "data", "runs_repro", "__pycache__", ".pytest_cache"}
EXCLUDE_REL_DIRS = {"runs/06_a_s5_repro"}
EXCLUDE_SUFFIXES = {".pyc", ".pyo"}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def walk() -> list[str]:
    out: list[str] = []
    for dirpath, dirnames, filenames in os.walk(ROOT):
        rel_dir = Path(dirpath).relative_to(ROOT).as_posix()
        rel_dir = "" if rel_dir == "." else rel_dir
        # prune
        kept = []
        for d in sorted(dirnames):
            rel = d if not rel_dir else f"{rel_dir}/{d}"
            if d in EXCLUDE_DIRS or rel in EXCLUDE_REL_DIRS:
                continue
            kept.append(d)
        dirnames[:] = kept
        for fn in sorted(filenames):
            rel = fn if not rel_dir else f"{rel_dir}/{fn}"
            if rel in EXCLUDE_FILES or fn in EXCLUDE_FILES:
                continue
            if Path(fn).suffix in EXCLUDE_SUFFIXES:
                continue
            p = ROOT / rel
            if p.is_file():
                out.append(rel)
    return sorted(out)


def main() -> int:
    rels = walk()
    lines = [f"{sha256(ROOT / rel)}  {rel}" for rel in rels]
    with OUT.open("w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(lines) + "\n")
    print(f"{len(lines)} files -> {OUT}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
