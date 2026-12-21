#!/usr/bin/env python3
"""Check that a PHASE checkout has the public runtime layout.

Run from anywhere: python3 .github/scripts/check_layout.py
Checks that every file the installers and the updater require exists, that
every Python file compiles, and that no development material (tests, private
documents, examples) is part of the public repository.
"""

from __future__ import annotations

import importlib.util
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[2]
# Entries allowed at the top of the public repository.
PUBLIC_ROOT = {
    ".git", ".github", ".gitignore", ".gitattributes", "README.md", "LICENSE", "CHANGELOG.md",
    "RELEASE_NOTES.md", "CITATION.cff", "THIRD_PARTY.md", "PHASE_Manual.pdf", "PHASE_Hub.m",
    "phase_update.py", "matlab", "ui", "python", "bin", "data", "installer", "paper",
    "tools",  # developer tools (interface preview), removed by the installers
}
# Local, untracked folders that may exist in a working installation.
LOCAL_ROOT = {"StaMPS", "TRAIN", "PHASE_Preprocessing", "__pycache__", ".pytest_cache"}


def load(name: str, path: Path):
    """Import a Python file that is not on sys.path."""
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def windows_required() -> list[str]:
    """Files listed by Assert-PhaseStandaloneRuntime in install-phase.ps1."""
    text = (ROOT / "installer" / "install-phase.ps1").read_text(encoding="utf-8-sig")
    start = text.index("function Assert-PhaseStandaloneRuntime")
    block = text[text.index("$required = @(", start):]
    block = block[:block.index(")")]
    return [item.replace("\\", "/") for item in re.findall(r"'([^']+)'", block)]


def main() -> int:
    problems = []
    unix = load("phase_installer", ROOT / "installer" / "install-phase-unix.py")
    updater = load("phase_updater", ROOT / "phase_update.py")
    required = set(unix.REQUIRED_FILES) | set(updater.CORE_FILES) | set(windows_required())
    problems += [f"missing required file: {name}" for name in sorted(required)
                 if not (ROOT / name).is_file()]
    for entry in sorted(ROOT.iterdir()):
        if entry.name not in PUBLIC_ROOT | LOCAL_ROOT:
            problems.append(f"unexpected top-level entry: {entry.name}")
    for source in sorted(ROOT.rglob("*.py")):
        if ".git" in source.parts or "StaMPS" in source.parts or "TRAIN" in source.parts:
            continue
        try:
            compile(source.read_bytes(), str(source), "exec")
        except SyntaxError as error:
            problems.append(f"does not compile: {source.relative_to(ROOT)}: {error}")
    for problem in problems:
        print(problem)
    print(f"{len(required)} required files checked, {len(problems)} problem(s).")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
