"""Print the CHANGELOG.md section for a version, e.g. ``python scripts/changelog_section.py 0.3.0``.

Used by the release workflow to fill the GitHub Release notes (#101).
"""

from __future__ import annotations

import re
import sys
from pathlib import Path


def section(text: str, version: str) -> str:
    pattern = rf"^## {re.escape(version)}\b.*?$(.*?)(?=^## |\Z)"
    match = re.search(pattern, text, flags=re.MULTILINE | re.DOTALL)
    if not match:
        raise SystemExit(f"No section for version {version} in CHANGELOG.md")
    return match.group(1).strip() + "\n"


if __name__ == "__main__":
    changelog = Path(__file__).resolve().parents[1] / "CHANGELOG.md"
    sys.stdout.write(section(changelog.read_text(), sys.argv[1]))
