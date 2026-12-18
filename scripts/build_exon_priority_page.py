#!/usr/bin/env python3
"""Render the browsable version of the exon priority table.

Reads web/exon_priority.template.html and data/predictions/exon_priority.json
and writes a single self-contained HTML file with the rows embedded, so the
page is a snapshot of one commit rather than something that can drift away from
the data silently. The commit it was built from is printed on the page.

The page is not committed -- only the template and this script are, because the
rendered file would be a second copy of the data in git. Rebuild it whenever
the table changes, then republish it.

Usage:
    python scripts/build_exon_priority_page.py [--out /tmp/exon_priority.html]
"""

from __future__ import annotations

import argparse
import json
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
TEMPLATE = ROOT / "web" / "exon_priority.template.html"
DATA = ROOT / "data" / "predictions" / "exon_priority.json"
DEFAULT_OUT = Path("/tmp/exon_priority.html")


def head_sha() -> str:
    try:
        sha = subprocess.run(
            ["git", "rev-parse", "--short", "HEAD"],
            cwd=ROOT, capture_output=True, text=True, check=True,
        ).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown"
    dirty = subprocess.run(
        ["git", "status", "--porcelain"], cwd=ROOT, capture_output=True, text=True
    ).stdout.strip()
    return sha + (" (working tree modified)" if dirty else "")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()

    payload = json.loads(DATA.read_text())
    # </script> inside embedded JSON would end the block early.
    blob = json.dumps(payload, separators=(",", ":")).replace("</", "<\\/")

    html = TEMPLATE.read_text()
    if "/*__DATA__*/" not in html or "__SHA__" not in html:
        raise SystemExit("template is missing its /*__DATA__*/ or __SHA__ placeholder")
    html = html.replace("/*__DATA__*/", blob).replace("__SHA__", head_sha())

    args.out.write_text(html)
    print(f"wrote {args.out} ({len(html) / 1024:.0f} KB, {len(payload['rows'])} exons)")


if __name__ == "__main__":
    main()
