#!/usr/bin/env python3
"""Render the browsable version of the exon priority table.

Writes two files: the page, and candidates.json beside it, holding the top
candidates for every exon so that an exon row can be opened to show them. The
candidates are a separate file because embedding ~2,000 rows would double the
size of a page whose HTML somebody has to read next.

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
import csv
import json
import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
TEMPLATE = ROOT / "web" / "exon_priority.template.html"
DATA = ROOT / "data" / "predictions" / "exon_priority.json"
CANDIDATES = ROOT / "data" / "predictions" / "ranked_candidates.tsv"
EXONS = ROOT / "data" / "reference" / "dmd_exons.tsv"
DEFAULT_OUT = Path("/tmp/exon_priority.html")

NAME = re.compile(r"^H(\d+)A\(([+-]\d+)([+-]\d+)\)$")


def candidate_rows() -> dict[str, list]:
    """Top candidates per exon, as compact arrays, keyed by exon number.

    Junction span is derived from the oligo's own coordinate name rather than
    from the splice-site columns, which are blank: the Pangolin splice-site
    feature measured rho -0.005 against real skipping and is off by default,
    so those columns carry nothing. Exon-relative numbering has no position 0,
    so a negative start is intronic upstream of the acceptor, and an end past
    the exon's length is intronic downstream of the donor.
    """
    with EXONS.open(newline="") as fh:
        lengths = {r["number"]: int(r["length"]) for r in csv.DictReader(fh, delimiter="\t")}

    out: dict[str, list] = {}
    with CANDIDATES.open(newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            exon = row["exon"]
            spans = ""
            match = NAME.match(row["name"])
            if match:
                start, end = int(match.group(2)), int(match.group(3))
                if start < 0:
                    spans = "acceptor"
                elif end > lengths.get(exon, 10 ** 9):
                    spans = "donor"
            out.setdefault(exon, []).append([
                int(row["within_exon_rank"]),
                row["name"],
                row["aso"],
                int(row["length"]),
                round(float(row["gc"]), 3),
                round(float(row["score"]), 4),
                row["passes"] == "True",
                row["flags"],
                int(row["acceptor_distance"]) if row["acceptor_distance"] else None,
                spans,
            ])
    return out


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

    cands = candidate_rows()
    side = args.out.parent / "candidates.json"
    side.write_text(json.dumps({
        "fields": ["rank", "name", "aso", "length", "gc", "score",
                   "passes", "flags", "acceptor_distance", "spans"],
        "note": "score is a rank sum computed WITHIN one exon; it is not comparable between exons",
        "by_exon": cands,
    }, separators=(",", ":")) + "\n")

    per_exon = sorted({len(v) for v in cands.values()})
    print(f"wrote {args.out} ({len(html) / 1024:.0f} KB, {len(payload['rows'])} exons)")
    print(f"wrote {side} ({side.stat().st_size / 1024:.0f} KB, "
          f"{len(cands)} exons, {per_exon} candidates each)")


if __name__ == "__main__":
    main()
