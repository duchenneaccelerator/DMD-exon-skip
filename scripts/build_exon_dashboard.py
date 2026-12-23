#!/usr/bin/env python3
"""Render the per-exon dashboard: one page, all 79 exons, one at a time.

The priority page (scripts/build_exon_priority_page.py) answers "which exon
should we go after?". This answers the next question: "given that exon, which
twenty bases, and what does anyone actually know about it?". Its centrepiece
is the site map -- every ranked candidate window and every published
measurement we could locate, drawn against the same axis, with the acceptor
at zero.

Reads only committed data:

    data/predictions/exon_priority.tsv        prevalence, frame, tier, support
    data/predictions/exon_skippability.tsv    the absolute design rules
    data/predictions/ranked_candidates.tsv    top 25 windows per exon
    data/predictions/documented_lead_ranks.tsv
    data/predictions/approved_drug_ranks.tsv
    data/eskip/measured_sites.tsv             located measurements, aggregates
    data/reference/dmd_exons.tsv              exon lengths

and writes one self-contained HTML file. The rendered page is NOT committed,
on the same reasoning as the priority page: it would be a second copy of the
data in git, free to drift. The template and this script are committed, the
page is rebuilt and republished whenever the tables change, and the commit it
was built from is printed on the page.

What the page may not say, and is written not to:
  * no number on it is a predicted skipping percentage. Candidate ordering is
    an ordinal rank computed inside one exon and is not comparable between
    exons;
  * reported skipping is drawn with its across-filing range, never as a single
    value, because the same oligomer reads 0.06% to 90.50% depending on who
    filed;
  * every exon shows its own measurement count, so an exon ranked off three
    measurements cannot be mistaken for exon 45.

Usage:
    python scripts/build_exon_dashboard.py [--out /tmp/exon_dashboard.html]
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
TEMPLATE = ROOT / "web" / "exon_dashboard.template.html"
DATA = ROOT / "data"
DEFAULT_OUT = Path("/tmp/exon_dashboard.html")

NAME = re.compile(r"^H(\d+)A\(([+-]\d+)([+-]\d+)\)$")

APPROVED = {
    "H45A(-3+19)": "casimersen",
    "H51A(+66+95)": "eteplirsen",
    "H53A(+36+56)": "viltolarsen",
    "H53A(+36+60)": "golodirsen",
}


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as fh:
        lines = [line for line in fh if not line.startswith("#")]
    return list(csv.DictReader(lines, delimiter="\t"))


def number(value: str) -> float | None:
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def span(site_name: str) -> list[int] | None:
    """Exon-relative (start, end), drawn on an axis with the acceptor at 0.

    Exon-relative numbering has no position 0: +1 is the first exonic base and
    -1 the last intronic base before it. Mapping +n to n-1 and -n to -n puts
    both halves on one continuous axis without moving any base relative to its
    neighbour, which is what the page draws against.
    """
    match = NAME.match(site_name)
    if not match:
        return None
    start, end = int(match.group(2)), int(match.group(3))
    return [start - 1 if start > 0 else start, end if end > 0 else end + 1]


def head_sha() -> str:
    try:
        sha = subprocess.run(
            ["git", "rev-parse", "--short", "HEAD"],
            cwd=ROOT,
            capture_output=True,
            text=True,
            check=True,
        ).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown"
    dirty = subprocess.run(
        ["git", "status", "--porcelain"], cwd=ROOT, capture_output=True, text=True
    ).stdout.strip()
    return sha + (" (working tree modified)" if dirty else "")


def build_payload() -> dict:
    lengths = {
        int(row["number"]): int(row["length"])
        for row in read_tsv(DATA / "reference" / "dmd_exons.tsv")
    }
    priority = {int(row["exon"]): row for row in read_tsv(DATA / "predictions" / "exon_priority.tsv")}
    design = {
        int(row["exon"]): row
        for row in read_tsv(DATA / "predictions" / "exon_skippability.tsv")
    }
    leads = {
        int(row["exon"]): row["documented_lead"]
        for row in read_tsv(DATA / "predictions" / "documented_lead_ranks.tsv")
    }
    lead_rank = {
        int(row["exon"]): (row["heuristic_rank"], row["of_passing_candidates"])
        for row in read_tsv(DATA / "predictions" / "documented_lead_ranks.tsv")
    }

    candidates: dict[int, list] = {}
    for row in read_tsv(DATA / "predictions" / "ranked_candidates.tsv"):
        exon = int(row["exon"])
        coords = span(row["name"])
        if coords is None:
            continue
        candidates.setdefault(exon, []).append(
            [
                int(row["within_exon_rank"]),
                row["name"],
                row["aso"],
                int(row["length"]),
                coords[0],
                coords[1],
                number(row["gc"]),
                number(row["ese_density"]),
                number(row["binding_energy"]),
                number(row["score"]),
                row["passes"] == "True",
                row["flags"],
            ]
        )

    measured: dict[int, list] = {}
    for row in read_tsv(DATA / "eskip" / "measured_sites.tsv"):
        exon = int(row["exon"])
        coords = span(row["site_name"])
        if coords is None:
            continue
        measured.setdefault(exon, []).append(
            [
                row["site_name"],
                coords[0],
                coords[1],
                int(row["length"]),
                number(row["median_skip_pct"]),
                number(row["min_skip_pct"]),
                number(row["max_skip_pct"]),
                int(row["n_measurements"]),
                int(row["n_sources"]),
                row["chemistry"],
                APPROVED.get(row["site_name"], ""),
            ]
        )

    exons = []
    for exon in sorted(lengths):
        priority_row = priority.get(exon, {})
        design_row = design.get(exon, {})
        exons.append(
            {
                "exon": exon,
                "length": lengths[exon],
                "frame": priority_row.get("frame", ""),
                "region": priority_row.get("region", ""),
                "route": priority_row.get("route", ""),
                "tier": priority_row.get("tier", ""),
                "priority_rank": number(priority_row.get("priority_rank", "")),
                "pct_all_dmd": number(priority_row.get("pct_all_dmd", "")),
                "single_skip_pct": number(
                    priority_row.get("single_skip_pct_all_dmd", "")
                ),
                "candidates": number(priority_row.get("candidates", "")),
                "passing": number(priority_row.get("passing", "")),
                "pass_rate": number(priority_row.get("pass_rate", "")),
                "measurements": number(priority_row.get("eskip_measurements", "")) or 0,
                "oligomers": number(priority_row.get("eskip_oligomers", "")) or 0,
                "support": priority_row.get("support", ""),
                "notes": priority_row.get("notes", ""),
                "designability": design_row.get("designability", ""),
                "designability_rank": number(design_row.get("skippability_rank", "")),
                "hq_zone_sites": number(design_row.get("hq_zone_sites", "")),
                "hq_zone_rate": number(design_row.get("hq_zone_rate", "")),
                "best_hq_name": design_row.get("best_hq_name", ""),
                "lead": leads.get(exon, ""),
                "lead_rank": list(lead_rank.get(exon, ("", ""))),
                "candidates_top": candidates.get(exon, []),
                "measured": measured.get(exon, []),
            }
        )

    return {
        "built_at_commit": head_sha(),
        "candidate_fields": [
            "rank",
            "name",
            "aso",
            "length",
            "start",
            "end",
            "gc",
            "ese_density",
            "binding_energy",
            "score",
            "passes",
            "flags",
        ],
        "measured_fields": [
            "site_name",
            "start",
            "end",
            "length",
            "median_skip_pct",
            "min_skip_pct",
            "max_skip_pct",
            "n_measurements",
            "n_sources",
            "chemistry",
            "approved_drug",
        ],
        "exons": exons,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()

    payload = build_payload()
    # </script> inside embedded JSON would end the block early.
    blob = json.dumps(payload, separators=(",", ":")).replace("</", "<\\/")

    html = TEMPLATE.read_text()
    for marker in ("/*__DATA__*/", "__SHA__"):
        if marker not in html:
            raise SystemExit(f"template is missing its {marker} placeholder")
    html = html.replace("/*__DATA__*/", blob).replace("__SHA__", payload["built_at_commit"])

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(html)
    sites = sum(len(exon["measured"]) for exon in payload["exons"])
    windows = sum(len(exon["candidates_top"]) for exon in payload["exons"])
    print(
        f"wrote {args.out} ({len(html) / 1024:.0f} KB, {len(payload['exons'])} exons, "
        f"{windows} candidate windows, {sites} measured sites)"
    )


if __name__ == "__main__":
    main()
