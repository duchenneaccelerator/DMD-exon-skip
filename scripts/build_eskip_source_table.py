#!/usr/bin/env python3
"""Build data/provenance/eskip_sources.tsv: one row per underlying source document
inside the eSkip-Finder export.

The eSkip-Finder database is a curation of skipping percentages read out of patent
filings and papers. Each row of the export carries the document it came from, so the
export can be collapsed to a bibliography with per-document counts and conditions.

What is written here is AGGREGATE STATISTICS plus bibliographic metadata (patent
numbers, titles, assignees, filing dates -- all public record). No oligo sequence and
no individual measurement is written, which keeps the standing rule that raw
eSkip-Finder data stays in project files and out of the public repository.

Usage:
    python scripts/build_eskip_source_table.py [--eskip-dir DIR] [--out PATH] [--check]

The export is not in git. Without it the script exits 2 and changes nothing.
"""

from __future__ import annotations

import argparse
import csv
import statistics
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DEFAULT_EXPORT = Path("/mnt/project-files/sequences/eskip/eskip_measurements.tsv")
DEFAULT_OUT = ROOT / "data" / "provenance" / "eskip_sources.tsv"

COLUMNS = [
    "source_id",
    "record_type",
    "source",
    "source_alt",
    "title",
    "assignee",
    "date",
    "rows_total",
    "rows_usable",
    "unique_oligos",
    "n_exons",
    "exons",
    "chemistries",
    "delivery",
    "cell_types",
    "conc_uM_min",
    "conc_uM_max",
    "median_skip_pct",
    "max_skip_pct",
    "pct_whole_number_values",
    "pct_curator_confident",
]


JOURNAL_MARKERS = ("vol.", "et al", "molecular therapy", "hum.")


def classify(source: str, assignee: str = "") -> str:
    """Guess whether a source string names a patent document or a journal article.

    Patent numbers in this export look like 'US/2012/270925', 'WO/2006/000057',
    'US9078911B2', 'P2022-058379A', 'EP/3806868'. Journal rows instead carry a bare
    PubMed ID, a volume citation, or an author-year string, and often put the journal
    name in the assignee column.
    """
    head = source.strip()
    low = head.lower()
    if not head:
        return "unknown"
    if head.isdigit():
        return "journal_pmid"
    if any(marker in low for marker in JOURNAL_MARKERS):
        return "journal"
    first = head.split(",")[0].strip().replace(" ", "")
    if len(first) >= 4 and first[:2].isalpha() and first[:2].isupper() and any(c.isdigit() for c in first):
        return "patent"
    if first[:1] == "P" and "-" in first:
        return "patent"
    if assignee and "patent" not in assignee.lower():
        return "journal"
    return "unparsed"


def _floats(values):
    out = []
    for v in values:
        try:
            out.append(float(v))
        except (TypeError, ValueError):
            continue
    return out


def _mix(counter: dict[str, int], limit: int = 6) -> str:
    """Render a value->count mapping as 'PMO:120; 2OMe:30', commonest first."""
    items = sorted(counter.items(), key=lambda kv: (-kv[1], kv[0]))
    rendered = "; ".join(f"{k or 'unspecified'}:{n}" for k, n in items[:limit])
    if len(items) > limit:
        rendered += f"; (+{len(items) - limit} more)"
    return rendered


def build(export: Path) -> list[dict[str, str]]:
    with export.open(newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if not rows:
        raise SystemExit(f"{export} has no rows")

    by_source: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        by_source[row["source"].strip()].append(row)

    out: list[dict[str, str]] = []
    for source in sorted(by_source, key=lambda s: (-len(by_source[s]), s)):
        group = by_source[source]
        usable = [r for r in group if r["usable"] == "yes"]
        skips = _floats(r["pct_skipping"] for r in usable)
        concs = _floats(r["concentration_uM"] for r in usable)
        exons = sorted(
            {r["target_exon"] for r in usable if r["target_exon"].isdigit()},
            key=int,
        )
        confident = [r for r in usable if r["confidence"] == "1"]
        whole = [s for s in skips if s == round(s)]

        chem: dict[str, int] = defaultdict(int)
        deliv: dict[str, int] = defaultdict(int)
        cells: dict[str, int] = defaultdict(int)
        for r in usable:
            chem[r["chemistry"]] += 1
            deliv[r["delivery"]] += 1
            cells[r["cell_type"].strip()] += 1

        # Several export rows name a whole patent family; keep the first member as the id.
        first = source.split(",")[0].strip() if source else "UNKNOWN"
        out.append(
            {
                "source_id": first or "UNKNOWN",
                "record_type": classify(source, group[0]["assignee"]),
                "source": source,
                "source_alt": group[0]["source_alt"],
                "title": group[0]["title"],
                "assignee": group[0]["assignee"],
                "date": group[0]["date"],
                "rows_total": str(len(group)),
                "rows_usable": str(len(usable)),
                "unique_oligos": str(len({r["aso_id"] for r in usable})),
                "n_exons": str(len(exons)),
                "exons": ",".join(exons),
                "chemistries": _mix(chem),
                "delivery": _mix(deliv),
                "cell_types": _mix(cells, limit=4),
                "conc_uM_min": f"{min(concs):g}" if concs else "",
                "conc_uM_max": f"{max(concs):g}" if concs else "",
                "median_skip_pct": f"{statistics.median(skips):.2f}" if skips else "",
                "max_skip_pct": f"{max(skips):.2f}" if skips else "",
                "pct_whole_number_values": f"{100 * len(whole) / len(skips):.1f}" if skips else "",
                "pct_curator_confident": f"{100 * len(confident) / len(usable):.1f}" if usable else "",
            }
        )
    return out


def write(rows: list[dict[str, str]], out: Path) -> None:
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--eskip-dir", type=Path, default=None)
    parser.add_argument("--export", type=Path, default=None)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--check", action="store_true", help="compare with the committed file instead of writing")
    args = parser.parse_args(argv)

    export = args.export or (
        args.eskip_dir / "eskip_measurements.tsv" if args.eskip_dir else DEFAULT_EXPORT
    )
    if not export.exists():
        print(f"eSkip-Finder export not found at {export}; nothing to do.", file=sys.stderr)
        return 2

    rows = build(export)
    if args.check:
        if not args.out.exists():
            print(f"{args.out} does not exist", file=sys.stderr)
            return 1
        import io

        buf = io.StringIO()
        writer = csv.DictWriter(buf, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
        if buf.getvalue() != args.out.read_text(encoding="utf-8"):
            print(f"{args.out} is out of date; re-run without --check", file=sys.stderr)
            return 1
        print(f"{args.out} matches the export ({len(rows)} sources)")
        return 0

    write(rows, args.out)
    print(f"wrote {args.out} ({len(rows)} sources)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
