#!/usr/bin/env python3
"""Where every measurement behind this project comes from, and what kind of
experiment produced it.

Writes one row per reporting source: who filed it, when, how many measurements
and distinct oligomers it contributes, which exons it covers, and the assay
conditions it used. Also prints the filtering chain from the raw export down to
the rows the calibration actually uses, with a reason for every row dropped.

Only aggregate counts are written, never the measurements themselves: the
export is not redistributable until its authors reply, while statistics derived
from it are.

Usage:
    python scripts/describe_measurement_provenance.py --measurements DIR \
        [--out data/predictions/measurement_provenance.tsv]
"""

from __future__ import annotations

import argparse
import csv
from collections import Counter, defaultdict
from statistics import median
from pathlib import Path

MIN_BLOCK = 4
BLOCK_KEYS = (
    "source",
    "target_exon",
    "chemistry",
    "length",
    "concentration_uM",
    "delivery",
    "cell_type",
)


def classify(source: str, assignee: str = "") -> str:
    """Whether a source string names a patent document or a journal article.

    Patent numbers here look like 'US/2012/270925', 'WO/2006/000057',
    'US9078911B2', 'P2022-058379A'. Journal rows carry a bare PubMed ID, a
    volume citation or an author-year string, and often put the journal name in
    the assignee column.
    """
    head = source.strip()
    low = head.lower()
    if not head:
        return "unknown"
    if head.isdigit():
        return "journal_pmid"
    if any(marker in low for marker in ("vol.", "et al", "molecular therapy", "hum.")):
        return "journal"
    first = head.split(",")[0].strip().replace(" ", "")
    if (
        len(first) >= 4
        and first[:2].isalpha()
        and first[:2].isupper()
        and any(c.isdigit() for c in first)
    ):
        return "patent"
    if first[:1] == "P" and "-" in first:
        return "patent"
    if assignee and "patent" not in assignee.lower():
        return "journal"
    return "unparsed"


def floats(values) -> list[float]:
    out = []
    for value in values:
        try:
            out.append(float(value))
        except (TypeError, ValueError):
            continue
    return out


def summarise(values, limit=3) -> str:
    counts = Counter(v if v else "unspecified" for v in values)
    return "; ".join(f"{name} ({count})" for name, count in counts.most_common(limit))


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--measurements", type=Path, required=True)
    parser.add_argument(
        "--out", type=Path, default=Path("data/predictions/measurement_provenance.tsv")
    )
    args = parser.parse_args()

    rows = list(
        csv.DictReader(
            (args.measurements / "eskip_measurements.tsv").open(), delimiter="\t"
        )
    )
    located = {
        row["aso_id"]
        for row in csv.DictReader(
            (args.measurements / "eskip_sequence_features.tsv").open(), delimiter="\t"
        )
    }

    print("THE FILTERING CHAIN")
    print(f"  rows in the cleaned export:                      {len(rows):>6}")
    usable = [row for row in rows if row["usable"].lower() in {"true", "1", "yes"}]
    print(f"  usable as a numeric percent-skipping measurement:{len(usable):>6}")
    dropped = Counter(
        row["exclusion_reason"] or "unspecified"
        for row in rows
        if row not in usable and row["exclusion_reason"]
    )
    for reason, count in dropped.most_common():
        print(f"      dropped, {reason}: {count}")
    with_features = [row for row in usable if row["aso_id"] in located]
    print(
        f"  of those, oligomer located in our own DMD reference:"
        f"{len(with_features):>6}"
    )
    print(
        f"      dropped, oligomer not found within 200 nt of its stated exon: "
        f"{len(usable) - len(with_features)}"
    )

    blocks = defaultdict(int)
    for row in with_features:
        blocks[tuple(row[key] for key in BLOCK_KEYS)] += 1
    in_blocks = sum(size for size in blocks.values() if size >= MIN_BLOCK)
    print(
        f"  inside a matched block of >= {MIN_BLOCK} comparable measurements:"
        f"{in_blocks:>6}"
    )
    print(
        f"      {len(blocks)} blocks in all; "
        f"{sum(1 for v in blocks.values() if v == 1)} contain a single measurement, "
        f"{sum(1 for v in blocks.values() if v >= MIN_BLOCK)} contain {MIN_BLOCK} or more"
    )
    print(
        "  A block is one experiment: the same filing, exon, chemistry, oligo\n"
        "  length, concentration, delivery method and cell type. Inside a block the\n"
        "  only thing that differs between rows is which oligomer was used, so the\n"
        "  comparison is fair. Blocks of one or two carry no comparison, which is\n"
        "  why the calibration uses the 220 blocks of four or more."
    )

    print("\nWHAT KIND OF EXPERIMENT")
    for field in ("chemistry", "delivery", "in_vivo", "standard_type_raw"):
        print(f"  {field:18s} {summarise([row[field] for row in usable], 5)}")
    print(f"  {'cell_type':18s} {summarise([row['cell_type'] for row in usable], 5)}")

    by_source = defaultdict(list)
    for row in rows:
        by_source[row["source"]].append(row)
    out_rows = []
    for source, group in by_source.items():
        usable_group = [
            row for row in group if row["usable"].lower() in {"true", "1", "yes"}
        ]
        skips = floats(row["pct_skipping"] for row in usable_group)
        concs = floats(row["concentration_uM"] for row in usable_group)
        whole = [value for value in skips if value == round(value)]
        confident = [row for row in usable_group if row["confidence"] == "1"]
        out_rows.append(
            {
                "source": source,
                "record_type": classify(source, group[0]["assignee"]),
                "title": group[0]["title"][:80],
                "assignee": group[0]["assignee"][:60],
                "date": group[0]["date"][:10],
                "rows": len(group),
                "usable_rows": len(usable_group),
                "oligomers": len({row["aso_id"] for row in group}),
                "exons": len({row["target_exon"] for row in group}),
                "exon_list": ",".join(
                    sorted(
                        {row["target_exon"] for row in group if row["target_exon"]},
                        key=lambda value: int(value) if value.isdigit() else 0,
                    )
                )[:120],
                "chemistry": summarise([row["chemistry"] for row in group], 2),
                "delivery": summarise([row["delivery"] for row in group], 2),
                "cell_type": summarise([row["cell_type"] for row in group], 2)[:80],
                # The columns below describe the USABLE rows only, because an
                # unusable row has no number to summarise.
                "conc_uM_min": f"{min(concs):g}" if concs else "",
                "conc_uM_max": f"{max(concs):g}" if concs else "",
                "median_skip_pct": f"{median(skips):.2f}" if skips else "",
                "max_skip_pct": f"{max(skips):.2f}" if skips else "",
                "pct_whole_number_values": (
                    f"{100 * len(whole) / len(skips):.1f}" if skips else ""
                ),
                "pct_curator_confident": (
                    f"{100 * len(confident) / len(usable_group):.1f}"
                    if usable_group
                    else ""
                ),
            }
        )
    out_rows.sort(key=lambda row: -row["rows"])
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="") as handle:
        handle.write(
            "# Provenance of every measurement behind this project. Generated by\n"
            "# scripts/describe_measurement_provenance.py -- do not hand-edit.\n"
            "# One row per reporting source. Aggregate counts only; the measurements\n"
            "# themselves are not redistributable until the export's authors reply.\n"
            "# Nearly every source is a patent filing, not a peer-reviewed assay run\n"
            "# to a common protocol. That is the central limitation of this project.\n"
            "# Row, oligomer and exon counts cover every exported row; the condition\n"
            "# and skipping columns cover the usable rows alone. The report over this\n"
            "# table is docs/data-provenance.md.\n"
        )
        writer = csv.DictWriter(
            handle, fieldnames=list(out_rows[0].keys()), delimiter="\t"
        )
        writer.writeheader()
        writer.writerows(out_rows)
    print(f"\nwrote {args.out} ({len(out_rows)} sources)")

    top = out_rows[:10]
    print("\nTHE TEN LARGEST SOURCES")
    for row in top:
        print(
            f"  {row['rows']:>5} rows  {row['oligomers']:>4} oligomers  "
            f"{row['exons']:>2} exons  {row['date']}  {row['assignee'][:38]}"
        )
    share = sum(row["rows"] for row in top) / len(rows)
    print(f"  these ten account for {share:.0%} of all rows")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
