#!/usr/bin/env python3
"""Inventory the assay conditions recorded behind every measurement.

The project's model is fitted on reported skipping percentages whose spread is
dominated by how the experiment was run, not by the oligo. Before those
conditions can be used as model inputs, somebody has to say plainly what is
recorded and what is not. That is this script: for each condition field, how
many usable measurements carry a value, how many distinct values there are,
and how the corpus distributes over them.

Nothing here is imputed. A field the export has no column for is reported at
0% coverage and kept in the table, because its absence is the finding.

Writes two tables:

``data/provenance/assay_conditions.tsv``
    One row per condition field: coverage, distinct values, and whether it has
    enough coverage and spread to be conditioned on.

``data/provenance/assay_condition_levels.tsv``
    One row per (field, level): how many measurements, how many exons and how
    many source documents sit at that level. The exon and source counts are
    what decide whether a level is a condition or a synonym for one filing.

Both are aggregate statistics over the export and carry no sequences, so they
are publishable under the same rule as ``data/provenance/sources.tsv``.

Usage::

    python scripts/inventory_assay_conditions.py [--measurements DIR] [--report PATH]
"""

from __future__ import annotations

import argparse
import csv
import statistics as st
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from dmdskip.conditions import CONDITION_FIELDS, conditions  # noqa: E402

DEFAULT_DIR = Path("/mnt/project-files/sequences/eskip-corrected")
ROOT = Path(__file__).resolve().parents[1]

#: Condition fields the export has no column for, with what we know instead.
#: Written out in the report so that the gap is stated rather than left to be
#: inferred from a zero.
ABSENT_FIELDS = {
    "time_point": (
        "Hours or days between delivery and harvest. Never recorded, in any "
        "row of any source. Skipping rises then falls, and the peak comes at "
        "different times for different chemistries, so two rows at 20% may be "
        "the same experiment read on different days."
    ),
    "assay_readout": (
        "How skipping was measured. No column exists. The document types "
        "imply nested or semi-quantitative RT-PCR read off gels by "
        "densitometry; ddPCR and RNA-seq appear nowhere."
    ),
    "normalisation": (
        "What the percentage is a percentage of -- skipped/(skipped+unskipped), "
        "skipped/total, or normalised to a housekeeping transcript. Never "
        "stated. This alone can move a value by tens of points."
    ),
    "replicates": (
        "Number of biological or technical replicates, and whether the value "
        "is a mean or one well. Never recorded. The same oligo appears twice "
        "in one table at 50% and 5%."
    ),
    "differentiation_protocol": (
        "Days in differentiation medium, serum, confluence. Never recorded, "
        "and myotube maturity changes transfection efficiency."
    ),
}

#: A level has to clear both to be worth conditioning on: enough rows to
#: estimate anything, and enough source documents that it is not a single
#: filing wearing a condition's name.
MIN_ROWS = 100
MIN_SOURCES = 3


def load(directory: Path) -> list[dict[str, str]]:
    path = directory / "eskip_measurements.tsv"
    with open(path, newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    return [r for r in rows if r.get("usable") == "yes" and r.get("pct_skipping")]


def field_values(rows: list[dict[str, str]], name: str) -> list[str]:
    """Raw recorded value of one condition field, '' where absent."""
    column = CONDITION_FIELDS[name]
    if column is None:
        return ["" for _ in rows]
    if name == "concentration":
        out = []
        for row in rows:
            value = row.get(column) or ""
            # A literal zero is a missing concentration written as a number:
            # no ASO experiment is run at 0 uM and reports 27% skipping.
            out.append("" if not value or float(value) == 0 else value)
        return out
    return [(row.get(column) or "").strip() for row in rows]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--measurements", default=str(DEFAULT_DIR))
    parser.add_argument("--report", default=str(ROOT / "docs" / "assay-conditions.md"))
    parser.add_argument("--out", default=str(ROOT / "data" / "provenance"))
    args = parser.parse_args()

    rows = load(Path(args.measurements))
    total = len(rows)
    if not total:
        print("no usable valued rows", file=sys.stderr)
        return 1

    field_rows = []
    for name in CONDITION_FIELDS:
        values = field_values(rows, name)
        present = sum(1 for v in values if v)
        distinct = len({v for v in values if v})
        field_rows.append(
            {
                "field": name,
                "export_column": CONDITION_FIELDS[name] or "(none)",
                "rows_with_value": present,
                "rows_total": total,
                "coverage_pct": f"{100.0 * present / total:.1f}",
                "distinct_values": distinct,
            }
        )

    # Canonical levels, including the three pulled out of the cell_type string.
    canon: dict[str, list[str]] = defaultdict(list)
    for row in rows:
        for key, value in conditions(row).items():
            canon[key].append(value)
    canon["concentration_decade"] = [
        "missing" if not v else f"{float(v):g} uM"
        for v in field_values(rows, "concentration")
    ]

    level_rows = []
    for field, values in canon.items():
        exons: dict[str, set] = defaultdict(set)
        sources: dict[str, set] = defaultdict(set)
        for row, value in zip(rows, values):
            exons[value].add(row.get("target_exon", ""))
            sources[value].add(row.get("source", ""))
        for value, count in Counter(values).most_common():
            level_rows.append(
                {
                    "field": field,
                    "level": value,
                    "rows": count,
                    "pct_of_corpus": f"{100.0 * count / total:.1f}",
                    "exons": len(exons[value]),
                    "sources": len(sources[value]),
                    "conditionable": (
                        "yes"
                        if count >= MIN_ROWS and len(sources[value]) >= MIN_SOURCES
                        else "no"
                    ),
                }
            )

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    _write(out / "assay_conditions.tsv", field_rows)
    _write(out / "assay_condition_levels.tsv", level_rows)

    report = _report(rows, field_rows, level_rows, canon)
    Path(args.report).write_text(report, encoding="utf-8")
    print(f"{total} usable valued measurements; wrote {args.report}", file=sys.stderr)
    return 0


def _write(path: Path, rows: list[dict]) -> None:
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def _report(rows, field_rows, level_rows, canon) -> str:
    total = len(rows)
    concentrations = [
        float(v) for v in field_values(rows, "concentration") if v
    ]
    lines = [
        "# What is actually recorded about how each measurement was made",
        "",
        f"Computed by `scripts/inventory_assay_conditions.py` over **{total}** usable",
        "valued measurements in the corrected corpus (the source audit's exclusions",
        "applied). Tables: `data/provenance/assay_conditions.tsv` and",
        "`data/provenance/assay_condition_levels.tsv`.",
        "",
        "Every number here is computed. Nothing is imputed: a field with no column",
        "in the export is reported at 0% rather than filled in from the document type.",
        "",
        "What happens when the covered fields are used as model inputs is in",
        "`docs/condition-conditioning.md`. The short version is that it does not beat",
        "blocking on the reporting document, and the reason is visible here: the",
        "conditions that are recorded barely vary within a source.",
        "",
        "## Coverage per field",
        "",
        "| field | export column | rows with a value | coverage | distinct values |",
        "| --- | --- | ---: | ---: | ---: |",
    ]
    for row in field_rows:
        lines.append(
            f"| {row['field']} | `{row['export_column']}` | {row['rows_with_value']} "
            f"| {row['coverage_pct']}% | {row['distinct_values']} |"
        )
    lines += [
        "",
        "## The five fields that do not exist",
        "",
        "These are not thinly covered. There is no column for them anywhere in the",
        "export, so no amount of care with the data we hold recovers them.",
        "",
    ]
    for name, text in ABSENT_FIELDS.items():
        lines.append(f"- **{name}** — {text}")
    lines += [
        "",
        "## Concentration, the one continuous condition",
        "",
        f"- {len(concentrations)} of {total} rows carry a positive concentration "
        f"({100.0 * len(concentrations) / total:.1f}%).",
        f"- Range {min(concentrations):g}–{max(concentrations):g} uM, median "
        f"{st.median(concentrations):g} uM, {len(set(concentrations))} distinct values.",
        "- A literal `0` is counted as missing above: no experiment is run at 0 uM.",
        "",
        "## Canonical levels",
        "",
        "`cell_type` is free text and holds dozens of spellings of a handful of",
        "systems, so `src/dmdskip/conditions.py` reduces it to three independent",
        "facts — lineage, differentiation state and genotype. A level is marked",
        f"conditionable when it has at least {MIN_ROWS} rows from at least",
        f"{MIN_SOURCES} source documents; a level carried by one or two filings is",
        "a name for that filing, not a condition.",
        "",
        "| field | level | rows | % | exons | sources | conditionable |",
        "| --- | --- | ---: | ---: | ---: | ---: | --- |",
    ]
    for row in level_rows:
        if row["field"] == "concentration_decade" and row["rows"] < 50:
            continue
        lines.append(
            f"| {row['field']} | {row['level']} | {row['rows']} | {row['pct_of_corpus']}% "
            f"| {row['exons']} | {row['sources']} | {row['conditionable']} |"
        )
    lines.append("")
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    raise SystemExit(main())
