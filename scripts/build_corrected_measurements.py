#!/usr/bin/env python3
"""Apply the source audit's exclusions to the eSkip-Finder measurement table.

``docs/eskip-source-audit.md`` read the original filings behind the export and
recommended three exclusions. None of them had been applied: the audit produced
findings, and every correlation in the project was still being computed over
the uncorrected table. This script applies them, so those numbers can be
re-run on the corpus the audit says we actually have.

Three exclusions, in the audit's own numbering:

``censored``
    The three UWA family filings report skipping as *words*, not numbers:
    "No skipping", "Skipping to 300 nM", "Strong", "Not tested". Only the
    negative words parse, so the corpus keeps those documents' failures and
    discards every one of their successes. 530 rows, all exactly 0.00%, all
    pointing the same way. They are censored observations, not measurements.

``not_dmd``
    EP/3279324 is COL7A1 assayed in keratinocytes, curated as DMD exons 73, 74
    and 80 -- and DMD has 79 exons. 29246294 is mouse *Dmd* exon 23 in H2K mdx
    cells, recorded as human.

``redundant``
    A measurement re-counted under another member of the same patent family,
    or repeated inside one source. One row of each
    (sequence, exon, value, concentration, chemistry) group survives; the
    survivor is the earliest row_id, so the choice is deterministic.

The output is a whole corrected *directory*, laid out exactly like the
export's own, so every downstream script takes it with no change at all:

    eskip_measurements.tsv          same columns plus ``audit_exclusion``,
                                    with ``usable`` set to ``no`` on the
                                    excluded rows
    eskip_features.tsv              the per-row feature table with the
                                    excluded rows removed
    eskip_sequence_features.tsv     copied unchanged; it is keyed by oligo,
                                    not by row, and is only a locator

Every script filters on ``usable``, so pointing ``--measurements`` or
``--table`` at this directory is the whole change.

These are derivatives of the eSkip-Finder export, so they are written beside
it in project files and never into the repository.

Usage:
    python scripts/build_corrected_measurements.py [--measurements DIR] [--out-dir DIR]
"""
from __future__ import annotations

import argparse
import csv
import shutil
from collections import defaultdict
from pathlib import Path

DEFAULT_DIR = Path("/mnt/project-files/sequences/eskip")

# The three UWA family filings whose tables are categorical. The first is one
# export "source" string naming four family members.
CATEGORICAL_SOURCES = {
    "US/2017/0009234, US/2011/046203, WO/2006/000057, EP/3808845",
    "US/2012/270925",
    "JP/2019/141073",
}

# Sources whose subject is not human DMD and that carry usable rows.
OFF_TARGET_SOURCES = {
    "EP/3279324": "COL7A1, curated as DMD exons 73/74/80",
    "29246294": "mouse Dmd exon 23 in H2K mdx cells",
}


def duplicate_key(row: dict) -> tuple:
    return (
        row["sequence"], row["target_exon"], row["pct_skipping"],
        row["concentration_uM"], row["chemistry"],
    )


def classify(rows: list[dict]) -> dict[str, str]:
    """Map row_id -> exclusion reason, for the usable valued rows only."""
    usable = [r for r in rows if r["usable"] == "yes" and r["pct_skipping"]]
    reason: dict[str, str] = {}

    for row in usable:
        if row["source"] in OFF_TARGET_SOURCES:
            reason[row["row_id"]] = "not_dmd"
        elif row["source"] in CATEGORICAL_SOURCES and float(row["pct_skipping"]) == 0.0:
            reason[row["row_id"]] = "censored"

    # Redundancy is judged over the rows that survive the first two cuts, so a
    # dropped row never knocks out the copy we keep.
    groups: dict[tuple, list[dict]] = defaultdict(list)
    for row in usable:
        if row["row_id"] not in reason:
            groups[duplicate_key(row)].append(row)
    for members in groups.values():
        if len(members) < 2:
            continue
        for row in sorted(members, key=lambda r: r["row_id"])[1:]:
            reason[row["row_id"]] = "redundant"
    return reason


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--measurements", type=Path, default=DEFAULT_DIR)
    parser.add_argument("--out-dir", type=Path, default=None)
    args = parser.parse_args()

    source = args.measurements / "eskip_measurements.tsv"
    out_dir = args.out_dir or args.measurements.parent / "eskip-corrected"
    out_dir.mkdir(parents=True, exist_ok=True)

    with source.open(encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = list(reader.fieldnames or [])
        rows = list(reader)

    reason = classify(rows)
    counts: dict[str, int] = defaultdict(int)
    for row in rows:
        why = reason.get(row["row_id"], "")
        row["audit_exclusion"] = why
        if why:
            row["usable"] = "no"
            row["exclusion_reason"] = (
                row["exclusion_reason"] + "; " if row["exclusion_reason"] else ""
            ) + "source audit: " + why
            counts[why] += 1

    with (out_dir / "eskip_measurements.tsv").open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fields + ["audit_exclusion"], delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(rows)

    # The per-row feature table carries the same row_ids, so it is filtered.
    features = args.measurements / "eskip_features.tsv"
    kept_rows = 0
    if features.exists():
        with features.open(encoding="utf-8", newline="") as handle:
            reader = csv.reader(handle, delimiter="\t")
            header = next(reader)
            index = header.index("row_id")
            keep = [r for r in reader if r[index] not in reason]
        kept_rows = len(keep)
        with (out_dir / "eskip_features.tsv").open(
            "w", encoding="utf-8", newline=""
        ) as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(header)
            writer.writerows(keep)

    # The sequence-feature table is keyed by oligo, not by row: an oligo can
    # lose some rows and keep others, so it is copied as it stands.
    locator = args.measurements / "eskip_sequence_features.tsv"
    if locator.exists():
        shutil.copyfile(locator, out_dir / "eskip_sequence_features.tsv")

    remaining = sum(
        1 for r in rows
        if r["pct_skipping"] and r["usable"] == "yes" and not r["audit_exclusion"]
    )
    print("wrote %s" % out_dir)
    for why in ("censored", "not_dmd", "redundant"):
        print("  excluded %-10s %5d" % (why, counts[why]))
    print("  usable valued rows remaining: %d" % remaining)
    if kept_rows:
        print("  feature rows remaining:      %d" % kept_rows)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
