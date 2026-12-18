#!/usr/bin/env python3
"""Attach sequence features to each eSkip-Finder measurement.

Usage::

    python scripts/build_eskip_features.py MEASUREMENTS.tsv OUT.tsv

Reads the cleaned measurement table, locates each oligomer's target window in
the DMD reference, and computes the reimplemented eSkip-Finder feature set for
it. One accessibility scan is done per exon and reused across every oligomer
targeting that exon, which is the difference between a minute and an hour.

Rows whose oligomer cannot be located are written out with an empty feature
block and a reason, not dropped. The reasons are informative:

* **gapped designs** -- names like ``H45_1-13_18-30`` denote oligomers
  complementary to two separate stretches of the exon with a gap between them.
  They are not a contiguous window and have no single target site.
* **mouse rows** -- exon 23 is dominated by *mdx* mouse work (``DmdE23D(...)``)
  despite every row being labelled human.
* **mismatched oligomers** -- deliberately imperfect complements from the
  mismatch-tolerance literature.
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from dmdskip.features.accessibility import AccessibilityScanner, ViennaUnavailable  # noqa: E402
from dmdskip.features.eskip import EskipFeatures, features_for_window  # noqa: E402
from dmdskip.sequence import SequenceError, load_genome  # noqa: E402

FLANK = 200

FEATURE_FIELDS = [field for field in EskipFeatures.__dataclass_fields__]

PASSTHROUGH = [
    "row_id",
    "aso_id",
    "sequence",
    "length",
    "target_exon",
    "chemistry",
    "pct_skipping",
    "concentration_uM",
    "delivery",
    "cell_type",
    "confidence",
    "source",
    "assignee",
    "oligo_name",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("measurements")
    parser.add_argument("out")
    args = parser.parse_args()

    genome = load_genome()
    with open(args.measurements, newline="", encoding="utf-8") as handle:
        rows = [r for r in csv.DictReader(handle, delimiter="\t") if r["usable"] == "yes"]

    by_exon: dict[int, list[dict[str, str]]] = {}
    unplaced = 0
    for row in rows:
        try:
            exon = int(row["target_exon"])
        except ValueError:
            unplaced += 1
            continue
        by_exon.setdefault(exon, []).append(row)

    out_rows: list[dict[str, object]] = []
    located = 0
    for exon in sorted(by_exon):
        try:
            context = genome.exon_context(exon, FLANK)
        except SequenceError:
            for row in by_exon[exon]:
                out_rows.append(_blank(row, "no_such_exon_in_reference"))
            continue

        scanner: AccessibilityScanner | None
        try:
            scanner = AccessibilityScanner(context.sequence)
        except ViennaUnavailable:
            scanner = None

        # Locate once per distinct oligomer, not once per measurement.
        offsets: dict[str, int] = {}
        for row in by_exon[exon]:
            sequence = row["sequence"]
            if sequence not in offsets:
                offsets[sequence] = context.sequence.find(
                    _reverse_complement(sequence)
                )
            offset = offsets[sequence]
            if offset < 0:
                out_rows.append(_blank(row, "target_not_found"))
                continue
            features = features_for_window(context, offset, len(sequence), scanner)
            record = {key: row[key] for key in PASSTHROUGH}
            record["window_offset"] = offset
            record["located"] = "yes"
            record["locate_problem"] = ""
            record.update(features.as_dict())
            out_rows.append(record)
            located += 1
        print(f"  exon {exon:>2}: {len(by_exon[exon]):5d} rows, {len(offsets)} oligomers", file=sys.stderr)

    fieldnames = PASSTHROUGH + ["window_offset", "located", "locate_problem"] + FEATURE_FIELDS
    with open(args.out, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(out_rows)

    print(
        f"\n{located} of {len(rows)} measurements located "
        f"({len(out_rows) - located} unplaced, {unplaced} without an exon number)"
    )
    return 0


def _reverse_complement(sequence: str) -> str:
    return sequence.upper().translate(str.maketrans("ACGT", "TGCA"))[::-1]


def _blank(row: dict[str, str], reason: str) -> dict[str, object]:
    record: dict[str, object] = {key: row[key] for key in PASSTHROUGH}
    record["window_offset"] = ""
    record["located"] = "no"
    record["locate_problem"] = reason
    for field in FEATURE_FIELDS:
        record[field] = ""
    return record


if __name__ == "__main__":
    raise SystemExit(main())
