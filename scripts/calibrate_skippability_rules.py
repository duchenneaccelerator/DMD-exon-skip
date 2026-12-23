#!/usr/bin/env python3
"""Derive the thresholds used by scripts/build_exon_skippability.py from data.

The rules in that script are not chosen by eye. Each one is a cut point on a
feature whose relationship with measured skipping is estimated here, inside
matched blocks of (source, exon, chemistry, oligo length, concentration,
delivery, cell type). Blocking on source is not optional: golodirsen is
reported from 0.1% to 90.5% depending on whose patent the row came from, so
pooling raw percentages measures the reporting document and its assay conditions
rather than biology.

The response is each measurement's normalised rank within its own block, 0 to
1. A bin mean above 0.5 means sites in that bin beat their own block-mates.

The eSkip-Finder export is not redistributable and is not in this repo; pass
the directory holding eskip_measurements.tsv and eskip_sequence_features.tsv.

Usage:
    python scripts/calibrate_skippability_rules.py --measurements DIR
"""

from __future__ import annotations

import argparse
import csv
import statistics as st
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from dmdskip.stats import ranks  # noqa: E402
from dmdskip.reference import load_transcript  # noqa: E402

MIN_BLOCK = 4


def load(directory: Path) -> list[dict[str, float]]:
    features = {
        row["aso_id"]: row
        for row in csv.DictReader(
            (directory / "eskip_sequence_features.tsv").open(), delimiter="\t"
        )
    }
    exon_length = {str(exon.number): exon.length for exon in load_transcript().exons}
    rows = []
    for row in csv.DictReader(
        (directory / "eskip_measurements.tsv").open(), delimiter="\t"
    ):
        if row["usable"].lower() not in {"true", "1", "yes"}:
            continue
        if row["species"].lower() != "human":
            continue
        feature = features.get(row["aso_id"])
        length = exon_length.get(row["target_exon"])
        if feature is None or length is None:
            continue
        try:
            rows.append(
                {
                    "block": (
                        row["source"],
                        row["target_exon"],
                        row["chemistry"],
                        row["length"],
                        row["concentration_uM"],
                        row["delivery"],
                        row["cell_type"],
                    ),
                    "pct": float(row["pct_skipping"]),
                    "relpos": float(feature["exon_offset"]) / length,
                    "gc": float(feature["gc"]),
                    "ese": float(feature["ese_density"]),
                }
            )
        except ValueError:
            continue
    return rows


def blocked(rows: list[dict]) -> list[dict]:
    groups = defaultdict(list)
    for row in rows:
        groups[row["block"]].append(row)
    out = []
    for group in groups.values():
        if len(group) < MIN_BLOCK:
            continue
        positions = ranks([item["pct"] for item in group])
        for row, position in zip(group, positions):
            row["rank"] = position / (len(group) - 1) if len(group) > 1 else 0.5
            out.append(row)
    return out


def report(rows: list[dict], key: str, edges: list[float], label: str) -> None:
    print(f"\n{label}")
    print("  bin                 n     mean within-block rank   median skip %")
    for low, high in zip(edges, edges[1:]):
        group = [row for row in rows if low <= row[key] < high]
        if not group:
            continue
        print(
            f"  [{low:+.2f}, {high:+.2f})  {len(group):5d}   "
            f"{st.mean(row['rank'] for row in group):.3f}                  "
            f"{st.median(row['pct'] for row in group):.1f}"
        )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--measurements", type=Path, required=True)
    args = parser.parse_args()

    rows = load(args.measurements)
    print(f"usable human measurements with features: {len(rows)}")
    matched = blocked(rows)
    print(f"inside blocks of >= {MIN_BLOCK}: {len(matched)}")

    report(
        matched,
        "relpos",
        [-0.30, -0.10, 0.0, 0.10, 0.20, 0.30, 0.50, 1.01],
        "R3  position of the window start, as a fraction of exon length",
    )
    report(
        matched,
        "gc",
        [0.0, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 1.01],
        "R4  GC fraction of the oligo",
    )
    report(
        matched,
        "ese",
        [0.0, 0.20, 0.30, 0.40, 0.50, 0.60, 1.01],
        "R5  ESE density (ESRseq enhancer hexamer fraction) of the target site",
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
