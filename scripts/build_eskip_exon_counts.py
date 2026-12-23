#!/usr/bin/env python3
"""Derive per-exon measurement counts from the eSkip-Finder export.

The raw and cleaned eSkip-Finder tables are NOT in this repository -- the
database carries no licence and the export was made by the project owner as a
user of the site, which gives us no redistribution rights (see
docs/eskip-data.md). Derived counts and statistics are fine to publish, and
this script produces them:

    data/eskip/exon_measurement_counts.tsv

That file is the *support check* the scoring model needs. A high-scoring
candidate in an exon with three measurements is an extrapolation; the same
candidate in exon 55 (322 measurements) is not. See docs/SYNTHESIS.md.

Usage:
    python scripts/build_eskip_exon_counts.py \
        /path/to/eskip_measurements.tsv [--out data/eskip/exon_measurement_counts.tsv]

Caveats carried into the output, do not strip them:
  * `max_reported_skip_pct` measures research effort and reporting source far
    more than biology. Golodirsen is reported anywhere from 0.1% to 90.5%
    depending on whose patent filing the row came from. Never rank exons by it.
  * Exon 23's rows are mostly MOUSE Dmd exon 23 in H2K mdx cells, labelled
    species=human in the export. Its count is inflated and is flagged in
    data/predictions/exon_priority.tsv rather than silently corrected.
"""

from __future__ import annotations

import argparse
import collections
import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DEFAULT_OUT = ROOT / "data" / "eskip" / "exon_measurement_counts.tsv"
N_EXONS = 79


def build(src: Path, out: Path) -> int:
    with src.open(newline="") as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t") if r.get("usable") == "yes"]

    measurements: collections.Counter[int] = collections.Counter()
    oligomers: dict[int, set[str]] = collections.defaultdict(set)
    best: dict[int, float] = {}

    for row in rows:
        raw = (row.get("target_exon") or "").strip()
        if not raw.isdigit():
            continue
        exon = int(raw)
        if not 1 <= exon <= N_EXONS:
            continue
        measurements[exon] += 1
        oligomers[exon].add(row["aso_id"])
        try:
            value = float(row["pct_skipping"])
        except (TypeError, ValueError):
            continue
        best[exon] = max(best.get(exon, 0.0), value)

    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(["exon", "measurements", "oligomers", "max_reported_skip_pct"])
        for exon in range(1, N_EXONS + 1):
            writer.writerow([
                exon,
                measurements.get(exon, 0),
                len(oligomers.get(exon, ())),
                f"{best[exon]:.1f}" if exon in best else "",
            ])
    return len(measurements)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("measurements", type=Path, help="cleaned eSkip-Finder TSV")
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    covered = build(args.measurements, args.out)
    print(f"wrote {args.out} ({covered} exons with at least one measurement)")


if __name__ == "__main__":
    main()
