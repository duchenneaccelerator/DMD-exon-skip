#!/usr/bin/env python3
"""Rank exons by their best observed skipping, and show why that is not a ranking.

"Skippability should just be the peak skipping of that exon" is the obvious
index, and it is the first thing anyone asks for. This script builds it
properly rather than arguing about it, then measures the three things that
decide whether it means anything:

1. How strongly the peak tracks how many times an exon has been measured. The
   maximum of N draws rises with N whatever the underlying biology.
2. How many exons have enough independent evidence for a peak to be a
   measurement rather than an anecdote.
3. Whether it agrees with the designability ranking.

It also writes a peak-based table so the two rankings can be read side by side.

Usage:
    python scripts/peak_skipping_index.py --measurements DIR [--out FILE]
"""

from __future__ import annotations

import argparse
import csv
import statistics as st
from collections import defaultdict
from pathlib import Path

MIN_OLIGOMERS = 5
MIN_SOURCES = 3


def spearman(a: list[float], b: list[float]) -> float:
    def ranks(values: list[float]) -> list[float]:
        order = sorted(range(len(values)), key=lambda i: values[i])
        out = [0.0] * len(values)
        for position, index in enumerate(order):
            out[index] = float(position)
        return out

    ra, rb = ranks(a), ranks(b)
    ma, mb = st.mean(ra), st.mean(rb)
    num = sum((ra[i] - ma) * (rb[i] - mb) for i in range(len(a)))
    den = (
        sum((v - ma) ** 2 for v in ra) * sum((v - mb) ** 2 for v in rb)
    ) ** 0.5
    return num / den if den else float("nan")


def load(directory: Path) -> dict[int, list[tuple[float, str, str]]]:
    per_exon = defaultdict(list)
    with (directory / "eskip_measurements.tsv").open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["usable"].lower() not in {"true", "1", "yes"}:
                continue
            if row["species"].lower() != "human":
                continue
            try:
                per_exon[int(row["target_exon"])].append(
                    (float(row["pct_skipping"]), row["source"], row["aso_id"])
                )
            except ValueError:
                continue
    return per_exon


def read_designability(path: Path) -> dict[int, float]:
    with path.open() as handle:
        rows = csv.DictReader(
            [line for line in handle if not line.startswith("#")], delimiter="\t"
        )
        return {int(row["exon"]): float(row["hq_zone_rate"]) for row in rows}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--measurements", type=Path, required=True)
    parser.add_argument(
        "--designability",
        type=Path,
        default=Path("data/predictions/exon_skippability.tsv"),
    )
    parser.add_argument("--out", type=Path, default=None)
    args = parser.parse_args()

    per_exon = load(args.measurements)
    exons = sorted(per_exon)
    rows = []
    for exon in exons:
        values = per_exon[exon]
        rows.append(
            {
                "exon": exon,
                "peak_skip_pct": max(v for v, _, _ in values),
                "median_skip_pct": round(st.median(v for v, _, _ in values), 1),
                "measurements": len(values),
                "oligomers": len({a for _, _, a in values}),
                "sources": len({s for _, s, _ in values}),
            }
        )
    peak = [row["peak_skip_pct"] for row in rows]

    print(f"exons with any usable human measurement: {len(rows)} of 79")
    print("\n1. what the peak tracks")
    for label, key in (
        ("measurements", "measurements"),
        ("distinct oligomers", "oligomers"),
        ("distinct reporting sources", "sources"),
    ):
        value = spearman([float(row[key]) for row in rows], peak)
        print(f"   rho(peak, {label}): {value:+.3f}")
    print(
        "   The maximum of N draws rises with N. These are the size of that effect,\n"
        "   before any biology."
    )

    ceiling = [row for row in rows if row["peak_skip_pct"] >= 100.0]
    print(f"\n   exons whose peak is exactly 100.0%: {len(ceiling)}")
    for row in sorted(ceiling, key=lambda r: r["measurements"]):
        print(
            f"     exon {row['exon']:>2}: {row['measurements']:>4} measurements, "
            f"{row['oligomers']:>3} oligomers, {row['sources']:>2} sources"
        )
    print(
        "   A reported 100% skipping is a figure read off a gel in a patent, not a\n"
        "   calibrated number. Several of these rest on a handful of measurements."
    )

    floor = [row for row in rows if row["peak_skip_pct"] <= 0.0]
    print(f"\n   exons whose peak is 0% (would rank as 'unskippable'): {len(floor)}")
    for row in floor:
        print(
            f"     exon {row['exon']:>2}: {row['measurements']:>4} measurements, "
            f"{row['oligomers']:>3} oligomers"
        )
    print(
        "   An exon nobody skipped with one or two oligos is an exon nobody has\n"
        "   really tried. That is not the same claim as 'cannot be skipped'."
    )

    print("\n2. how many exons could support a peak-based ranking")
    solid = [
        row
        for row in rows
        if row["oligomers"] >= MIN_OLIGOMERS and row["sources"] >= MIN_SOURCES
    ]
    print(
        f"   exons with >= {MIN_OLIGOMERS} distinct oligomers from >= {MIN_SOURCES} "
        f"independent sources: {len(solid)} of 79"
    )
    print(f"   the other {79 - len(solid)} cannot be ranked on peak at all.")

    print("\n3. agreement with the designability ranking")
    design = read_designability(args.designability)
    shared = [row for row in rows if row["exon"] in design]
    print(
        f"   rho(peak, designability) over {len(shared)} exons: "
        f"{spearman([row['peak_skip_pct'] for row in shared], [design[row['exon']] for row in shared]):+.3f}"
    )
    solid_shared = [row for row in solid if row["exon"] in design]
    print(
        f"   on the {len(solid_shared)} well-evidenced exons only: "
        f"{spearman([row['peak_skip_pct'] for row in solid_shared], [design[row['exon']] for row in solid_shared]):+.3f}"
    )

    if args.out:
        for row in rows:
            row["evidence"] = (
                "usable"
                if row["oligomers"] >= MIN_OLIGOMERS and row["sources"] >= MIN_SOURCES
                else "too thin to rank"
            )
        ordered = sorted(rows, key=lambda r: -r["peak_skip_pct"])
        args.out.parent.mkdir(parents=True, exist_ok=True)
        with args.out.open("w", newline="") as handle:
            handle.write(
                "# Peak observed skipping per exon. Generated by "
                "scripts/peak_skipping_index.py -- do not hand-edit.\n"
                "# NOT a skippability ranking: the peak rises with how many times an\n"
                "# exon has been measured, and the sources disagree by up to 900-fold\n"
                "# on the same molecule. Read the evidence column before using a row.\n"
            )
            writer = csv.DictWriter(
                handle,
                fieldnames=[
                    "exon",
                    "peak_skip_pct",
                    "median_skip_pct",
                    "measurements",
                    "oligomers",
                    "sources",
                    "evidence",
                ],
                delimiter="\t",
            )
            writer.writeheader()
            writer.writerows(ordered)
        print(f"\nwrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
