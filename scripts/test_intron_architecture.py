#!/usr/bin/env python3
"""Test gene-architecture predictors of exon skipping: intron speed and length.

Goossens et al. 2023 (RNA Biology 20:1, doi:10.1080/15476286.2023.2254041,
PMC10481881, CC-BY) report the only mechanistic cross-exon predictor of DMD
skippability we have found: an out-of-frame exon whose UPSTREAM intron is
retained longer in the transcript (a 'slow' intron, from the splicing-order map
in Gazzoli et al. 2016) skips better than one preceded by a fast intron. The
downstream intron showed no effect. They tested 153 PMOs of deliberately matched
physical properties across 24 exons, which makes it the protocol-matched panel
this project has been asking for -- and their raw data is available only on
request to the corresponding author.

This script tests what we can test without that data:

1. Their Figure 1 exon classes against our own measured per-exon response.
2. Flanking intron LENGTH, computable for all 79 exons from our own reference,
   as a crude proxy for retention time.

Both tests are run against the same per-exon response used by
validate_exon_skippability.py: mean within-source rank of measured skipping.
That response is confounded by how much an exon has been studied, so the
confounds are reported next to every coefficient rather than below them.

Usage:
    python scripts/test_intron_architecture.py --measurements DIR
"""

from __future__ import annotations

import argparse
import csv
import statistics as st
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

# Goossens et al. 2023, Figure 1: three out-of-frame exons per flanking-intron
# class. This is the clean, pre-registered-style comparison in that paper.
FIG1_SLOW_UPSTREAM = [17, 21, 70, 18, 22, 50]
FIG1_FAST_UPSTREAM = [57, 65, 67, 51, 55, 59]
# Figure 2 adds further exons; the frame status of some is not stated, so they
# are reported separately rather than pooled into the headline comparison.
FIG2_SLOW_UPSTREAM = [10, 14, 42, 53]
FIG2_FAST_UPSTREAM = [9, 27, 52]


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


def partial(a: list[float], b: list[float], c: list[float]) -> float:
    rab, rac, rbc = spearman(a, b), spearman(a, c), spearman(b, c)
    return (rab - rac * rbc) / (((1 - rac**2) * (1 - rbc**2)) ** 0.5)


def measured_response(directory: Path) -> dict[int, tuple[float, int]]:
    features = {
        row["aso_id"]
        for row in csv.DictReader(
            (directory / "eskip_sequence_features.tsv").open(), delimiter="\t"
        )
    }
    by_source = defaultdict(list)
    for row in csv.DictReader(
        (directory / "eskip_measurements.tsv").open(), delimiter="\t"
    ):
        if row["usable"].lower() not in {"true", "1", "yes"}:
            continue
        if row["species"].lower() != "human" or row["aso_id"] not in features:
            continue
        try:
            by_source[row["source"]].append(
                (int(row["target_exon"]), float(row["pct_skipping"]))
            )
        except ValueError:
            continue
    per_exon = defaultdict(list)
    for group in by_source.values():
        if len(group) < 5:
            continue
        order = sorted(group, key=lambda item: item[1])
        for position, (exon, _) in enumerate(order):
            per_exon[exon].append(position / (len(order) - 1))
    return {
        exon: (st.mean(values), len(values))
        for exon, values in per_exon.items()
        if len(values) >= 5
    }


def intron_lengths(spans: Path) -> tuple[dict[int, int], dict[int, int]]:
    rows = sorted(
        (int(r["number"]), int(r["start"]), int(r["end"]))
        for r in csv.DictReader(spans.open(), delimiter="\t")
    )
    upstream, downstream = {}, {}
    for index, (number, start, end) in enumerate(rows):
        if index:
            upstream[number] = start - rows[index - 1][2]
        if index < len(rows) - 1:
            downstream[number] = rows[index + 1][1] - end
    return upstream, downstream


def compare(label, slow, fast, response) -> None:
    a = [(e, response[e]) for e in slow if e in response]
    b = [(e, response[e]) for e in fast if e in response]
    if not a or not b:
        print(f"  {label}: not enough overlap with our measurements")
        return
    x = [value for _, (value, _) in a]
    y = [value for _, (value, _) in b]
    u = sum(1 for p in x for q in y if p > q) + 0.5 * sum(
        1 for p in x for q in y if p == q
    )
    print(f"  {label}")
    print(f"    5'Slow exons {[e for e, _ in a]} mean response {st.mean(x):.3f}")
    print(f"    5'Fast exons {[e for e, _ in b]} mean response {st.mean(y):.3f}")
    print(
        f"    Mann-Whitney U = {u:g} of {len(x) * len(y)}; the published claim "
        f"predicts U near the maximum"
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--measurements", type=Path, required=True)
    parser.add_argument(
        "--spans", type=Path, default=Path("data/reference/dmd_exon_spans.tsv")
    )
    args = parser.parse_args()

    response = measured_response(args.measurements)
    print(f"exons with >= 5 measurements: {len(response)}\n")

    print("1. Goossens et al. 2023 upstream-intron speed classes")
    compare(
        "Figure 1 set only (out-of-frame, 3 exons per class)",
        FIG1_SLOW_UPSTREAM,
        FIG1_FAST_UPSTREAM,
        response,
    )
    compare(
        "Figure 1 + Figure 2 sets pooled",
        FIG1_SLOW_UPSTREAM + FIG2_SLOW_UPSTREAM,
        FIG1_FAST_UPSTREAM + FIG2_FAST_UPSTREAM,
        response,
    )
    print(
        "    Our database is patent filings; theirs is one matched PMO library.\n"
        "    With three to six exons a side this comparison has no power either way."
    )

    upstream, downstream = intron_lengths(args.spans)
    exons = [e for e in sorted(response) if e in upstream and e in downstream]
    y = [response[e][0] for e in exons]
    numbers = [float(e) for e in exons]
    counts = [float(response[e][1]) for e in exons]
    print(f"\n2. Flanking intron length as a proxy for retention time (n = {len(exons)})")
    for name, values in (
        ("upstream intron", [float(upstream[e]) for e in exons]),
        ("downstream intron", [float(downstream[e]) for e in exons]),
        ("both flanking introns", [float(upstream[e] + downstream[e]) for e in exons]),
    ):
        print(
            f"  {name:22s} rho {spearman(values, y):+.3f}  "
            f"partial | exon number {partial(values, y, numbers):+.3f}  "
            f"partial | measurement count {partial(values, y, counts):+.3f}"
        )
    well = [e for e in exons if response[e][1] >= 10]
    print(
        f"  on the {len(well)} better-measured exons (>= 10 measurements), "
        "both flanking introns: "
        f"rho {spearman([float(upstream[e] + downstream[e]) for e in well], [response[e][0] for e in well]):+.3f}"
    )
    print(
        "  The sign flips on the better-measured half, so this is not a finding.\n"
        "  Long introns cluster in the deletion hotspot, which is also where almost\n"
        "  all the measurements are: rho(upstream intron length, measurement count) "
        f"= {spearman([float(upstream[e]) for e in exons], counts):+.3f}."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
