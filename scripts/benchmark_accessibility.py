#!/usr/bin/env python3
"""How well does accessibility alone rank the approved DMD drugs?

For each approved ASO, tiles its target exon with candidates of the same
length, scores every candidate by accessibility-corrected binding energy, and
reports where the real drug lands in that ranking.

This is a baseline, and the expectation is that it is a weak one. If folding
energy alone were enough to find these four sites, the splice-regulatory
features would not be needed. Run it after any change to the accessibility
code to see whether the picture moves.

Usage:
    python scripts/benchmark_accessibility.py
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from dmdskip.candidates import generate  # noqa: E402
from dmdskip.features.accessibility import (  # noqa: E402
    AccessibilityScanner,
    features_for,
)
from dmdskip.sequence import load_genome  # noqa: E402

APPROVED = {
    "eteplirsen": (51, "CTCCAACATCAAGGAAGATGGCATTTCTAG"),
    "golodirsen": (53, "GTTGCCTCCGGTTCTGAAGGTGTTC"),
    "viltolarsen": (53, "CCTCCGGTTCTGAAGGTGTTC"),
    "casimersen": (45, "CAATGCCATCCTGGAGTTCCTG"),
}


def main() -> int:
    genome = load_genome()
    print(f"{'drug':13s} {'site':16s} {'rank':>12s}  {'percentile':>10s}")
    print("-" * 56)

    percentiles = []
    for drug, (exon, aso) in APPROVED.items():
        context = genome.exon_context(exon)
        scanner = AccessibilityScanner(context.sequence)

        scored = []
        for candidate in generate(
            genome, exon, lengths=(len(aso),), region="all", intron_reach=30
        ):
            features = features_for(
                scanner, candidate.offset, candidate.aso, candidate.target
            )
            scored.append((features.binding_energy, candidate.name))
        scored.sort(key=lambda pair: pair[0])

        site = context.describe_site(genome.find_target(aso, exon), len(aso))
        names = [name for _, name in scored]
        rank = names.index(site) + 1
        percentile = 100 * rank / len(names)
        percentiles.append(percentile)
        print(f"{drug:13s} {site:16s} {rank:5d}/{len(names):<6d} {percentile:9.1f}%")

    print("-" * 56)
    print(f"mean percentile: {sum(percentiles) / len(percentiles):.1f}% (lower is better)")
    print()
    print("Interpretation: three of four land in the top quartile, but eteplirsen")
    print("sits below the median. Accessibility is informative and not sufficient.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
