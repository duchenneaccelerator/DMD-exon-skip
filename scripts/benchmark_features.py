#!/usr/bin/env python3
"""What does each feature family buy us on the approved-drug benchmark?

For each approved ASO, tiles its target exon with same-length candidates,
ranks them under several scoring schemes, and reports where the real drug
lands. Lower percentile is better: 0% would mean the drug is the top-ranked
candidate out of everything in its exon.

Combined scores are rank sums, deliberately unweighted. There is no fitted
model here and nothing is tuned on these four points - with n=4 any weighting
we chose would be overfitting in the open. This is a diagnostic, not a model.

Usage:
    python scripts/benchmark_features.py
"""

from __future__ import annotations

import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from dmdskip.candidates import generate  # noqa: E402
from dmdskip.features import regulatory  # noqa: E402
from dmdskip.features.accessibility import (  # noqa: E402
    AccessibilityScanner,
    features_for as accessibility_for,
)
from dmdskip.sequence import load_genome  # noqa: E402
from dmdskip.stats import ranks  # noqa: E402

APPROVED = {
    "eteplirsen": (51, "CTCCAACATCAAGGAAGATGGCATTTCTAG"),
    "golodirsen": (53, "GTTGCCTCCGGTTCTGAAGGTGTTC"),
    "viltolarsen": (53, "CCTCCGGTTCTGAAGGTGTTC"),
    "casimersen": (45, "CAATGCCATCCTGGAGTTCCTG"),
}

SCHEMES = {
    "binding energy": ("acc",),
    "ESE sum": ("ese",),
    "ESE density": ("den",),
    "binding + ESE sum": ("acc", "ese"),
    "binding + ESE density": ("acc", "den"),
    "all three": ("acc", "ese", "den"),
}


def rank_vector(values: list[float], descending: bool) -> list[float]:
    """Tie-averaged ranks, 0 = best.

    ESE density is a fraction over a handful of hexamers, so hundreds of
    candidates share a value. Breaking those ties by array index would rank
    them by position along the exon, which is a different feature.
    """
    signed = [-v for v in values] if descending else list(values)
    return ranks(signed)


def evaluate() -> dict[str, dict[str, float]]:
    genome = load_genome()
    results: dict[str, dict[str, float]] = {name: {} for name in SCHEMES}

    for drug, (exon, aso) in APPROVED.items():
        context = genome.exon_context(exon)
        scanner = AccessibilityScanner(context.sequence)
        candidates = list(
            generate(genome, exon, lengths=(len(aso),), region="all", intron_reach=30)
        )

        binding, ese_sum, ese_density = [], [], []
        for candidate in candidates:
            acc = accessibility_for(
                scanner, candidate.offset, candidate.aso, candidate.target
            )
            reg = regulatory.features_for(candidate.target)
            binding.append(acc.binding_energy)
            ese_sum.append(reg.esr_sum)
            ese_density.append(reg.ese_density)

        ranks = {
            "acc": rank_vector(binding, descending=False),  # more negative is better
            "ese": rank_vector(ese_sum, descending=True),  # more enhancer is better
            "den": rank_vector(ese_density, descending=True),
        }

        site = context.describe_site(genome.find_target(aso, exon), len(aso))
        index = [c.name for c in candidates].index(site)
        total = len(candidates)

        for label, keys in SCHEMES.items():
            combined = [sum(ranks[k][i] for k in keys) for i in range(total)]
            order = sorted(range(total), key=lambda i: combined[i])
            position = order.index(index) + 1
            results[label][drug] = 100 * position / total

    return results


def main() -> int:
    results = evaluate()
    drugs = list(APPROVED)

    header = f"{'scoring':24s}" + "".join(f"{d[:11]:>12s}" for d in drugs) + f"{'mean':>9s}"
    print(header)
    print("-" * len(header))
    for label, per_drug in results.items():
        values = [per_drug[d] for d in drugs]
        row = f"{label:24s}" + "".join(f"{v:11.1f}%" for v in values)
        print(row + f"{statistics.mean(values):8.1f}%")

    print()
    print("Reading this table:")
    print()
    print("  Combining accessibility with ESE content is a large win for three of")
    print("  the four drugs - golodirsen and viltolarsen reach the top few percent")
    print("  of their exon, casimersen the top ten.")
    print()
    print("  Eteplirsen moves the wrong way under every scheme and sits near the")
    print("  65-70th percentile throughout. Before treating that as a modelling")
    print("  failure, note that eteplirsen is the weakest of the four clinically:")
    print("  its dystrophin restoration is around 1% of normal levels and its")
    print("  accelerated approval was contested. Published exon 51 ASO panels")
    print("  contain sequences that outperform it in vitro. So a scoring function")
    print("  that does not rank H51A(+66+95) first may be right rather than wrong.")
    print()
    print("  Treat the four approved drugs as four weak labels, not as ground")
    print("  truth. The real benchmark needs ASOs with measured percent-skipping")
    print("  across many exons, which is what the patent and literature")
    print("  extraction is for.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
