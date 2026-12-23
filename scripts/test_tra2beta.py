#!/usr/bin/env python3
"""Test the one loose thread in Aartsma-Rus et al. 2009: Tra2-beta sites.

That retrospective of 156 dystrophin AONs (Mol Ther 17:548, PMC2835096) found
effective oligos enriched for predicted exonic splicing enhancers -- except for
predicted binding sites of the SR protein Tra2-beta, which were enriched in the
INEFFECTIVE oligos. Every other enhancer class pointed the other way.

That matters here because our ESE feature is a single pooled number: the
fraction of hexamers in a target site that score as enhancers in the ESRseq
table. If one enhancer class carries the opposite sign, pooling hides it, and a
site rich in Tra2-beta motifs would look good to us and behave badly.

This script tests it on our own measurements. The motif is taken from CLIP
rather than from our own data: Grellscheid et al. 2011 (PLoS Genet 7:e1002390,
PMC3240583) report AGAAGA as the Tra2-beta consensus, with AGAA as the core and
GAA essential, present in 27 of the top 30 recovered hexamers.

Motifs are counted on the TARGET sequence -- the sense pre-mRNA the oligo binds,
which is the reverse complement of the oligo itself -- because that is the
strand an SR protein reads.

The comparison is the same one the design rules were calibrated with: within
matched blocks of source, exon, chemistry, oligo length, concentration, delivery
and cell type, so only the oligomer differs. A NEGATIVE correlation reproduces
the 2009 observation.

Usage:
    python scripts/test_tra2beta.py --measurements DIR
"""

from __future__ import annotations

import argparse
import csv
import statistics as st
from collections import defaultdict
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
COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A"}
MOTIFS = {
    "AGAAGA (CLIP consensus)": "AGAAGA",
    "AGAA (core)": "AGAA",
    "GAAG": "GAAG",
    "GAA (essential trinucleotide)": "GAA",
}


def reverse_complement(sequence: str) -> str | None:
    try:
        return "".join(COMPLEMENT[base] for base in reversed(sequence))
    except KeyError:
        return None


def count_overlapping(haystack: str, needle: str) -> int:
    total = start = 0
    while True:
        found = haystack.find(needle, start)
        if found < 0:
            return total
        total += 1
        start = found + 1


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


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--measurements", type=Path, required=True)
    args = parser.parse_args()

    ese = {
        row["aso_id"]: float(row["ese_density"])
        for row in csv.DictReader(
            (args.measurements / "eskip_sequence_features.tsv").open(), delimiter="\t"
        )
        if row["ese_density"]
    }

    rows = []
    for row in csv.DictReader(
        (args.measurements / "eskip_measurements.tsv").open(), delimiter="\t"
    ):
        if row["usable"].lower() not in {"true", "1", "yes"}:
            continue
        if row["species"].lower() != "human":
            continue
        target = reverse_complement(row["sequence"].strip().upper())
        if not target:
            continue
        try:
            pct = float(row["pct_skipping"])
        except ValueError:
            continue
        record = {
            "block": tuple(row[key] for key in BLOCK_KEYS),
            "pct": pct,
            "ese": ese.get(row["aso_id"]),
            "nt": len(target),
        }
        for label, motif in MOTIFS.items():
            record[label] = count_overlapping(target, motif) / len(target)
        rows.append(record)

    groups = defaultdict(list)
    for row in rows:
        groups[row["block"]].append(row)
    blocked = []
    for group in groups.values():
        if len(group) < MIN_BLOCK:
            continue
        order = sorted(group, key=lambda item: item["pct"])
        for position, row in enumerate(order):
            row["rank"] = position / (len(order) - 1)
            blocked.append(row)

    print(f"usable human measurements with a readable sequence: {len(rows)}")
    print(f"inside matched blocks of >= {MIN_BLOCK}: {len(blocked)}")
    print(
        "\nAartsma-Rus 2009 predicts a NEGATIVE correlation for Tra2-beta motifs\n"
        "and a positive one for pooled ESE content.\n"
    )
    response = [row["rank"] for row in blocked]
    for label in MOTIFS:
        density = [row[label] for row in blocked]
        carriers = sum(1 for value in density if value > 0)
        print(
            f"  {label:32s} rho {spearman(density, response):+.3f}   "
            f"present in {carriers:>5} of {len(blocked)} sites"
        )
    with_ese = [row for row in blocked if row["ese"] is not None]
    print(
        f"\n  {'pooled ESE density (ours)':32s} rho "
        f"{spearman([row['ese'] for row in with_ese], [row['rank'] for row in with_ese]):+.3f}"
        f"   n = {len(with_ese)}"
    )
    print(
        "\n  Cross-check: Tra2-beta motifs are purine-rich, and so is much of what the\n"
        "  pooled ESE term rewards. If the two correlate strongly with each other,\n"
        "  this test cannot separate them."
    )
    for label in MOTIFS:
        print(
            f"    rho({label}, pooled ESE density) = "
            f"{spearman([row[label] for row in with_ese], [row['ese'] for row in with_ese]):+.3f}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
