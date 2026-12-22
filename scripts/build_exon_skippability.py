#!/usr/bin/env python3
"""Rank all 79 DMD exons by *designability*: how many high-quality ASO target
sites each one offers, measured in absolute, cross-exon-comparable units.

Why this script is not a skipping predictor
-------------------------------------------
The repo's candidate score is a rank sum computed INSIDE one exon. It cannot
support any cross-exon claim. Predicting a new exon's absolute skipping
percentage from the eSkip-Finder measurements fails outright: R2 is negative on
held-out exons for every feature set, because the reporting source is a bigger
effect than any sequence feature (golodirsen is reported from 0.1% to 90.5%
depending on whose patent the row came from).

So this table ranks what IS comparable across exons: the number of target sites
in an exon that satisfy absolute, sequence-intrinsic rules, each rule calibrated
against measured skipping. A high rank means "this exon offers many good places
to aim", not "this exon will skip well".

The five rules (each tagged with its evidence)
----------------------------------------------
R1  Design filter (committed in src/dmdskip/score.py): GC 0.30-0.70, no G-quad
    motif, no homopolymer run > 4, self-structure dG > -8 kcal/mol. Bounds set
    so all four approved drugs pass. Sequence-intrinsic, hence cross-exon
    comparable.                                                      [sourced]
R2  At least 6 exonic bases. Guards the model's known failure mode: given free
    rein it promotes wholly intronic windows past the donor, a region with 3
    measurements in the whole database, both oligomers at 0% skipping. Windows
    crossing the acceptor junction are kept -- casimersen crosses one.    [computed]
R3  Window starts in the acceptor zone: anywhere from 10 nt upstream of the
    acceptor to 20% into the exon.
    Calibrated here: within matched blocks of (source, exon, chemistry, length,
    concentration, delivery, cell type), windows starting in the first fifth
    score a mean within-block rank of 0.57-0.60 against 0.39-0.48 everywhere
    else. The zone reaches 10 nt upstream because casimersen starts 3 nt before
    its exon; windows crossing the acceptor are neutral in the calibration
    (0.447) rather than better, but excluding them would exclude an approved
    drug.                                                            [computed]
R4  GC fraction >= 0.45. Same calibration: mean within-block rank rises from
    0.34-0.40 below 0.40 GC to 0.52-0.59 above 0.45.                 [computed]
R5  ESE density >= 0.40 (ESRseq enhancer hexamer fraction). Same calibration:
    0.44-0.51 below the threshold, 0.49-0.69 above it.               [computed]

A window meeting all five is a "high-quality site". Two further columns matter
more than the raw count: `hq_rate`, the fraction of the exon's acceptor-zone
windows that qualify, which is length-independent; and `hq_blocks`, the number
of NON-OVERLAPPING high-quality regions, which is the real design slack. A
fallback oligo 14 nt from the lead shares nearly every liability with it.

Usage:
    python scripts/build_exon_skippability.py [--out data/predictions/exon_skippability.tsv]
"""

from __future__ import annotations

import argparse
import csv
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from dmdskip.score import score_exon  # noqa: E402
from dmdskip.sequence import load_genome  # noqa: E402

# Calibrated thresholds. See the module docstring for the evidence behind each.
MIN_EXONIC_BASES = 6
MAX_REL_START = 0.20
UPSTREAM_REACH = 10  # nt of intron 5' of the acceptor still counted as in-zone
MIN_GC = 0.45
MIN_ESE_DENSITY = 0.40

LENGTHS = (20, 21, 22, 25, 30)

COLUMNS = [
    "skippability_rank",
    "exon",
    "exon_length_nt",
    "frame",
    "candidates",
    "passing",
    "pass_rate",
    "acceptor_zone_windows",
    "hq_zone_sites",
    "hq_zone_rate",
    "hq_zone_rate_relaxed",
    "hq_anywhere_sites",
    "hq_fallback_blocks",
    "best_hq_name",
    "best_hq_aso",
    "best_hq_gc",
    "best_hq_ese_density",
    "designability",
]


def exonic_bases(scored, exon_start: int, exon_end: int) -> int:
    start = scored.candidate.offset
    end = start + scored.candidate.length
    return max(0, min(end, exon_end) - max(start, exon_start))


def blocks_of(sites) -> int:
    """Count non-overlapping clusters among high-quality windows."""
    spans = sorted(
        (s.candidate.offset, s.candidate.offset + s.candidate.length) for s in sites
    )
    count = 0
    reach = None
    for start, end in spans:
        if reach is None or start >= reach:
            count += 1
            reach = end
        else:
            reach = max(reach, end)
    return count


def band(zone_rate: float, zone_sites: int, fallback_blocks: int) -> str:
    """Design slack, in words. Two separated sites is the thing that buys
    anything: a fallback 14 nt from the lead shares nearly every liability
    with it, so the count that matters is non-overlapping blocks."""
    if zone_sites and zone_rate >= 0.25 and fallback_blocks >= 2:
        return "wide"
    if zone_sites and fallback_blocks >= 2:
        return "adequate"
    if zone_sites:
        return "single site"
    if fallback_blocks:
        return "off-zone only"
    return "none found"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--out", default="data/predictions/exon_skippability.tsv", type=Path
    )
    parser.add_argument("--exons", default="", help="comma-separated subset")
    args = parser.parse_args()

    genome = load_genome()
    exons = (
        [int(x) for x in args.exons.split(",")]
        if args.exons
        else list(genome.exon_numbers)
    )

    rows = []
    started = time.time()
    for exon in exons:
        context = genome.exon_context(exon)
        exon_start, exon_end = context.exon_start, context.exon_end
        exon_length = exon_end - exon_start
        scored = score_exon(genome, exon, lengths=LENGTHS, region="all")
        overlapping = [
            s
            for s in scored
            if exonic_bases(s, exon_start, exon_end) >= MIN_EXONIC_BASES
        ]
        passing = [s for s in overlapping if s.passes]
        zone = [
            s
            for s in passing
            if -UPSTREAM_REACH
            <= (s.candidate.offset - exon_start)
            <= MAX_REL_START * exon_length
        ]
        hq = [
            s
            for s in zone
            if s.candidate.gc_fraction >= MIN_GC
            and s.regulatory.ese_density >= MIN_ESE_DENSITY
        ]
        relaxed = [
            s
            for s in zone
            if s.candidate.gc_fraction >= MIN_GC
            or s.regulatory.ese_density >= MIN_ESE_DENSITY
        ]
        hq_anywhere = [
            s
            for s in passing
            if s.candidate.gc_fraction >= MIN_GC
            and s.regulatory.ese_density >= MIN_ESE_DENSITY
        ]
        hq.sort(key=lambda s: s.score)
        best = hq[0] if hq else None
        hq_rate = len(hq) / len(zone) if zone else 0.0
        n_blocks = blocks_of(hq_anywhere)
        rows.append(
            {
                "exon": exon,
                "exon_length_nt": exon_length,
                "frame": "in-frame" if exon_length % 3 == 0 else "out-of-frame",
                "candidates": len(overlapping),
                "passing": len(passing),
                "pass_rate": round(len(passing) / len(overlapping), 3)
                if overlapping
                else 0.0,
                "acceptor_zone_windows": len(zone),
                "hq_zone_sites": len(hq),
                "hq_zone_rate": round(hq_rate, 3),
                "hq_zone_rate_relaxed": round(
                    len(relaxed) / len(zone) if zone else 0.0, 3
                ),
                "hq_anywhere_sites": len(hq_anywhere),
                "hq_fallback_blocks": n_blocks,
                "best_hq_name": best.name if best else "",
                "best_hq_aso": best.aso if best else "",
                "best_hq_gc": round(best.candidate.gc_fraction, 3) if best else "",
                "best_hq_ese_density": round(best.regulatory.ese_density, 3)
                if best
                else "",
                "designability": band(hq_rate, len(hq), n_blocks),
            }
        )
        print(f"exon {exon:>2}: {len(hq):>3} zone sites, {n_blocks} fallback blocks")

    rows.sort(
        key=lambda r: (
            -r["hq_zone_rate"],
            -r["hq_zone_sites"],
            -r["hq_fallback_blocks"],
            -r["pass_rate"],
        )
    )
    for i, row in enumerate(rows, start=1):
        row["skippability_rank"] = i

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="") as handle:
        handle.write(
            "# DMD exon designability ranking. Generated by "
            "scripts/build_exon_skippability.py -- do not hand-edit.\n"
            "# This ranks how many high-quality ASO target sites each exon offers.\n"
            "# It is NOT a prediction of skipping efficiency: cross-exon efficiency is\n"
            "# not predictable from the available data (negative R2 on held-out exons).\n"
            "# Rules R1-R5 and their calibration are documented in the script's docstring.\n"
        )
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {args.out} ({len(rows)} exons, {time.time() - started:.0f}s)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
