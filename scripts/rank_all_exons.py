#!/usr/bin/env python3
"""Rank candidate skipping ASOs for every DMD exon.

Writes a ranked table of the best-scoring candidates per exon, plus a
per-exon summary. This is the in silico shortlist the project is for: one
ranked list of skip predictions for each of the 79 exons, not only the
clinically established hotspots.

Scores are rank sums computed *within* an exon, so they compare candidates
inside one exon and say nothing about which exon is the easier target. See
src/dmdskip/score.py for why they are unweighted.

Usage:
    python scripts/rank_all_exons.py [--top 20] [--lengths 20,25,30]
                                     [--exons 45,51,53] [--out-dir DIR]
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

COLUMNS = [
    "exon",
    "within_exon_rank",
    "name",
    "aso",
    "length",
    "gc",
    "binding_energy",
    "opening_energy",
    "duplex_energy",
    "self_energy",
    "homodimer_energy",
    "esr_sum",
    "ese_density",
    "ess_density",
    "max_site_prob",
    "covers_acceptor",
    "covers_donor",
    "rank_binding",
    "rank_ese",
    "rank_position",
    "rank_splice",
    "acceptor_distance",
    "score",
    "passes",
    "flags",
]


def parse_int_list(text: str) -> tuple[int, ...]:
    return tuple(int(part) for part in text.split(",") if part.strip())


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--top", type=int, default=20, help="candidates kept per exon")
    parser.add_argument(
        "--lengths",
        default="20,21,22,25,30",
        help="comma-separated ASO lengths; the default spans the approved drugs",
    )
    parser.add_argument("--exons", default=None, help="comma-separated; default all")
    parser.add_argument("--region", default="all", choices=["exon", "acceptor", "donor", "all"])
    parser.add_argument("--intron-reach", type=int, default=30)
    parser.add_argument("--out-dir", type=Path, default=None)
    parser.add_argument(
        "--include-filtered",
        action="store_true",
        help="keep candidates that raised a design flag",
    )
    args = parser.parse_args()

    out_dir = args.out_dir or (Path(__file__).resolve().parents[1] / "data" / "predictions")
    out_dir.mkdir(parents=True, exist_ok=True)

    genome = load_genome()
    exons = parse_int_list(args.exons) if args.exons else tuple(genome.exon_numbers)
    lengths = parse_int_list(args.lengths)

    ranked_path = out_dir / "ranked_candidates.tsv"
    summary_path = out_dir / "exon_summary.tsv"

    started = time.time()
    summary_rows = []

    with ranked_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, delimiter="\t")
        writer.writeheader()

        for position, exon in enumerate(exons, start=1):
            scored = score_exon(
                genome,
                exon,
                lengths=lengths,
                region=args.region,
                intron_reach=args.intron_reach,
            )
            kept = scored if args.include_filtered else [s for s in scored if s.passes]
            top = kept[: args.top]

            for rank, item in enumerate(top, start=1):
                row = item.as_row()
                row["within_exon_rank"] = rank
                writer.writerow(row)

            context = genome.exon_context(exon)
            summary_rows.append(
                {
                    "exon": exon,
                    "exon_length": context.exon_length,
                    "candidates": len(scored),
                    "passing": sum(1 for s in scored if s.passes),
                    "reported": len(top),
                    "best_name": top[0].name if top else "",
                    "best_aso": top[0].aso if top else "",
                    "best_score": top[0].score if top else "",
                }
            )

            print(
                f"[{position:2d}/{len(exons)}] exon {exon:2d}: "
                f"{len(scored):4d} candidates, {len(top)} reported",
                file=sys.stderr,
            )

    with summary_path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "exon",
                "exon_length",
                "candidates",
                "passing",
                "reported",
                "best_name",
                "best_aso",
                "best_score",
            ],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(summary_rows)

    elapsed = time.time() - started
    total = sum(row["reported"] for row in summary_rows)
    print(
        f"\n{total} candidates across {len(exons)} exons in {elapsed:.1f}s",
        file=sys.stderr,
    )
    print(f"wrote {ranked_path}", file=sys.stderr)
    print(f"wrote {summary_path}", file=sys.stderr)
    print(
        "\nReminder: these are in silico predictions from a rank-sum heuristic\n"
        "whose terms correlate with measured skipping at rho 0.287. Ranks compare\n"
        "candidates within an exon and within a length, never across exons.\n"
        "A shortlist worth testing, not a predictor worth trusting.",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
