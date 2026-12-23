#!/usr/bin/env python3
"""Find where the documented lead sequences rank under THIS repo's heuristic.

The lead sequences in docs/SYNTHESIS.md came from the model fitted on the
eSkip-Finder measurements. The ranker committed in this repository is a
different thing: the unweighted rank sum in src/dmdskip/score.py. This script
scores every candidate window in each exon that has a documented lead and
records where that lead lands, writing:

    data/predictions/documented_lead_ranks.tsv

The answer is not "near the top". That is the point of running it: the two
rankers are not variations on one ordering, and a table that showed only the
heuristic's best candidate would hide that completely.

Reads the committed genomic reference; to refetch it from NCBI:
    python scripts/build_sequences.py

Usage:
    python scripts/locate_documented_leads.py
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from dmdskip.score import score_exon  # noqa: E402
from dmdskip.sequence import load_genome  # noqa: E402

OUT = ROOT / "data" / "predictions" / "documented_lead_ranks.tsv"

# score_exon's own default is a single length, 25 nt. Leave it alone and the
# 20-mer leads cannot be generated at all, and the script reports "not
# generated" for a sequence that is simply outside the search. These are the
# CLI defaults of scripts/rank_all_exons.py, which is what produced the ranked
# table this is compared against.
LENGTHS = (20, 21, 22, 25, 30)
REGION = "all"
INTRON_REACH = 30

# Keep in step with DOCUMENTED_LEADS in scripts/build_exon_priority.py.
LEADS = {
    34: "H34A(+37+56)",
    35: "H35A(+93+112)",
    55: "H55A(-1+20)",
}


def main() -> None:
    genome = load_genome()
    rows = []
    for exon in sorted(LEADS):
        lead = LEADS[exon]
        scored = score_exon(genome, exon, lengths=LENGTHS, region=REGION,
                             intron_reach=INTRON_REACH)
        ranked = [c for c in scored if c.passes]
        position = ""
        passes = ""
        for index, candidate in enumerate(ranked, start=1):
            if candidate.name == lead:
                position = index
                passes = "yes"
                break
        else:
            for candidate in scored:
                if candidate.name == lead:
                    passes = "no"
                    break
        rows.append({
            "exon": exon,
            "documented_lead": lead,
            "heuristic_rank": position,
            "of_passing_candidates": len(ranked),
            "passes_design_filter": passes or "not generated",
        })
        print(f"exon {exon}: {lead} ranks {position or '-'} of {len(ranked)} passing candidates")

    with OUT.open("w", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=["exon", "documented_lead", "heuristic_rank",
                        "of_passing_candidates", "passes_design_filter"],
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
