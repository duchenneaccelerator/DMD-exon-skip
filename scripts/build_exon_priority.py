#!/usr/bin/env python3
"""Build the one ranked, machine-readable table of DMD exons to prioritise.

Until now the prioritisation lived in prose (docs/exon-prioritization.md,
docs/SYNTHESIS.md) and the per-exon design numbers lived separately in
data/predictions/exon_summary.tsv. This script joins them into a single row per
exon and writes:

    data/predictions/exon_priority.tsv
    data/predictions/exon_priority.json   (same rows, for the browser view)

Inputs, all already in the repository except the last:
    data/reference/dmd_exons.tsv            exon lengths -> frame, blocks
    data/prevalence/umd_dmd_2024_table1.tsv Leckie 2024 UMD-DMD Table 1
    data/predictions/exon_summary.tsv       candidates, passing, best oligo
    data/eskip/exon_measurement_counts.tsv  see build_eskip_exon_counts.py

Provenance tagging, as the project requires. Every column is one of:
    [S] sourced    - copied from a publication or a measured database
    [C] computed   - derived here or upstream from [S] inputs by stated rule
    [E] estimate   - a judgement call, ours, arguable
The tag for each column is in COLUMN_PROVENANCE below and is emitted into the
JSON so the browser view can show it.

THE RULE THAT MUST TRAVEL WITH THIS TABLE
    `best_score_within_exon` is a rank sum computed *inside* one exon. It is
    NOT comparable between exons and no cross-exon claim may rest on it. The
    cross-exon comparable design number is `pass_rate`, because the design
    filter reads only the oligo's own sequence. Both the TSV header comment and
    the browser view say so.

Usage:
    python scripts/build_exon_priority.py [--check]
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
EXONS = ROOT / "data" / "reference" / "dmd_exons.tsv"
PREVALENCE = ROOT / "data" / "prevalence" / "umd_dmd_2024_table1.tsv"
SUMMARY = ROOT / "data" / "predictions" / "exon_summary.tsv"
ESKIP = ROOT / "data" / "eskip" / "exon_measurement_counts.tsv"
LEAD_RANKS = ROOT / "data" / "predictions" / "documented_lead_ranks.tsv"
OUT_TSV = ROOT / "data" / "predictions" / "exon_priority.tsv"
OUT_JSON = ROOT / "data" / "predictions" / "exon_priority.json"

N_EXONS = 79

# Share of UMD-DMD records that are small lesions (Leckie 2024 section 4.1),
# the same constant scripts/umd_dmd_table1.py uses. Needed to turn a
# "% of small lesions" figure into a "% of all DMD" one.
SMALL_LESION_SHARE = 0.27

# Domain bands, exactly the five rows of docs/exon-prioritization.md section 7b,
# which took them from the BMD structure-phenotype evidence in section 5.
REGIONS: list[tuple[int, int, str]] = [
    (1, 10, "ABD1 / hinge 1"),
    (11, 23, "R1-R6"),
    (24, 47, "R7-R18"),
    (48, 61, "R19-R24"),
    (62, 79, "hinge 4 / CRD / C-terminal"),
]

# Exons whose single skip is already an approved drug or a late-stage
# commercial programme; we are not going to out-compete these.
COMMERCIAL = {43, 44, 45, 46, 50, 51, 52, 53}

# The duplication programme of docs/exon-prioritization.md section 7c.
DUPLICATION = {2, 6, 7, 8}

UMBRELLA_A = set(range(17, 23))   # 17-22
UMBRELLA_B = set(range(54, 60))   # 54-59
DEFERRED_RUN = set(range(65, 71))  # 65-70, section 4

TIERS = {
    1: "1 - in-frame rod platform (R7-R18)",
    2: "2 - duplication programme",
    3: "3 - umbrella 17-22",
    4: "4 - umbrella 54-59",
    5: "5 - other in-frame single skip",
    6: "6 - other out-of-frame, needs a block",
    7: "7 - deferred on biology (CRD / C-terminal)",
    8: "- commercially established",
}

# Leads recorded in docs/SYNTHESIS.md, derived from the model FITTED ON THE
# eSkip-Finder measurements, with exons 34/35/55 held out of training. The
# repository's committed per-exon ranking (data/predictions/exon_summary.tsv)
# comes from a different ranker -- the unweighted rank-sum heuristic in
# src/dmdskip/score.py -- and the two DISAGREE. Exon 35: the heuristic's top
# candidate is H35A(+11+40); the lead to synthesise is H35A(+93+112). Both
# columns are carried so the disagreement is visible rather than resolved by
# whichever file was read last. Where they differ, the fitted-model lead is the
# documented one.
DOCUMENTED_LEADS = {
    34: "H34A(+37+56)",
    35: "H35A(+93+112)",
    55: "H55A(-1+20)",
}

NOTES = {
    2: "Taken: scAAV9.U7.ACCA, Nationwide Children's, Phase 1/2.",
    6: "Pairs with exon 7; freedom to operate not established.",
    7: "Pairs with exon 6; freedom to operate not established.",
    8: "Zero small-lesion applicability in UMD-DMD; its 3.3% is deletions + duplications. "
       "Natural history already mild, so a poor efficacy trial. Freedom to operate not established.",
    5: "In-frame, but deletion of exon 5 alone gives a severe phenotype.",
    12: "BMD cohort links exon 12 deletions to more wheelchair use.",
    23: "eSkip-Finder counts inflated: most of its rows are MOUSE Dmd exon 23 in H2K mdx cells, "
        "labelled species=human in the export.",
    34: "Co-lead with exon 35 on pass rate, but its lead overlaps its own second site by 14 nt, "
        "so it has one usable region, not two.",
    35: "Current first target. Two independent sites 32 nt apart. Held out of model training. "
        "The heuristic ranker and the fitted model disagree on the lead here; the documented lead wins.",
    55: "Validation anchor: best-covered exon in the database, held out, model recovered the right region.",
    64: "In-frame and single-ASO, but sits in the cysteine-rich domain, which cardiac data says to preserve.",
    67: "No two-exon solution; needs 66-68.",
}


def region_of(exon: int) -> str:
    for lo, hi, name in REGIONS:
        if lo <= exon <= hi:
            return name
    return ""


def minimal_block(exon: int, lengths: dict[int, int]) -> list[int]:
    """Smallest contiguous run containing `exon` whose CDS length is a multiple of 3.

    Computed, not sourced: it is the frame arithmetic, nothing more. It says a
    block restores the reading frame; it says nothing about whether the
    resulting protein works. That is the domain question, handled separately.

    Equal-sized blocks are broken in favour of the earlier start, so this can
    name a different pair from docs/exon-prioritization.md where that document
    chose between two equally small blocks on biological grounds (exon 69, for
    instance, is written up as 69&70 and comes out here as 68-69).
    """
    if lengths[exon] % 3 == 0:
        return [exon]
    for size in range(2, 9):
        for start in range(exon - size + 1, exon + 1):
            end = start + size - 1
            if start < 1 or end > N_EXONS:
                continue
            if sum(lengths[e] for e in range(start, end + 1)) % 3 == 0:
                return list(range(start, end + 1))
    return []


def tier_of(exon: int, in_frame: bool) -> int:
    if exon in COMMERCIAL:
        return 8
    if exon in DEFERRED_RUN or (62 <= exon <= 79):
        return 7
    if exon in DUPLICATION:
        return 2
    if in_frame and 24 <= exon <= 47:
        return 1
    if exon in UMBRELLA_A:
        return 3
    if exon in UMBRELLA_B:
        return 4
    if in_frame:
        return 5
    return 6


def support_of(measurements: int) -> str:
    """How much measured evidence stands behind a prediction for this exon.

    Bands are ours [E]. The point is not the band but that the number is on the
    row at all: the model was most confident exactly where it had almost no
    measurements, and a score read without this column repeats that mistake.
    """
    if measurements == 0:
        return "none"
    if measurements < 10:
        return "very thin"
    if measurements < 50:
        return "thin"
    if measurements < 150:
        return "moderate"
    return "strong"


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


COLUMN_PROVENANCE: dict[str, str] = {
    "priority_rank": "E",
    "exon": "S",
    "exon_length_nt": "S",
    "frame": "C",
    "region": "C",
    "route": "C",
    "block": "C",
    "tier": "E",
    "pct_all_dmd": "S",
    "pct_deletions": "S",
    "pct_small_lesions": "S",
    "pct_duplications": "S",
    "single_skip_pct_all_dmd": "C",
    "candidates": "C",
    "passing": "C",
    "pass_rate": "C",
    "heuristic_best_name": "C",
    "heuristic_best_aso": "C",
    "heuristic_best_score_within_exon": "C",
    "documented_lead": "C",
    "documented_lead_heuristic_rank": "C",
    "eskip_measurements": "S",
    "eskip_oligomers": "S",
    "eskip_max_skip_pct": "S",
    "support": "E",
    "notes": "E",
}
COLUMNS = list(COLUMN_PROVENANCE)

HEADER_COMMENT = [
    "# DMD exon priority table. Generated by scripts/build_exon_priority.py -- do not hand-edit.",
    "# Provenance: S=sourced, C=computed, E=estimate. Per-column tags in that script.",
    "# heuristic_best_* is the rank-sum heuristic's top candidate (src/dmdskip/score.py).",
    "#   The score is a rank sum computed INSIDE one exon: NOT comparable across exons, and no",
    "#   cross-exon claim may rest on it. pass_rate IS cross-exon comparable, because the design",
    "#   filter reads only the oligo's own sequence.",
    "# documented_lead is from the model fitted on the eSkip-Finder measurements (docs/SYNTHESIS.md).",
    "#   The two rankers DISAGREE; where they do, the documented lead is the one to synthesise.",
    "# eskip_max_skip_pct measures research effort and reporting source, not biology. Do not rank by it.",
    "# Prevalence: Leckie, Zia & Yokota 2024, Genes 15:1489, UMD-DMD Table 1, N=1,717.",
]


def build() -> list[dict[str, object]]:
    lengths = {int(r["number"]): int(r["length"]) for r in read_tsv(EXONS)}
    if sorted(lengths) != list(range(1, N_EXONS + 1)):
        raise SystemExit("dmd_exons.tsv does not cover exons 1-79")

    prevalence = {
        int(r["target"]): r
        for r in read_tsv(PREVALENCE)
        if r["target"].isdigit()
    }
    summary = {int(r["exon"]): r for r in read_tsv(SUMMARY)}
    eskip = {int(r["exon"]): r for r in read_tsv(ESKIP)}
    lead_rank = {}
    if LEAD_RANKS.exists():
        for r in read_tsv(LEAD_RANKS):
            if r["heuristic_rank"]:
                lead_rank[int(r["exon"])] = f'{r["heuristic_rank"]} of {r["of_passing_candidates"]}'



    rows: list[dict[str, object]] = []
    for exon in range(1, N_EXONS + 1):
        length = lengths[exon]
        in_frame = length % 3 == 0
        block = minimal_block(exon, lengths)
        prev = prevalence.get(exon, {})
        summ = summary.get(exon, {})
        esk = eskip.get(exon, {})

        small = prev.get("pct_small_lesions") or ""
        single_skip = ""
        if in_frame and small:
            single_skip = round(float(small) * SMALL_LESION_SHARE, 3)

        candidates = int(summ["candidates"]) if summ.get("candidates") else ""
        passing = int(summ["passing"]) if summ.get("passing") else ""
        pass_rate = round(passing / candidates, 3) if candidates else ""

        measurements = int(esk.get("measurements") or 0)

        rows.append({
            "priority_rank": 0,  # filled after sorting
            "exon": exon,
            "exon_length_nt": length,
            "frame": "in-frame" if in_frame else "out-of-frame",
            "region": region_of(exon),
            "route": "single ASO" if in_frame else (
                f"block of {len(block)}" if block else "no frame-restoring block found"
            ),
            "block": "-".join(str(e) for e in (block[:1] + block[-1:])) if len(block) > 1 else str(exon),
            "tier": TIERS[tier_of(exon, in_frame)],
            "pct_all_dmd": prev.get("pct_all") or "",
            "pct_deletions": prev.get("pct_deletions") or "",
            "pct_small_lesions": small,
            "pct_duplications": prev.get("pct_duplications") or "",
            "single_skip_pct_all_dmd": single_skip,
            "candidates": candidates,
            "passing": passing,
            "pass_rate": pass_rate,
            "heuristic_best_name": summ.get("best_name", ""),
            "heuristic_best_aso": summ.get("best_aso", ""),
            "heuristic_best_score_within_exon": round(float(summ["best_score"]), 4) if summ.get("best_score") else "",
            "documented_lead": DOCUMENTED_LEADS.get(exon, ""),
            "documented_lead_heuristic_rank": lead_rank.get(exon, ""),
            "eskip_measurements": measurements,
            "eskip_oligomers": int(esk.get("oligomers") or 0),
            "eskip_max_skip_pct": esk.get("max_reported_skip_pct") or "",
            "support": support_of(measurements),
            "notes": NOTES.get(exon, ""),
        })

    # Default ordering [E]: by tier, then by the prevalence that the tier's
    # route actually addresses -- single-skip reach for in-frame exons, the
    # all-DMD figure otherwise -- then by exon number.
    def sort_key(row: dict[str, object]) -> tuple:
        tier_index = int(str(row["tier"]).split(" ")[0]) if str(row["tier"])[0].isdigit() else 99
        reach = row["single_skip_pct_all_dmd"] or row["pct_all_dmd"] or 0
        return (tier_index, -float(reach), int(row["exon"]))

    rows.sort(key=sort_key)
    for index, row in enumerate(rows, start=1):
        row["priority_rank"] = index
    return rows


def write(rows: list[dict[str, object]]) -> None:
    OUT_TSV.parent.mkdir(parents=True, exist_ok=True)
    with OUT_TSV.open("w", newline="") as fh:
        for line in HEADER_COMMENT:
            fh.write(line + "\n")
        writer = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    payload = {
        "generated_by": "scripts/build_exon_priority.py",
        "provenance_key": {"S": "sourced", "C": "computed", "E": "estimate"},
        "column_provenance": COLUMN_PROVENANCE,
        "caveats": [line.lstrip("# ") for line in HEADER_COMMENT[2:]],
        "rows": rows,
    }
    OUT_JSON.write_text(json.dumps(payload, indent=1) + "\n")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true",
                        help="rebuild in memory and fail if the committed TSV differs")
    args = parser.parse_args()

    rows = build()
    if args.check:
        before = OUT_TSV.read_text() if OUT_TSV.exists() else ""
        write(rows)
        if OUT_TSV.read_text() != before:
            print("exon_priority.tsv is out of date; rerun scripts/build_exon_priority.py",
                  file=sys.stderr)
            raise SystemExit(1)
        print("exon_priority.tsv is up to date")
        return

    write(rows)
    tiers: dict[str, int] = {}
    for row in rows:
        tiers[str(row["tier"])] = tiers.get(str(row["tier"]), 0) + 1
    print(f"wrote {OUT_TSV} and {OUT_JSON} ({len(rows)} exons)")
    for tier in sorted(tiers):
        print(f"  {tier}: {tiers[tier]}")


if __name__ == "__main__":
    main()
