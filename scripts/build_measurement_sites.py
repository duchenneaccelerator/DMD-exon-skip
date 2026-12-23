#!/usr/bin/env python3
"""Derive the per-site measurement tables the report and the dashboard read.

The eSkip-Finder export is NOT in this repository: it carries no licence and
was exported by the project owner as a user of the site, which gives us no
redistribution rights (docs/eskip-data.md). Derived statistics are fine to
publish, and that is what this script writes. No oligo sequence leaves the
export -- only its coordinate name, its features, and aggregate skipping.

    data/eskip/measured_sites.tsv     one row per located oligomer per exon
    data/eskip/feature_profile.tsv    binned feature vs skipping, blocked
    data/eskip/source_effect.tsv      the same oligomer, split by who reported it

Both are read by scripts/build_figures.py and scripts/build_exon_page.py, so
every figure and the dashboard are reproducible from a clean clone even
though the export is not.

What the two tables mean, and what they do not:

* `median_skip_pct` in measured_sites.tsv pools measurements of ONE oligomer
  across filings, and the same oligomer is reported from 0.06% to 90.50%
  depending on which document reports it. It is there to show WHERE the evidence is and how
  wide its spread is, never to rank two oligomers against each other. The
  spread columns ship with it so the width is visible.
* feature_profile.tsv is the blocked view: every measurement is scored as its
  normalised rank inside a matched block of (source, exon, chemistry, oligo
  length, concentration, delivery, cell type), so a bin mean above 0.5 means
  sites in that bin beat their own block-mates under identical conditions.
  That is the only comparison in this project that survives the source
  confound, and it is ordinal -- it carries no percentage scale.

Usage:
    python scripts/build_measurement_sites.py --measurements DIR
"""

from __future__ import annotations

import argparse
import csv
import statistics as st
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from dmdskip.stats import ranks  # noqa: E402
from dmdskip.reference import load_transcript  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
SITES_OUT = ROOT / "data" / "eskip" / "measured_sites.tsv"
PROFILE_OUT = ROOT / "data" / "eskip" / "feature_profile.tsv"
SOURCE_OUT = ROOT / "data" / "eskip" / "source_effect.tsv"

# An oligomer has to be reported by at least this many separate filings before
# its spread says anything about the corpus rather than about one experiment.
MIN_SOURCES = 3

MIN_BLOCK = 4

SITE_HEADER = [
    "exon",
    "aso_id",
    "site_name",
    "exon_offset",
    "length",
    "rel_pos",
    "gc",
    "ese_density",
    "chemistry",
    "n_measurements",
    "n_sources",
    "median_skip_pct",
    "min_skip_pct",
    "max_skip_pct",
]

SOURCE_HEADER = [
    "exon",
    "site_name",
    "aso_id",
    "source",
    "assignee",
    "n_measurements",
    "min_skip_pct",
    "median_skip_pct",
    "max_skip_pct",
]

PROFILE_HEADER = [
    "feature",
    "bin_low",
    "bin_high",
    "n",
    "mean_within_block_rank",
    "median_skip_pct",
]

BINS = {
    "rel_pos": [-0.2, 0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2],
    "gc": [0.0, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.70, 1.01],
    "ese_density": [0.0, 0.2, 0.3, 0.4, 0.5, 0.6, 1.01],
}
# Oligo length is deliberately absent. It is part of the block key, so it is
# held constant inside every block and its within-block rank is 0.5 by
# construction -- a binned profile of it would look like a flat null and would
# be an artefact of the method, not a result. The length effect is estimated
# separately, across blocks and per chemistry, by scripts/analyse_length_effect.py.


def load(directory: Path) -> list[dict]:
    """Usable human measurements joined to the features of their oligomer."""
    features = {
        row["aso_id"]: row
        for row in csv.DictReader(
            (directory / "eskip_sequence_features.tsv").open(), delimiter="\t"
        )
    }
    exon_length = {str(exon.number): exon.length for exon in load_transcript().exons}

    rows = []
    for row in csv.DictReader(
        (directory / "eskip_measurements.tsv").open(), delimiter="\t"
    ):
        if row["usable"].lower() not in {"true", "1", "yes"}:
            continue
        if row["species"].lower() != "human":
            continue
        feature = features.get(row["aso_id"])
        length = exon_length.get(row["target_exon"])
        if feature is None or length is None:
            continue
        try:
            rows.append(
                {
                    "exon": int(row["target_exon"]),
                    "aso_id": row["aso_id"],
                    "site_name": feature["site_name"],
                    "exon_offset": int(float(feature["exon_offset"])),
                    "length": int(float(feature["length"])),
                    "rel_pos": float(feature["exon_offset"]) / length,
                    "gc": float(feature["gc"]),
                    "ese_density": float(feature["ese_density"]),
                    "chemistry": row["chemistry"],
                    "source": row["source"],
                    "assignee": row.get("assignee", ""),
                    "pct": float(row["pct_skipping"]),
                    "block": (
                        row["source"],
                        row["target_exon"],
                        row["chemistry"],
                        row["length"],
                        row["concentration_uM"],
                        row["delivery"],
                        row["cell_type"],
                    ),
                }
            )
        except ValueError:
            continue
    return rows


def site_table(rows: list[dict]) -> list[dict]:
    groups: dict[tuple[int, str], list[dict]] = defaultdict(list)
    for row in rows:
        groups[(row["exon"], row["aso_id"])].append(row)

    out = []
    for (exon, aso_id), group in groups.items():
        head = group[0]
        chemistries = sorted({row["chemistry"] for row in group if row["chemistry"]})
        pcts = [row["pct"] for row in group]
        out.append(
            {
                "exon": exon,
                "aso_id": aso_id,
                "site_name": head["site_name"],
                "exon_offset": head["exon_offset"],
                "length": head["length"],
                "rel_pos": round(head["rel_pos"], 4),
                "gc": round(head["gc"], 4),
                "ese_density": round(head["ese_density"], 4),
                "chemistry": ";".join(chemistries),
                "n_measurements": len(group),
                "n_sources": len({row["source"] for row in group}),
                "median_skip_pct": round(st.median(pcts), 2),
                "min_skip_pct": round(min(pcts), 2),
                "max_skip_pct": round(max(pcts), 2),
            }
        )
    out.sort(key=lambda row: (row["exon"], row["exon_offset"], row["length"]))
    return out


def source_effect_table(rows: list[dict]) -> list[dict]:
    """Per-filing skipping for every oligomer that several filings report.

    This is the project's largest confound made visible. Nothing is averaged
    across filings here: each row is one filing's own account of one oligomer.
    """
    by_oligo: dict[str, list[dict]] = defaultdict(list)
    for row in rows:
        by_oligo[row["aso_id"]].append(row)

    out = []
    for group in by_oligo.values():
        by_source: dict[str, list[dict]] = defaultdict(list)
        for row in group:
            by_source[row["source"]].append(row)
        if len(by_source) < MIN_SOURCES:
            continue
        head = group[0]
        for source, members in by_source.items():
            pcts = [row["pct"] for row in members]
            assignees = sorted({row["assignee"] for row in members if row["assignee"]})
            out.append(
                {
                    "exon": head["exon"],
                    "site_name": head["site_name"],
                    "aso_id": head["aso_id"],
                    "source": source,
                    "assignee": "; ".join(assignees),
                    "n_measurements": len(members),
                    "min_skip_pct": round(min(pcts), 2),
                    "median_skip_pct": round(st.median(pcts), 2),
                    "max_skip_pct": round(max(pcts), 2),
                }
            )
    out.sort(key=lambda row: (row["exon"], row["site_name"], -row["median_skip_pct"]))
    return out


def blocked(rows: list[dict]) -> list[dict]:
    """Normalised rank of each measurement inside its own matched block."""
    groups: dict[tuple, list[dict]] = defaultdict(list)
    for row in rows:
        groups[row["block"]].append(row)
    out = []
    for group in groups.values():
        if len(group) < MIN_BLOCK:
            continue
        positions = ranks([item["pct"] for item in group])
        for row, position in zip(group, positions):
            row["rank"] = position / (len(group) - 1)
            out.append(row)
    return out


def profile_table(matched: list[dict]) -> list[dict]:
    out = []
    for feature, edges in BINS.items():
        for low, high in zip(edges, edges[1:]):
            group = [row for row in matched if low <= row[feature] < high]
            if len(group) < 10:
                continue
            out.append(
                {
                    "feature": feature,
                    "bin_low": low,
                    "bin_high": high,
                    "n": len(group),
                    "mean_within_block_rank": round(
                        st.mean(row["rank"] for row in group), 4
                    ),
                    "median_skip_pct": round(
                        st.median(row["pct"] for row in group), 2
                    ),
                }
            )
    return out


def write(path: Path, header: list[str], rows: list[dict], preamble: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as fh:
        for line in preamble:
            fh.write(f"# {line}\n")
        writer = csv.DictWriter(fh, fieldnames=header, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {path} ({len(rows)} rows)")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--measurements",
        type=Path,
        required=True,
        help="directory holding eskip_measurements.tsv and eskip_sequence_features.tsv",
    )
    args = parser.parse_args()

    rows = load(args.measurements)
    print(f"usable human measurements with located features: {len(rows)}")

    sites = site_table(rows)
    write(
        SITES_OUT,
        SITE_HEADER,
        sites,
        [
            "Measured ASO sites in DMD, derived from the eSkip-Finder export.",
            "Generated by scripts/build_measurement_sites.py -- do not hand-edit.\n# Built on the CORRECTED corpus: the source audit's exclusions applied by\n# scripts/build_corrected_measurements.py, 4,058 usable valued rows of 5,021.\n# docs/eskip-source-audit.md, docs/corrected-corpus-rerun.md.",
            "Aggregates only: no oligo sequence is reproduced here.",
            "median_skip_pct pools filings and IS NOT comparable between oligomers;",
            "min/max ship with it so the source spread stays visible. Use it to see",
            "where the evidence sits, never to rank two sites against each other.",
        ],
    )

    write(
        SOURCE_OUT,
        SOURCE_HEADER,
        source_effect_table(rows),
        [
            f"Oligomers reported by {MIN_SOURCES} or more separate filings, split by filing.",
            "Generated by scripts/build_measurement_sites.py -- do not hand-edit.\n# Built on the CORRECTED corpus: the source audit's exclusions applied by\n# scripts/build_corrected_measurements.py, 4,058 usable valued rows of 5,021.\n# docs/eskip-source-audit.md, docs/corrected-corpus-rerun.md.",
            "Nothing is averaged across filings: each row is one filing's own account",
            "of one oligomer. The spread between rows for the same site_name is larger",
            "than any sequence feature we measured. It is NOT an authorship effect: the",
            "reporting document and the recorded conditions explain the same variance and",
            "cannot be separated, and the corpus records no assay and no time point.",
        ],
    )

    matched = blocked(rows)
    print(f"inside matched blocks of >= {MIN_BLOCK}: {len(matched)}")
    write(
        PROFILE_OUT,
        PROFILE_HEADER,
        profile_table(matched),
        [
            "Feature vs measured skipping, inside matched blocks of",
            "(source, exon, chemistry, oligo length, concentration, delivery, cell type).",
            "Generated by scripts/build_measurement_sites.py -- do not hand-edit.\n# Built on the CORRECTED corpus: the source audit's exclusions applied by\n# scripts/build_corrected_measurements.py, 4,058 usable valued rows of 5,021.\n# docs/eskip-source-audit.md, docs/corrected-corpus-rerun.md.",
            "mean_within_block_rank is 0-1; above 0.5 means that bin beats its own",
            "block-mates under identical conditions. It is ordinal and has no",
            "percentage scale. median_skip_pct is shown for orientation only and is",
            "pooled across filings, which is the project's largest known confound.",
        ],
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
