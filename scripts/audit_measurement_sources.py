#!/usr/bin/env python3
"""Audit the eSkip-Finder export against the documents it was curated from.

Two kinds of check live here.

The *computable* checks run over the export and need no external document:
how much of the corpus is duplicated across members of one patent family, how
many rows carry a sequence that cannot be found in the human DMD reference,
how many come from a different gene or species, and how much of the
"patent source dominates efficiency" effect survives conditioning on the assay
conditions the export already records.

The *document* checks are the ones that required reading the original filings.
They cannot be recomputed here, so they are recorded as a committed table of
findings (``data/provenance/source_audit_findings.tsv``) with the document,
the affected rows, and what the source actually shows. The narrative is in
``docs/eskip-source-audit.md``.

Only aggregate counts are written, never the measurements themselves.

Usage:
    python scripts/audit_measurement_sources.py --measurements DIR
    python scripts/audit_measurement_sources.py --check
"""

from __future__ import annotations

import argparse
import csv
import math
import statistics
from collections import Counter, defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
SUMMARY = REPO / "data" / "provenance" / "source_audit.tsv"
FINDINGS = REPO / "data" / "provenance" / "source_audit_findings.tsv"

# Sources whose subject is not human DMD at all. Established by reading the
# title and the assay cells of each; see docs/eskip-source-audit.md.
OFF_TARGET_SOURCES = {
    "EP/3279324": "COL7A1 (dystrophic epidermolysis bullosa), curated as DMD exons 73/74/80",
    "29246294": "mouse Dmd exon 23 in H2K mdx cells, species recorded as human",
    "US/2012/270930": "dysferlin (DYSF), curated as DMD exons 18-43 (all rows already unusable)",
}


def read_rows(measurements: Path) -> list[dict]:
    path = measurements / "eskip_measurements.tsv"
    with path.open(encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_unlocated(measurements: Path) -> dict[str, str]:
    path = measurements / "eskip_sequence_features_unlocated.tsv"
    if not path.exists():
        return {}
    with path.open(encoding="utf-8") as handle:
        return {r["aso_id"]: r["reason"] for r in csv.DictReader(handle, delimiter="\t")}


def logit(pct: float) -> float:
    p = min(max(pct, 0.05), 99.5) / 100.0
    return math.log(p / (1 - p))


def variance_explained(rows: list[dict], keys: tuple[str, ...]) -> float:
    """Fraction of variance in logit skipping absorbed by a grouping."""
    groups: dict[tuple, list[float]] = defaultdict(list)
    for row in rows:
        groups[tuple(row[k] for k in keys)].append(row["y"])
    total = statistics.pvariance([r["y"] for r in rows])
    within = sum(statistics.pvariance(v) * len(v) for v in groups.values()) / len(rows)
    return 1.0 - within / total


def two_segment(name: str) -> bool:
    """Oligo names of the form H45_-2-11_20-32 join two separate target spans."""
    parts = name.split("_")
    if len(parts) < 3:
        return False
    spans = 0
    for part in parts[1:]:
        body = part[1:] if part.startswith("-") else part
        if "-" in body and all(c.isdigit() or c == "-" for c in body):
            spans += 1
    return spans >= 2


def audit(rows: list[dict], unlocated: dict[str, str]) -> list[tuple[str, str, str]]:
    usable = [r for r in rows if r["usable"] == "yes" and r["pct_skipping"]]
    out: list[tuple[str, str, str]] = []

    def add(metric: str, value, note: str) -> None:
        out.append((metric, str(value), note))

    add("usable_valued_rows", len(usable), "denominator for every figure below")

    # --- duplication across and within sources -----------------------------
    key = lambda r: (
        r["sequence"], r["target_exon"], r["pct_skipping"],
        r["concentration_uM"], r["chemistry"],
    )
    groups: dict[tuple, list[dict]] = defaultdict(list)
    for row in usable:
        groups[key(row)].append(row)
    cross = {k: v for k, v in groups.items() if len({x["source"] for x in v}) > 1}
    cross_repeats = sum(len(v) for v in cross.values()) - len(cross)
    within = sum(len(v) - len({x["source"] for x in v}) for v in groups.values())
    add("distinct_measurements", len(groups),
        "unique (sequence, exon, value, concentration, chemistry)")
    add("cross_source_repeat_rows", cross_repeats,
        "same measurement re-counted under another family member")
    add("within_source_duplicate_rows", within,
        "identical row repeated inside one source")
    add("redundant_rows_total", cross_repeats + within,
        "rows that add no new measurement")

    # --- sequences that do not match the reference -------------------------
    unloc = [r for r in usable if r["aso_id"] in unlocated]
    gapped = [r for r in unloc if two_segment(r["oligo_name"])]
    add("rows_sequence_not_in_reference", len(unloc),
        "oligo not found in DMD within 200 nt flanks of its stated exon")
    add("rows_two_segment_oligos", len(gapped),
        "non-contiguous bipartite designs; our generator cannot express these")
    add("rows_unmatched_other", len(unloc) - len(gapped),
        "off-gene, off-species, deep intronic, or a sequence typo in the source")

    # --- material that is not human DMD ------------------------------------
    for source, why in sorted(OFF_TARGET_SOURCES.items()):
        n = sum(1 for r in usable if r["source"] == source)
        add("off_target_rows:%s" % source, n, why)

    # --- categorical table entries rendered as a measured zero -------------
    # The three UWA family filings report skipping as words, not numbers
    # ("No skipping", "Skipping to 300 nM", "Not tested"). Only the negative
    # words parse to a number, so the corpus keeps the failures from these
    # documents and discards every success. See docs/eskip-source-audit.md.
    categorical = {
        "US/2017/0009234, US/2011/046203, WO/2006/000057, EP/3808845",
        "US/2012/270925",
        "JP/2019/141073",
    }
    cat_rows = [r for r in usable if r["source"] in categorical]
    cat_zero = [r for r in cat_rows if float(r["pct_skipping"]) == 0.0]
    all_zero = [r for r in usable if float(r["pct_skipping"]) == 0.0]
    add("rows_exact_zero", len(all_zero), "usable rows recorded as exactly 0.00%")
    add("rows_from_categorical_sources", len(cat_rows),
        "usable rows from the three UWA filings that report skipping in words")
    add("rows_categorical_rendered_zero", len(cat_zero),
        "of those, the ones that are a 'No skipping' table cell turned into 0.00%")
    add("share_of_corpus_categorical_zero", "%.1f%%" % (100 * len(cat_zero) / len(usable)),
        "fraction of the whole usable corpus that is a word, not a measurement")

    # --- concentrations that are uniform across a whole source -------------
    by_source: dict[str, list[dict]] = defaultdict(list)
    for row in usable:
        by_source[row["source"]].append(row)
    uniform = [
        (s, len(v), sorted({x["concentration_uM"] for x in v})[0])
        for s, v in by_source.items()
        if len(v) >= 15 and len({x["concentration_uM"] for x in v}) == 1
    ]
    add("sources_single_concentration", len(uniform),
        "sources of >=15 rows where every row carries the same concentration")
    add("rows_single_concentration", sum(n for _, n, _ in uniform),
        "candidates for an imputed rather than a reported concentration")

    # --- does the source effect survive the recorded conditions? -----------
    model = []
    for row in usable:
        model.append({
            "y": logit(float(row["pct_skipping"])),
            "exon": row["target_exon"],
            "src": row["source"],
            "chem": row["chemistry"],
            "deliv": row["delivery"],
            "cell": row["cell_type"].strip().lower()[:40],
        })
    base = variance_explained(model, ("exon",))
    src = variance_explained(model, ("exon", "src"))
    cond = variance_explained(model, ("exon", "chem", "deliv", "cell"))
    both = variance_explained(model, ("exon", "chem", "deliv", "cell", "src"))
    add("r2_exon", "%.3f" % base, "variance in logit Skip[%] absorbed by exon alone")
    add("r2_exon_source", "%.3f" % src, "adding the reporting document")
    add("r2_exon_conditions", "%.3f" % cond, "adding chemistry, delivery and cell type")
    add("r2_exon_conditions_source", "%.3f" % both, "adding both")
    add("source_unique_r2", "%.3f" % (both - cond),
        "variance only the document identity explains")
    add("conditions_unique_r2", "%.3f" % (both - src),
        "variance only the recorded conditions explain")
    return out


def write(path: Path, header: tuple[str, ...], rows, preamble: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        for line in preamble:
            handle.write("# %s\n" % line)
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def load(path: Path) -> list[list[str]]:
    with path.open(encoding="utf-8") as handle:
        rows = [l for l in handle if not l.startswith("#")]
    return [r for r in csv.reader(rows, delimiter="\t")][1:]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--measurements", type=Path,
                        help="directory holding the eSkip-Finder export")
    parser.add_argument("--check", action="store_true",
                        help="verify the committed summary is reproducible")
    args = parser.parse_args()

    if not args.measurements:
        if not args.check:
            parser.error("give --measurements DIR, or --check")
        # Without the export there is nothing to recompute; confirm the
        # committed tables are present and well formed. This is what lets CI
        # run while the export itself stays out of the repository.
        for path in (SUMMARY, FINDINGS):
            if not path.exists():
                print("missing %s" % path)
                return 1
            if not load(path):
                print("empty %s" % path)
                return 1
        print("audit tables present and parseable (export absent, nothing recomputed)")
        return 0

    rows = read_rows(args.measurements)
    unlocated = read_unlocated(args.measurements)
    result = audit(rows, unlocated)

    if args.check:
        committed = {r[0]: r[1] for r in load(SUMMARY)}
        bad = [(m, v, committed.get(m)) for m, v, _ in result if committed.get(m) != v]
        for metric, got, want in bad:
            print("%s: computed %s, committed %s" % (metric, got, want))
        print("%d of %d metrics match" % (len(result) - len(bad), len(result)))
        return 1 if bad else 0

    write(
        SUMMARY,
        ("metric", "value", "note"),
        result,
        [
            "Audit of the eSkip-Finder export against the documents behind it.",
            "Generated by scripts/audit_measurement_sources.py -- do not hand-edit.",
            "Aggregate counts only; the measurements are not redistributable.",
            "The document-level findings are in source_audit_findings.tsv and",
            "the narrative is in docs/eskip-source-audit.md.",
        ],
    )
    for metric, value, note in result:
        print("%-34s %-10s %s" % (metric, value, note))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
