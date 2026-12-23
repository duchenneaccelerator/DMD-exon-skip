#!/usr/bin/env python3
"""Check the exon designability ranking against everything that can test it.

Prints every number quoted in docs/exon-skippability.md, so none of them is
hand-copied. Four checks:

1. Strict vs relaxed rules -- does the ranking survive loosening the thresholds?
2. The ranking vs measured per-exon skipping in the eSkip-Finder export, with
   the two confounds (exon number, measurement count) measured alongside, so
   the reader can see whether any apparent signal is research effort.
3. The four approved drugs against the five rules.
4. The project's two documented lead oligomers against the same rules.

The measurement export is NOT in the repo (licence: not redistributable until
the eSkip-Finder authors reply). Point --measurements at it; checks 2 is
skipped when it is absent.

Usage:
    python scripts/validate_exon_skippability.py \
        --measurements /mnt/project-files/sequences/eskip
"""

from __future__ import annotations

import argparse
import csv
import statistics as st
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from dmdskip.score import score_exon  # noqa: E402
from dmdskip.sequence import load_genome  # noqa: E402

APPROVED = {
    51: ("eteplirsen", "H51A(+66+95)"),
    45: ("casimersen", "H45A(-3+19)"),
    53: ("golodirsen", "H53A(+36+60)"),
}
APPROVED_EXTRA = {53: ("viltolarsen", "H53A(+36+56)")}
LEADS = {35: "H35A(+93+112)", 34: "H34A(+37+56)"}

MIN_GC = 0.45
MIN_ESE = 0.40
MAX_REL_START = 0.20
UPSTREAM_REACH = 10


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


def read_table(path: Path) -> list[dict[str, str]]:
    with path.open() as handle:
        lines = [line for line in handle if not line.startswith("#")]
    return list(csv.DictReader(lines, delimiter="\t"))


def audit_sites(genome, exon: int, wanted: dict[str, str]) -> None:
    context = genome.exon_context(exon)
    length = context.exon_end - context.exon_start
    for scored in score_exon(genome, exon, lengths=(20, 21, 22, 25, 30), region="all"):
        if scored.name not in wanted:
            continue
        offset = scored.candidate.offset - context.exon_start
        in_zone = -UPSTREAM_REACH <= offset <= MAX_REL_START * length
        gc = scored.candidate.gc_fraction
        ese = scored.regulatory.ese_density
        verdict = [
            "R1 filter" if scored.passes else "R1 FAIL",
            "R3 zone" if in_zone else f"R3 FAIL ({offset:+d} nt, {offset / length:+.2f})",
            f"R4 GC {gc:.3f}" + ("" if gc >= MIN_GC else " FAIL"),
            f"R5 ESE {ese:.3f}" + ("" if ese >= MIN_ESE else " FAIL"),
        ]
        print(f"  {wanted[scored.name]:12s} {scored.name:14s} " + " | ".join(verdict))


def measured_response(directory: Path) -> dict[int, tuple[float, int]]:
    """Per-exon mean within-source rank of measured skipping."""
    features = {
        row["aso_id"]: row
        for row in csv.DictReader(
            (directory / "eskip_sequence_features.tsv").open(), delimiter="\t"
        )
    }
    rows = []
    for row in csv.DictReader(
        (directory / "eskip_measurements.tsv").open(), delimiter="\t"
    ):
        if row["usable"].lower() not in {"true", "1", "yes"}:
            continue
        if row["species"].lower() != "human" or row["aso_id"] not in features:
            continue
        try:
            rows.append(
                (row["source"], int(row["target_exon"]), float(row["pct_skipping"]))
            )
        except ValueError:
            continue
    by_source = defaultdict(list)
    for source, exon, pct in rows:
        by_source[source].append((exon, pct))
    per_exon = defaultdict(list)
    for source, group in by_source.items():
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


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--table", default="data/predictions/exon_skippability.tsv", type=Path
    )
    parser.add_argument("--measurements", type=Path, default=None)
    args = parser.parse_args()

    table = read_table(args.table)
    strict = [float(row["hq_zone_rate"]) for row in table]
    relaxed = [float(row["hq_zone_rate_relaxed"]) for row in table]
    print("1. strict vs relaxed thresholds")
    print(f"   Spearman over all {len(table)} exons: {spearman(strict, relaxed):+.3f}")
    zero = sum(1 for value in strict if value == 0)
    print(f"   exons with no high-quality site in the acceptor zone: {zero}")

    if args.measurements:
        print("\n2. ranking vs measured per-exon skipping")
        response = measured_response(args.measurements)
        pairs = [
            (int(row["exon"]), float(row["hq_zone_rate"]))
            for row in table
            if int(row["exon"]) in response
        ]
        index = [value for _, value in pairs]
        observed = [response[exon][0] for exon, _ in pairs]
        counts = [float(response[exon][1]) for exon, _ in pairs]
        numbers = [float(exon) for exon, _ in pairs]
        print(f"   exons with >= 5 measurements: {len(pairs)}")
        print(f"   rho(designability, measured response): {spearman(index, observed):+.3f}")
        print(f"   rho(exon number,    measured response): {spearman(numbers, observed):+.3f}")
        print(f"   rho(measurement count, measured response): {spearman(counts, observed):+.3f}")
        print("   The last two are confounds, not findings: the hotspot exons")
        print("   carry hundreds of measurements and the rest carry five.")
        rab = spearman(index, observed)
        rac = spearman(index, numbers)
        rbc = spearman(observed, numbers)
        partial = (rab - rac * rbc) / (((1 - rac**2) * (1 - rbc**2)) ** 0.5)
        print(f"   partial rho(designability, measured | exon number): {partial:+.3f}")
        print("   i.e. nothing. The designability index does not predict measured")
        print("   skipping across exons, and is not offered as doing so.")
        all_index = [float(row["hq_zone_rate"]) for row in table]
        print(
            "   independence checks: rho(index, exon number) "
            f"{spearman([float(row['exon']) for row in table], all_index):+.3f}, "
            "rho(index, exon length) "
            f"{spearman([float(row['exon_length_nt']) for row in table], all_index):+.3f}, "
            "rho(index, filter pass rate) "
            f"{spearman([float(row['pass_rate']) for row in table], all_index):+.3f}"
        )
    else:
        print("\n2. skipped (no --measurements directory given)")

    genome = load_genome()
    print("\n3. the four approved drugs against the five rules")
    for exon, (name, site) in APPROVED.items():
        wanted = {site: name}
        if exon in APPROVED_EXTRA:
            extra_name, extra_site = APPROVED_EXTRA[exon]
            wanted[extra_site] = extra_name
        audit_sites(genome, exon, wanted)

    print("\n4. the project's documented leads against the same rules")
    for exon, site in LEADS.items():
        audit_sites(genome, exon, {site: f"exon {exon} lead"})
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
