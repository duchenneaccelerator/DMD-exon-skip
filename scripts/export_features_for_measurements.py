#!/usr/bin/env python3
"""Emit sequence-derived features for every oligomer in the measurement table.

Keyed on aso_id so it joins straight onto eskip_measurements.tsv. One row per
distinct (aso_id, target_exon) pair rather than per measurement, because the
features depend only on the sequence and where it binds - not on the assay,
the dose or who filed the patent.

An oligomer that cannot be located in its stated exon is reported in the
unlocated file with a reason, rather than silently dropped.

Usage:
    python scripts/export_features_for_measurements.py
        [--table PATH] [--out PATH] [--flank 200]
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from dmdskip.features import regulatory  # noqa: E402
from dmdskip.features.accessibility import (  # noqa: E402
    AccessibilityScanner,
    features_for as accessibility_for,
)
from dmdskip.features.splicesite import SpliceSiteScanner, torch  # noqa: E402
from dmdskip.sequence import load_genome, reverse_complement  # noqa: E402

DEFAULT_TABLE = Path("/mnt/project-files/sequences/eskip/eskip_measurements.tsv")
DEFAULT_OUT = Path("/mnt/project-files/sequences/eskip/eskip_sequence_features.tsv")

COLUMNS = [
    "aso_id",
    "target_exon",
    "length",
    "site_name",
    "exon_offset",
    "gc",
    "opening_energy",
    "duplex_energy",
    "binding_energy",
    "self_energy",
    "homodimer_energy",
    "esr_sum",
    "esr_mean",
    "ese_density",
    "ess_density",
    "ese_sum",
    "ess_sum",
    "max_site_prob",
    "mean_site_prob",
    "covers_acceptor",
    "covers_donor",
    "exon_acceptor_prob",
    "exon_donor_prob",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table", type=Path, default=DEFAULT_TABLE)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--flank", type=int, default=200)
    parser.add_argument("--no-splice", action="store_true")
    args = parser.parse_args()

    if not args.table.exists():
        raise SystemExit(f"measurement table not found at {args.table}")

    with args.table.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))

    # Collapse to distinct oligomer/exon pairs; features do not vary by assay.
    pairs: dict[tuple[str, int], str] = {}
    for row in rows:
        sequence = (row.get("sequence") or "").upper().replace("U", "T")
        try:
            exon = int(row["target_exon"])
        except (TypeError, ValueError, KeyError):
            continue
        if not sequence or not row.get("aso_id"):
            continue
        pairs.setdefault((row["aso_id"], exon), sequence)

    print(f"{len(rows)} rows -> {len(pairs)} distinct (aso_id, exon) pairs",
          file=sys.stderr)

    genome = load_genome()
    use_splice = torch is not None and not args.no_splice
    scanners: dict[int, tuple] = {}

    out_rows = []
    unlocated = []

    for (aso_id, exon), sequence in sorted(pairs.items()):
        if exon not in genome.exon_numbers:
            unlocated.append((aso_id, exon, sequence, "exon not in reference"))
            continue

        if exon not in scanners:
            context = genome.exon_context(exon, flank=args.flank)
            splice = None
            if use_splice:
                try:
                    splice = SpliceSiteScanner(genome, exon, flank=args.flank)
                except Exception as exc:  # pragma: no cover
                    print(f"  splice scan failed for exon {exon}: {exc}",
                          file=sys.stderr)
            scanners[exon] = (context, AccessibilityScanner(context.sequence), splice)
            print(f"  exon {exon} ready", file=sys.stderr)

        context, accessibility, splice = scanners[exon]
        target = reverse_complement(sequence)
        offset = context.sequence.find(target)
        if offset < 0:
            unlocated.append(
                (aso_id, exon, sequence, f"not found within {args.flank} nt flanks")
            )
            continue

        acc = accessibility_for(accessibility, offset, sequence, target)
        reg = regulatory.features_for(target)
        gc = sum(1 for b in sequence if b in "GC") / len(sequence)

        record = {
            "aso_id": aso_id,
            "target_exon": exon,
            "length": len(sequence),
            "site_name": context.describe_site(offset, len(sequence)),
            "exon_offset": context.to_exon_relative(offset),
            "gc": round(gc, 4),
            "opening_energy": round(acc.opening_energy, 4),
            "duplex_energy": round(acc.duplex_energy, 4),
            "binding_energy": round(acc.binding_energy, 4),
            "self_energy": round(acc.self_energy, 4),
            "homodimer_energy": round(acc.homodimer_energy, 4),
            "esr_sum": round(reg.esr_sum, 4),
            "esr_mean": round(reg.esr_mean, 5),
            "ese_density": round(reg.ese_density, 4),
            "ess_density": round(reg.ess_density, 4),
            "ese_sum": round(reg.ese_sum, 4),
            "ess_sum": round(reg.ess_sum, 4),
        }
        if splice is not None:
            site = splice.features_for(offset, len(target))
            strength = splice.exon_strength()
            record.update(
                {
                    "max_site_prob": round(site.max_site_prob, 5),
                    "mean_site_prob": round(site.mean_site_prob, 5),
                    "covers_acceptor": int(site.covers_acceptor),
                    "covers_donor": int(site.covers_donor),
                    "exon_acceptor_prob": round(strength.acceptor_prob, 5),
                    "exon_donor_prob": round(strength.donor_prob, 5),
                }
            )
        else:
            for column in COLUMNS[-6:]:
                record[column] = ""
        out_rows.append(record)

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, delimiter="\t")
        writer.writeheader()
        writer.writerows(out_rows)

    if unlocated:
        unlocated_path = args.out.with_name(args.out.stem + "_unlocated.tsv")
        with unlocated_path.open("w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(["aso_id", "target_exon", "sequence", "reason"])
            writer.writerows(unlocated)
        print(f"wrote {unlocated_path} ({len(unlocated)} unlocated)", file=sys.stderr)

    print(f"wrote {args.out} ({len(out_rows)} rows)", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
