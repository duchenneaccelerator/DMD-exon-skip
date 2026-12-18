#!/usr/bin/env python3
"""Build data/reference/dmd_exons.tsv from the NCBI RefSeq record for DMD.

Fetches NM_004006 (Dp427m, the canonical muscle dystrophin transcript) from
NCBI E-utilities and writes one row per exon with its CDS-only length, which is
what the frame arithmetic needs.

RefSeq is used rather than Ensembl because NM_004006 is the reference that
clinical DMD variant reporting and the Leiden LOVD database are expressed
against, so our exon numbering matches the deletions we will be handed.

Coordinates in the record are transcript coordinates (it is an mRNA entry), so
intersecting each exon with the CDS span is straightforward: no strand or
intron arithmetic is involved.

Usage:
    python scripts/build_reference.py [--accession NM_004006.3] [--out PATH]
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
DEFAULT_ACCESSION = "NM_004006.3"
USER_AGENT = "dmdskip-reference-builder/0.1"
TIMEOUT = 90

# Dp427m: 3685 amino acids, so 3685 * 3 + 3 (stop codon).
EXPECTED_CDS_LENGTH = 11058
EXPECTED_EXONS = 79

FEATURE_RE = re.compile(r"^ {5}(\w+)\s+(.+)$")
SPAN_RE = re.compile(r"^<?(\d+)\.\.>?(\d+)$")


def fetch_genbank(accession: str) -> str:
    query = urllib.parse.urlencode(
        {"db": "nuccore", "id": accession, "rettype": "gb", "retmode": "text"}
    )
    url = f"{EUTILS}?{query}"
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    try:
        with urllib.request.urlopen(request, timeout=TIMEOUT) as response:
            return response.read().decode()
    except urllib.error.HTTPError as exc:
        raise SystemExit(f"NCBI returned HTTP {exc.code} for {accession}") from exc
    except urllib.error.URLError as exc:
        raise SystemExit(
            f"could not reach NCBI: {exc.reason}. "
            "eutils.ncbi.nlm.nih.gov may not be reachable from this environment."
        ) from exc


def parse_features(record: str) -> tuple[tuple[int, int], list[tuple[int, int]]]:
    """Return the CDS span and the ordered exon spans, in transcript coordinates."""
    cds: tuple[int, int] | None = None
    exons: list[tuple[int, int]] = []

    in_features = False
    for line in record.splitlines():
        if line.startswith("FEATURES"):
            in_features = True
            continue
        if not in_features:
            continue
        if line.startswith("ORIGIN"):
            break

        match = FEATURE_RE.match(line)
        if not match:
            continue
        kind, location = match.group(1), match.group(2).strip()

        span = SPAN_RE.match(location)
        if not span:
            continue
        start, end = int(span.group(1)), int(span.group(2))

        if kind == "CDS" and cds is None:
            cds = (start, end)
        elif kind == "exon":
            exons.append((start, end))

    if cds is None:
        raise SystemExit("no CDS feature found in the record")
    if not exons:
        raise SystemExit("no exon features found in the record")
    return cds, exons


def coding_rows(
    cds: tuple[int, int], exons: list[tuple[int, int]]
) -> list[dict[str, object]]:
    """Trim each exon to its coding portion.

    Exons wholly inside a UTR drop out entirely. The exons carrying the start
    and stop codons are trimmed, because UTR nucleotides do not participate in
    the reading frame. Exon numbering follows the record's order and is kept
    even for exons that contribute no coding sequence, so that the numbers
    still line up with clinically reported exon numbers.
    """
    cds_start, cds_end = cds
    rows: list[dict[str, object]] = []
    for index, (start, end) in enumerate(exons, start=1):
        coding_start = max(start, cds_start)
        coding_end = min(end, cds_end)
        length = max(0, coding_end - coding_start + 1)
        rows.append(
            {
                "number": index,
                "length": length,
                "start": start,
                "end": end,
                "phase": "NA",
            }
        )
    return rows


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--accession", default=DEFAULT_ACCESSION)
    parser.add_argument("--out", type=Path, default=None)
    args = parser.parse_args()

    out = args.out or (
        Path(__file__).resolve().parents[1] / "data" / "reference" / "dmd_exons.tsv"
    )
    out.parent.mkdir(parents=True, exist_ok=True)

    print(f"fetching {args.accession} from NCBI ...", file=sys.stderr)
    record = fetch_genbank(args.accession)
    cds, exons = parse_features(record)
    rows = coding_rows(cds, exons)

    total = sum(int(r["length"]) for r in rows)
    print(f"CDS {cds[0]}..{cds[1]}, {len(rows)} exons, {total} nt coding", file=sys.stderr)

    problems = []
    if len(rows) != EXPECTED_EXONS:
        problems.append(f"expected {EXPECTED_EXONS} exons, got {len(rows)}")
    if total % 3 != 0:
        problems.append(f"coding length {total} is not a multiple of 3")
    if total != EXPECTED_CDS_LENGTH:
        problems.append(f"coding length {total} != expected {EXPECTED_CDS_LENGTH}")
    if problems:
        for problem in problems:
            print(f"ERROR: {problem}", file=sys.stderr)
        raise SystemExit("reference build failed its sanity checks; nothing written")

    with out.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["number", "length", "start", "end", "phase"],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(rows)

    print(f"wrote {out}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
