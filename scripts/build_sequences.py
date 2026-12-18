#!/usr/bin/env python3
"""Build the genomic sequence reference from NCBI RefSeqGene NG_012232.

Writes two files into data/reference/:

  dmd_genomic.fa        NG_012232.1, the 2.23 Mb DMD RefSeqGene (gitignored)
  dmd_exon_spans.tsv    genomic span of each of the 79 exons of Dp427m

NG_012232 is used because it is oriented 5'->3' along the gene, so no strand
arithmetic is needed: the plus strand of this record *is* the pre-mRNA sense
sequence. An ASO targeting a site is the reverse complement of it.

The exon spans come from the record's own mRNA feature for Dp427m, and are
cross-checked against data/reference/dmd_exons.tsv.

Usage:
    python scripts/build_sequences.py
"""

from __future__ import annotations

import argparse
import csv
import sys
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
ACCESSION = "NG_012232.1"
PRODUCT_SUFFIX = "Dp427m"
USER_AGENT = "dmdskip-reference-builder/0.1"
TIMEOUT = 300

EXPECTED_EXONS = 79
EXPECTED_GENOMIC_LENGTH = 2227382


def fetch(rettype: str) -> str:
    query = urllib.parse.urlencode(
        {"db": "nuccore", "id": ACCESSION, "rettype": rettype, "retmode": "text"}
    )
    request = urllib.request.Request(
        f"{EUTILS}?{query}", headers={"User-Agent": USER_AGENT}
    )
    try:
        with urllib.request.urlopen(request, timeout=TIMEOUT) as response:
            return response.read().decode()
    except urllib.error.HTTPError as exc:
        raise SystemExit(f"NCBI returned HTTP {exc.code} for {ACCESSION}") from exc
    except urllib.error.URLError as exc:
        raise SystemExit(f"could not reach NCBI: {exc.reason}") from exc


def parse_mrna_exons(feature_table: str) -> list[tuple[int, int]]:
    """Pull the exon intervals out of the Dp427m mRNA feature.

    The NCBI feature-table format puts the first interval on the same line as
    the feature key and each further interval on its own two-column line, with
    qualifiers indented below. So we open a block on an ``mRNA`` key, collect
    bare interval lines, and close it at the first qualifier.
    """
    blocks: list[dict] = []
    current: dict | None = None

    for line in feature_table.splitlines():
        fields = line.split("\t")
        if len(fields) >= 3 and fields[2] == "mRNA":
            current = {"intervals": [(int(fields[0]), int(fields[1]))]}
            blocks.append(current)
        elif current is not None and len(fields) == 2 and fields[0].isdigit():
            current["intervals"].append((int(fields[0]), int(fields[1])))
        elif line.startswith("\t\t\t"):
            if current is not None and "product" in line:
                current["product"] = line.strip().split("\t")[-1]
            current = None

    for block in blocks:
        if block.get("product", "").endswith(PRODUCT_SUFFIX):
            return block["intervals"]
    raise SystemExit(f"no mRNA feature for {PRODUCT_SUFFIX} in {ACCESSION}")


def parse_fasta(text: str) -> str:
    return "".join(
        line.strip() for line in text.splitlines() if not line.startswith(">")
    ).upper()


def cross_check(spans: list[tuple[int, int]], transcript_tsv: Path) -> list[str]:
    """Compare genomic exon lengths with the transcript-derived table.

    Internal exons must agree exactly. Exons 1 and 79 are allowed to differ,
    because NG_012232 is annotated against NM_004006.2 while the transcript
    table is built from NM_004006.3, and RefSeq version bumps adjust UTR
    extents on the terminal exons. Neither affects the coding sequence.
    """
    if not transcript_tsv.exists():
        return ["transcript table not built; skipped cross-check"]

    with transcript_tsv.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    transcript_lengths = [int(r["end"]) - int(r["start"]) + 1 for r in rows]
    genomic_lengths = [end - start + 1 for start, end in spans]

    if len(genomic_lengths) != len(transcript_lengths):
        raise SystemExit(
            f"exon count mismatch: genomic {len(genomic_lengths)} vs "
            f"transcript {len(transcript_lengths)}"
        )

    notes: list[str] = []
    for number, (g, t) in enumerate(zip(genomic_lengths, transcript_lengths), start=1):
        if g == t:
            continue
        if number in (1, len(genomic_lengths)):
            notes.append(f"exon {number}: UTR extent differs ({g} vs {t} nt), expected")
        else:
            raise SystemExit(
                f"internal exon {number} length disagrees: genomic {g} vs "
                f"transcript {t}. The two references are out of step."
            )
    return notes


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out-dir", type=Path, default=None)
    args = parser.parse_args()

    out_dir = args.out_dir or (
        Path(__file__).resolve().parents[1] / "data" / "reference"
    )
    out_dir.mkdir(parents=True, exist_ok=True)

    print(f"fetching {ACCESSION} feature table ...", file=sys.stderr)
    spans = parse_mrna_exons(fetch("ft"))
    if len(spans) != EXPECTED_EXONS:
        raise SystemExit(f"expected {EXPECTED_EXONS} exons, got {len(spans)}")

    for note in cross_check(spans, out_dir / "dmd_exons.tsv"):
        print(f"note: {note}", file=sys.stderr)

    print(f"fetching {ACCESSION} sequence ({EXPECTED_GENOMIC_LENGTH} bp) ...",
          file=sys.stderr)
    sequence = parse_fasta(fetch("fasta"))
    if len(sequence) != EXPECTED_GENOMIC_LENGTH:
        raise SystemExit(
            f"sequence length {len(sequence)} != expected "
            f"{EXPECTED_GENOMIC_LENGTH}; the record may have been revised"
        )
    unknown = set(sequence) - set("ACGT")
    if unknown:
        print(f"note: sequence contains {sorted(unknown)}", file=sys.stderr)

    fasta_path = out_dir / "dmd_genomic.fa"
    with fasta_path.open("w") as handle:
        handle.write(f">{ACCESSION} DMD RefSeqGene\n")
        for i in range(0, len(sequence), 60):
            handle.write(sequence[i : i + 60] + "\n")

    spans_path = out_dir / "dmd_exon_spans.tsv"
    with spans_path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["number", "start", "end"])
        for number, (start, end) in enumerate(spans, start=1):
            writer.writerow([number, start, end])

    print(f"wrote {fasta_path} and {spans_path}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
