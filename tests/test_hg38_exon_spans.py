"""The hg38 exon blocks must keep agreeing with our own reference.

``data/reference/dmd_exons_hg38.tsv`` is UCSC's ``ncbiRefSeqSelect`` entry
for NM_004006.3, an independently curated view of the same transcript our
reference comes from. It is the strongest check we have that the exon model
is right, and it costs nothing to keep: the table is committed, so this runs
offline.

**What the check found.** UCSC agrees exactly with the transcript table
``dmd_exons.tsv`` on all 79 exons. It agrees with the genomic span table
``dmd_exon_spans.tsv`` — the one scoring actually runs on — on 77 of 79. Our
NG_012232 spans make **exon 1 seven nucleotides longer** (275 against 268)
and **exon 79 six nucleotides shorter** (2,703 against 2,709). The two
reference files in this repository therefore already disagreed with each
other at those two exons, and nothing had noticed.

The consequence is small but should not be assumed away. Both differences
are at the exon's 3' end, so no exon-relative offset moves: the exon 1 site
``+230`` means the same base under both. Neither exon is a skipping target —
exon 1 carries the start codon and exon 79 the stop and 3' UTR. But the
spans are wrong where they are wrong, and this test pins the two known
differences so a third cannot appear quietly.

Trap recorded because it cost a confusing minute: ``dmd_exons.tsv`` has a
``length`` column that is the CODING length, 31 for exon 1 and 12 for exon
79. Compare ``end - start + 1``, never that column.
"""

from __future__ import annotations

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
HG38 = ROOT / "data" / "reference" / "dmd_exons_hg38.tsv"
SPANS = ROOT / "data" / "reference" / "dmd_exon_spans.tsv"
EXONS = ROOT / "data" / "reference" / "dmd_exons.tsv"

#: Exon number to (UCSC span, our genomic span). The only two differences
#: between hg38 and ``dmd_exon_spans.tsv``, both at the exon's 3' end.
KNOWN_SPAN_DIFFERENCES = {1: (268, 275), 79: (2709, 2703)}


def read_tsv(path: Path) -> list[dict]:
    with path.open() as handle:
        return list(
            csv.DictReader(
                (line for line in handle if not line.startswith("#")), delimiter="\t"
            )
        )


def hg38_lengths() -> dict[int, int]:
    return {int(r["exon"]): int(r["end"]) - int(r["start"]) for r in read_tsv(HG38)}


def test_transcript_exons_agree_exactly() -> None:
    """All 79 transcript exon lengths reproduce UCSC's NM_004006.3 blocks."""
    hg38 = hg38_lengths()
    ours = {
        int(r["number"]): int(r["end"]) - int(r["start"]) + 1 for r in read_tsv(EXONS)
    }
    assert len(hg38) == 79
    assert sorted(hg38) == sorted(ours)
    assert {n: (hg38[n], ours[n]) for n in ours if hg38[n] != ours[n]} == {}


def test_genomic_spans_differ_only_where_we_know() -> None:
    """The NG_012232 spans differ from hg38 at exons 1 and 79, nowhere else."""
    hg38 = hg38_lengths()
    ours = {
        int(r["number"]): int(r["end"]) - int(r["start"]) + 1 for r in read_tsv(SPANS)
    }
    differences = {n: (hg38[n], ours[n]) for n in ours if hg38[n] != ours[n]}
    assert differences == KNOWN_SPAN_DIFFERENCES


def test_minus_strand_ordering_is_preserved() -> None:
    """Exon 1 has the highest coordinates; reading UCSC forwards would invert."""
    rows = sorted(read_tsv(HG38), key=lambda r: int(r["exon"]))
    starts = [int(r["start"]) for r in rows]
    assert starts == sorted(starts, reverse=True)
    assert all(r["strand"] == "-" for r in rows)
    assert all(r["chrom"] == "chrX" for r in rows)


def test_header_names_the_transcript_and_build() -> None:
    text = HG38.read_text()
    assert "NM_004006.3" in text
    assert "hg38" in text
    assert "minus strand" in text
