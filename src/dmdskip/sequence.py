"""Genomic sequence access for DMD exons and their flanking introns.

Backed by NCBI RefSeqGene NG_012232, which is oriented 5'->3' along the gene.
That orientation is the whole point: the plus strand of this record *is* the
pre-mRNA sense sequence, so no strand arithmetic is needed anywhere downstream.

An antisense oligonucleotide targeting a site is the reverse complement of the
sense sequence at that site. ``reverse_complement`` is the only place that
conversion happens.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from functools import cached_property
from pathlib import Path

ACCESSION = "NG_012232.1"
DEFAULT_FLANK = 200

_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


class SequenceError(RuntimeError):
    """Raised when sequence data is missing or a request is out of range."""


def reverse_complement(sequence: str) -> str:
    """The antisense strand of a sense sequence, 5'->3'."""
    return sequence.translate(_COMPLEMENT)[::-1]


@dataclass(frozen=True)
class ExonContext:
    """An exon plus its flanking intron sequence.

    ``sequence`` is sense (pre-mRNA) orientation. ``exon_start`` and
    ``exon_end`` are 0-based offsets into ``sequence``, half-open, marking
    where the exon itself sits inside the flanked window.
    """

    number: int
    sequence: str
    exon_start: int
    exon_end: int
    genomic_start: int
    flank: int

    @property
    def exon_sequence(self) -> str:
        return self.sequence[self.exon_start : self.exon_end]

    @property
    def exon_length(self) -> int:
        return self.exon_end - self.exon_start

    def to_exon_relative(self, offset: int) -> int:
        """Convert a 0-based offset in ``sequence`` to exon-relative notation.

        Exon-relative numbering is what the ASO literature uses: position +1 is
        the first nucleotide of the exon, and negative positions are in the
        upstream intron, with -1 the last intronic nucleotide before the exon.
        There is no position 0. Eteplirsen is H51A(+66+95) in this notation.
        """
        delta = offset - self.exon_start
        return delta + 1 if delta >= 0 else delta

    def describe_site(self, offset: int, length: int) -> str:
        """Render a target site in the literature's H<exon>A(start end) form."""
        start = self.to_exon_relative(offset)
        end = self.to_exon_relative(offset + length - 1)
        return f"H{self.number}A({start:+d}{end:+d})"


class GenomicReference:
    """The DMD gene sequence plus exon spans, with context extraction."""

    def __init__(self, sequence: str, spans: dict[int, tuple[int, int]]):
        if not sequence:
            raise SequenceError("empty genomic sequence")
        if not spans:
            raise SequenceError("no exon spans")
        self._sequence = sequence
        self._spans = spans

    @cached_property
    def exon_numbers(self) -> list[int]:
        return sorted(self._spans)

    def __len__(self) -> int:
        return len(self._sequence)

    def span(self, number: int) -> tuple[int, int]:
        """Genomic span of an exon, 1-based inclusive, as NCBI reports it."""
        try:
            return self._spans[number]
        except KeyError:
            raise SequenceError(f"no exon {number}") from None

    def exon_context(self, number: int, flank: int = DEFAULT_FLANK) -> ExonContext:
        """Exon sequence with ``flank`` nt of intron on each side.

        200 nt is the default because that is the window eSkip-Finder's
        published model takes, so our feature extraction stays comparable to it.
        """
        if flank < 0:
            raise SequenceError("flank must be non-negative")
        start, end = self.span(number)

        # Genomic coordinates are 1-based inclusive; string slicing is 0-based.
        window_start = max(0, start - 1 - flank)
        window_end = min(len(self._sequence), end + flank)
        sequence = self._sequence[window_start:window_end]

        exon_start = (start - 1) - window_start
        exon_end = exon_start + (end - start + 1)

        return ExonContext(
            number=number,
            sequence=sequence,
            exon_start=exon_start,
            exon_end=exon_end,
            genomic_start=window_start + 1,
            flank=flank,
        )

    def find_target(self, aso: str, number: int, flank: int = DEFAULT_FLANK) -> int:
        """Where an ASO binds within an exon's context window, or -1.

        Takes the ASO in its own 5'->3' orientation and looks for its reverse
        complement in the sense sequence.
        """
        context = self.exon_context(number, flank)
        return context.sequence.find(reverse_complement(aso.upper()))


def default_paths() -> tuple[Path, Path]:
    base = Path(__file__).resolve().parents[2] / "data" / "reference"
    return base / "dmd_genomic.fa", base / "dmd_exon_spans.tsv"


def load_genome(
    fasta: Path | str | None = None, spans: Path | str | None = None
) -> GenomicReference:
    """Load the genomic reference, with an actionable error when unbuilt."""
    default_fasta, default_spans = default_paths()
    fasta = Path(fasta) if fasta is not None else default_fasta
    spans = Path(spans) if spans is not None else default_spans

    for path in (fasta, spans):
        if not path.exists():
            raise SequenceError(
                f"sequence data not found at {path}. "
                "Run: python scripts/build_sequences.py"
            )

    sequence = "".join(
        line.strip()
        for line in fasta.read_text().splitlines()
        if not line.startswith(">")
    ).upper()

    table: dict[int, tuple[int, int]] = {}
    with spans.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            table[int(row["number"])] = (int(row["start"]), int(row["end"]))

    return GenomicReference(sequence, table)


__all__ = [
    "ACCESSION",
    "DEFAULT_FLANK",
    "ExonContext",
    "GenomicReference",
    "SequenceError",
    "default_paths",
    "load_genome",
    "reverse_complement",
]
