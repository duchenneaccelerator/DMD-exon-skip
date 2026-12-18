"""Candidate ASO generation: sliding windows over an exon and its flanks.

Produces every target site of a given length within a search region, converts
each to the ASO sequence that would bind it, and labels it with the literature's
H<exon>A(start end) coordinate name so candidates can be matched against
published ASOs by name as well as by sequence.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterator, Literal

from .sequence import ExonContext, GenomicReference, reverse_complement

Region = Literal["exon", "acceptor", "donor", "all"]

# Approved DMD drugs run 21-30 nt; most published panels sit in 20-30. The
# default spans all four approved lengths: an earlier (20, 25, 30) silently
# made viltolarsen (21 nt) and casimersen (22 nt) impossible to generate.
DEFAULT_LENGTHS = (20, 21, 22, 25, 30)


@dataclass(frozen=True)
class Candidate:
    """One candidate ASO and the site it binds."""

    exon: int
    offset: int  # 0-based into the exon context window
    length: int
    aso: str  # the oligo itself, 5'->3', antisense
    target: str  # the sense pre-mRNA sequence it binds
    name: str  # e.g. H51A(+66+95)

    @property
    def gc_fraction(self) -> float:
        gc = sum(1 for base in self.aso if base in "GC")
        return gc / len(self.aso) if self.aso else 0.0

    def __str__(self) -> str:
        return f"{self.name} {self.aso}"


def _region_bounds(
    context: ExonContext, region: Region, intron_reach: int
) -> tuple[int, int]:
    """Half-open [start, end) offsets of the search region in the window.

    ``intron_reach`` is how far into the flanking introns to search. Intronic
    and boundary-spanning target sites matter: casimersen binds across the
    intron 44 / exon 45 acceptor junction, so an exon-only search would never
    have proposed it.
    """
    if region == "exon":
        return context.exon_start, context.exon_end
    if region == "acceptor":
        start = max(0, context.exon_start - intron_reach)
        return start, min(context.exon_end, context.exon_start + intron_reach)
    if region == "donor":
        end = min(len(context.sequence), context.exon_end + intron_reach)
        return max(context.exon_start, context.exon_end - intron_reach), end
    if region == "all":
        return (
            max(0, context.exon_start - intron_reach),
            min(len(context.sequence), context.exon_end + intron_reach),
        )
    raise ValueError(f"unknown region {region!r}")


def generate(
    genome: GenomicReference,
    exon: int,
    lengths: tuple[int, ...] = DEFAULT_LENGTHS,
    region: Region = "exon",
    intron_reach: int = 30,
    step: int = 1,
    flank: int = 200,
) -> Iterator[Candidate]:
    """Yield candidate ASOs tiling the search region of one exon.

    Candidates containing ambiguous bases are skipped, since neither the
    folding tools nor the scoring handle them meaningfully.
    """
    if step < 1:
        raise ValueError("step must be at least 1")
    if not lengths or any(n < 1 for n in lengths):
        raise ValueError("lengths must all be positive")

    context = genome.exon_context(exon, flank=flank)
    start, end = _region_bounds(context, region, intron_reach)

    for length in lengths:
        for offset in range(start, end - length + 1, step):
            target = context.sequence[offset : offset + length]
            if len(target) < length or set(target) - set("ACGT"):
                continue
            yield Candidate(
                exon=exon,
                offset=offset,
                length=length,
                aso=reverse_complement(target),
                target=target,
                name=context.describe_site(offset, length),
            )


def generate_all(
    genome: GenomicReference,
    exons: list[int] | None = None,
    **kwargs,
) -> Iterator[Candidate]:
    """Tile several exons. Defaults to every exon in the reference."""
    for exon in exons if exons is not None else genome.exon_numbers:
        yield from generate(genome, exon, **kwargs)


__all__ = ["Candidate", "DEFAULT_LENGTHS", "Region", "generate", "generate_all"]
