"""Common-variant overlap as a design filter.

An ASO is one sequence given to every patient. A target window sitting on a
common polymorphism is a window where some patients receive a mismatched
oligo, and a single central mismatch is enough to cost most of the duplex.
That is a reason to prefer another site, and it has nothing to do with how
well the site would skip.

**This is a filter, never a scoring term.** Scores here are within-exon rank
sums and every cross-exon claim built on them moves when the model moves;
claims built on the design filter do not, because the filter reads absolute
properties of the window rather than its rank among its neighbours. Adding
variant overlap as a rank term would quietly convert a hard, transferable
fact into one more soft, exon-local one. So it emits a flag and nothing else.

The table is ``data/reference/dmd_common_variants.tsv``, written by
``scripts/fetch_gnomad_common_variants.py`` from gnomAD ``gnomad_r4``: short
variants over the DMD coding exons and 75 nt of flanking intron, allele
frequency 0.001 or more over exome and genome allele counts added. Positions
are stored exon-relative in the literature's notation, so nothing downstream
needs genomic coordinates.

Two cautions that belong with any use of it:

- The frequency is over all gnomAD samples. A variant that is rare overall
  can be common in one ancestry group, and gnomAD's grouped frequencies are
  not in this table. A window this filter calls clear is not thereby clear
  for every population.
- gnomAD's rows do not mark which variants failed its quality filters, so a
  flagged site should be confirmed before it is used to reject a lead.

The 75 nt reach matches the window candidate generation can reach into the
intron. A candidate that runs further than that into an intron is outside the
table's coverage, and :func:`coverage_gap` says so rather than returning a
reassuring empty list.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

__all__ = [
    "CommonVariant",
    "VariantTable",
    "default_variant_path",
    "load_common_variants",
]

#: How far into the flanking introns the committed table reaches, in
#: nucleotides. gnomAD's ``gene_variants`` call returns variants in or within
#: 75 bases of a gene's coding exons, and that bound is the table's.
INTRON_REACH = 75


@dataclass(frozen=True)
class CommonVariant:
    """One common variant, positioned exon-relative."""

    exon: int
    offset_start: int
    offset_end: int
    chrom: str
    pos: int
    ref: str
    alt: str
    rsid: str
    af: float

    @property
    def label(self) -> str:
        return self.rsid or f"{self.chrom}:{self.pos}"

    def covers(self, start: int, end: int) -> bool:
        """Does this variant fall inside the exon-relative span ``start..end``?"""
        low, high = (start, end) if start <= end else (end, start)
        return self.offset_end >= low and self.offset_start <= high


class VariantTable:
    """Common variants for the whole gene, indexed by exon."""

    def __init__(self, variants: list[CommonVariant]):
        self._by_exon: dict[int, list[CommonVariant]] = {}
        for variant in variants:
            self._by_exon.setdefault(variant.exon, []).append(variant)

    def __len__(self) -> int:
        return sum(len(v) for v in self._by_exon.values())

    @property
    def exons(self) -> list[int]:
        return sorted(self._by_exon)

    def for_exon(self, exon: int) -> list[CommonVariant]:
        return list(self._by_exon.get(exon, ()))

    def overlapping(self, exon: int, start: int, end: int) -> list[CommonVariant]:
        """Common variants inside an exon-relative window, worst first."""
        hits = [v for v in self._by_exon.get(exon, ()) if v.covers(start, end)]
        return sorted(hits, key=lambda v: -v.af)

    def coverage_gap(self, start: int, end: int) -> bool:
        """True when part of the window lies beyond the table's intron reach.

        A window that reaches further into an intron than gnomAD's call
        covered is one this table cannot clear. Saying so is the point: an
        empty overlap list would otherwise read as a clean bill of health.
        """
        low, high = (start, end) if start <= end else (end, start)
        return low < -INTRON_REACH or high > INTRON_REACH + _LONGEST_EXON

    def flags(self, exon: int, start: int, end: int) -> tuple[str, ...]:
        """Design flags for one window. Empty when the window is clear."""
        out = [
            f"common_variant:{v.label}({v.af:.3f})"
            for v in self.overlapping(exon, start, end)
        ]
        if self.coverage_gap(start, end):
            out.append("variant_coverage_unknown")
        return tuple(out)


# Exons run to 2,703 nt (exon 79). A window cannot start past the exon's own
# length plus the intron reach, so this is the bound on the far side.
_LONGEST_EXON = 2_800


def default_variant_path() -> Path:
    return (
        Path(__file__).resolve().parents[2]
        / "data"
        / "reference"
        / "dmd_common_variants.tsv"
    )


def _rows(path: Path):
    with path.open() as handle:
        lines = [line for line in handle if not line.startswith("#")]
    return csv.DictReader(lines, delimiter="\t")


@lru_cache(maxsize=4)
def _load(path: str) -> VariantTable:
    variants = [
        CommonVariant(
            exon=int(row["exon"]),
            offset_start=int(row["offset_start"]),
            offset_end=int(row["offset_end"]),
            chrom=row["chrom"],
            pos=int(row["pos"]),
            ref=row["ref"],
            alt=row["alt"],
            rsid=row["rsid"],
            af=float(row["af"]),
        )
        for row in _rows(Path(path))
    ]
    return VariantTable(variants)


def load_common_variants(path: Path | str | None = None) -> VariantTable:
    """Load the committed common-variant table.

    Returns an empty table when the file is missing, so scoring still runs on
    a checkout that has not fetched it. An empty table flags nothing, which is
    the honest behaviour: absence of the file is not absence of variants.
    """
    resolved = Path(path) if path is not None else default_variant_path()
    if not resolved.exists():
        return VariantTable([])
    return _load(str(resolved))
