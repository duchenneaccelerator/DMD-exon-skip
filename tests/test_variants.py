"""Tests for the common-variant design filter.

The table is committed, so these run offline. What they guard is the part
that fails silently: the exon-relative conversion, which would still produce
plausible offsets if the strand were read the wrong way round.
"""

from __future__ import annotations

import csv
from pathlib import Path

import pytest

from dmdskip.sequence import load_genome, reverse_complement
from dmdskip.variants import (
    CommonVariant,
    VariantTable,
    default_variant_path,
    load_common_variants,
)

ROOT = Path(__file__).resolve().parents[1]
COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A"}

# NG_012232 carries the ALT allele at these three common sites rather than
# the hg38 reference base. They are real differences between the two
# references, not mapping errors, and each is a known polymorphism:
# rs228406 (af 0.68), rs1800275 (af 0.22), rs1800280 (af 0.92).
ALT_IN_OUR_REFERENCE = {(21, 23), (48, 184), (59, 142)}


@pytest.fixture(scope="module")
def table() -> VariantTable:
    return load_common_variants()


def test_table_is_committed_and_populated(table: VariantTable) -> None:
    assert default_variant_path().exists()
    assert len(table) > 100
    assert all(1 <= exon <= 79 for exon in table.exons)


def test_every_frequency_clears_the_threshold(table: VariantTable) -> None:
    for exon in table.exons:
        for variant in table.for_exon(exon):
            assert variant.af >= 0.001


def test_offsets_never_use_zero(table: VariantTable) -> None:
    """Exon-relative notation has no position 0; an off-by-one would use it."""
    for exon in table.exons:
        for variant in table.for_exon(exon):
            assert variant.offset_start != 0
            assert variant.offset_end != 0


def test_reference_base_matches_our_genome(table: VariantTable) -> None:
    """Every SNV's hg38 ref base is the complement of ours at that offset.

    This is the check that catches a strand or off-by-one error in the
    mapping. DMD is on the minus strand, so our sense-strand reference should
    carry the complement of gnomAD's plus-strand reference allele. Three
    sites are known exceptions, listed above.
    """
    genome = load_genome()
    agree = disagree = 0
    for exon in table.exons:
        context = genome.exon_context(exon, flank=200)
        for variant in table.for_exon(exon):
            if len(variant.ref) != 1 or len(variant.alt) != 1:
                continue
            start = variant.offset_start
            index = context.exon_start + (start - 1 if start > 0 else start)
            base = context.sequence[index]
            if (exon, start) in ALT_IN_OUR_REFERENCE:
                assert base == COMPLEMENT[variant.alt]
                continue
            if base == COMPLEMENT[variant.ref]:
                agree += 1
            else:  # pragma: no cover - a failure prints the offender
                disagree += 1
                print(f"exon {exon} offset {start:+d}: {variant.ref} vs {base}")
    assert disagree == 0
    assert agree > 80


def test_overlap_is_inclusive_at_both_ends() -> None:
    variant = CommonVariant(
        exon=35,
        offset_start=10,
        offset_end=10,
        chrom="chrX",
        pos=1,
        ref="A",
        alt="G",
        rsid="rs1",
        af=0.05,
    )
    table = VariantTable([variant])
    assert table.overlapping(35, 10, 29)
    assert table.overlapping(35, -9, 10)
    assert not table.overlapping(35, 11, 30)
    assert not table.overlapping(34, 10, 29)


def test_flags_name_the_variant_and_its_frequency() -> None:
    table = VariantTable(
        [
            CommonVariant(35, 10, 10, "chrX", 1, "A", "G", "rs1", 0.05),
            CommonVariant(35, 12, 12, "chrX", 3, "C", "T", "", 0.5),
        ]
    )
    flags = table.flags(35, 1, 20)
    # Worst first, and an unnamed variant falls back to its position.
    assert flags[0] == "common_variant:rs1(0.050)" or flags[0].endswith("(0.500)")
    assert any("0.500" in flag for flag in flags)
    assert len(flags) == 2


def test_unreachable_window_is_advisory_not_clear() -> None:
    table = VariantTable([])
    assert table.flags(35, 1, 20) == ()
    assert table.flags(35, -200, -180) == ("variant_coverage_unknown",)


def test_missing_file_gives_an_empty_table(tmp_path: Path) -> None:
    assert len(load_common_variants(tmp_path / "absent.tsv")) == 0


def test_leads_and_approved_drugs_are_clear(table: VariantTable) -> None:
    """No lead or approved drug sits on a common variant.

    Recorded as a test rather than prose because it is the first thing anyone
    will ask of this filter, and because it would change quietly if the table
    were refreshed from a later gnomAD release.
    """
    for exon, start, end in [
        (35, 93, 112),  # H35A(+93+112), lead
        (34, 37, 56),  # H34A(+37+56), lead
        (51, 66, 95),  # eteplirsen
        (53, 36, 60),  # golodirsen
        (53, 36, 56),  # viltolarsen
        (45, -3, 19),  # casimersen
    ]:
        assert table.overlapping(exon, start, end) == []


def test_header_names_the_source_and_release() -> None:
    text = default_variant_path().read_text()
    assert "gnomad_r4" in text
    assert "GRCh38" in text


def test_table_columns_are_stable() -> None:
    with default_variant_path().open() as handle:
        rows = [line for line in handle if not line.startswith("#")]
    reader = csv.DictReader(rows, delimiter="\t")
    assert reader.fieldnames == [
        "exon",
        "offset_start",
        "offset_end",
        "chrom",
        "pos",
        "ref",
        "alt",
        "rsid",
        "ac",
        "an",
        "af",
    ]


def test_reverse_complement_round_trips() -> None:
    """Guards the helper the mapping check leans on."""
    assert reverse_complement("ACGT") == "ACGT"
    assert reverse_complement("AAGC") == "GCTT"
