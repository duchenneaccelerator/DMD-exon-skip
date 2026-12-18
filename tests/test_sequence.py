"""Tests for genomic sequence access and ASO coordinate conventions.

The approved-drug tests here are the strongest validation in the repo. Each of
the four drugs has a published coordinate name, and reproducing those names
from our own reference confirms the exon spans, the orientation of the record,
the sense/antisense convention and the exon-relative numbering all at once. If
any one of them were wrong, these names would not come out right.
"""

from __future__ import annotations

import pytest

from dmdskip.sequence import (
    GenomicReference,
    SequenceError,
    default_paths,
    load_genome,
    reverse_complement,
)

_fasta, _spans = default_paths()
pytestmark = pytest.mark.skipif(
    not (_fasta.exists() and _spans.exists()),
    reason="sequence data not built; run python scripts/build_sequences.py",
)

# drug -> (exon, ASO 5'->3', published coordinate name)
APPROVED = {
    "eteplirsen": (51, "CTCCAACATCAAGGAAGATGGCATTTCTAG", "H51A(+66+95)"),
    "golodirsen": (53, "GTTGCCTCCGGTTCTGAAGGTGTTC", "H53A(+36+60)"),
    "viltolarsen": (53, "CCTCCGGTTCTGAAGGTGTTC", "H53A(+36+56)"),
    "casimersen": (45, "CAATGCCATCCTGGAGTTCCTG", "H45A(-3+19)"),
}


@pytest.fixture(scope="module")
def genome():
    return load_genome()


class TestReverseComplement:
    def test_basic(self):
        assert reverse_complement("ACGT") == "ACGT"
        assert reverse_complement("AAAA") == "TTTT"
        assert reverse_complement("ATGC") == "GCAT"

    def test_is_an_involution(self):
        seq = "ACGTTGCAAGGCTTAC"
        assert reverse_complement(reverse_complement(seq)) == seq

    def test_preserves_n(self):
        assert reverse_complement("ACNGT") == "ACNGT"


class TestGenomicReference:
    def test_loaded_size(self, genome):
        assert len(genome) == 2227382

    def test_has_79_exons(self, genome):
        assert genome.exon_numbers == list(range(1, 80))

    def test_unknown_exon_raises(self, genome):
        with pytest.raises(SequenceError, match="no exon"):
            genome.span(999)

    def test_rejects_empty_construction(self):
        with pytest.raises(SequenceError):
            GenomicReference("", {1: (1, 10)})
        with pytest.raises(SequenceError):
            GenomicReference("ACGT", {})


class TestExonContext:
    def test_flank_is_applied_on_both_sides(self, genome):
        context = genome.exon_context(51, flank=200)
        assert context.exon_start == 200
        assert len(context.sequence) == context.exon_length + 400

    def test_exon_sequence_matches_span(self, genome):
        context = genome.exon_context(51)
        start, end = genome.span(51)
        assert context.exon_length == end - start + 1
        assert len(context.exon_sequence) == context.exon_length

    def test_exon_51_is_233_nt(self, genome):
        assert genome.exon_context(51).exon_length == 233

    def test_zero_flank_gives_bare_exon(self, genome):
        context = genome.exon_context(51, flank=0)
        assert context.sequence == context.exon_sequence

    def test_negative_flank_rejected(self, genome):
        with pytest.raises(SequenceError):
            genome.exon_context(51, flank=-1)


class TestExonRelativeNumbering:
    def test_first_exon_base_is_plus_one(self, genome):
        context = genome.exon_context(51)
        assert context.to_exon_relative(context.exon_start) == 1

    def test_last_intron_base_is_minus_one(self, genome):
        context = genome.exon_context(51)
        assert context.to_exon_relative(context.exon_start - 1) == -1

    def test_there_is_no_position_zero(self, genome):
        context = genome.exon_context(51)
        offsets = range(context.exon_start - 5, context.exon_start + 5)
        assert 0 not in {context.to_exon_relative(o) for o in offsets}


class TestApprovedDrugs:
    """Each approved ASO must be findable at its published coordinates."""

    @pytest.mark.parametrize("drug", sorted(APPROVED))
    def test_aso_is_found_in_its_target_exon(self, genome, drug):
        exon, aso, _ = APPROVED[drug]
        assert genome.find_target(aso, exon) >= 0, f"{drug} not found in exon {exon}"

    @pytest.mark.parametrize("drug", sorted(APPROVED))
    def test_coordinates_match_published_name(self, genome, drug):
        exon, aso, expected = APPROVED[drug]
        offset = genome.find_target(aso, exon)
        context = genome.exon_context(exon)
        assert context.describe_site(offset, len(aso)) == expected

    def test_casimersen_spans_the_acceptor_junction(self, genome):
        """It starts in intron 44, which is why its name begins at -3."""
        exon, aso, _ = APPROVED["casimersen"]
        offset = genome.find_target(aso, exon)
        context = genome.exon_context(exon)
        assert offset < context.exon_start, "should start before the exon"
        assert offset + len(aso) > context.exon_start, "should end inside the exon"

    def test_golodirsen_and_viltolarsen_share_a_start(self, genome):
        """Both target exon 53 from +36; they differ only in length."""
        g_offset = genome.find_target(APPROVED["golodirsen"][1], 53)
        v_offset = genome.find_target(APPROVED["viltolarsen"][1], 53)
        assert g_offset == v_offset
        assert len(APPROVED["golodirsen"][1]) != len(APPROVED["viltolarsen"][1])

    def test_an_unrelated_sequence_is_not_found(self, genome):
        assert genome.find_target("AAAAAAAAAAAAAAAAAAAAAAAAAAAAAA", 51) == -1
