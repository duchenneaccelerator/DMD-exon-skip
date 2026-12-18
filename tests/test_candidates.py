"""Tests for candidate ASO generation."""

from __future__ import annotations

import pytest

from dmdskip.candidates import generate
from dmdskip.sequence import default_paths, load_genome, reverse_complement

_fasta, _spans = default_paths()
pytestmark = pytest.mark.skipif(
    not (_fasta.exists() and _spans.exists()),
    reason="sequence data not built; run python scripts/build_sequences.py",
)


@pytest.fixture(scope="module")
def genome():
    return load_genome()


class TestGeneration:
    def test_tiles_the_exon(self, genome):
        candidates = list(generate(genome, 51, lengths=(30,), region="exon"))
        # 233 nt exon, 30 nt windows, step 1
        assert len(candidates) == 233 - 30 + 1

    def test_every_aso_is_the_reverse_complement_of_its_target(self, genome):
        for candidate in generate(genome, 51, lengths=(25,), region="exon"):
            assert candidate.aso == reverse_complement(candidate.target)

    def test_all_candidates_have_requested_length(self, genome):
        for candidate in generate(genome, 45, lengths=(22,), region="all"):
            assert len(candidate.aso) == 22 == candidate.length

    def test_multiple_lengths(self, genome):
        lengths = {c.length for c in generate(genome, 51, lengths=(20, 25, 30))}
        assert lengths == {20, 25, 30}

    def test_step_reduces_count(self, genome):
        dense = list(generate(genome, 51, lengths=(25,), step=1))
        sparse = list(generate(genome, 51, lengths=(25,), step=5))
        assert len(sparse) < len(dense)

    def test_rejects_bad_arguments(self, genome):
        with pytest.raises(ValueError):
            list(generate(genome, 51, step=0))
        with pytest.raises(ValueError):
            list(generate(genome, 51, lengths=()))
        with pytest.raises(ValueError):
            list(generate(genome, 51, lengths=(0,)))
        with pytest.raises(ValueError):
            list(generate(genome, 51, region="nonsense"))


class TestRegions:
    def test_exon_region_stays_inside_the_exon(self, genome):
        context = genome.exon_context(51)
        for candidate in generate(genome, 51, lengths=(25,), region="exon"):
            assert candidate.offset >= context.exon_start
            assert candidate.offset + candidate.length <= context.exon_end

    def test_all_region_reaches_into_introns(self, genome):
        context = genome.exon_context(45)
        offsets = [c.offset for c in generate(genome, 45, lengths=(22,), region="all")]
        assert min(offsets) < context.exon_start

    def test_acceptor_region_covers_the_5_prime_junction(self, genome):
        context = genome.exon_context(45)
        candidates = list(generate(genome, 45, lengths=(22,), region="acceptor"))
        assert candidates
        assert min(c.offset for c in candidates) < context.exon_start

    def test_donor_region_covers_the_3_prime_junction(self, genome):
        context = genome.exon_context(45)
        candidates = list(generate(genome, 45, lengths=(22,), region="donor"))
        assert candidates
        ends = [c.offset + c.length for c in candidates]
        assert max(ends) > context.exon_end


class TestRecoversApprovedDrugs:
    """A generator that cannot propose the approved drugs is not useful."""

    @pytest.mark.parametrize(
        "exon,aso,region",
        [
            (51, "CTCCAACATCAAGGAAGATGGCATTTCTAG", "exon"),
            (53, "GTTGCCTCCGGTTCTGAAGGTGTTC", "exon"),
            (53, "CCTCCGGTTCTGAAGGTGTTC", "exon"),
            # casimersen starts in intron 44, so an exon-only scan misses it
            (45, "CAATGCCATCCTGGAGTTCCTG", "all"),
        ],
    )
    def test_drug_appears_among_candidates(self, genome, exon, aso, region):
        produced = {
            c.aso for c in generate(genome, exon, lengths=(len(aso),), region=region)
        }
        assert aso in produced

    def test_exon_only_scan_misses_casimersen(self, genome):
        """Documents why the region argument exists at all."""
        aso = "CAATGCCATCCTGGAGTTCCTG"
        produced = {
            c.aso for c in generate(genome, 45, lengths=(len(aso),), region="exon")
        }
        assert aso not in produced


class TestCandidateProperties:
    def test_gc_fraction(self, genome):
        candidate = next(generate(genome, 51, lengths=(25,)))
        expected = sum(1 for b in candidate.aso if b in "GC") / 25
        assert candidate.gc_fraction == pytest.approx(expected)

    def test_name_round_trips_to_the_offset(self, genome):
        context = genome.exon_context(51)
        for candidate in list(generate(genome, 51, lengths=(30,), step=37)):
            assert candidate.name == context.describe_site(
                candidate.offset, candidate.length
            )


class TestDefaultLengths:
    """Regression: the default silently excluded two approved drugs.

    DEFAULT_LENGTHS was (25,) on main for several commits, so any caller using
    the default produced 25-mer-only results without saying so. Before that it
    was (20, 25, 30), which made viltolarsen (21 nt) and casimersen (22 nt)
    impossible to generate at all.
    """

    def test_spans_every_approved_drug_length(self):
        from dmdskip.candidates import DEFAULT_LENGTHS

        for length in (21, 22, 25, 30):  # vilto, casi, golo, etep
            assert length in DEFAULT_LENGTHS

    def test_default_generates_multiple_lengths(self, genome):
        from dmdskip.candidates import DEFAULT_LENGTHS

        lengths = {c.length for c in generate(genome, 51, region="exon")}
        assert lengths == set(DEFAULT_LENGTHS)

    @pytest.mark.parametrize(
        "exon,aso",
        [
            (53, "CCTCCGGTTCTGAAGGTGTTC"),  # viltolarsen, 21 nt
            (53, "GTTGCCTCCGGTTCTGAAGGTGTTC"),  # golodirsen, 25 nt
            (51, "CTCCAACATCAAGGAAGATGGCATTTCTAG"),  # eteplirsen, 30 nt
        ],
    )
    def test_approved_drugs_reachable_with_defaults(self, genome, exon, aso):
        produced = {c.aso for c in generate(genome, exon, region="all")}
        assert aso in produced
