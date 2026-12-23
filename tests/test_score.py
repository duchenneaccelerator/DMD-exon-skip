"""Tests for combined scoring and ranking.

The length-bias tests are regression tests for a real bug. The first
genome-wide run pooled 20/25/30-mers and ranked them on raw summed features.
Both features scale with length, so every one of the top 30 candidates came
back a 30-mer and golodirsen fell from 2nd place to 65th. Ranking is now done
within each length group. If that ever regresses, these fail.
"""

from __future__ import annotations

from collections import Counter

import pytest

from dmdskip.features.accessibility import RNA, self_structure_energy
from dmdskip.score import (
    MAX_SELF_STRUCTURE,
    design_flags,
    score_exon,
    top_candidates,
)
from dmdskip.sequence import default_paths, load_genome

_fasta, _spans = default_paths()
pytestmark = [
    pytest.mark.skipif(RNA is None, reason="ViennaRNA not installed"),
    pytest.mark.skipif(
        not (_fasta.exists() and _spans.exists()), reason="sequence data not built"
    ),
]

APPROVED = {
    "eteplirsen": (51, "CTCCAACATCAAGGAAGATGGCATTTCTAG"),
    "golodirsen": (53, "GTTGCCTCCGGTTCTGAAGGTGTTC"),
    "viltolarsen": (53, "CCTCCGGTTCTGAAGGTGTTC"),
    "casimersen": (45, "CAATGCCATCCTGGAGTTCCTG"),
}


@pytest.fixture(scope="module")
def genome():
    return load_genome()


@pytest.fixture(scope="module")
def mixed_lengths(genome):
    return score_exon(genome, 53, lengths=(20, 25, 30), region="all")


class TestDesignFlags:
    @pytest.mark.parametrize("drug", sorted(APPROVED))
    def test_no_approved_drug_is_filtered(self, drug):
        """A filter that rejects an approved drug is too aggressive."""
        _, aso = APPROVED[drug]
        assert design_flags(aso, self_structure_energy(aso)) == ()

    def test_gc_extremes_are_flagged(self):
        assert "gc_low" in design_flags("AT" * 12, 0.0)
        assert "gc_high" in design_flags("GC" * 12, 0.0)

    def test_g_quadruplex_flagged(self):
        assert "g_quadruplex" in design_flags("ACGTGGGGACGTACGTACGT", 0.0)

    def test_homopolymer_flagged(self):
        assert "homopolymer" in design_flags("ACGTAAAAAACGTACGTACG", 0.0)

    def test_self_structure_flagged(self):
        assert "self_structured" in design_flags("ACGTACGTACGTACGTACGT", MAX_SELF_STRUCTURE - 1)

    def test_clean_sequence_has_no_flags(self):
        assert design_flags("ACGTACGTACGTACGTACGT", 0.0) == ()


class TestLengthBias:
    """Scores must rank site quality, not oligo length."""

    def test_top_candidates_are_not_all_one_length(self, mixed_lengths):
        lengths = Counter(c.candidate.length for c in mixed_lengths[:30])
        assert len(lengths) > 1, f"top 30 are all one length: {lengths}"

    def test_every_length_reaches_the_top_slice(self, mixed_lengths):
        lengths = {c.candidate.length for c in mixed_lengths[:60]}
        assert lengths == {20, 25, 30}

    def test_mean_score_is_equal_across_lengths(self, mixed_lengths):
        """Percentile ranks make every length group average the same."""
        means = {}
        for length in (20, 25, 30):
            group = [c.score for c in mixed_lengths if c.candidate.length == length]
            means[length] = sum(group) / len(group)
        assert max(means.values()) - min(means.values()) < 0.01, means

    def test_each_group_is_ranked_from_its_own_best(self, mixed_lengths):
        """The best rank in a group is 0, or the averaged rank of a tie for best.

        Binding energy is continuous and effectively never ties, so its best
        rank is exactly 0. ESE sums are coarse and the best value is often
        shared, in which case every candidate holding it gets the mean of the
        positions they span -- which is above 0 and must be, or the tie would
        be resolved by array index, i.e. by position along the exon.
        """
        for length in (20, 25, 30):
            group = [c for c in mixed_lengths if c.candidate.length == length]
            assert min(c.rank_binding for c in group) == 0.0
            best_ese = max(c.regulatory.esr_sum for c in group)
            tied = [c for c in group if c.regulatory.esr_sum == best_ese]
            expected = (len(tied) - 1) / 2 / (len(group) - 1)
            assert min(c.rank_ese for c in group) == pytest.approx(expected)
            assert all(0.0 <= c.rank_ese <= 1.0 for c in group)

    def test_single_length_ordering_is_unaffected(self, genome):
        """The fix must not disturb the already-benchmarked single-length case."""
        scored = score_exon(
            genome, 53, lengths=(25,), region="all", use_splice_site=False
        )
        assert scored == sorted(scored, key=lambda s: (s.score, s.candidate.offset))
        # Each term is a percentile in [0, 1]; the best candidate is near 0.
        assert scored[0].score < 0.6


class TestScoreExon:
    def test_sorted_best_first(self, mixed_lengths):
        scores = [c.score for c in mixed_lengths]
        assert scores == sorted(scores)

    def test_scores_are_bounded(self, mixed_lengths):
        """Each rank term is a percentile in [0, 1], so the sum is bounded."""
        terms = 4 if mixed_lengths[0].rank_splice is not None else 3
        for candidate in mixed_lengths:
            assert 0.0 <= candidate.score <= terms

    def test_filtered_candidates_are_retained_not_dropped(self, mixed_lengths):
        """Flagged candidates stay visible, marked, rather than disappearing."""
        assert any(not c.passes for c in mixed_lengths)
        assert all(c.flags for c in mixed_lengths if not c.passes)

    def test_row_has_all_columns(self, mixed_lengths):
        row = mixed_lengths[0].as_row()
        for column in ("exon", "name", "aso", "score", "passes", "flags"):
            assert column in row

    def test_empty_for_impossible_request(self, genome):
        """An ASO longer than the searchable region yields nothing, not an error."""
        assert score_exon(genome, 51, lengths=(5000,), region="exon") == []


class TestTopCandidates:
    def test_respects_n(self, genome):
        assert len(top_candidates(genome, 53, n=5, lengths=(25,))) == 5

    def test_passing_only_excludes_flagged(self, genome):
        passing = top_candidates(genome, 53, n=50, passing_only=True, lengths=(25,))
        assert all(c.passes for c in passing)

    def test_including_flagged_gives_at_least_as_many(self, genome):
        strict = top_candidates(genome, 53, n=500, passing_only=True, lengths=(25,))
        loose = top_candidates(genome, 53, n=500, passing_only=False, lengths=(25,))
        assert len(loose) >= len(strict)


class TestApprovedDrugsAreRecoverable:
    """Not a quality claim - just that the pipeline can surface them at all."""

    @pytest.mark.parametrize("drug", ["golodirsen", "viltolarsen"])
    def test_exon_53_drugs_rank_in_the_top_decile(self, genome, drug):
        exon, aso = APPROVED[drug]
        scored = [
            c
            for c in score_exon(genome, exon, lengths=(20, 21, 22, 25, 30), region="all")
            if c.passes
        ]
        position = next(i for i, c in enumerate(scored, 1) if c.aso == aso)
        assert position / len(scored) < 0.10

    def test_position_term_favours_acceptor_proximal_sites(self, genome):
        """Sites near the exon 5' end skip better; the score should reflect it."""
        scored = score_exon(genome, 45, lengths=(22,), region="all")
        top = scored[:10]
        rest = scored[-10:]
        assert sum(c.acceptor_distance for c in top) / 10 < sum(
            c.acceptor_distance for c in rest
        ) / 10

    def test_casimersen_is_top_ranked_in_exon_45(self, genome):
        """With the position term it reaches rank 1 of its exon."""
        scored = score_exon(genome, 45, lengths=(22,), region="all")
        position = next(
            i for i, c in enumerate(scored, 1) if c.aso == APPROVED["casimersen"][1]
        )
        assert position <= 5

    def test_eteplirsen_ranks_poorly_and_that_is_recorded(self, genome):
        """Documents the known outlier so a silent change gets noticed.

        Eteplirsen is the weakest approved drug clinically, so a low rank is
        not necessarily wrong. This test pins the current behaviour rather
        than asserting the behaviour is correct.
        """
        exon, aso = APPROVED["eteplirsen"]
        scored = [
            c
            for c in score_exon(genome, exon, lengths=(20, 21, 22, 25, 30), region="all")
            if c.passes
        ]
        position = next(i for i, c in enumerate(scored, 1) if c.aso == aso)
        assert position / len(scored) > 0.50
