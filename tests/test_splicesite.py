"""Tests for Pangolin splice-site features.

The strongest test here is that Pangolin, given only sequence, independently
rediscovers the exon boundaries we took from the RefSeq annotation. The two
highest-scoring positions in an exon's context window should be its first and
last bases. That is a genuine cross-check between two unrelated sources, and
it would catch a coordinate or off-by-one error in the sequence module.
"""

from __future__ import annotations

import numpy as np
import pytest

from dmdskip.features import splicesite as ss
from dmdskip.sequence import default_paths, load_genome

_fasta, _spans = default_paths()
pytestmark = [
    pytest.mark.skipif(ss.torch is None, reason="torch/Pangolin not installed"),
    pytest.mark.skipif(
        not (_fasta.exists() and _spans.exists()), reason="sequence data not built"
    ),
]


@pytest.fixture(scope="module")
def genome():
    return load_genome()


@pytest.fixture(scope="module")
def scanner51(genome):
    return ss.SpliceSiteScanner(genome, 51)


class TestScannerBasics:
    def test_track_covers_the_whole_context_window(self, scanner51):
        assert len(scanner51.probabilities) == len(scanner51.context.sequence)

    def test_probabilities_are_in_range(self, scanner51):
        assert scanner51.probabilities.min() >= 0.0
        assert scanner51.probabilities.max() <= 1.0

    def test_rejects_unknown_tissue(self, genome):
        with pytest.raises(ValueError, match="tissue"):
            ss.load_models("spleen")

    def test_short_sequence_rejected(self):
        with pytest.raises(ValueError, match="context"):
            ss.site_probabilities("ACGT" * 100)


class TestRediscoversExonBoundaries:
    """Pangolin sees only sequence, so agreement with RefSeq is independent."""

    @pytest.mark.parametrize("exon", [45, 51, 53])
    def test_top_two_sites_are_the_exon_boundaries(self, genome, exon):
        scanner = ss.SpliceSiteScanner(genome, exon)
        context = scanner.context
        top_two = set(np.argsort(-scanner.probabilities)[:2].tolist())
        assert top_two == {context.exon_start, context.exon_end - 1}

    @pytest.mark.parametrize("exon", [45, 51, 53])
    def test_both_sites_are_confidently_predicted(self, genome, exon):
        scanner = ss.SpliceSiteScanner(genome, exon)
        assert scanner.acceptor_probability > 0.5
        assert scanner.donor_probability > 0.5

    def test_interior_positions_score_far_lower(self, scanner51):
        context = scanner51.context
        interior = scanner51.probabilities[
            context.exon_start + 10 : context.exon_end - 10
        ]
        assert interior.max() < scanner51.acceptor_probability
        assert interior.max() < scanner51.donor_probability


class TestExonStrength:
    def test_weakest_site_is_the_minimum(self, scanner51):
        strength = scanner51.exon_strength()
        assert strength.weakest_site == min(
            strength.acceptor_prob, strength.donor_prob
        )

    def test_records_the_exon_number(self, scanner51):
        assert scanner51.exon_strength().exon == 51


class TestCandidateFeatures:
    def test_casimersen_is_detected_as_acceptor_spanning(self, genome):
        """Its known mechanism: it binds across the intron 44 junction."""
        scanner = ss.SpliceSiteScanner(genome, 45)
        offset = genome.find_target("CAATGCCATCCTGGAGTTCCTG", 45)
        features = scanner.features_for(offset, 22)
        assert features.covers_acceptor
        assert not features.covers_donor
        assert features.max_site_prob > 0.5

    def test_an_interior_site_covers_neither_boundary(self, genome, scanner51):
        context = scanner51.context
        features = scanner51.features_for(context.exon_start + 60, 25)
        assert not features.covers_acceptor
        assert not features.covers_donor

    def test_max_is_at_least_mean(self, scanner51):
        features = scanner51.features_for(scanner51.context.exon_start, 25)
        assert features.max_site_prob >= features.mean_site_prob

    def test_empty_window_is_zeroed(self, scanner51):
        features = scanner51.features_for(len(scanner51.probabilities) + 10, 25)
        assert features.max_site_prob == 0.0
        assert not features.covers_acceptor

    def test_as_dict_keys(self, scanner51):
        keys = set(scanner51.features_for(100, 25).as_dict())
        assert keys == {
            "max_site_prob",
            "mean_site_prob",
            "covers_acceptor",
            "covers_donor",
        }
