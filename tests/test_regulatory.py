"""Tests for ESE/ESS hexamer features.

The integrity tests on the score table are load-bearing. The table was taken
from a third-party mirror because the authors' own host is unreachable from
this build environment, so these assertions are what justify trusting it:
they check the published counts from Ke et al. 2011 exactly. If the file is
ever swapped or corrupted, the suite fails rather than quietly scoring
everything differently.
"""

from __future__ import annotations

import pytest

from dmdskip.features import regulatory as reg

pytestmark = pytest.mark.skipif(
    not reg.default_scores_path().exists(),
    reason="ESRseq score table not present",
)


@pytest.fixture(scope="module")
def scores():
    return reg.load_scores()


class TestScoreTableIntegrity:
    def test_has_2272_hexamers(self, scores):
        assert len(scores) == 2272

    def test_published_ese_count(self, scores):
        """Ke et al. 2011 report 1,182 ESEseq hexamers."""
        assert sum(1 for v in scores.values() if v > 0) == 1182

    def test_published_ess_count(self, scores):
        """Ke et al. 2011 report 1,090 ESSseq hexamers."""
        assert sum(1 for v in scores.values() if v < 0) == 1090

    def test_no_zero_scores(self, scores):
        """Every listed hexamer reached significance, so none scores exactly 0."""
        assert not [h for h, v in scores.items() if v == 0]

    def test_all_keys_are_acgt_hexamers(self, scores):
        for hexamer in scores:
            assert len(hexamer) == 6
            assert not set(hexamer) - set("ACGT")

    def test_score_range(self, scores):
        values = list(scores.values())
        assert min(values) == pytest.approx(-1.061, abs=1e-3)
        assert max(values) == pytest.approx(1.0339, abs=1e-4)

    def test_missing_file_raises(self, tmp_path):
        with pytest.raises(reg.RegulatoryError, match="not found"):
            reg.load_scores(str(tmp_path / "absent.tsv"))

    def test_malformed_table_raises(self, tmp_path):
        bad = tmp_path / "bad.tsv"
        bad.write_text("NOTAHEXAMER\t1.0\n")
        with pytest.raises(reg.RegulatoryError, match="6-mer"):
            reg.load_scores(str(bad))

    def test_duplicate_hexamer_raises(self, tmp_path):
        bad = tmp_path / "dup.tsv"
        bad.write_text("AGAAGA\t1.0\nAGAAGA\t0.5\n")
        with pytest.raises(reg.RegulatoryError, match="duplicate"):
            reg.load_scores(str(bad))


class TestHexamerScores:
    def test_counts_overlapping_windows(self):
        values = reg.hexamer_scores("A" * 11)
        assert len(values) == 11 - 6 + 1

    def test_short_sequence_gives_nothing(self):
        assert reg.hexamer_scores("ACGTA") == []

    def test_unknown_hexamer_scores_zero(self):
        """Hexamers absent from the table are not significant, so they score 0."""
        assert reg.hexamer_scores("NNNNNN") == [0.0]

    def test_known_enhancer_scores_positive(self, scores):
        assert scores["AGAAGA"] > 0
        assert reg.hexamer_scores("AGAAGA")[0] == pytest.approx(scores["AGAAGA"])

    def test_case_insensitive(self):
        assert reg.hexamer_scores("agaaga") == reg.hexamer_scores("AGAAGA")


class TestFeatures:
    def test_empty_sequence_is_all_zero(self):
        features = reg.features_for("")
        assert features.n_hexamers == 0
        assert features.esr_sum == 0.0

    def test_densities_sum_to_at_most_one(self):
        features = reg.features_for("AGAAGAGAAGATGACGTCTCGTCG")
        assert 0 <= features.ese_density <= 1
        assert 0 <= features.ess_density <= 1
        assert features.ese_density + features.ess_density <= 1

    def test_sum_splits_into_ese_and_ess(self):
        features = reg.features_for("AGAAGAGAAGATGACGTCTCGTCGATTTTT")
        assert features.esr_sum == pytest.approx(features.ese_sum + features.ess_sum)

    def test_mean_is_sum_over_count(self):
        features = reg.features_for("AGAAGAGAAGATGACGTC")
        assert features.esr_mean == pytest.approx(
            features.esr_sum / features.n_hexamers
        )

    def test_enhancer_rich_beats_silencer_rich(self, scores):
        enhancers = sorted(scores, key=lambda h: -scores[h])[:4]
        silencers = sorted(scores, key=lambda h: scores[h])[:4]
        assert reg.features_for("".join(enhancers)).esr_sum > reg.features_for(
            "".join(silencers)
        ).esr_sum

    def test_as_dict_keys(self):
        keys = set(reg.features_for("AGAAGAGAAGAT").as_dict())
        assert keys == {
            "esr_sum",
            "esr_mean",
            "ese_density",
            "ess_density",
            "ese_sum",
            "ess_sum",
            "n_hexamers",
        }


class TestProfile:
    def test_length_lines_up_with_candidate_offsets(self):
        sequence = "AGAAGA" * 10  # 60 nt
        window = 25
        values = reg.profile(sequence, window)
        assert len(values) == len(sequence) - window + 1

    def test_matches_direct_computation(self):
        sequence = "AGAAGAGAAGATGACGTCTCGTCGATTTTTACGTACGTACGT"
        window = 20
        values = reg.profile(sequence, window)
        for offset, value in enumerate(values):
            direct = sum(reg.hexamer_scores(sequence[offset : offset + window]))
            assert value == pytest.approx(direct)

    def test_window_shorter_than_hexamer_raises(self):
        with pytest.raises(reg.RegulatoryError):
            reg.profile("ACGTACGTACGT", 5)

    def test_sequence_shorter_than_window_gives_nothing(self):
        assert reg.profile("ACGTACGTACGT", 50) == []
