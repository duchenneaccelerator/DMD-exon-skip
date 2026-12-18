"""Tests against the real DMD reference, including clinical ground truth.

These skip themselves when data/reference/dmd_exons.tsv is absent, so a fresh
checkout still has a green suite before `scripts/build_reference.py` has run.

The clinical cases below are the real value of this file. They check the frame
arithmetic against mutations whose correct answer is known from the approved
drugs' own indications: if skipping exon 51 did not rescue del48-50, eteplirsen
would not exist.
"""

from __future__ import annotations

import pytest

from dmdskip.frame import Deletion, best_rescue, frame_shift, rescue_options
from dmdskip.reference import (
    EXPECTED_CDS_LENGTH,
    ReferenceError,
    default_reference_path,
    load_transcript,
)

pytestmark = pytest.mark.skipif(
    not default_reference_path().exists(),
    reason="reference not built; run python scripts/build_reference.py",
)


@pytest.fixture(scope="module")
def dmd():
    return load_transcript()


class TestReferenceIntegrity:
    def test_has_79_exons(self, dmd):
        assert len(dmd) == 79

    def test_exon_numbering_is_gapless(self, dmd):
        assert dmd.exon_numbers == list(range(1, 80))

    def test_cds_length_matches_dp427m(self, dmd):
        assert dmd.cds_length == EXPECTED_CDS_LENGTH

    def test_cds_is_a_whole_number_of_codons(self, dmd):
        assert dmd.cds_length % 3 == 0

    def test_validate_passes(self, dmd):
        dmd.validate()

    def test_validate_catches_a_wrong_total(self, dmd):
        with pytest.raises(ReferenceError, match="expected"):
            dmd.validate(expected_cds=EXPECTED_CDS_LENGTH + 3)

    def test_missing_file_gives_actionable_error(self, tmp_path):
        with pytest.raises(ReferenceError, match="build_reference"):
            load_transcript(tmp_path / "absent.tsv")


class TestApprovedDrugIndications:
    """Each case is a deletion the four approved drugs are indicated for."""

    @pytest.mark.parametrize(
        "deletion",
        [
            Deletion(48, 50),
            Deletion(45, 50),
            Deletion(49, 50),
            Deletion(50, 50),
            Deletion(52, 52),
        ],
    )
    def test_exon_51_skipping_rescues(self, dmd, deletion):
        """Eteplirsen's amenable deletions: skipping exon 51 restores frame."""
        assert frame_shift(dmd, deletion) != 0, "should be out of frame to start"
        options = {o.exons: o for o in rescue_options(dmd, deletion, max_exons=1)}
        assert options[(51,)].restores_frame

    @pytest.mark.parametrize(
        "deletion",
        [Deletion(45, 52), Deletion(50, 52), Deletion(52, 52)],
    )
    def test_exon_53_skipping_rescues(self, dmd, deletion):
        """Golodirsen and viltolarsen both target exon 53."""
        assert frame_shift(dmd, deletion) != 0
        options = {o.exons: o for o in rescue_options(dmd, deletion, max_exons=1)}
        assert options[(53,)].restores_frame

    @pytest.mark.parametrize(
        "deletion",
        [Deletion(46, 47), Deletion(46, 48), Deletion(46, 49), Deletion(46, 51)],
    )
    def test_exon_45_skipping_rescues(self, dmd, deletion):
        """Casimersen's amenable deletions."""
        assert frame_shift(dmd, deletion) != 0
        options = {o.exons: o for o in rescue_options(dmd, deletion, max_exons=1)}
        assert options[(45,)].restores_frame

    def test_exon_52_deletion_has_two_rescues(self, dmd):
        """del52 is amenable to both 51 and 53 skipping, a known double case."""
        working = {
            o.exons[0]
            for o in rescue_options(dmd, Deletion(52, 52), max_exons=1)
            if o.restores_frame
        }
        assert working == {51, 53}


class TestKnownInFrameDeletions:
    """In-frame deletions cause Becker, not Duchenne, and need no skipping."""

    @pytest.mark.parametrize(
        "deletion",
        [Deletion(45, 47), Deletion(45, 48), Deletion(48, 51)],
    )
    def test_in_frame_deletions_are_detected(self, dmd, deletion):
        assert frame_shift(dmd, deletion) == 0


class TestExonLengths:
    """Spot checks on individual exon lengths, which the whole model rests on."""

    @pytest.mark.parametrize(
        "number,length",
        [(45, 176), (51, 233), (53, 212)],
    )
    def test_therapeutic_target_exon_lengths(self, dmd, number, length):
        assert dmd.exon(number).length == length

    def test_all_three_target_exons_are_frame_shifting(self, dmd):
        """Each is not a multiple of 3, which is why skipping them changes frame."""
        for number in (45, 51, 53):
            assert dmd.exon(number).length % 3 != 0


class TestBestRescue:
    def test_prefers_single_exon_skip_for_del48_50(self, dmd):
        option = best_rescue(dmd, Deletion(48, 50), max_exons=2)
        assert option is not None
        assert option.n_exons == 1
        assert option.exons == (51,)
