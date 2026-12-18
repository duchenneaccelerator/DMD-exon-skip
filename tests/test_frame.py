"""Frame arithmetic tests.

These run against a synthetic transcript so they do not depend on the Ensembl
build having been run. The tests that need real DMD exon lengths live in
test_reference.py and skip themselves when the reference TSV is absent.
"""

from __future__ import annotations

import pytest

from dmdskip.frame import (
    Deletion,
    FrameError,
    best_rescue,
    deleted_length,
    describe,
    frame_shift,
    is_in_frame,
    rescue_options,
)
from dmdskip.reference import DmdTranscript, Exon


@pytest.fixture
def toy() -> DmdTranscript:
    """Ten exons with deliberately chosen lengths.

    Lengths mod 3 run: 1, 2, 0, 1, 2, 0, 1, 2, 0, 1 — so every combination of
    shifts is reachable, and the total is a multiple of 3.
    """
    lengths = [31, 32, 33, 34, 35, 36, 37, 38, 39, 42]
    assert sum(lengths) % 3 == 0
    exons = [
        Exon(number=i + 1, length=n, start=i * 1000, end=i * 1000 + n)
        for i, n in enumerate(lengths)
    ]
    return DmdTranscript(exons, transcript_id="TOY")


class TestDeletion:
    def test_rejects_reversed_range(self):
        with pytest.raises(FrameError):
            Deletion(5, 3)

    def test_single_exon_allowed(self):
        assert Deletion(5, 5).exons() == range(5, 6)

    def test_str(self):
        assert str(Deletion(48, 50)) == "del48-50"
        assert str(Deletion(45, 45)) == "del45"


class TestFrameShift:
    def test_length_sums_exons(self, toy):
        assert deleted_length(toy, Deletion(1, 3)) == 31 + 32 + 33

    def test_in_frame_deletion(self, toy):
        # 31 + 32 = 63, divisible by 3
        assert frame_shift(toy, Deletion(1, 2)) == 0
        assert is_in_frame(toy, Deletion(1, 2))

    def test_out_of_frame_deletion(self, toy):
        assert frame_shift(toy, Deletion(1, 1)) == 31 % 3 == 1
        assert not is_in_frame(toy, Deletion(1, 1))

    def test_unknown_exon_raises(self, toy):
        with pytest.raises(FrameError, match="no exon"):
            deleted_length(toy, Deletion(99, 99))


class TestRescueOptions:
    def test_only_flanking_exons_are_candidates(self, toy):
        options = rescue_options(toy, Deletion(4, 6), max_exons=1)
        candidates = {o.exons for o in options}
        # exon 3 is immediately before, exon 7 immediately after
        assert candidates == {(3,), (7,)}

    def test_non_adjacent_exons_never_offered(self, toy):
        options = rescue_options(toy, Deletion(4, 6), max_exons=2)
        for option in options:
            for exon in option.exons:
                assert exon in (2, 3, 7, 8), f"exon {exon} is not adjacent"

    def test_restores_frame_is_computed_correctly(self, toy):
        deletion = Deletion(4, 4)  # 34 nt, shift 1
        options = {o.exons: o for o in rescue_options(toy, deletion, max_exons=1)}
        # skipping exon 3 adds 33 nt: 34 + 33 = 67, 67 % 3 == 1, no rescue
        assert options[(3,)].restores_frame is False
        assert options[(3,)].resulting_shift == 1
        # skipping exon 5 adds 35 nt: 34 + 35 = 69, divisible by 3, rescue
        assert options[(5,)].restores_frame is True
        assert options[(5,)].resulting_shift == 0

    def test_single_exon_options_come_first(self, toy):
        options = rescue_options(toy, Deletion(4, 6), max_exons=2)
        sizes = [o.n_exons for o in options]
        assert sizes == sorted(sizes)

    def test_max_exons_must_be_positive(self, toy):
        with pytest.raises(FrameError):
            rescue_options(toy, Deletion(4, 4), max_exons=0)

    def test_deletion_at_transcript_start_has_no_left_flank(self, toy):
        options = rescue_options(toy, Deletion(1, 2), max_exons=2)
        assert all(min(o.exons) > 2 for o in options)

    def test_deletion_at_transcript_end_has_no_right_flank(self, toy):
        options = rescue_options(toy, Deletion(9, 10), max_exons=2)
        assert all(max(o.exons) < 9 for o in options)


class TestBestRescue:
    def test_prefers_fewest_exons(self, toy):
        option = best_rescue(toy, Deletion(4, 4), max_exons=2)
        assert option is not None
        assert option.n_exons == 1
        assert option.restores_frame

    def test_returns_none_when_nothing_works(self, toy):
        # A deletion spanning everything but exon 1 leaves only exon 2 to skip.
        transcript = DmdTranscript(
            [
                Exon(number=1, length=3, start=0, end=3),
                Exon(number=2, length=3, start=10, end=13),
                Exon(number=3, length=1, start=20, end=21),
            ],
            transcript_id="TINY",
        )
        # del3 shifts by 1; skipping exon 2 adds 3, still shift 1.
        assert best_rescue(transcript, Deletion(3, 3), max_exons=1) is None


class TestDescribe:
    def test_flags_already_in_frame(self, toy):
        text = describe(toy, Deletion(1, 2))
        assert "already in-frame" in text

    def test_lists_working_options(self, toy):
        text = describe(toy, Deletion(4, 4), max_exons=1)
        assert "skip 5" in text
