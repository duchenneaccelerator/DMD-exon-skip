"""Tests for oligomer-name parsing and sequence derivation.

The COL7A1 cases are the valuable ones: they come from a different gene, a
different lab and a different publication than the DMD patent family the
convention was originally fitted on, and eSkip-Finder printed both the names and
the sequences, so they are an independent check that the acceptor-frame rule is
right rather than merely self-consistent.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from dmdskip.oligo import (
    OligoNameError,
    parse_oligo_name,
    reverse_complement,
)

FIXTURE = Path(__file__).resolve().parents[1] / "data" / "validation" / "col7a1_exon73_eskipfinder.json"


@pytest.fixture(scope="module")
def col7a1() -> dict:
    return json.loads(FIXTURE.read_text())


def test_parses_the_parts_of_a_name() -> None:
    name = parse_oligo_name("H73A(+16+40)")
    assert (name.species, name.exon, name.frame) == ("H", 73, "A")
    assert (name.first, name.second) == (16, 40)
    assert name.is_acceptor


def test_parses_a_donor_frame_name() -> None:
    name = parse_oligo_name("H58D(+17-07)")
    assert name.frame == "D"
    assert not name.is_acceptor
    assert (name.first, name.second) == (17, -7)


def test_tolerates_whitespace_from_pdf_copy_paste() -> None:
    assert parse_oligo_name("  H45A( -03 +19 ) ").exon == 45


@pytest.mark.parametrize(
    "bad",
    ["", "H73A", "73A(+16+40)", "H73X(+16+40)", "H73A(+16)", "H73A(16+40)", "hello"],
)
def test_rejects_unparseable_names(bad: str) -> None:
    with pytest.raises(OligoNameError):
        parse_oligo_name(bad)


def test_reverse_complement_round_trips() -> None:
    assert reverse_complement("ACGT") == "ACGT"
    assert reverse_complement("AAAC") == "GTTT"
    assert reverse_complement("AAAC", as_rna=True) == "GUUU"
    assert reverse_complement(reverse_complement("GGATTCCA")) == "GGATTCCA"


def test_reverse_complement_rejects_rubbish() -> None:
    with pytest.raises(OligoNameError):
        reverse_complement("ACGTX")
    with pytest.raises(OligoNameError):
        reverse_complement("")


def test_col7a1_oligos_match_the_published_sequences(col7a1: dict) -> None:
    """Every oligomer in eSkip-Finder's own worked example must reproduce."""
    exon = col7a1["input"]["exon"]
    assert col7a1["oligos"], "fixture carries no oligomers"
    for entry in col7a1["oligos"]:
        name = parse_oligo_name(entry["name"])
        derived = name.aso(exon, as_rna=True)
        assert derived == entry["sequence"], entry["name"]
        assert len(derived) == entry["length"]


def test_col7a1_target_windows_are_the_right_length(col7a1: dict) -> None:
    exon = col7a1["input"]["exon"]
    for entry in col7a1["oligos"]:
        name = parse_oligo_name(entry["name"])
        assert len(name.target(exon)) == name.second - name.first + 1


def test_col7a1_fixture_flanks_are_200_nt(col7a1: dict) -> None:
    """eSkip-Finder requires exactly 200 nt of each flanking intron."""
    assert len(col7a1["input"]["upstream_intron_200"]) == 200
    assert len(col7a1["input"]["downstream_intron_200"]) == 200


def test_acceptor_frame_crosses_into_the_upstream_intron() -> None:
    """Casimersen's window: 3 intronic nucleotides then 19 exonic ones.

    There is no position zero, so -3..+19 is 22 nucleotides, not 23.
    """
    exon = "GAAACA" + "T" * 20
    intron = "C" * 50 + "TTG"
    name = parse_oligo_name("H45A(-03+19)")
    target = name.target(exon, upstream_intron=intron)
    assert target.startswith("TTG")
    assert target[3:] == exon[:19]
    assert len(target) == 22


def test_acceptor_frame_rejects_position_zero() -> None:
    with pytest.raises(OligoNameError, match="no position zero"):
        parse_oligo_name("H45A(+00+19)").target("ACGT" * 10)


def test_donor_frame_takes_the_exon_tail_then_the_intron_head() -> None:
    exon = "A" * 30 + "GGGGG"
    intron = "TTTTTTT" + "C" * 40
    name = parse_oligo_name("H58D(+05-07)")
    assert name.target(exon, downstream_intron=intron) == "GGGGG" + "TTTTTTT"


def test_errors_when_the_window_runs_off_the_exon() -> None:
    with pytest.raises(OligoNameError, match="past the end"):
        parse_oligo_name("H45A(+10+99)").target("ACGT" * 5)


def test_errors_when_intron_context_is_missing() -> None:
    with pytest.raises(OligoNameError, match="upstream intron"):
        parse_oligo_name("H45A(-10+5)").target("ACGT" * 10)
    with pytest.raises(OligoNameError, match="downstream intron"):
        parse_oligo_name("H45D(+5-10)").target("ACGT" * 10)


def test_window_order_is_checked() -> None:
    with pytest.raises(OligoNameError, match="after its end"):
        parse_oligo_name("H45A(+40+16)").target("ACGT" * 20)
