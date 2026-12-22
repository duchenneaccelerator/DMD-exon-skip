"""Tests for the cross-exon designability ranking.

These pin the two things that would silently invalidate the table: the
calibrated thresholds, and the claim that its columns are cross-exon
comparable. They do not assert that any exon is more skippable than another --
that is a finding, not a property, and docs/exon-skippability.md explains why
it is not predictable at all.
"""

from __future__ import annotations

import csv
import importlib.util
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
TABLE = ROOT / "data" / "predictions" / "exon_skippability.tsv"


def load_script():
    path = ROOT / "scripts" / "build_exon_skippability.py"
    spec = importlib.util.spec_from_file_location("build_exon_skippability", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def script():
    return load_script()


def test_thresholds_are_the_calibrated_ones(script):
    """Changing one of these changes every number in the published doc.

    The values come from scripts/calibrate_skippability_rules.py, run over
    2,044 measurements inside matched blocks. If a future change moves one,
    this test should fail and the doc should be regenerated with it.
    """
    assert script.MIN_GC == 0.45
    assert script.MIN_ESE_DENSITY == 0.40
    assert script.MAX_REL_START == 0.20
    assert script.MIN_EXONIC_BASES == 6
    assert script.UPSTREAM_REACH == 10


def test_upstream_reach_admits_casimersen(script):
    """Casimersen starts 3 nt before its exon. The acceptor zone must reach it."""
    assert script.UPSTREAM_REACH >= 3


def test_blocks_counts_non_overlapping_regions(script):
    class FakeCandidate:
        def __init__(self, offset, length):
            self.offset = offset
            self.length = length

    class Fake:
        def __init__(self, offset, length):
            self.candidate = FakeCandidate(offset, length)

    assert script.blocks_of([]) == 0
    # Two windows 14 nt apart overlap: one block, not two. A fallback that close
    # shares nearly every liability with the lead.
    assert script.blocks_of([Fake(0, 20), Fake(14, 20)]) == 1
    assert script.blocks_of([Fake(0, 20), Fake(40, 20)]) == 2
    assert script.blocks_of([Fake(0, 20), Fake(10, 20), Fake(60, 20)]) == 2


def test_band_requires_separated_sites(script):
    assert script.band(0.5, 10, 3) == "wide"
    assert script.band(0.1, 10, 2) == "adequate"
    assert script.band(0.1, 10, 1) == "single site"
    assert script.band(0.0, 0, 2) == "off-zone only"
    assert script.band(0.0, 0, 0) == "none found"


@pytest.mark.skipif(not TABLE.exists(), reason="ranking not built")
def test_table_is_complete_and_consistent():
    with TABLE.open() as handle:
        rows = list(
            csv.DictReader(
                [line for line in handle if not line.startswith("#")], delimiter="\t"
            )
        )
    assert len(rows) == 79
    assert {int(row["exon"]) for row in rows} == set(range(1, 80))
    assert [int(row["skippability_rank"]) for row in rows] == list(range(1, 80))

    for row in rows:
        zone = int(row["acceptor_zone_windows"])
        hq = int(row["hq_zone_sites"])
        assert hq <= zone
        assert int(row["passing"]) <= int(row["candidates"])
        assert int(row["hq_zone_sites"]) <= int(row["hq_anywhere_sites"])
        rate = float(row["hq_zone_rate"])
        assert rate == pytest.approx(hq / zone, abs=1e-3) if zone else rate == 0.0
        # The relaxed rule is a superset of the strict one, always.
        assert float(row["hq_zone_rate_relaxed"]) >= rate

    rates = [float(row["hq_zone_rate"]) for row in rows]
    assert rates == sorted(rates, reverse=True)


@pytest.mark.skipif(not TABLE.exists(), reason="ranking not built")
def test_the_ranking_is_not_a_proxy_for_exon_length():
    """If it were, it would be measuring opportunity to search, not site quality.

    Measured Spearman is +0.008; this asserts only that it stays near zero.
    """
    with TABLE.open() as handle:
        rows = list(
            csv.DictReader(
                [line for line in handle if not line.startswith("#")], delimiter="\t"
            )
        )
    lengths = [float(row["exon_length_nt"]) for row in rows]
    rates = [float(row["hq_zone_rate"]) for row in rows]

    def ranks(values):
        order = sorted(range(len(values)), key=lambda i: values[i])
        out = [0.0] * len(values)
        for position, index in enumerate(order):
            out[index] = float(position)
        return out

    a, b = ranks(lengths), ranks(rates)
    mean_a = sum(a) / len(a)
    mean_b = sum(b) / len(b)
    num = sum((a[i] - mean_a) * (b[i] - mean_b) for i in range(len(a)))
    den = (
        sum((v - mean_a) ** 2 for v in a) * sum((v - mean_b) ** 2 for v in b)
    ) ** 0.5
    assert abs(num / den) < 0.25
