"""The exons 1-25 table, and the one gene-wide count the prose quotes.

The zone-site count moved from 28 to 30 when the common-variant filter was
added, and three documents quoted the old figure. That is the same drift the
ranked-table test catches for ranks, so it gets the same treatment here.
"""

from __future__ import annotations

import csv
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
TABLE = ROOT / "data" / "predictions" / "exons_1_25.tsv"
SKIPPABILITY = ROOT / "data" / "predictions" / "exon_skippability.tsv"
DOCS = sorted((ROOT / "docs").glob("*.md")) + [ROOT / "README.md"]


def read_tsv(path: Path) -> list[dict]:
    with path.open() as handle:
        return list(
            csv.DictReader(
                (line for line in handle if not line.startswith("#")), delimiter="\t"
            )
        )


@pytest.fixture(scope="module")
def rows() -> list[dict]:
    return read_tsv(TABLE)


def test_one_row_per_exon(rows: list[dict]) -> None:
    assert [int(r["exon"]) for r in rows] == list(range(1, 26))


def test_verdicts_follow_the_stated_rule(rows: list[dict]) -> None:
    """Every verdict is reproducible from the three columns it reads."""
    for row in rows:
        exon = int(row["exon"])
        zone = int(row["hq_zone_sites"])
        anywhere = int(row["hq_anywhere_sites"])
        blocks = int(row["hq_fallback_blocks"])
        if exon == 1:
            expected = "not a target (start codon)"
        elif anywhere <= 5:
            expected = "no good site"
        elif zone == 0:
            expected = "off-zone only"
        elif blocks >= 2:
            expected = "pursue"
        else:
            expected = "pursue, one site only"
        assert row["verdict"] == expected, f"exon {exon}"


def test_designability_columns_match_the_source_table(rows: list[dict]) -> None:
    source = {int(r["exon"]): r for r in read_tsv(SKIPPABILITY)}
    for row in rows:
        other = source[int(row["exon"])]
        assert row["hq_zone_sites"] == other["hq_zone_sites"]
        assert row["hq_anywhere_sites"] == other["hq_anywhere_sites"]
        assert row["designability"] == other["designability"]


def test_the_headline_zone_count_is_not_stale() -> None:
    """No document may quote a zone-site count the table has moved past."""
    actual = sum(
        1 for r in read_tsv(SKIPPABILITY) if int(r["hq_zone_sites"]) == 0
    )
    pattern = re.compile(
        r"\b(\d+) of 79 exons (?:have|contain) no high-quality (?:site|acceptor-zone)"
    )
    stale = []
    quoted = 0
    for path in DOCS:
        for number, line in enumerate(path.read_text().splitlines(), start=1):
            for match in pattern.findall(line):
                quoted += 1
                if int(match) != actual:
                    stale.append(
                        f"{path.relative_to(ROOT)}:{number}: quotes {match}, "
                        f"the table says {actual}"
                    )
    assert quoted >= 1, "nothing quotes the count; has the claim been renamed?"
    assert not stale, "stale zone-site counts:\n" + "\n".join(stale)


def test_exon_two_has_no_designable_site(rows: list[dict]) -> None:
    """The sharpest result in the block, and the one most likely to be lost."""
    exon_two = next(r for r in rows if r["exon"] == "2")
    assert int(exon_two["hq_anywhere_sites"]) == 0
    assert exon_two["verdict"] == "no good site"
