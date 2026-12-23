"""Tests for the figures, the derived measurement tables and the dashboard.

Two things these guard that nothing else does.

**The licence boundary.** The eSkip-Finder export is not redistributable, so
the derived tables and the dashboard must carry aggregates and coordinates and
never an oligo sequence from it. A future convenience column could leak one
quietly; these tests fail if any does.

**Staleness.** The approved drugs' ranks were quoted by hand in the README for
months and went stale when the candidate scan started searching into the
introns. They are generated now, and this checks the generated table against
the names the figures and the dashboard mark.
"""

from __future__ import annotations

import csv
import json
import re
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
SCRIPTS = REPO / "scripts"
DATA = REPO / "data"
FIGURES = REPO / "docs" / "figures"

N_EXONS = 79
SEQUENCE = re.compile(r"\b[ACGTU]{15,}\b")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as fh:
        lines = [line for line in fh if not line.startswith("#")]
    return list(csv.DictReader(lines, delimiter="\t"))


class TestDerivedMeasurementTables:
    def test_located_sites_carry_no_sequence(self):
        rows = read_tsv(DATA / "eskip" / "measured_sites.tsv")
        assert rows, "measured_sites.tsv is empty"
        for row in rows:
            for field, value in row.items():
                assert not SEQUENCE.search(value or ""), (
                    f"{field} in {row['site_name']} looks like an oligo sequence; "
                    "the eSkip-Finder export is not redistributable"
                )

    def test_spread_columns_bracket_the_median(self):
        """min <= median <= max, or the figures draw whiskers the wrong way."""
        for row in read_tsv(DATA / "eskip" / "measured_sites.tsv"):
            low = float(row["min_skip_pct"])
            median = float(row["median_skip_pct"])
            high = float(row["max_skip_pct"])
            assert low <= median <= high, row["site_name"]

    def test_profile_is_ordinal_and_says_so(self):
        """The blocked profile must keep its caveat preamble.

        A bare TSV of `median_skip_pct` next to a rank would invite exactly the
        comparison the whole project refuses to make.
        """
        text = (DATA / "eskip" / "feature_profile.tsv").read_text()
        assert "ordinal" in text
        assert "matched blocks" in text
        rows = read_tsv(DATA / "eskip" / "feature_profile.tsv")
        assert {row["feature"] for row in rows} == {"rel_pos", "gc", "ese_density"}
        for row in rows:
            assert 0.0 <= float(row["mean_within_block_rank"]) <= 1.0

    def test_length_is_absent_from_the_blocked_profile(self):
        """Length is in the block key, so its within-block rank is 0.5 by
        construction. A bin table for it would read as a measured null."""
        rows = read_tsv(DATA / "eskip" / "feature_profile.tsv")
        assert all(row["feature"] != "length" for row in rows)

    def test_source_effect_shows_several_filings_per_oligomer(self):
        rows = read_tsv(DATA / "eskip" / "source_effect.tsv")
        by_site: dict[str, set[str]] = {}
        for row in rows:
            by_site.setdefault(row["site_name"], set()).add(row["source"])
        assert by_site, "source_effect.tsv is empty"
        assert all(len(sources) >= 3 for sources in by_site.values())
        golodirsen = [row for row in rows if row["site_name"] == "H53A(+36+60)"]
        assert len(golodirsen) >= 5
        spread = max(float(r["max_skip_pct"]) for r in golodirsen) - min(
            float(r["min_skip_pct"]) for r in golodirsen
        )
        assert spread > 80, "the cross-filing spread should be enormous; it is the finding"


class TestApprovedDrugRanks:
    def test_table_matches_the_names_the_figures_mark(self):
        sys.path.insert(0, str(SCRIPTS))
        rows = read_tsv(DATA / "predictions" / "approved_drug_ranks.tsv")
        assert {row["drug"] for row in rows} == {
            "casimersen",
            "eteplirsen",
            "golodirsen",
            "viltolarsen",
        }
        # Imported from the dashboard builder rather than from build_figures,
        # which needs matplotlib; the figure script is checked as text so the
        # two copies of this mapping cannot drift apart.
        from build_exon_dashboard import APPROVED  # noqa: PLC0415

        assert {row["coordinates"] for row in rows} == set(APPROVED)
        assert {row["drug"] for row in rows} == set(APPROVED.values())

        figures = (SCRIPTS / "build_figures.py").read_text()
        for coordinates, drug in APPROVED.items():
            assert f'"{coordinates}": "{drug}"' in figures

    def test_eteplirsen_is_not_tuned_away(self):
        """It ranks badly. That is recorded, not fixed."""
        rows = {row["drug"]: row for row in read_tsv(DATA / "predictions" / "approved_drug_ranks.tsv")}
        assert float(rows["eteplirsen"]["percentile_within_exon"]) > 50
        for drug in ("casimersen", "golodirsen", "viltolarsen"):
            assert float(rows[drug]["percentile_within_exon"]) < 5


class TestCommittedFigures:
    def test_one_site_map_per_exon(self):
        maps = sorted((FIGURES / "exons").glob("exon-*.svg"))
        assert len(maps) == N_EXONS
        numbers = {int(path.stem.split("-")[1]) for path in maps}
        assert numbers == set(range(1, N_EXONS + 1))

    @pytest.mark.parametrize(
        "name",
        [
            "feature-scoreboard.svg",
            "position-effect.svg",
            "content-features.svg",
            "source-effect.svg",
            "evidence-density.svg",
        ],
    )
    def test_summary_figure_exists_and_is_svg(self, name):
        text = (FIGURES / name).read_text()
        assert text.lstrip().startswith("<?xml") or "<svg" in text[:400]

    def test_no_figure_claims_a_predicted_percentage(self):
        """The axis labels are part of the honesty rules, not decoration."""
        for path in FIGURES.glob("*.svg"):
            text = path.read_text().lower()
            assert "predicted skipping" not in text
            assert "predicted efficiency" not in text


class TestDashboard:
    @pytest.fixture(scope="class")
    def page(self, tmp_path_factory) -> str:
        out = tmp_path_factory.mktemp("dash") / "exon_dashboard.html"
        result = subprocess.run(
            [sys.executable, str(SCRIPTS / "build_exon_dashboard.py"), "--out", str(out)],
            capture_output=True,
            text=True,
            timeout=300,
            cwd=REPO,
        )
        assert result.returncode == 0, result.stderr
        return out.read_text()

    def test_every_exon_is_present(self, page):
        payload = json.loads(
            page.split('<script id="data" type="application/json">')[1].split("</script>")[0]
        )
        assert len(payload["exons"]) == N_EXONS
        assert {exon["exon"] for exon in payload["exons"]} == set(range(1, N_EXONS + 1))

    def test_placeholders_are_filled(self, page):
        assert "/*__DATA__*/" not in page
        assert "__SHA__" not in page

    def test_measured_rows_carry_no_sequence(self, page):
        payload = json.loads(
            page.split('<script id="data" type="application/json">')[1].split("</script>")[0]
        )
        index = payload["measured_fields"]
        assert "sequence" not in index and "aso" not in index
        for exon in payload["exons"]:
            for row in exon["measured"]:
                for value in row:
                    if isinstance(value, str):
                        assert not SEQUENCE.search(value)

    def test_the_page_states_what_it_may_not_claim(self, page):
        assert "predicted skipping percentage" in page
        assert "ordinal rank" in page


class TestProseMatchesTheGeneratedRanks:
    """The prose quotes ranks that only the tables should own.

    Regenerating the ranked candidates moves these by a place or two, and the
    markdown does not move with them. This happened in PR #24: averaging rank
    ties inside the scoring function shifted eteplirsen from 860 to 857 and
    exon 34's lead from 342 to 341, and four documents went on quoting the old
    figures. Anywhere a document names one of these coordinates on the same
    line as an "N of M", the N and the M must be the ones in the table.
    """

    RANKED = (
        ("predictions/approved_drug_ranks.tsv", "rank_all", "of_all_candidates"),
        ("predictions/approved_drug_ranks.tsv", "rank_passing", "of_passing_candidates"),
        ("predictions/documented_lead_ranks.tsv", "heuristic_rank", "of_passing_candidates"),
    )

    @staticmethod
    def _expected() -> dict[str, set[tuple[int, int]]]:
        """coordinates -> every (rank, total) pair the tables support."""
        pairs: dict[str, set[tuple[int, int]]] = {}
        for name, rank_key, total_key in TestProseMatchesTheGeneratedRanks.RANKED:
            for row in read_tsv(DATA / name):
                key = row.get("coordinates") or row["documented_lead"]
                pairs.setdefault(key, set()).add((int(row[rank_key]), int(row[total_key])))
        return pairs

    def test_no_document_quotes_a_stale_rank(self):
        expected = self._expected()
        quoted = re.compile(r"\b([\d,]+) of ([\d,]+)\b")
        stale: list[str] = []
        checked = 0
        for path in sorted((REPO / "docs").glob("*.md")) + [REPO / "README.md"]:
            for number, line in enumerate(path.read_text().splitlines(), start=1):
                for coordinates, pairs in expected.items():
                    if coordinates not in line:
                        continue
                    for rank, total in quoted.findall(line):
                        found = (int(rank.replace(",", "")), int(total.replace(",", "")))
                        checked += 1
                        if found not in pairs:
                            stale.append(
                                f"{path.relative_to(REPO)}:{number}: {coordinates} "
                                f"quoted as {found[0]} of {found[1]}; the table says "
                                + " or ".join(f"{r} of {t}" for r, t in sorted(pairs))
                            )
        assert not stale, "stale ranks in prose:\n" + "\n".join(stale)
        assert checked, "the scan matched nothing, so it is not guarding anything"
