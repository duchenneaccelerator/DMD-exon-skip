"""End-to-end smoke tests for the command-line scripts.

These exist because `rank_all_exons.py` — the project's headline deliverable —
once shipped broken on main for several commits. A scoring change added four
fields to `as_row()` without updating the script's `COLUMNS` list, so
`csv.DictWriter` raised before writing a single line. Every unit test passed
throughout, because no test ever ran the script.

So these tests actually execute the scripts in a subprocess and check the
files they claim to write. They are slower than the rest of the suite and
worth it.
"""

from __future__ import annotations

import csv
import subprocess
import sys
from pathlib import Path

import pytest

from dmdskip.sequence import default_paths

REPO = Path(__file__).resolve().parents[1]
SCRIPTS = REPO / "scripts"
_fasta, _spans = default_paths()

pytestmark = pytest.mark.skipif(
    not (_fasta.exists() and _spans.exists()),
    reason="sequence data not built; run python scripts/build_sequences.py",
)


def run(script: str, *args: str) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, str(SCRIPTS / script), *args],
        capture_output=True,
        text=True,
        timeout=600,
        cwd=REPO,
    )


class TestRankAllExons:
    """The deliverable. If this breaks, the project produces nothing."""

    @pytest.fixture(scope="class")
    def output(self, tmp_path_factory):
        out_dir = tmp_path_factory.mktemp("predictions")
        result = run(
            "rank_all_exons.py",
            "--exons",
            "45,51,53",
            "--top",
            "5",
            "--lengths",
            "22,25",
            "--out-dir",
            str(out_dir),
        )
        return result, out_dir

    def test_exits_cleanly(self, output):
        result, _ = output
        assert result.returncode == 0, (
            f"rank_all_exons.py failed:\n{result.stderr[-3000:]}"
        )

    def test_writes_both_tables(self, output):
        _, out_dir = output
        assert (out_dir / "ranked_candidates.tsv").exists()
        assert (out_dir / "exon_summary.tsv").exists()

    def test_ranked_table_has_rows_for_every_exon(self, output):
        _, out_dir = output
        with (out_dir / "ranked_candidates.tsv").open(newline="") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        assert rows, "no candidates written"
        assert {int(r["exon"]) for r in rows} == {45, 51, 53}

    def test_every_declared_column_is_populated(self, output):
        """Catches the class of bug that broke this script before.

        A field present in as_row() but missing from COLUMNS crashes the
        writer; the reverse leaves a column silently empty for every row.
        """
        _, out_dir = output
        with (out_dir / "ranked_candidates.tsv").open(newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            rows = list(reader)
            columns = reader.fieldnames or []

        # Splice columns are blank unless Pangolin scoring is switched on, and
        # `flags` is blank by construction when only passing candidates are
        # reported, which is the default.
        optional = {
            "max_site_prob",
            "covers_acceptor",
            "covers_donor",
            "rank_splice",
            "flags",
        }
        for column in columns:
            if column in optional:
                continue
            assert any(
                str(row[column]).strip() != "" for row in rows
            ), f"column {column!r} is empty in every row"

    def test_respects_top_n(self, output):
        _, out_dir = output
        with (out_dir / "ranked_candidates.tsv").open(newline="") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        for exon in (45, 51, 53):
            assert sum(1 for r in rows if int(r["exon"]) == exon) <= 5

    def test_ranks_are_ordered_within_each_exon(self, output):
        _, out_dir = output
        with (out_dir / "ranked_candidates.tsv").open(newline="") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        for exon in (45, 51, 53):
            ranks = [
                int(r["within_exon_rank"]) for r in rows if int(r["exon"]) == exon
            ]
            assert ranks == sorted(ranks)
            assert ranks[0] == 1

    def test_summary_has_one_row_per_exon(self, output):
        _, out_dir = output
        with (out_dir / "exon_summary.tsv").open(newline="") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        assert len(rows) == 3
        assert all(int(r["passing"]) > 0 for r in rows)


class TestRowColumnAgreement:
    """Guards the script's COLUMNS list against the scoring function."""

    def test_columns_cover_every_as_row_field(self):
        from dmdskip.score import score_exon
        from dmdskip.sequence import load_genome

        sys.path.insert(0, str(SCRIPTS))
        from rank_all_exons import COLUMNS  # noqa: E402

        genome = load_genome()
        scored = score_exon(genome, 51, lengths=(25,), region="exon")
        assert scored, "no candidates to check against"

        produced = set(scored[0].as_row())
        declared = set(COLUMNS) - {"within_exon_rank"}
        missing = produced - declared
        assert not missing, f"as_row() emits fields COLUMNS does not declare: {missing}"


class TestBenchmarkScripts:
    def test_benchmark_features_runs(self):
        result = run("benchmark_features.py")
        assert result.returncode == 0, result.stderr[-2000:]
        assert "eteplirsen" in result.stdout
