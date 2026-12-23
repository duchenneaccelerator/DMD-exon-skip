"""Tests for the source audit's exclusions.

The corrected table itself lives in project files and is not redistributable,
so these tests run the classifier over synthetic rows that reproduce each
pattern the audit found, plus a check that the committed before/after table
stays self-consistent.
"""

from __future__ import annotations

import csv
import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

_spec = importlib.util.spec_from_file_location(
    "build_corrected_measurements", ROOT / "scripts" / "build_corrected_measurements.py"
)
_module = importlib.util.module_from_spec(_spec)
assert _spec.loader is not None
_spec.loader.exec_module(_module)

CATEGORICAL = "US/2012/270925"


def row(row_id, **kw):
    base = {
        "row_id": row_id,
        "usable": "yes",
        "pct_skipping": "10.0",
        "source": "SOME/PATENT",
        "sequence": "ACGTACGTACGTACGTACGT",
        "target_exon": "51",
        "concentration_uM": "5.0",
        "chemistry": "PMO",
    }
    base.update(kw)
    return base


def test_categorical_zero_is_censored():
    rows = [row("R1", source=CATEGORICAL, pct_skipping="0.0")]
    assert _module.classify(rows) == {"R1": "censored"}


def test_a_real_number_from_a_categorical_source_is_kept():
    """Those filings do carry a few genuine percentages; only the zeros are words."""
    rows = [row("R1", source=CATEGORICAL, pct_skipping="100.0")]
    assert _module.classify(rows) == {}


def test_a_zero_from_any_other_source_is_kept():
    rows = [row("R1", pct_skipping="0.0")]
    assert _module.classify(rows) == {}


def test_off_target_sources_are_dropped():
    rows = [
        row("R1", source="EP/3279324", target_exon="80"),
        row("R2", source="29246294", target_exon="23"),
    ]
    assert _module.classify(rows) == {"R1": "not_dmd", "R2": "not_dmd"}


def test_duplicates_keep_exactly_one_row():
    rows = [row("R3"), row("R1"), row("R2")]
    reason = _module.classify(rows)
    assert reason == {"R2": "redundant", "R3": "redundant"}, reason


def test_the_survivor_is_deterministic():
    assert "R1" not in _module.classify([row("R2"), row("R1")])


def test_an_excluded_row_does_not_knock_out_the_copy_we_keep():
    """A censored duplicate must not be the one row that survives its group."""
    rows = [
        row("R1", source=CATEGORICAL, pct_skipping="0.0"),
        row("R2", pct_skipping="0.0"),
    ]
    reason = _module.classify(rows)
    assert reason == {"R1": "censored"}


def test_unusable_rows_are_left_alone():
    rows = [row("R1", usable="no", source="EP/3279324")]
    assert _module.classify(rows) == {}


def test_rows_with_no_value_are_left_alone():
    rows = [row("R1", pct_skipping="", source="EP/3279324")]
    assert _module.classify(rows) == {}


def _rerun_rows():
    path = ROOT / "data" / "eskip" / "corrected_corpus_rerun.tsv"
    with path.open(encoding="utf-8") as handle:
        lines = [l for l in handle if not l.startswith("#")]
    return list(csv.DictReader(lines, delimiter="\t"))


def test_rerun_table_is_well_formed():
    rows = _rerun_rows()
    assert len(rows) >= 25
    allowed = {"holds", "weaker", "withdrawn", "new"}
    for r in rows:
        assert r["verdict"] in allowed, r
        assert r["script"] and r["quantity"] and r["before"] and r["after"]


def test_the_headline_did_not_move():
    """If this ever fails, the project's one load-bearing number has changed."""
    rows = _rerun_rows()
    headline = [r for r in rows if "ese+binding+pos" in r["quantity"]]
    assert len(headline) == 1
    assert headline[0]["before"] == "0.331"
    assert headline[0]["after"] == "0.331"
    assert headline[0]["verdict"] == "holds"


def test_the_withdrawn_rows_are_the_ones_the_docs_withdraw():
    withdrawn = {r["quantity"] for r in _rerun_rows() if r["verdict"] == "withdrawn"}
    assert withdrawn == {
        "exons whose peak skipping is 0%",
        "rho(measurement count, measured response)",
        "rho(both flanking intron lengths, measured response)",
    }, withdrawn


def test_the_committed_tables_say_which_corpus_they_came_from():
    """Regenerating these from the uncorrected export must not pass silently."""
    for name in (
        "measured_sites.tsv",
        "feature_profile.tsv",
        "source_effect.tsv",
    ):
        path = ROOT / "data" / "eskip" / name
        header = "".join(
            line for line in path.read_text(encoding="utf-8").splitlines(True)
            if line.startswith("#")
        )
        assert "CORRECTED corpus" in header, name
        assert "build_corrected_measurements.py" in header, name
