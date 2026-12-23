"""Tests for the data-provenance tables.

The per-document table lives at data/predictions/measurement_provenance.tsv and is
written by scripts/describe_measurement_provenance.py, which needs the export and so
cannot run in CI. These tests guard the committed copy of it either way.

Two things are guarded here. First, that the committed tables still match the files
and the registry they were generated from. Second -- and this is the one that matters
legally -- that the published per-document table carries no oligo sequence and no
individual measurement, because the raw eSkip-Finder export may not leave
/mnt/project-files.
"""

from __future__ import annotations

import csv
import importlib.util
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
SOURCES = ROOT / "data" / "provenance" / "sources.tsv"
ESKIP_SOURCES = ROOT / "data" / "predictions" / "measurement_provenance.tsv"
EXPORT = Path("/mnt/project-files/sequences/eskip/eskip_measurements.tsv")

VALID_TAGS = {"sourced", "computed", "estimate", "n/a"}


def _load(path: Path):
    spec = importlib.util.spec_from_file_location(path.stem, path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def _rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as fh:
        lines = [line for line in fh if not line.startswith("#")]
    return list(csv.DictReader(lines, delimiter="\t"))


def test_sources_table_is_current():
    """The committed table matches the registry, and the counts match the files.

    This passes with or without the gitignored files present: counts are verified
    when the file is reachable and left alone when it is not.
    """
    module = _load(ROOT / "scripts" / "build_provenance.py")
    assert module.main(["--check"]) == 0


def test_every_source_row_is_complete():
    rows = _rows(SOURCES)
    assert len(rows) >= 20
    ids = [r["source_id"] for r in rows]
    assert len(set(ids)) == len(ids), "duplicate source_id"
    for row in rows:
        for column, value in row.items():
            assert value.strip(), f"{row['source_id']} has an empty {column}"
        assert row["records_tag"] in VALID_TAGS, row["records_tag"]
        # The whole point of the table: no source may be listed without a citation
        # or without the caveat that travels with it.
        assert len(row["citation"]) > 10, row["source_id"]
        assert len(row["key_limitation"]) > 10, row["source_id"]


def test_the_one_source_of_measured_efficiency_is_named_as_such():
    """If this ever stops being true, the comparability report needs rewriting."""
    rows = {r["source_id"]: r for r in _rows(SOURCES)}
    assert "eskip-finder-export" in rows
    assert "never scraped" in rows["eskip-finder-export"]["access_route"].lower() or (
        "not scraped" in rows["eskip-finder-export"]["access_route"].lower()
    )
    assert "gitignored" in rows["eskip-finder-export"]["held_in"]


def test_published_eskip_table_carries_no_sequences_or_measurements():
    """The standing rule: aggregate statistics may be published, raw rows may not."""
    rows = _rows(ESKIP_SOURCES)
    assert rows
    assert "sequence" not in rows[0]
    assert "pct_skipping" not in rows[0]
    assert "aso_id" not in rows[0]
    oligo = re.compile(r"\b[ACGTU]{12,}\b")
    for row in rows:
        for column, value in row.items():
            assert not oligo.search(value.upper()), f"{row['source_id']}/{column} looks like a sequence"


@pytest.mark.skipif(not EXPORT.exists(), reason="eSkip-Finder export is not in git")
def test_eskip_source_table_accounts_for_every_exported_row():
    rows = _rows(ESKIP_SOURCES)
    total = sum(int(r["rows"]) for r in rows)
    declared = {r["source_id"]: r for r in _rows(SOURCES)}["eskip-finder-export"]["records"]
    assert total == int(declared)
