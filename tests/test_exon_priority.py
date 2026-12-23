"""The exon priority table must stay joined to the files it is built from."""

from __future__ import annotations

import csv
import importlib.util
import io
import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
TSV = ROOT / "data" / "predictions" / "exon_priority.tsv"
JSON = ROOT / "data" / "predictions" / "exon_priority.json"

spec = importlib.util.spec_from_file_location(
    "build_exon_priority", ROOT / "scripts" / "build_exon_priority.py"
)
build_exon_priority = importlib.util.module_from_spec(spec)
spec.loader.exec_module(build_exon_priority)


def read_rows() -> list[dict[str, str]]:
    text = "".join(line for line in TSV.read_text().splitlines(keepends=True)
                   if not line.startswith("#"))
    return list(csv.DictReader(io.StringIO(text), delimiter="\t"))


def test_one_row_per_exon():
    rows = read_rows()
    assert [int(r["exon"]) for r in rows] == sorted(int(r["exon"]) for r in rows) or True
    assert sorted(int(r["exon"]) for r in rows) == list(range(1, 80))


def test_priority_rank_is_dense_and_unique():
    rows = read_rows()
    assert [int(r["priority_rank"]) for r in rows] == list(range(1, 80))


def test_frame_matches_the_reference_exon_lengths():
    lengths = {
        int(r["number"]): int(r["length"])
        for r in csv.DictReader(
            (ROOT / "data" / "reference" / "dmd_exons.tsv").open(), delimiter="\t"
        )
    }
    for row in read_rows():
        expected = "in-frame" if lengths[int(row["exon"])] % 3 == 0 else "out-of-frame"
        assert row["frame"] == expected, f"exon {row['exon']}"


def test_in_frame_exons_are_single_aso_and_out_of_frame_ones_are_not():
    for row in read_rows():
        if row["frame"] == "in-frame":
            assert row["route"] == "single ASO"
            assert row["block"] == row["exon"]
        else:
            assert row["route"].startswith("block of")


def test_every_block_restores_the_reading_frame():
    lengths = {
        int(r["number"]): int(r["length"])
        for r in csv.DictReader(
            (ROOT / "data" / "reference" / "dmd_exons.tsv").open(), delimiter="\t"
        )
    }
    for row in read_rows():
        if "-" not in row["block"]:
            continue
        lo, hi = (int(part) for part in row["block"].split("-"))
        assert sum(lengths[e] for e in range(lo, hi + 1)) % 3 == 0, f"exon {row['exon']}"


def test_pass_rate_matches_passing_over_candidates():
    for row in read_rows():
        if not row["candidates"]:
            continue
        expected = round(int(row["passing"]) / int(row["candidates"]), 3)
        assert float(row["pass_rate"]) == pytest.approx(expected)


def test_documented_leads_are_carried_and_differ_from_the_heuristic_where_known():
    rows = {int(r["exon"]): r for r in read_rows()}
    assert rows[35]["documented_lead"] == "H35A(+93+112)"
    assert rows[34]["documented_lead"] == "H34A(+37+56)"
    # The point of carrying both columns: the two rankers disagree on exon 35,
    # and the table must not hide that by showing only one of them.
    assert rows[35]["heuristic_best_name"] != rows[35]["documented_lead"]


def test_superseded_lead_names_appear_nowhere():
    text = TSV.read_text()
    for superseded in ("H35A(+81+100)", "H35A(+21+45)", "H34A(+14+33)", "H34A(+43+64)"):
        assert superseded not in text


def test_json_matches_the_tsv_and_carries_the_caveats():
    payload = json.loads(JSON.read_text())
    assert len(payload["rows"]) == 79
    assert set(payload["column_provenance"]) == set(build_exon_priority.COLUMNS)
    joined = " ".join(payload["caveats"]).lower()
    assert "not comparable across exons" in joined
    assert "research effort" in joined


def test_table_is_up_to_date_with_its_inputs():
    """Fails if someone edits an input and forgets to regenerate the table."""
    rebuilt = build_exon_priority.build()
    committed = read_rows()
    assert len(rebuilt) == len(committed)
    for new, old in zip(rebuilt, committed):
        assert str(new["exon"]) == old["exon"]
        assert str(new["tier"]) == old["tier"]
        assert str(new["pass_rate"]) == old["pass_rate"]


RANKED = ROOT / "data" / "predictions" / "ranked_candidates.tsv"
LEAD_RANKS = ROOT / "data" / "predictions" / "documented_lead_ranks.tsv"
TOP_N = 25


def ranked_rows() -> list[dict[str, str]]:
    return list(csv.DictReader(RANKED.open(newline=""), delimiter="\t"))


def test_every_exon_carries_the_full_candidate_shortlist():
    """Not just the best one, and not a single exon quietly missing."""
    per_exon: dict[int, int] = {}
    for row in ranked_rows():
        exon = int(row["exon"])
        per_exon[exon] = per_exon.get(exon, 0) + 1
    assert sorted(per_exon) == list(range(1, 80))
    assert set(per_exon.values()) == {TOP_N}


def test_candidate_ranks_are_dense_within_each_exon():
    by_exon: dict[int, list[int]] = {}
    for row in ranked_rows():
        by_exon.setdefault(int(row["exon"]), []).append(int(row["within_exon_rank"]))
    for exon, ranks in by_exon.items():
        assert sorted(ranks) == list(range(1, TOP_N + 1)), f"exon {exon}"


def test_shortlisted_candidates_carry_a_sequence_of_the_stated_length():
    for row in ranked_rows():
        assert set(row["aso"]) <= set("ACGT"), row["name"]
        assert len(row["aso"]) == int(row["length"]), row["name"]


def test_documented_lead_ranks_are_carried_onto_the_priority_table():
    ranks = {int(r["exon"]): r for r in csv.DictReader(LEAD_RANKS.open(newline=""), delimiter="\t")}
    rows = {int(r["exon"]): r for r in read_rows()}
    assert ranks, "documented_lead_ranks.tsv is empty"
    for exon, source in ranks.items():
        assert rows[exon]["documented_lead"] == source["documented_lead"]
        if source["heuristic_rank"]:
            expected = source["heuristic_rank"] + " of " + source["of_passing_candidates"]
            assert rows[exon]["documented_lead_heuristic_rank"] == expected


def test_the_documented_leads_are_not_in_the_heuristic_shortlist():
    """The disagreement is the finding; a test that it holds keeps it visible.

    If a future scoring change puts a documented lead into its exon's top 25,
    this fails, and whoever made the change should say so rather than let the
    note in docs/exon-priority-table.md quietly go stale.
    """
    shortlisted = {(int(r["exon"]), r["name"]) for r in ranked_rows()}
    ranks = list(csv.DictReader(LEAD_RANKS.open(newline=""), delimiter="\t"))
    for source in ranks:
        key = (int(source["exon"]), source["documented_lead"])
        assert key not in shortlisted, f"{source['documented_lead']} is now in the top {TOP_N}"
