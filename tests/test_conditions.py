"""Tests for the canonical assay-condition labels.

The strings here are taken verbatim from the export's ``cell_type`` column,
which is free text written by whoever curated each filing. They are the cases
that decide whether the three derived facts mean anything, so they are pinned
rather than left to a regex that looks reasonable.
"""

from __future__ import annotations

import math

import pytest

from dmdskip.conditions import (
    CONDITION_FIELDS,
    canonical_cell,
    cell_lineage,
    conditions,
    differentiation,
    genotype,
)


@pytest.mark.parametrize(
    "text,expected",
    [
        ("RD Cells", "rd"),
        ("RD cells", "rd"),
        ("Human Rhabdomyosarcoma cells (RD Cells)", "rd"),
        ("human rhabdomyosarcoma cell", "rd"),
        ("healthy human myoblasts", "muscle"),
        ("Ex45del primary patient myotubes", "muscle"),
        ("immortalized DMD muscle cell", "muscle"),
        ("Healthy primary human myblasts", "muscle"),  # the filing's own typo
        ("primary human fibroblast cells from normal individual", "fibroblast"),
        ("DZNep-treated MYOD1-converted urine derived myotubes, ex45 del", "fibroblast"),
        ("KM571", "unknown"),
        ("", "unknown"),
    ],
)
def test_cell_lineage(text, expected):
    assert cell_lineage(text) == expected


@pytest.mark.parametrize(
    "text,expected",
    [
        ("healthy human myoblasts", "myoblast"),
        ("Healthy human myotubes", "myotube"),
        ("differentiated human myocytes", "myotube"),
        # Named as both: the state it was assayed in wins.
        ("Immortalized myoblasts, derived from a healthy donor", "myoblast"),
        ("RD Cells", "unknown"),
    ],
)
def test_differentiation(text, expected):
    assert differentiation(text) == expected


@pytest.mark.parametrize(
    "text,expected",
    [
        ("healthy human myoblasts", "healthy"),
        ("Normal human pryimary skeletal muscle cell", "healthy"),
        ("human control myotubes", "healthy"),
        ("DMD myoblast", "dmd"),
        ("Ex48-50del immortalized primary DMD human skeletal muscle cells", "dmd"),
        ("the fibroblasts from human DMD patient with deletion of exon45 (GM05112 cells)", "dmd"),
        # Named as both: the arm carrying the deletion is the informative one.
        ("Control and DMD patient-derived myotube cultures (specifics not provided)", "dmd"),
        # A tumour line is neither a patient nor a healthy donor.
        ("RD Cells", "unknown"),
        ("KM571", "unknown"),
    ],
)
def test_genotype(text, expected):
    assert genotype(text) == expected


def test_rd_is_not_called_healthy():
    """The trap this mapping exists to avoid.

    RD cells are dystrophin-positive, so a naive mapping lands them in the
    healthy arm -- and they are 60% of the corpus, which would make "healthy"
    a synonym for "the big patent panels" and the genotype term meaningless.
    """
    assert genotype("RD Cells") == "unknown"
    assert canonical_cell("RD Cells") == "RD line"


def test_conditions_fills_unspecified():
    row = {"chemistry": "", "delivery": "", "cell_type": ""}
    out = conditions(row)
    assert out["chemistry"] == "unspecified"
    assert out["delivery"] == "unspecified"
    assert out["cell_lineage"] == "unknown"


def test_absent_fields_are_declared_absent():
    """The five fields with no column must stay in the list, mapped to None.

    Dropping them would turn "never recorded" into "not asked about", which is
    the whole finding of the inventory.
    """
    for name in (
        "time_point",
        "assay_readout",
        "normalisation",
        "replicates",
        "differentiation_protocol",
    ):
        assert name in CONDITION_FIELDS
        assert CONDITION_FIELDS[name] is None


def test_sign_test_matches_hand_computed_values():
    import importlib.util
    from pathlib import Path

    root = Path(__file__).resolve().parents[1]
    spec = importlib.util.spec_from_file_location(
        "test_condition_conditioning", root / "scripts" / "test_condition_conditioning.py"
    )
    module = importlib.util.module_from_spec(spec)
    try:
        spec.loader.exec_module(module)
    except ModuleNotFoundError:  # numpy/sklearn are an optional extra
        pytest.skip("model extra not installed")

    assert module.sign_test(5, 10) == pytest.approx(1.0)
    assert module.sign_test(10, 10) == pytest.approx(2 / 1024)
    assert module.sign_test(0, 10) == pytest.approx(2 / 1024)
    assert module.sign_test(8, 10) == pytest.approx(0.109375)
    assert math.isnan(module.sign_test(0, 0))


def test_committed_condition_tables_carry_no_sequences():
    """The standing rule, applied to the two tables the inventory commits.

    They are aggregates over data that may not be redistributed, so a column
    added later must not smuggle an oligo out through them.
    """
    import csv
    import re
    from pathlib import Path

    root = Path(__file__).resolve().parents[1]
    oligo = re.compile(r"\b[ACGTU]{12,}\b")
    for name in ("assay_conditions.tsv", "assay_condition_levels.tsv"):
        path = root / "data" / "provenance" / name
        assert path.exists(), f"{name} is missing; run scripts/inventory_assay_conditions.py"
        with open(path, newline="", encoding="utf-8") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        assert rows
        for row in rows:
            assert "sequence" not in row
            assert "aso_id" not in row
            for column, value in row.items():
                assert not oligo.search(value.upper()), f"{name}/{column} looks like a sequence"
