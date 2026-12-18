"""Read the eSkip-Finder database export, repairing its CSV damage.

The export is produced by the site's own "export" button and is not clean CSV.
Two defects show up in the 9,064-row DMD export we were given:

1.  133 rows carry one **extra empty field**, inserted at an inconsistent
    position (we have seen index 5 and index 28). Everything after the insertion
    is shifted by one, which silently moves assignees into the figure column,
    figure labels into the confidence column, and so on. Left unrepaired this
    corrupts roughly 1.5% of rows in ways that look like data rather than damage.

2.  At least one row's free-text appendix contains unescaped double quotes
    around an embedded comma, so the row splits into 34 fields. The overflow
    always belongs to the final column.

Rather than guess, we repair by **anchor validation**: several columns have small
closed vocabularies, so we try removing each empty field in turn and keep the
candidate that satisfies the most anchors. A row that cannot be repaired is
reported rather than dropped silently.
"""

from __future__ import annotations

import csv
from pathlib import Path

N_FIELDS = 32

# Column indices, by position in the export's header.
COL_SPECIES = 6
COL_CHEMISTRY = 12
COL_CONC_UNIT = 14
COL_STANDARD_TYPE = 20
COL_CONFIDENCE = 30

_EMPTY = {"", "Null", "None", "unspecified"}

_ANCHORS: list[tuple[int, set[str]]] = [
    (COL_SPECIES, {"human", "mouse"} | _EMPTY),
    (COL_CONFIDENCE, {"0", "1"} | _EMPTY),
    (COL_CONC_UNIT, {"uM", "nM", "mg/kg", "ug", "ug/muscle", "pM", "mM"} | _EMPTY),
]


def _anchor_score(row: list[str]) -> int:
    """How many closed-vocabulary columns hold a value from their vocabulary."""
    score = 0
    for idx, vocab in _ANCHORS:
        if idx < len(row) and row[idx] in vocab:
            score += 1
    # Chemistry and standard type are open-ended but highly characteristic.
    if COL_CHEMISTRY < len(row):
        chem = row[COL_CHEMISTRY]
        if "PMO" in chem or "2OMe" in chem or chem.startswith("Others") or chem in _EMPTY:
            score += 1
    if COL_STANDARD_TYPE < len(row):
        if "kip" in row[COL_STANDARD_TYPE] or "EC50" in row[COL_STANDARD_TYPE] or row[
            COL_STANDARD_TYPE
        ] in _EMPTY:
            score += 1
    return score


def repair_row(row: list[str]) -> tuple[list[str], str]:
    """Return ``(row_of_32_fields, how)``.

    ``how`` is ``"ok"``, ``"merged_tail"``, ``"dropped_empty_at_<i>"`` or
    ``"unrepaired"``, so the caller can report what was done to the data.
    """
    n = len(row)
    if n == N_FIELDS:
        return row, "ok"

    if n < N_FIELDS:
        return row + [""] * (N_FIELDS - n), "padded"

    # Prefer dropping a spurious empty field: that is the defect we understand.
    best: tuple[int, list[str], str] | None = None
    for i, value in enumerate(row):
        if value != "":
            continue
        candidate = row[:i] + row[i + 1 :]
        if len(candidate) != N_FIELDS:
            continue
        score = _anchor_score(candidate)
        if best is None or score > best[0]:
            best = (score, candidate, f"dropped_empty_at_{i}")
    if best is not None and best[0] >= len(_ANCHORS) + 1:
        return best[1], best[2]

    # Otherwise assume the overflow belongs to the final free-text column.
    merged = row[: N_FIELDS - 1] + [",".join(row[N_FIELDS - 1 :])]
    if _anchor_score(merged) >= len(_ANCHORS) + 1:
        return merged, "merged_tail"

    if best is not None:
        return best[1], best[2]
    return merged, "unrepaired"


def read_export(path: str | Path) -> tuple[list[str], list[dict[str, str]], dict[str, int]]:
    """Read the export, returning ``(header, rows, repair_counts)``."""
    repairs: dict[str, int] = {}
    with open(path, newline="", encoding="utf-8", errors="replace") as handle:
        reader = csv.reader(handle)
        header = [c.strip().strip('"').strip() for c in next(reader)]
        if len(header) != N_FIELDS:
            raise ValueError(f"expected {N_FIELDS} header fields, found {len(header)}")
        rows = []
        for raw in reader:
            fixed, how = repair_row(raw)
            key = "dropped_empty" if how.startswith("dropped_empty") else how
            repairs[key] = repairs.get(key, 0) + 1
            rows.append(dict(zip(header, fixed)))
    return header, rows, repairs
