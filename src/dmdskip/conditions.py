"""Canonical assay conditions for an eSkip-Finder measurement row.

The export records the experimental conditions as free text written by whoever
curated each patent filing, so ``cell_type`` alone holds 74 distinct strings
for what is really a handful of systems. Before a condition can be used as a
model input it has to be reduced to a small number of levels, and that
reduction has to live in one place so that the inventory and the model agree
on what "DMD myotube" means.

Three independent facts are hiding inside the one ``cell_type`` string, and
they are pulled apart here rather than one-hot encoding 74 strings:

``cell_lineage``
    What the cells are -- ``rd`` (the RD rhabdomyosarcoma line, over half the
    corpus), ``muscle`` (primary or immortalised myoblasts and myotubes),
    ``fibroblast`` (including MyoD-converted fibroblasts and urine-derived
    cells, which start as non-muscle), or ``unknown``.

``differentiation``
    ``myotube`` if the cells were differentiated, ``myoblast`` if named as
    undifferentiated, else ``unknown``. RD cells are neither and read
    ``unknown``; they are a tumour line kept proliferating.

``genotype``
    ``dmd`` for patient-derived cells carrying a dystrophin deletion,
    ``healthy`` for control cells, ``unknown`` otherwise. RD cells are
    dystrophin-positive but are not a healthy donor, so they read ``unknown``
    and are separated by lineage instead.

None of this adds information that was not in the string. It only makes the
information usable, and makes the places where there is none visible.
"""

from __future__ import annotations

import re

#: Fields the project treats as assay conditions, with the export column each
#: is read from, or ``None`` where the export has no column at all. Keeping the
#: absent ones in the list is the point: a field that is never recorded is a
#: finding, not an omission.
CONDITION_FIELDS: dict[str, str | None] = {
    "chemistry": "chemistry",
    "concentration": "concentration_uM",
    "delivery": "delivery",
    "transfection_reagent": "transfection_reagent",
    "cell_type": "cell_type",
    "species": "species",
    "time_point": None,
    "assay_readout": None,
    "normalisation": None,
    "replicates": None,
    "differentiation_protocol": None,
}

_DMD_PATTERNS = (
    "dmd",
    "patient",
    "del",
    "gm05112",
    "gm04364",
    "gm05017",
    "04-035",
    "11-0627",
    "5017",
)
_HEALTHY_PATTERNS = ("healthy", "normal", "control", "healthy donor")


def _has(text: str, needles) -> bool:
    return any(n in text for n in needles)


def cell_lineage(cell_type: str) -> str:
    """``rd``, ``muscle``, ``fibroblast``, ``unknown``."""
    text = cell_type.lower()
    if not text.strip():
        return "unknown"
    if "rhabdomyosarcoma" in text or re.search(r"\brd\b", text):
        return "rd"
    if "fibroblast" in text or "urine derived" in text or "urine-derived" in text:
        return "fibroblast"
    if _has(text, ("myoblast", "myotube", "myocyte", "muscle", "myogenic", "myblast")):
        return "muscle"
    return "unknown"


def differentiation(cell_type: str) -> str:
    """``myotube``, ``myoblast``, ``unknown``.

    Myotube wins where a string names both, because "myoblasts differentiated
    into myotubes" describes the state the ASO was assayed in.
    """
    text = cell_type.lower()
    if _has(text, ("myotube", "myocyte", "differentiated")):
        return "myotube"
    if _has(text, ("myoblast", "myblast")):
        return "myoblast"
    return "unknown"


def genotype(cell_type: str) -> str:
    """``dmd``, ``healthy``, ``unknown``.

    Checked in that order: a string like "Control and DMD patient-derived
    myotube cultures" names both, and the DMD arm is the one with the deletion
    the ASO is addressing.
    """
    text = cell_type.lower()
    if cell_lineage(cell_type) == "rd":
        return "unknown"
    if _has(text, _DMD_PATTERNS):
        return "dmd"
    if _has(text, _HEALTHY_PATTERNS):
        return "healthy"
    return "unknown"


def canonical_cell(cell_type: str) -> str:
    """A single compact label, for tables that want one column."""
    lineage = cell_lineage(cell_type)
    if lineage == "rd":
        return "RD line"
    if lineage == "unknown":
        return "unknown"
    state = differentiation(cell_type)
    geno = genotype(cell_type)
    parts = [geno if geno != "unknown" else "ungenotyped", lineage]
    if state != "unknown":
        parts.append(state)
    return " ".join(parts)


def conditions(row: dict[str, str]) -> dict[str, str]:
    """Every canonical condition for one measurement row."""
    cell = row.get("cell_type", "") or ""
    return {
        "chemistry": row.get("chemistry") or "unspecified",
        "delivery": row.get("delivery") or "unspecified",
        "cell_lineage": cell_lineage(cell),
        "differentiation": differentiation(cell),
        "genotype": genotype(cell),
        "canonical_cell": canonical_cell(cell),
    }
