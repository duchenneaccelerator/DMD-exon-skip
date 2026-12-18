"""Turn the eSkip-Finder database export into a tidy measurement table.

Usage::

    python scripts/clean_eskip_export.py EXPORT.csv OUT.tsv [--report REPORT.md]

The export is a literature- and patent-curation table, not an experiment table:
one row is *one reported measurement*, so the same oligomer appears many times
at different concentrations, in different cell lines, from different patents.
Nothing here deduplicates that, because the repetition is the signal -- a
dose-response series is several rows.

What this script does do is make the columns trustworthy:

* repairs the export's CSV damage (see ``eskip_export.py``);
* normalises chemistry into a small vocabulary, keeping the raw string;
* parses the skipping value, separating genuine numbers from qualitative
  statements like "No skipping" and from bounded ones like "< 5";
* converts concentration to micromolar where the unit permits, and flags the
  in-vivo rows (mg/kg, ug/muscle) that must not be pooled with cell culture;
* normalises the delivery method, which matters as much as concentration;
* keeps the curators' confidence flag, so values inferred from a figure can be
  held out from training.

Provenance columns are preserved verbatim. The data is unlicensed, so it stays
out of the repository; only this script and the derived statistics live here.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import re
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from eskip_export import read_export  # noqa: E402

NULLISH = {"", "null", "none", "unspecified", "unspecfied", "n/a", "na"}

OUT_COLUMNS = [
    "row_id",
    "aso_id",
    "sequence",
    "sequence_as_given",
    "length",
    "target_exon",
    "target_exon_raw",
    "chemistry",
    "chemistry_raw",
    "pct_skipping",
    "relation",
    "qualitative",
    "value_raw",
    "standard_type_raw",
    "concentration_uM",
    "concentration_value",
    "concentration_unit",
    "in_vivo",
    "delivery",
    "electroporation",
    "transfection",
    "transfection_reagent",
    "cell_type",
    "species",
    "oligo_name",
    "confidence",
    "source",
    "source_alt",
    "title",
    "assignee",
    "date",
    "figure",
    "appendix",
    "usable",
    "exclusion_reason",
]


def nullish(value: str) -> bool:
    return value.strip().lower() in NULLISH


def clean(value: str) -> str:
    """Strip, and map the export's several spellings of 'missing' to ''."""
    value = value.strip()
    return "" if nullish(value) else value


def normalise_chemistry(raw: str) -> str:
    """Collapse 20 chemistry strings into a vocabulary we can model with.

    PMO and 2OMe are kept apart because eSkip-Finder itself fitted separate
    models for them, and because their dose-response curves differ by orders of
    magnitude. Peptide-conjugated PMOs (PPMO, vivo-PMO, BPMO) are kept apart
    again: the conjugate changes uptake, which is most of what a cell-culture
    skipping percentage measures.
    """
    text = raw.strip()
    if nullish(text):
        return "unspecified"
    lowered = text.lower()
    if "ppmo" in lowered or "vivo-pmo" in lowered or "bpmo" in lowered:
        return "PMO_conjugated"
    if lowered.startswith("modified pmo"):
        return "PMO_modified"
    if "pmo" in lowered:
        return "PMO"
    if "2ome" in lowered or "2'-ome" in lowered or "2'ome" in lowered:
        # "Others (modified 2OMe)" and the stereochemistry variants are not
        # plain 2OMe; do not quietly pool them.
        return "2OMe" if lowered == "2ome" else "2OMe_modified"
    if lowered.startswith("others"):
        return "other"
    return "unspecified"


_SKIP_TYPE = re.compile(r"skip", re.IGNORECASE)
_PCT_TYPE = re.compile(r"%|\bpercent\b", re.IGNORECASE)


def is_percent_skipping(standard_type: str) -> bool:
    """True for the many spellings of 'Skip[%]', false for EC50 and ratios."""
    text = standard_type.strip()
    if nullish(text):
        return False
    if "ec50" in text.lower() or "ratio" in text.lower():
        return False
    return bool(_SKIP_TYPE.search(text) and _PCT_TYPE.search(text))


_NUMBER = re.compile(r"^-?\d+(?:\.\d+)?$")
_LEADING_NUMBER = re.compile(r"^\s*([<>]=?)?\s*(-?\d+(?:\.\d+)?)\s*%?\s*$")
_NO_SKIP = re.compile(r"^\s*(no|not)[\s_-]*(detectable\s+)?skip", re.IGNORECASE)


def parse_value(raw: str, relation: str) -> tuple[float | None, str, str]:
    """Parse a Standard value.

    Returns ``(number_or_None, relation, qualitative)``. A qualitative string is
    kept rather than coerced: "No skipping" is a real, usable zero but
    "Skipping" on its own is not a number and must not become one.
    """
    text = raw.strip()
    relation = "" if nullish(relation) else relation.strip()
    if relation in {"Average", "Skip[%]"}:  # stray values from the source table
        relation = ""
    if nullish(text):
        return None, relation, ""
    if _NUMBER.match(text):
        return float(text), relation or "=", ""
    match = _LEADING_NUMBER.match(text)
    if match:
        return float(match.group(2)), match.group(1) or relation or "=", ""
    if _NO_SKIP.match(text):
        # Explicit absence of skipping. Reported as zero, flagged so that a
        # modeller can choose to trust it or drop it.
        return 0.0, relation or "=", "no_skipping"
    return None, relation, text


_UNIT_TO_UM = {"um": 1.0, "nm": 1e-3, "mm": 1e3, "pm": 1e-6}
_IN_VIVO_UNITS = {"mg/kg", "ug", "ug/muscle"}


def parse_concentration(value: str, unit: str) -> tuple[float | None, bool]:
    """Return ``(micromolar_or_None, is_in_vivo)``."""
    unit_clean = unit.strip()
    in_vivo = unit_clean.lower() in _IN_VIVO_UNITS
    if nullish(value) or nullish(unit_clean) or in_vivo:
        return None, in_vivo
    if not _NUMBER.match(value.strip()):
        return None, in_vivo
    factor = _UNIT_TO_UM.get(unit_clean.lower())
    if factor is None:
        return None, in_vivo
    return float(value) * factor, in_vivo


def yes_no(raw: str) -> str:
    text = raw.strip().lower()
    if text in {"yes", "y"}:
        return "yes"
    if text in {"no", "n"}:
        return "no"
    return "unspecified"


def delivery_of(electroporation: str, transfection: str) -> str:
    """One label for how the oligomer was got into the cell.

    Delivery is a bigger lever on a skipping percentage than most sequence
    features, and the export splits it across two columns that disagree in
    spelling. Nucleofection/electroporation wins where both are claimed.
    """
    if electroporation == "yes":
        return "electroporation"
    if transfection == "yes":
        return "transfection"
    if electroporation == "no" and transfection == "no":
        return "naked"
    return "unspecified"


_DNA = re.compile(r"^[ACGT]+$")


def canonical_sequence(raw: str) -> tuple[str, str]:
    """Return ``(canonical_dna, reason_if_unusable)``.

    The export writes 2OMe oligomers as RNA and PMOs as DNA; we store one
    alphabet so that identical oligomers in different chemistries share an
    ``aso_id``. Cocktails (``/``) and linked oligomers (``-``) are not single
    sequences and are excluded from the modelling set, not silently split.
    """
    text = raw.strip().upper().replace(" ", "")
    if not text:
        return "", "empty_sequence"
    if "/" in text:
        return "", "cocktail"
    if "-" in text:
        return "", "linked_oligo"
    text = text.replace("U", "T")
    if not _DNA.match(text):
        return "", "non_nucleotide_characters"
    return text, ""


def aso_id_for(sequence: str) -> str:
    return "ASO" + hashlib.sha1(sequence.encode()).hexdigest()[:8]


_EXON = re.compile(r"^\d{1,2}$")


def build(rows: list[dict[str, str]]) -> list[dict[str, object]]:
    col = {name: name for name in rows[0]} if rows else {}
    del col  # the export's headers are used literally below

    out = []
    for index, row in enumerate(rows, start=1):
        get = lambda name: row.get(name, "")  # noqa: E731

        raw_seq = get("Oligo sequence /: Cocktail. -: weasel (connected).")
        sequence, seq_problem = canonical_sequence(raw_seq)

        exon_raw = get("Target exon").strip()
        exon = int(exon_raw) if _EXON.match(exon_raw) else None

        chemistry_raw = get("Oligo chemistry")
        chemistry = normalise_chemistry(chemistry_raw)

        standard_type = get("Standard type")
        value, relation, qualitative = parse_value(
            get("Standard value"), get("Standard relation")
        )
        percent_type = is_percent_skipping(standard_type)

        conc_um, in_vivo = parse_concentration(
            get("Oligo concentration"), get("Unit for oligo concentration")
        )
        electro = yes_no(get("Electroporation (Yes/No)"))
        transfect = yes_no(get("Use of transfection reagent (Yes/No)"))

        confidence_raw = get(
            "confidence level (1:describe to explicitly / 0:speculated from context)"
        ).strip()
        confidence = confidence_raw if confidence_raw in {"0", "1"} else ""

        reason = ""
        if seq_problem:
            reason = seq_problem
        elif exon is None:
            reason = "no_single_target_exon"
        elif not percent_type:
            reason = "not_percent_skipping" if not nullish(standard_type) else "no_standard_type"
        elif value is None:
            reason = "value_not_numeric"
        elif not (0.0 <= value <= 100.0):
            reason = "value_out_of_range"
        elif in_vivo:
            reason = "in_vivo"

        out.append(
            {
                "row_id": f"R{index:05d}",
                "aso_id": aso_id_for(sequence) if sequence else "",
                "sequence": sequence,
                "sequence_as_given": raw_seq.strip(),
                "length": len(sequence) if sequence else "",
                "target_exon": exon if exon is not None else "",
                "target_exon_raw": exon_raw,
                "chemistry": chemistry,
                "chemistry_raw": clean(chemistry_raw),
                "pct_skipping": value if value is not None else "",
                "relation": relation,
                "qualitative": qualitative,
                "value_raw": get("Standard value").strip(),
                "standard_type_raw": clean(standard_type),
                "concentration_uM": conc_um if conc_um is not None else "",
                "concentration_value": clean(get("Oligo concentration")),
                "concentration_unit": clean(get("Unit for oligo concentration")),
                "in_vivo": "yes" if in_vivo else "no",
                "delivery": delivery_of(electro, transfect),
                "electroporation": electro,
                "transfection": transfect,
                "transfection_reagent": clean(
                    get("Transfection reagent detail (Name, concentration)")
                ),
                "cell_type": clean(get("cells used")),
                "species": clean(get("Species")),
                "oligo_name": clean(get("Oligo name in literature")),
                "confidence": confidence,
                "source": clean(get("Literature info (Patent ID) (original)")),
                "source_alt": clean(get("Alternative/translated literature")),
                "title": clean(get("Title")),
                "assignee": clean(get("Assignee/Applicants")),
                "date": clean(get("Date")),
                "figure": clean(get("Figure/Table in literature")),
                "appendix": clean(get("Appendix")),
                "usable": "no" if reason else "yes",
                "exclusion_reason": reason,
            }
        )
    return out


def summarise(records: list[dict[str, object]], repairs: dict[str, int]) -> str:
    usable = [r for r in records if r["usable"] == "yes"]
    lines = [
        "# eSkip-Finder export: cleaning report",
        "",
        f"- rows in export: **{len(records)}**",
        f"- CSV repairs: {repairs}",
        f"- usable measurements: **{len(usable)}**",
        f"- unique oligomers (usable): **{len({r['aso_id'] for r in usable})}**",
        f"- exons represented (usable): **{len({r['target_exon'] for r in usable})}**",
        "",
        "## Why rows were excluded",
        "",
        "| reason | rows |",
        "| --- | ---: |",
    ]
    for reason, count in Counter(
        r["exclusion_reason"] for r in records if r["exclusion_reason"]
    ).most_common():
        lines.append(f"| {reason} | {count} |")

    for field, title in [
        ("chemistry", "Chemistry (usable rows)"),
        ("delivery", "Delivery (usable rows)"),
        ("confidence", "Curator confidence (usable rows)"),
    ]:
        lines += ["", f"## {title}", "", "| value | rows |", "| --- | ---: |"]
        for value, count in Counter(r[field] for r in usable).most_common():
            lines.append(f"| {value or '(blank)'} | {count} |")

    lines += ["", "## Measurements per exon (usable, top 25)", "", "| exon | rows | oligomers |", "| ---: | ---: | ---: |"]
    per_exon = Counter(r["target_exon"] for r in usable)
    for exon, count in per_exon.most_common(25):
        oligos = len({r["aso_id"] for r in usable if r["target_exon"] == exon})
        lines.append(f"| {exon} | {count} | {oligos} |")
    return "\n".join(lines) + "\n"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("export", help="the raw CSV from the eSkip-Finder export button")
    parser.add_argument("out", help="output TSV")
    parser.add_argument("--report", help="write a Markdown cleaning report here")
    args = parser.parse_args()

    _, rows, repairs = read_export(args.export)
    records = build(rows)

    with open(args.out, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=OUT_COLUMNS, delimiter="\t")
        writer.writeheader()
        writer.writerows(records)

    report = summarise(records, repairs)
    if args.report:
        Path(args.report).write_text(report, encoding="utf-8")
    print(report)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
