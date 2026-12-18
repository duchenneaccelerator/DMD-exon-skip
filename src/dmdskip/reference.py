"""The DMD transcript model that every other module is expressed against.

Deliberately data-driven: exon coordinates and lengths are loaded from a TSV
under ``data/reference/`` built by ``scripts/build_reference.py``, not hardcoded.
Hardcoding 79 exon lengths from memory is exactly the kind of quiet error that
would poison the frame arithmetic downstream without ever failing loudly.

The canonical muscle transcript is Dp427m, RefSeq NM_004006, 79 exons, CDS
238..11295 (11,058 nt). RefSeq rather than Ensembl because NM_004006 is what
clinical DMD variant reporting and the Leiden LOVD database are expressed
against, so our exon numbering lines up with the deletions we are handed.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from functools import cached_property
from pathlib import Path

DEFAULT_TRANSCRIPT = "NM_004006.3"

# Dp427m: 3685 amino acids, so 3685 * 3 + 3 (stop) coding nucleotides.
EXPECTED_CDS_LENGTH = 11058


class ReferenceError(RuntimeError):
    """Raised when the reference data is missing or internally inconsistent."""


@dataclass(frozen=True)
class Exon:
    """One exon of the transcript.

    ``length`` is the *coding* length used for frame arithmetic. For the two
    exons that carry the start and stop codons this is shorter than the exon's
    full genomic span, because the UTR portion does not shift the reading frame.
    """

    number: int
    length: int
    start: int
    end: int
    phase: int | None = None

    def __post_init__(self) -> None:
        if self.length < 0:
            raise ReferenceError(f"exon {self.number} has negative length")


class DmdTranscript:
    """An ordered set of DMD exons with lookup and validation."""

    def __init__(self, exons: list[Exon], transcript_id: str = DEFAULT_TRANSCRIPT):
        if not exons:
            raise ReferenceError("transcript has no exons")
        self.transcript_id = transcript_id
        self._exons = sorted(exons, key=lambda e: e.number)
        self._by_number = {e.number: e for e in self._exons}
        if len(self._by_number) != len(self._exons):
            raise ReferenceError("duplicate exon numbers in reference data")

    @cached_property
    def exon_numbers(self) -> list[int]:
        return [e.number for e in self._exons]

    @property
    def exons(self) -> list[Exon]:
        return list(self._exons)

    def exon(self, number: int) -> Exon:
        try:
            return self._by_number[number]
        except KeyError:
            raise ReferenceError(f"no exon {number} in {self.transcript_id}") from None

    @cached_property
    def cds_length(self) -> int:
        return sum(e.length for e in self._exons)

    def validate(self, expected_cds: int | None = EXPECTED_CDS_LENGTH) -> None:
        """Fail loudly if the reference data cannot be right.

        Two independent checks. The exon numbers must be a gapless 1..N run,
        and the total coding length must be divisible by three and match the
        known CDS length. If either fails, every frame call built on this data
        would be silently wrong.
        """
        expected_numbers = list(range(1, len(self._exons) + 1))
        if self.exon_numbers != expected_numbers:
            missing = sorted(set(expected_numbers) - set(self.exon_numbers))
            raise ReferenceError(
                f"exon numbering is not a gapless 1..{len(self._exons)} run; "
                f"missing {missing[:10]}"
            )

        if self.cds_length % 3 != 0:
            raise ReferenceError(
                f"total coding length {self.cds_length} is not a multiple of 3"
            )

        if expected_cds is not None and self.cds_length != expected_cds:
            raise ReferenceError(
                f"total coding length {self.cds_length} != expected {expected_cds}; "
                "the reference build may have used the wrong transcript"
            )

    def __len__(self) -> int:
        return len(self._exons)

    def __repr__(self) -> str:
        return (
            f"DmdTranscript({self.transcript_id}, {len(self)} exons, "
            f"cds={self.cds_length} nt)"
        )


def default_reference_path() -> Path:
    return (
        Path(__file__).resolve().parents[2] / "data" / "reference" / "dmd_exons.tsv"
    )


def load_transcript(
    path: Path | str | None = None, validate: bool = True
) -> DmdTranscript:
    """Load the DMD transcript from the reference TSV.

    Raises a clear, actionable error when the file is absent, since that is the
    expected state of a fresh checkout before the build script has run.
    """
    path = Path(path) if path is not None else default_reference_path()
    if not path.exists():
        raise ReferenceError(
            f"reference data not found at {path}. "
            "Run: python scripts/build_reference.py"
        )

    exons: list[Exon] = []
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"number", "length", "start", "end"}
        if reader.fieldnames is None or not required.issubset(reader.fieldnames):
            raise ReferenceError(
                f"{path} is missing required columns {sorted(required)}"
            )
        for row in reader:
            phase = row.get("phase")
            exons.append(
                Exon(
                    number=int(row["number"]),
                    length=int(row["length"]),
                    start=int(row["start"]),
                    end=int(row["end"]),
                    phase=int(phase) if phase not in (None, "", "NA") else None,
                )
            )

    transcript = DmdTranscript(exons)
    if validate:
        transcript.validate()
    return transcript


__all__ = [
    "DEFAULT_TRANSCRIPT",
    "EXPECTED_CDS_LENGTH",
    "DmdTranscript",
    "Exon",
    "ReferenceError",
    "default_reference_path",
    "load_transcript",
]
