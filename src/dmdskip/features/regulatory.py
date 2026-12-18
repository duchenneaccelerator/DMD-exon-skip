"""Exonic splicing regulatory element features, from ESRseq hexamer scores.

The biology this encodes, and the reason it should matter more than folding
energy: an exon is recognised by the spliceosome partly through exonic
splicing enhancers (ESEs) bound by SR proteins. An ASO that masks an
ESE-dense region removes that recognition signal and the exon gets skipped.
An ASO masking an ESS-dense region does the opposite and can *increase*
inclusion.

So the sign is not cosmetic. A good exon-skipping target should be ESE-rich,
and ``ese_density`` is the feature that says so.

Scores are ESRseq values from Ke et al. 2011 (see data/esr/README.md for
provenance). Hexamers that did not reach significance in that assay are
absent from the table and score 0 here.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

HEXAMER = 6


class RegulatoryError(RuntimeError):
    """Raised when the hexamer score table is missing or malformed."""


@dataclass(frozen=True)
class RegulatoryFeatures:
    """ESE/ESS content of one target site."""

    esr_sum: float  # total ESRseq score over the window
    esr_mean: float  # per-hexamer average, length-independent
    ese_density: float  # fraction of hexamers that are enhancers
    ess_density: float  # fraction that are silencers
    ese_sum: float  # enhancer score only, positive
    ess_sum: float  # silencer score only, negative
    n_hexamers: int

    def as_dict(self) -> dict[str, float]:
        return {
            "esr_sum": self.esr_sum,
            "esr_mean": self.esr_mean,
            "ese_density": self.ese_density,
            "ess_density": self.ess_density,
            "ese_sum": self.ese_sum,
            "ess_sum": self.ess_sum,
            "n_hexamers": float(self.n_hexamers),
        }


def default_scores_path() -> Path:
    return Path(__file__).resolve().parents[3] / "data" / "esr" / "esrseq_scores.tsv"


@lru_cache(maxsize=4)
def load_scores(path: str | None = None) -> dict[str, float]:
    """Load the hexamer -> ESRseq score table.

    Validated on load: every key must be a 6-mer over ACGT and unique.
    A malformed table would silently skew every downstream score.
    """
    resolved = Path(path) if path else default_scores_path()
    if not resolved.exists():
        raise RegulatoryError(f"ESRseq score table not found at {resolved}")

    scores: dict[str, float] = {}
    with resolved.open(newline="") as handle:
        for line_number, row in enumerate(
            csv.reader(handle, delimiter="\t"), start=1
        ):
            if not row or not row[0].strip():
                continue
            if len(row) < 2:
                raise RegulatoryError(f"{resolved}:{line_number}: expected two columns")
            hexamer = row[0].strip().upper()
            if len(hexamer) != HEXAMER or set(hexamer) - set("ACGT"):
                raise RegulatoryError(
                    f"{resolved}:{line_number}: {hexamer!r} is not an ACGT 6-mer"
                )
            if hexamer in scores:
                raise RegulatoryError(f"{resolved}:{line_number}: duplicate {hexamer}")
            scores[hexamer] = float(row[1])

    if not scores:
        raise RegulatoryError(f"{resolved} is empty")
    return scores


def hexamer_scores(sequence: str, scores: dict[str, float] | None = None) -> list[float]:
    """ESRseq score of every overlapping hexamer in a sequence.

    Hexamers absent from the table score 0, which is their meaning: not
    significantly enhancing or silencing in the original assay. Windows
    containing non-ACGT characters also score 0 rather than raising, so a
    masked region does not abort a whole scan.
    """
    table = scores if scores is not None else load_scores()
    sequence = sequence.upper()
    return [
        table.get(sequence[i : i + HEXAMER], 0.0)
        for i in range(len(sequence) - HEXAMER + 1)
    ]


def features_for(
    sequence: str, scores: dict[str, float] | None = None
) -> RegulatoryFeatures:
    """ESE/ESS features for one target site.

    ``sequence`` is the sense (pre-mRNA) target, not the ASO. Regulatory
    elements act on the pre-mRNA, so scoring the oligo itself would be
    reading the complement of the signal.
    """
    values = hexamer_scores(sequence, scores)
    n = len(values)
    if n == 0:
        return RegulatoryFeatures(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0)

    enhancers = [v for v in values if v > 0]
    silencers = [v for v in values if v < 0]

    return RegulatoryFeatures(
        esr_sum=sum(values),
        esr_mean=sum(values) / n,
        ese_density=len(enhancers) / n,
        ess_density=len(silencers) / n,
        ese_sum=sum(enhancers),
        ess_sum=sum(silencers),
        n_hexamers=n,
    )


def profile(sequence: str, window: int, scores: dict[str, float] | None = None) -> list[float]:
    """Sliding-window ESRseq sum across a sequence.

    Index i is the summed score of the window starting at offset i, so the
    result lines up with candidate offsets. Useful for seeing where an exon's
    enhancer-dense regions are before committing to candidate lengths.
    """
    if window < HEXAMER:
        raise RegulatoryError(f"window must be at least {HEXAMER}")
    values = hexamer_scores(sequence, scores)
    per_window = window - HEXAMER + 1
    if len(values) < per_window:
        return []

    running = sum(values[:per_window])
    out = [running]
    for i in range(per_window, len(values)):
        running += values[i] - values[i - per_window]
        out.append(running)
    return out


__all__ = [
    "HEXAMER",
    "RegulatoryError",
    "RegulatoryFeatures",
    "default_scores_path",
    "features_for",
    "hexamer_scores",
    "load_scores",
    "profile",
]
