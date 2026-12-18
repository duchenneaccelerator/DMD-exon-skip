"""Reading-frame arithmetic for DMD exon skipping.

The central question exon skipping therapy answers is: given a patient's
out-of-frame DMD mutation, which exon (or exons) can we skip to restore the
reading frame, turning a Duchenne phenotype into a milder Becker-like one?

This module implements that arithmetic locally rather than depending on the
Leiden reading-frame checker web tool. The logic is simple; the value is in
having it testable, offline, and callable in bulk.

Reference for the applicability concept:
    Aartsma-Rus et al. (2009) "Theoretic applicability of antisense-mediated
    exon skipping for Duchenne muscular dystrophy mutations."
    Hum Mutat 30:293-299. doi:10.1002/humu.20918
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable, Sequence

from .reference import DmdTranscript, Exon


class FrameError(ValueError):
    """Raised when a request cannot be expressed against the transcript."""


@dataclass(frozen=True)
class Deletion:
    """A contiguous whole-exon deletion, inclusive on both ends.

    Expressed in exon numbers, which is how DMD deletions are reported
    clinically (e.g. "del exons 48-50"), not in genomic coordinates.
    """

    first_exon: int
    last_exon: int

    def __post_init__(self) -> None:
        if self.first_exon > self.last_exon:
            raise FrameError(
                f"first_exon {self.first_exon} is after last_exon {self.last_exon}"
            )

    def exons(self) -> range:
        return range(self.first_exon, self.last_exon + 1)

    def __str__(self) -> str:
        if self.first_exon == self.last_exon:
            return f"del{self.first_exon}"
        return f"del{self.first_exon}-{self.last_exon}"


@dataclass(frozen=True)
class SkipOption:
    """One candidate rescue: skip these exons on top of the deletion."""

    exons: tuple[int, ...]
    restores_frame: bool
    resulting_shift: int

    @property
    def n_exons(self) -> int:
        return len(self.exons)

    def __str__(self) -> str:
        body = "+".join(str(e) for e in self.exons)
        verdict = "in-frame" if self.restores_frame else f"shift {self.resulting_shift}"
        return f"skip {body} ({verdict})"


def deleted_length(transcript: DmdTranscript, deletion: Deletion) -> int:
    """Total coding nucleotides removed by a whole-exon deletion."""
    missing = [e for e in deletion.exons() if e not in transcript.exon_numbers]
    if missing:
        raise FrameError(f"transcript has no exon(s) {missing}")
    return sum(transcript.exon(e).length for e in deletion.exons())


def frame_shift(transcript: DmdTranscript, deletion: Deletion) -> int:
    """Reading-frame shift caused by a deletion, as 0, 1 or 2.

    0 means the deletion is in-frame (Becker-like); 1 or 2 means the reading
    frame is disrupted downstream (Duchenne-like).
    """
    return deleted_length(transcript, deletion) % 3


def is_in_frame(transcript: DmdTranscript, deletion: Deletion) -> bool:
    return frame_shift(transcript, deletion) == 0


def _contiguous_blocks(
    transcript: DmdTranscript, deletion: Deletion, max_exons: int
) -> list[tuple[int, ...]]:
    """Candidate skip blocks flanking the deletion.

    Exon skipping works by making the spliceosome ignore exons that are still
    present in the patient's genome. Those must be adjacent to the existing
    deletion, otherwise the skipped block and the deleted block would leave an
    intact island of exons between them that is spliced in normally and does
    not help the frame. So candidates extend leftward from the exon before the
    deletion, or rightward from the exon after it.
    """
    numbers = transcript.exon_numbers
    blocks: list[tuple[int, ...]] = []

    before = [n for n in numbers if n < deletion.first_exon]
    for k in range(1, max_exons + 1):
        if len(before) >= k:
            blocks.append(tuple(before[-k:]))

    after = [n for n in numbers if n > deletion.last_exon]
    for k in range(1, max_exons + 1):
        if len(after) >= k:
            blocks.append(tuple(after[:k]))

    return blocks


def rescue_options(
    transcript: DmdTranscript,
    deletion: Deletion,
    max_exons: int = 2,
) -> list[SkipOption]:
    """Which flanking exon blocks, if skipped, restore the reading frame.

    Returns every candidate considered, in-frame or not, ordered by block size
    then by exon number, so callers can see what was rejected and why. Only the
    options with ``restores_frame`` are therapeutically useful.

    ``max_exons`` bounds how many extra exons we are willing to skip. Multi-exon
    skipping is harder to achieve and removes more protein, so single-exon
    skips are preferred where both work.
    """
    if max_exons < 1:
        raise FrameError("max_exons must be at least 1")

    base_loss = deleted_length(transcript, deletion)
    options: list[SkipOption] = []

    for block in _contiguous_blocks(transcript, deletion, max_exons):
        extra = sum(transcript.exon(e).length for e in block)
        shift = (base_loss + extra) % 3
        options.append(
            SkipOption(exons=block, restores_frame=shift == 0, resulting_shift=shift)
        )

    options.sort(key=lambda o: (o.n_exons, o.exons))
    return options


def best_rescue(
    transcript: DmdTranscript,
    deletion: Deletion,
    max_exons: int = 2,
) -> SkipOption | None:
    """The smallest frame-restoring skip, or None if none exists within bounds.

    Ties between equally small options are broken by exon number, which is
    arbitrary but deterministic. A real choice between two single-exon skips
    should be made on predicted ASO efficacy and on how much of the protein's
    functional domains each one removes, not here.
    """
    for option in rescue_options(transcript, deletion, max_exons):
        if option.restores_frame:
            return option
    return None


def applicable_exon_skips(
    transcript: DmdTranscript,
    deletions: Iterable[Deletion],
    max_exons: int = 1,
) -> dict[int, int]:
    """Count how many of the given deletions each single-exon skip would rescue.

    This reproduces the headline result of Aartsma-Rus 2009: a small number of
    exons (51, 53, 45, 44, 50) account for most treatable patients, which is
    exactly why the approved drugs target those exons.
    """
    tally: dict[int, int] = {}
    for deletion in deletions:
        for option in rescue_options(transcript, deletion, max_exons):
            if option.restores_frame and option.n_exons == 1:
                exon = option.exons[0]
                tally[exon] = tally.get(exon, 0) + 1
    return dict(sorted(tally.items(), key=lambda kv: (-kv[1], kv[0])))


def describe(transcript: DmdTranscript, deletion: Deletion, max_exons: int = 2) -> str:
    """Human-readable summary, for CLI and notebook use."""
    shift = frame_shift(transcript, deletion)
    lines = [
        f"{deletion}: removes {deleted_length(transcript, deletion)} nt, "
        f"frame shift {shift}"
    ]
    if shift == 0:
        lines.append("  already in-frame - exon skipping is not indicated")
        return "\n".join(lines)

    options = rescue_options(transcript, deletion, max_exons)
    working = [o for o in options if o.restores_frame]
    if not working:
        lines.append(f"  no frame-restoring skip found within {max_exons} exon(s)")
        return "\n".join(lines)

    for option in working:
        lines.append(f"  {option}")
    return "\n".join(lines)


__all__ = [
    "Deletion",
    "FrameError",
    "SkipOption",
    "applicable_exon_skips",
    "best_rescue",
    "deleted_length",
    "describe",
    "frame_shift",
    "is_in_frame",
    "rescue_options",
]
