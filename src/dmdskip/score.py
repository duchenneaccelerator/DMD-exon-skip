"""Combined scoring and ranking of candidate ASOs for one exon.

The score is a **rank sum**, not a fitted model. Each candidate is ranked by
accessibility-corrected binding energy and by summed ESE content, and the two
percentile ranks are added. That combination is what the approved-drug
benchmark supports (see scripts/benchmark_features.py), and it is deliberately
unweighted: with four approved drugs as the only labels, fitting weights would
be overfitting in the open.

**Ranks are computed within each ASO length separately.** Both raw features
scale with length - a 30-mer has more hexamers to sum and more base pairs to
form - so pooling lengths makes the score a proxy for length rather than for
site quality. Ranking a mixed 20/25/30-mer pool on raw sums puts 30-mers in
every one of the top 30 slots and drops golodirsen from 2nd to 65th. Within
each length the comparison is fair, and percentile ranks make the groups
commensurable afterwards.

Ranks are also computed per exon, so scores compare candidates *within* an
exon and say nothing about which exon is the easier target. Ranking exons
against each other needs skipping data we do not have yet.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field

from .candidates import Candidate, generate
from .features.accessibility import (
    AccessibilityFeatures,
    AccessibilityScanner,
    features_for as accessibility_for,
)
from .features.regulatory import RegulatoryFeatures, features_for as regulatory_for
from .sequence import GenomicReference

# Bounds chosen so that all four approved drugs pass. They span GC 0.43-0.57,
# longest homopolymer run 3, and no G-quadruplex motif.
MIN_GC = 0.30
MAX_GC = 0.70
MAX_HOMOPOLYMER = 4
MAX_SELF_STRUCTURE = -8.0  # reject ASOs more stably self-folded than this

_G_QUAD = re.compile(r"G{4,}")
_RUN = re.compile(r"(.)\1*")


@dataclass(frozen=True)
class ScoredCandidate:
    """A candidate with its features, filter verdict and within-exon rank."""

    candidate: Candidate
    accessibility: AccessibilityFeatures
    regulatory: RegulatoryFeatures
    rank_binding: float  # percentile within this exon and length, 0 = best
    rank_ese: float
    score: float  # rank_binding + rank_ese, in [0, 2], lower is better
    passes: bool
    flags: tuple[str, ...] = field(default_factory=tuple)

    @property
    def name(self) -> str:
        return self.candidate.name

    @property
    def aso(self) -> str:
        return self.candidate.aso

    def as_row(self) -> dict[str, object]:
        return {
            "exon": self.candidate.exon,
            "name": self.candidate.name,
            "aso": self.candidate.aso,
            "length": self.candidate.length,
            "gc": round(self.candidate.gc_fraction, 4),
            "binding_energy": round(self.accessibility.binding_energy, 3),
            "opening_energy": round(self.accessibility.opening_energy, 3),
            "duplex_energy": round(self.accessibility.duplex_energy, 3),
            "self_energy": round(self.accessibility.self_energy, 3),
            "homodimer_energy": round(self.accessibility.homodimer_energy, 3),
            "esr_sum": round(self.regulatory.esr_sum, 4),
            "ese_density": round(self.regulatory.ese_density, 4),
            "ess_density": round(self.regulatory.ess_density, 4),
            "rank_binding": round(self.rank_binding, 5),
            "rank_ese": round(self.rank_ese, 5),
            "score": round(self.score, 5),
            "passes": self.passes,
            "flags": ";".join(self.flags),
        }


def design_flags(aso: str, self_energy: float) -> tuple[str, ...]:
    """Manufacturability and specificity warnings for one oligo.

    Homodimer energy is deliberately **not** a filter: golodirsen homodimerises
    at -17.4 kcal/mol and is an approved drug, so a dimer cutoff would reject
    a sequence known to work. It is reported as a column instead.
    """
    flags: list[str] = []

    gc = sum(1 for base in aso if base in "GC") / len(aso) if aso else 0.0
    if gc < MIN_GC:
        flags.append("gc_low")
    elif gc > MAX_GC:
        flags.append("gc_high")

    if _G_QUAD.search(aso):
        flags.append("g_quadruplex")

    longest = max((len(m.group(0)) for m in _RUN.finditer(aso)), default=0)
    if longest > MAX_HOMOPOLYMER:
        flags.append("homopolymer")

    if self_energy < MAX_SELF_STRUCTURE:
        flags.append("self_structured")

    return tuple(flags)


def _percentile_ranks(
    values: list[float], groups: list[int], descending: bool
) -> list[float]:
    """Percentile rank of each value within its own group, 0 = best.

    Grouping is by ASO length. Both features we rank on scale with length, so
    a pooled ranking would order candidates by length rather than by quality.
    Percentiles rather than raw ranks so that groups of different sizes end up
    on the same 0-1 scale.
    """
    ranks = [0.0] * len(values)
    by_group: dict[int, list[int]] = {}
    for index, group in enumerate(groups):
        by_group.setdefault(group, []).append(index)

    for members in by_group.values():
        order = sorted(members, key=lambda i: values[i], reverse=descending)
        denominator = max(1, len(order) - 1)
        for position, index in enumerate(order):
            ranks[index] = position / denominator
    return ranks


def score_exon(
    genome: GenomicReference,
    exon: int,
    lengths: tuple[int, ...] = (25,),
    region: str = "all",
    intron_reach: int = 30,
    step: int = 1,
    flank: int = 200,
) -> list[ScoredCandidate]:
    """Rank every candidate in one exon, best first.

    Filtered candidates keep their scores and stay in the result with
    ``passes=False``, rather than being dropped. A design flag is a reason to
    look twice, not proof a sequence cannot work, and silently discarding
    candidates would hide that judgement from whoever reads the table.
    """
    context = genome.exon_context(exon, flank=flank)
    scanner = AccessibilityScanner(context.sequence)

    candidates = list(
        generate(
            genome,
            exon,
            lengths=lengths,
            region=region,
            intron_reach=intron_reach,
            step=step,
            flank=flank,
        )
    )
    if not candidates:
        return []

    accessibility: list[AccessibilityFeatures] = []
    regulatory: list[RegulatoryFeatures] = []
    for candidate in candidates:
        accessibility.append(
            accessibility_for(scanner, candidate.offset, candidate.aso, candidate.target)
        )
        regulatory.append(regulatory_for(candidate.target))

    # NaN opening energies sort last rather than poisoning the ordering.
    binding = [
        a.binding_energy if a.binding_energy == a.binding_energy else float("inf")
        for a in accessibility
    ]
    groups = [c.length for c in candidates]
    rank_binding = _percentile_ranks(binding, groups, descending=False)
    rank_ese = _percentile_ranks(
        [r.esr_sum for r in regulatory], groups, descending=True
    )

    scored = []
    for i, candidate in enumerate(candidates):
        flags = design_flags(candidate.aso, accessibility[i].self_energy)
        scored.append(
            ScoredCandidate(
                candidate=candidate,
                accessibility=accessibility[i],
                regulatory=regulatory[i],
                rank_binding=rank_binding[i],
                rank_ese=rank_ese[i],
                score=rank_binding[i] + rank_ese[i],
                passes=not flags,
                flags=flags,
            )
        )

    scored.sort(key=lambda s: (s.score, s.candidate.offset))
    return scored


def top_candidates(
    genome: GenomicReference,
    exon: int,
    n: int = 10,
    passing_only: bool = True,
    **kwargs,
) -> list[ScoredCandidate]:
    """The n best-scoring candidates for an exon."""
    scored = score_exon(genome, exon, **kwargs)
    if passing_only:
        scored = [s for s in scored if s.passes]
    return scored[:n]


__all__ = [
    "MAX_GC",
    "MAX_HOMOPOLYMER",
    "MAX_SELF_STRUCTURE",
    "MIN_GC",
    "ScoredCandidate",
    "design_flags",
    "score_exon",
    "top_candidates",
]
