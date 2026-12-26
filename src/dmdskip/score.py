"""Combined scoring and ranking of candidate ASOs for one exon.

The score is a **rank sum**, not a fitted model. Each candidate is ranked by
accessibility-corrected binding energy and by summed ESE content, and the two
percentile ranks are added. That combination is what the approved-drug
benchmark supports (see scripts/benchmark_features.py), and it is deliberately
unweighted: with four approved drugs as the only labels, fitting weights would
be overfitting in the open.

**What the terms are worth.** Validated against 3,754 measured skipping
values from the eSkip-Finder database, blocked by source, exon, chemistry and
length (weighted Spearman rho):

    ese + binding + pos  0.331   <- this scoring function
    ese + GC + pos       0.323
    ese + binding        0.299
    ese + GC             0.292
    ese alone            0.254
    GC alone             0.223
    position alone       0.178
    opening energy       0.003   <- RNA folding, on its own: nothing
    splice-site prob    -0.005   <- Pangolin, on its own: nothing

Position is distance from the acceptor: sites near the exon's 5' end skip
better, with measured efficiency falling monotonically from 17.3% median in
the first fifth of an exon to 1.2% in the last. Carry the caveat that the
field targets acceptor regions by convention, so two thirds of measurements
sit in the first 40% of their exon and some of the effect may be search
effort rather than biology.

Two things follow. Binding energy correlates -0.89 with GC content, so most
of what it contributes is base composition rather than structure, and the
pure accessibility term contributes nothing at all - independently
reproduced against OligoWalk on a different folding engine. And ESE is not
merely GC in disguise: its partial correlation given GC is +0.177. Swapping
binding for GC costs almost nothing (0.292 vs 0.299) and removes the folding
dependency entirely, which is the right trade for large scans.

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
from .features.splicesite import (
    SpliceSiteFeatures,
    SpliceSiteScanner,
    require_pangolin,
)
from .sequence import GenomicReference
from .stats import ranks as tied_ranks
from .variants import load_common_variants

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
    splicesite: SpliceSiteFeatures | None
    rank_binding: float  # percentile within this exon and length, 0 = best
    rank_ese: float
    rank_position: float
    rank_splice: float | None
    score: float  # sum of the rank terms, lower is better
    passes: bool
    flags: tuple[str, ...] = field(default_factory=tuple)

    acceptor_distance: int = 0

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
            "max_site_prob": (
                round(self.splicesite.max_site_prob, 5) if self.splicesite else ""
            ),
            "covers_acceptor": (
                self.splicesite.covers_acceptor if self.splicesite else ""
            ),
            "covers_donor": self.splicesite.covers_donor if self.splicesite else "",
            "rank_binding": round(self.rank_binding, 5),
            "rank_ese": round(self.rank_ese, 5),
            "rank_position": round(self.rank_position, 5),
            "acceptor_distance": self.acceptor_distance,
            "rank_splice": (
                round(self.rank_splice, 5) if self.rank_splice is not None else ""
            ),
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

    **Ties are averaged.** ESE density is a fraction over a handful of
    hexamers, so hundreds of candidates in an exon share a value. Breaking
    those ties by candidate index would rank them by position along the exon,
    which is a different feature and already has a term of its own.
    """
    out = [0.0] * len(values)
    by_group: dict[int, list[int]] = {}
    for index, group in enumerate(groups):
        by_group.setdefault(group, []).append(index)

    for members in by_group.values():
        signed = [-values[i] if descending else values[i] for i in members]
        denominator = max(1, len(members) - 1)
        for index, position in zip(members, tied_ranks(signed)):
            out[index] = position / denominator
    return out


def score_exon(
    genome: GenomicReference,
    exon: int,
    lengths: tuple[int, ...] = (25,),
    region: str = "all",
    intron_reach: int = 30,
    step: int = 1,
    flank: int = 200,
    use_splice_site: bool = False,
    variant_filter: bool = True,
) -> list[ScoredCandidate]:
    """Rank every candidate in one exon, best first.

    Filtered candidates keep their scores and stay in the result with
    ``passes=False``, rather than being dropped. A design flag is a reason to
    look twice, not proof a sequence cannot work, and silently discarding
    candidates would hide that judgement from whoever reads the table.

    ``use_splice_site`` adds Pangolin's splice-site coverage as a third rank
    term. It defaults to **off**: against measured skipping efficiency it
    scores rho -0.005, i.e. nothing. It looked valuable on the four-approved-
    drug benchmark, which was n=4 overfitting. The feature is kept because its
    ``covers_acceptor`` / ``covers_donor`` flags are descriptively useful, not
    because it predicts.

    ``variant_filter`` rejects candidates whose window covers a common variant
    (``data/reference/dmd_common_variants.tsv``, gnomAD allele frequency 0.001
    or more): one ASO is given to every patient, so a polymorphic site means a
    mismatched oligo for some of them. It is a **filter and never a rank
    term**, for the reason set out in :mod:`dmdskip.variants`. A window the
    table cannot reach gets an advisory ``variant_coverage_unknown`` flag that
    does not fail it, since "not checked" is not "found clean".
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

    splice_scanner = None
    if use_splice_site:
        try:
            require_pangolin()
            splice_scanner = SpliceSiteScanner(genome, exon, flank=flank)
        except Exception:
            splice_scanner = None

    accessibility: list[AccessibilityFeatures] = []
    regulatory: list[RegulatoryFeatures] = []
    splicesite: list[SpliceSiteFeatures | None] = []
    for candidate in candidates:
        accessibility.append(
            accessibility_for(scanner, candidate.offset, candidate.aso, candidate.target)
        )
        regulatory.append(regulatory_for(candidate.target))
        splicesite.append(
            splice_scanner.features_for(candidate.offset, candidate.length)
            if splice_scanner
            else None
        )

    # NaN opening energies sort last rather than poisoning the ordering.
    binding = [
        a.binding_energy if a.binding_energy == a.binding_energy else float("inf")
        for a in accessibility
    ]
    acceptor = context.exon_start
    distances = [abs(c.offset - acceptor) for c in candidates]

    groups = [c.length for c in candidates]
    rank_binding = _percentile_ranks(binding, groups, descending=False)
    rank_ese = _percentile_ranks(
        [r.esr_sum for r in regulatory], groups, descending=True
    )
    rank_position = _percentile_ranks(
        [float(d) for d in distances], groups, descending=False
    )
    rank_splice: list[float] | None = None
    if splice_scanner is not None:
        rank_splice = _percentile_ranks(
            [s.max_site_prob for s in splicesite if s is not None],
            groups,
            descending=True,
        )

    variants = load_common_variants() if variant_filter else None

    scored = []
    for i, candidate in enumerate(candidates):
        flags = design_flags(candidate.aso, accessibility[i].self_energy)
        advisory: tuple[str, ...] = ()
        if variants is not None:
            start = context.to_exon_relative(candidate.offset)
            end = context.to_exon_relative(candidate.offset + candidate.length - 1)
            for flag in variants.flags(exon, start, end):
                if flag == "variant_coverage_unknown":
                    advisory += (flag,)
                else:
                    flags += (flag,)
        splice_rank = rank_splice[i] if rank_splice is not None else None
        total = rank_binding[i] + rank_ese[i] + rank_position[i]
        if splice_rank is not None:
            total += splice_rank
        scored.append(
            ScoredCandidate(
                candidate=candidate,
                accessibility=accessibility[i],
                regulatory=regulatory[i],
                splicesite=splicesite[i],
                rank_binding=rank_binding[i],
                rank_ese=rank_ese[i],
                rank_position=rank_position[i],
                rank_splice=splice_rank,
                acceptor_distance=distances[i],
                score=total,
                passes=not flags,
                flags=flags + advisory,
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
