"""The eSkip-Finder feature set, reimplemented from the published description.

Chiba et al. (*Nucleic Acids Res* 2021;49:W193, CC BY) describe a support vector
regressor over 32 engineered features, of which each final model uses at most
six. The selected features are listed in their Table 1 and the rejected
candidates are defined in Supplementary Table S3. Between them the definitions
are precise enough to reimplement, which is what this module does.

Why reimplement rather than query the site: eskip-finder.org publishes
``User-agent: * / DisAllow: /``, so automated access is out. The paper is CC BY,
so the method is ours to rebuild. See ``docs/eskip-data.md``.

Three families of feature:

*Composition* -- GC content of the oligomer, of the exon, of the upstream
intron, and the several ratios and differences between them. The recurring idea
is "%GC of the exon when blocked by the oligomer": an exon that is GC-rich
relative to its flanking intron is thought to be better defined to the
spliceosome, and an oligomer that masks its GC-rich part degrades that
definition. Both selected models use a version of this.

*Position* -- distance from the acceptor and donor sites, exon length.

*Energy and accessibility* -- hybridisation energy of the oligomer to its target
computed in several context windows, and the cost of opening the target site,
from ViennaRNA.

Two published features are **not** implemented, and their absence is recorded
rather than papered over:

``niscore_per_base``
    Cumulative neighbourhood-inference score from Stadler et al. (2006). It
    needs that paper's hexamer dictionary, which we do not have. This is a
    selected feature in the PMO model, so our PMO reimplementation is
    necessarily incomplete.
``ACP``
    Selected in the 2OMe model and never defined in the paper or supplement.

What we can check without the website is the COL7A1 worked example in their
Supplementary Table S4, which gives three oligomers with the model's own
predicted values -- see ``data/validation/col7a1_exon73_eskipfinder.json``.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass

from ..sequence import ExonContext, reverse_complement
from .accessibility import AccessibilityScanner, duplex_energy

__all__ = [
    "EskipFeatures",
    "MISSING_FEATURES",
    "gc_fraction",
    "features_for_window",
]

#: Published features we cannot compute, and why. Kept visible so that a model
#: fitted here is never mistaken for a faithful reproduction of theirs.
MISSING_FEATURES = {
    "niscore_per_base": "needs the Stadler et al. 2006 NI-score hexamer dictionary",
    "ACP": "never defined in the paper or its supplement",
}

#: Context widths, in nucleotides, for the duplex-energy features. The paper
#: uses target-only, 50, 100 and 200 base flanks; the 50 base version is the one
#: selected in the PMO model.
FLANK_WIDTHS = (0, 50, 100, 200)


def gc_fraction(sequence: str) -> float:
    """Fraction of G and C, as a percentage. Empty input gives 0.0."""
    if not sequence:
        return 0.0
    gc = sum(1 for base in sequence.upper() if base in "GC")
    return 100.0 * gc / len(sequence)


@dataclass(frozen=True)
class EskipFeatures:
    """One candidate site's features.

    Field names follow the paper's own naming where it gives one, so that the
    mapping back to Table 1 and Table S3 stays checkable.
    """

    # Geometry
    length: int
    exon_length: int
    distance_from_acceptor: int
    distance_from_donor: int
    exonic_bases: int
    intronic_bases: int

    # Composition
    pct_gc_oligo: float
    pct_gc_exon: float
    pct_gc_exon_blocked: float
    pct_gc_upstream_intron: float
    pct_gc_downstream_intron: float
    exon_v_intron_gc: float
    exon_v_intron_gc_blocked: float
    decrease_gc_blocking: float
    decrease_gc_ratio_blocking: float
    total_gc_exon: int
    gc_blocked_by_oligo: int
    exon_length_blocked: int

    # Energy and accessibility
    dg_target: float
    dg_50_flanks: float
    dg_100_flanks: float
    dg_200_flanks: float
    opening_energy: float
    acc_last8: float
    acc_last15: float
    acc_best8: float
    acc_mean_per_base: float

    def as_dict(self) -> dict[str, float]:
        return {key: float(value) for key, value in asdict(self).items()}


def _slice_with_flanks(sequence: str, start: int, end: int, flank: int) -> str:
    return sequence[max(0, start - flank) : min(len(sequence), end + flank)]


def features_for_window(
    context: ExonContext,
    offset: int,
    length: int,
    scanner: AccessibilityScanner | None = None,
) -> EskipFeatures:
    """Compute the feature set for one target window.

    ``offset`` is a 0-based index into ``context.sequence`` -- the sense
    (pre-mRNA) strand with its flanking intron -- and ``length`` is the
    oligomer's length. The oligomer itself is the reverse complement of that
    window; nothing here assumes it lies wholly inside the exon, because real
    oligomers such as casimersen cross the acceptor junction.

    ``scanner`` should be an :class:`AccessibilityScanner` built once per exon
    context and reused; passing ``None`` skips the accessibility features and
    reports them as NaN, which is useful in tests and when ViennaRNA is absent.
    """
    if length <= 0:
        raise ValueError("length must be positive")
    sequence = context.sequence
    end = offset + length
    if offset < 0 or end > len(sequence):
        raise ValueError(
            f"window [{offset}, {end}) falls outside the {len(sequence)} nt context"
        )

    target = sequence[offset:end]
    aso = reverse_complement(target)

    exon_start, exon_end = context.exon_start, context.exon_end
    exon = sequence[exon_start:exon_end]
    upstream = sequence[:exon_start]
    downstream = sequence[exon_end:]

    # The part of the exon the oligomer masks, and what is left of it.
    masked_start = max(offset, exon_start)
    masked_end = min(end, exon_end)
    masked = exon[masked_start - exon_start : masked_end - exon_start] if masked_end > masked_start else ""
    remaining = (
        exon[: masked_start - exon_start] + exon[masked_end - exon_start :]
        if masked
        else exon
    )

    pct_gc_exon = gc_fraction(exon)
    pct_gc_exon_blocked = gc_fraction(remaining)
    pct_gc_upstream = gc_fraction(upstream)

    # The paper's ratios divide by the upstream intron's %GC. Guard the
    # degenerate case rather than emitting an infinity that a scaler would
    # silently turn into a dominant feature.
    def over_upstream(value: float) -> float:
        return value / pct_gc_upstream if pct_gc_upstream > 0 else 0.0

    energies = {
        width: duplex_energy(aso, _slice_with_flanks(sequence, offset, end, width))
        for width in FLANK_WIDTHS
    }

    if scanner is not None:
        opening = scanner.opening_energy(offset, length)
        acc_last8 = scanner.opening_energy(end - 8, 8) if length >= 8 else float("nan")
        acc_last15 = scanner.opening_energy(end - 15, 15) if length >= 15 else float("nan")
        best8 = min(
            (
                value
                for index in range(offset, end - 7)
                if (value := scanner.opening_energy(index, 8)) == value  # drop NaN
            ),
            default=float("nan"),
        )
        acc_mean = opening / length if opening == opening else float("nan")
    else:
        opening = acc_last8 = acc_last15 = best8 = acc_mean = float("nan")

    return EskipFeatures(
        length=length,
        exon_length=exon_end - exon_start,
        # "Position of last base of ASO relative to acceptor site" and
        # "position of 1st base of ASO relative to donor site", per Table S3.
        distance_from_acceptor=end - exon_start,
        distance_from_donor=offset - exon_end,
        exonic_bases=max(0, masked_end - masked_start),
        intronic_bases=length - max(0, masked_end - masked_start),
        pct_gc_oligo=gc_fraction(aso),
        pct_gc_exon=pct_gc_exon,
        pct_gc_exon_blocked=pct_gc_exon_blocked,
        pct_gc_upstream_intron=pct_gc_upstream,
        pct_gc_downstream_intron=gc_fraction(downstream),
        exon_v_intron_gc=over_upstream(pct_gc_exon),
        exon_v_intron_gc_blocked=over_upstream(pct_gc_exon_blocked),
        decrease_gc_blocking=pct_gc_exon - pct_gc_exon_blocked,
        decrease_gc_ratio_blocking=over_upstream(pct_gc_exon - pct_gc_exon_blocked),
        total_gc_exon=sum(1 for base in exon if base in "GC"),
        gc_blocked_by_oligo=sum(1 for base in masked if base in "GC"),
        exon_length_blocked=(exon_end - exon_start) - len(masked),
        dg_target=energies[0],
        dg_50_flanks=energies[50],
        dg_100_flanks=energies[100],
        dg_200_flanks=energies[200],
        opening_energy=opening,
        acc_last8=acc_last8,
        acc_last15=acc_last15,
        acc_best8=best8,
        acc_mean_per_base=acc_mean,
    )
