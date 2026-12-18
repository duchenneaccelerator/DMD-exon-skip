"""Target-site accessibility and duplex features, via ViennaRNA.

Three quantities, all in kcal/mol:

  opening energy    cost of unpairing the target site in the folded pre-mRNA
  duplex energy     energy released by ASO:target hybridisation
  binding energy    duplex + opening, i.e. the accessibility-corrected total

This mirrors OligoWalk's decomposition without needing RNAstructure, so the
scan can run over whole exons cheaply. RNAstructure's fuller breakdown is
intended for the shortlist, not the scan.

Two caveats that bound how much these numbers are worth:

1. There are no nearest-neighbour parameters for PMO, the chemistry of all four
   approved DMD drugs, nor for 2'-OMe. These are RNA:RNA energies, usable as a
   *relative* ranking within one chemistry and not as absolute affinities.
2. The target is nascent pre-mRNA, bound by snRNPs and hnRNPs and folding
   co-transcriptionally. Naked-RNA equilibrium folding is a crude stand-in.

Accessibility is one feature among several, and on the published evidence not
the strongest one for exon skipping.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache

try:  # pragma: no cover - import guard
    import RNA
except ImportError:  # pragma: no cover
    RNA = None

# RNAplfold's local-folding parameters. Defaults follow the ViennaRNA manual's
# recommendations for long sequences: base pairs span at most `max_span`, and
# pair probabilities are averaged over windows of `window`.
DEFAULT_WINDOW = 200
DEFAULT_MAX_SPAN = 150


class ViennaUnavailable(RuntimeError):
    """Raised when ViennaRNA is not installed."""


def require_vienna() -> None:
    if RNA is None:
        raise ViennaUnavailable(
            "ViennaRNA is not installed. Install it with: pip install ViennaRNA"
        )


@dataclass(frozen=True)
class AccessibilityFeatures:
    """Folding-derived features for one candidate site."""

    opening_energy: float
    duplex_energy: float
    binding_energy: float
    self_energy: float
    homodimer_energy: float

    def as_dict(self) -> dict[str, float]:
        return {
            "opening_energy": self.opening_energy,
            "duplex_energy": self.duplex_energy,
            "binding_energy": self.binding_energy,
            "self_energy": self.self_energy,
            "homodimer_energy": self.homodimer_energy,
        }


def _to_rna(sequence: str) -> str:
    return sequence.upper().replace("T", "U")


class AccessibilityScanner:
    """Computes accessibility over one context window.

    The expensive part — local pair probabilities across the window — is done
    once per exon in ``__init__``, then reused for every candidate site. Doing
    it per candidate instead would refold the same window thousands of times.
    """

    def __init__(
        self,
        sequence: str,
        window: int = DEFAULT_WINDOW,
        max_span: int = DEFAULT_MAX_SPAN,
    ):
        require_vienna()
        self.sequence = _to_rna(sequence)
        self.window = min(window, len(self.sequence))
        self.max_span = min(max_span, self.window)
        self._unpaired = self._compute_unpaired()

    def _compute_unpaired(self) -> dict[tuple[int, int], float]:
        """Opening energies for every site, keyed by (0-based start, length).

        RNAplfold's ``probs_window`` with ``RNA.PROBS_WINDOW_UP`` returns, for
        each position, the probability that a stretch ending there of each
        length up to ``ulength`` is unpaired. Opening energy is -RT ln(p).
        """
        results: dict[tuple[int, int], float] = {}
        max_u = min(40, len(self.sequence))

        fold = RNA.fold_compound(
            self.sequence,
            RNA.md(window_size=self.window, max_bp_span=self.max_span),
            RNA.OPTION_WINDOW,
        )

        kT = RNA.exp_param().kT / 1000.0  # kcal/mol

        def collect(values, _v_size, position, _maxsize, what, _data):
            if what & RNA.PROBS_WINDOW_UP:
                for length in range(1, min(max_u, position) + 1):
                    probability = values[length]
                    if probability is None or probability <= 0:
                        continue
                    import math

                    start = position - length  # 0-based start of the stretch
                    results[(start, length)] = -kT * math.log(probability)

        fold.probs_window(max_u, RNA.PROBS_WINDOW_UP, collect, None)
        return results

    def opening_energy(self, offset: int, length: int) -> float:
        """Cost of making a site single-stranded, in kcal/mol.

        Falls back to summing shorter sub-stretches when the site is longer
        than RNAplfold's ulength cap, which is an approximation but a
        monotone one: longer sites still cost more.
        """
        key = (offset, length)
        if key in self._unpaired:
            return self._unpaired[key]

        total = 0.0
        covered = 0
        chunk = 40
        while covered < length:
            size = min(chunk, length - covered)
            value = self._unpaired.get((offset + covered, size))
            if value is None:
                return float("nan")
            total += value
            covered += size
        return total


@lru_cache(maxsize=65536)
def duplex_energy(aso: str, target: str) -> float:
    """Hybridisation energy of the ASO:target duplex, kcal/mol."""
    require_vienna()
    return RNA.duplexfold(_to_rna(aso), _to_rna(target)).energy


@lru_cache(maxsize=65536)
def self_structure_energy(aso: str) -> float:
    """MFE of the ASO folding on itself. More negative is worse."""
    require_vienna()
    return RNA.fold(_to_rna(aso))[1]


@lru_cache(maxsize=65536)
def homodimer_energy(aso: str) -> float:
    """MFE of two copies of the ASO pairing with each other."""
    require_vienna()
    return RNA.duplexfold(_to_rna(aso), _to_rna(aso)).energy


def features_for(
    scanner: AccessibilityScanner, offset: int, aso: str, target: str
) -> AccessibilityFeatures:
    """Assemble all folding features for one candidate."""
    opening = scanner.opening_energy(offset, len(target))
    duplex = duplex_energy(aso, target)
    return AccessibilityFeatures(
        opening_energy=opening,
        duplex_energy=duplex,
        binding_energy=duplex + opening,
        self_energy=self_structure_energy(aso),
        homodimer_energy=homodimer_energy(aso),
    )


__all__ = [
    "AccessibilityFeatures",
    "AccessibilityScanner",
    "ViennaUnavailable",
    "duplex_energy",
    "features_for",
    "homodimer_energy",
    "require_vienna",
    "self_structure_energy",
]
