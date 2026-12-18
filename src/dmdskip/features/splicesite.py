"""Splice-site strength features, via Pangolin.

Pangolin predicts, for every position, the probability that it is a used
splice site, in each of four tissues. Two things that matters for exon
skipping:

1. **How strong is this exon's own acceptor and donor?** A weakly defined
   exon is easier to skip. This is a per-exon property and the most plausible
   explanation for why some exons skip readily and others resist.

2. **Does a candidate ASO cover a used splice site?** Masking the acceptor or
   donor directly is a different mechanism from masking an internal enhancer,
   and casimersen works precisely this way, binding across the intron 44
   acceptor junction.

Heart is used as the default tissue because it is the closest of the four to
skeletal muscle, which is the tissue that matters for DMD. The four-tissue
mean is also available. Neither is skeletal muscle, and that gap is real.

Pangolin needs 5,000 nt of context on each side of every scored position, so
scoring an exon window means feeding it the window plus 10 kb. The DMD
RefSeqGene is 2.2 Mb, so that context is available for every exon.

Requires `pip install torch` and Pangolin itself (GPL-3.0), which is not on
PyPI: clone https://github.com/tkzeng/Pangolin and `pip install .`
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache

import numpy as np

try:  # pragma: no cover - import guard
    import torch
    from pangolin.model import AR, L, W, Pangolin
except ImportError:  # pragma: no cover
    torch = None
    Pangolin = None

CONTEXT = 5000  # nt of flanking context Pangolin requires on each side
TISSUES = ("heart", "liver", "brain", "testis")
_MODEL_FAMILIES = (0, 2, 4, 6)  # P(splice) heads, one per tissue
_OUTPUT_CHANNELS = (1, 4, 7, 10)  # the P(splice) channel within each head
_REPLICATES = (1, 2, 3)

_ENCODING = np.asarray(
    [[0, 0, 0, 0], [1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]
)
_BASES = str.maketrans({"A": "1", "C": "2", "G": "3", "T": "4", "N": "0"})


class PangolinUnavailable(RuntimeError):
    """Raised when Pangolin or torch is not installed."""


def require_pangolin() -> None:
    if torch is None or Pangolin is None:
        raise PangolinUnavailable(
            "Pangolin is not installed. Install torch, then clone "
            "https://github.com/tkzeng/Pangolin and run `pip install .` in it."
        )


@dataclass(frozen=True)
class SpliceSiteFeatures:
    """Splice-site coverage of one candidate target site."""

    max_site_prob: float  # strongest splice site the ASO covers
    mean_site_prob: float
    covers_acceptor: bool
    covers_donor: bool

    def as_dict(self) -> dict[str, float]:
        return {
            "max_site_prob": self.max_site_prob,
            "mean_site_prob": self.mean_site_prob,
            "covers_acceptor": float(self.covers_acceptor),
            "covers_donor": float(self.covers_donor),
        }


@dataclass(frozen=True)
class ExonSpliceStrength:
    """How strongly defined an exon's own splice sites are."""

    exon: int
    acceptor_prob: float
    donor_prob: float

    @property
    def weakest_site(self) -> float:
        """The limiting site. A low value means an easily skipped exon."""
        return min(self.acceptor_prob, self.donor_prob)


@lru_cache(maxsize=1)
def load_models(tissue: str = "heart") -> tuple:
    """Load Pangolin's three replicate models for one tissue."""
    require_pangolin()
    if tissue not in TISSUES:
        raise ValueError(f"tissue must be one of {TISSUES}, got {tissue!r}")

    from importlib.resources import files

    base = files("pangolin") / "models"
    family = _MODEL_FAMILIES[TISSUES.index(tissue)]

    models = []
    for replicate in _REPLICATES:
        model = Pangolin(L, W, AR)
        weights = torch.load(
            str(base / f"final.{replicate}.{family}.3.v2"),
            map_location="cpu",
            weights_only=True,
        )
        model.load_state_dict(weights)
        model.eval()
        models.append(model)
    return tuple(models)


def _one_hot(sequence: str) -> "torch.Tensor":
    digits = sequence.upper().translate(_BASES)
    indices = np.frombuffer(digits.encode(), dtype=np.uint8) - ord("0")
    encoded = _ENCODING[indices].T
    return torch.from_numpy(np.expand_dims(encoded, axis=0)).float()


def site_probabilities(sequence: str, tissue: str = "heart") -> np.ndarray:
    """Per-position P(used splice site) for the middle of ``sequence``.

    ``sequence`` must carry CONTEXT nt of flanking sequence on each side; the
    returned array has ``len(sequence) - 2 * CONTEXT`` entries, aligned to the
    sequence after trimming that context. Averaged over the three replicate
    models, which is how Pangolin is meant to be used.
    """
    require_pangolin()
    if len(sequence) <= 2 * CONTEXT:
        raise ValueError(
            f"sequence must be longer than {2 * CONTEXT} nt of required context"
        )

    models = load_models(tissue)
    channel = _OUTPUT_CHANNELS[TISSUES.index(tissue)]
    encoded = _one_hot(sequence)

    predictions = []
    for model in models:
        with torch.no_grad():
            predictions.append(model(encoded)[0][channel, :].numpy())
    return np.mean(predictions, axis=0)


class SpliceSiteScanner:
    """Splice-site probabilities across one exon's context window.

    The model runs once per exon in ``__init__`` and every candidate then
    indexes into the resulting track.
    """

    def __init__(self, genome, exon: int, flank: int = 200, tissue: str = "heart"):
        require_pangolin()
        self.exon = exon
        self.flank = flank
        self.tissue = tissue

        context = genome.exon_context(exon, flank=flank)
        self.context = context

        # Re-extract the same window with Pangolin's context added either side.
        start, end = genome.span(exon)
        padded = genome.exon_context(exon, flank=flank + CONTEXT)
        if len(padded.sequence) < len(context.sequence) + 2 * CONTEXT:
            raise ValueError(
                f"exon {exon} is too close to the end of the reference for "
                f"Pangolin's {CONTEXT} nt context"
            )

        self.probabilities = site_probabilities(padded.sequence, tissue)
        if len(self.probabilities) != len(context.sequence):
            raise RuntimeError(
                f"expected {len(context.sequence)} scores, got "
                f"{len(self.probabilities)}"
            )

    @property
    def acceptor_probability(self) -> float:
        """P(splice site) at the exon's first base."""
        return float(self.probabilities[self.context.exon_start])

    @property
    def donor_probability(self) -> float:
        """P(splice site) at the exon's last base."""
        return float(self.probabilities[self.context.exon_end - 1])

    def exon_strength(self) -> ExonSpliceStrength:
        return ExonSpliceStrength(
            exon=self.exon,
            acceptor_prob=self.acceptor_probability,
            donor_prob=self.donor_probability,
        )

    def features_for(self, offset: int, length: int) -> SpliceSiteFeatures:
        window = self.probabilities[offset : offset + length]
        if len(window) == 0:
            return SpliceSiteFeatures(0.0, 0.0, False, False)
        acceptor = self.context.exon_start
        donor = self.context.exon_end - 1
        return SpliceSiteFeatures(
            max_site_prob=float(window.max()),
            mean_site_prob=float(window.mean()),
            covers_acceptor=offset <= acceptor < offset + length,
            covers_donor=offset <= donor < offset + length,
        )


__all__ = [
    "CONTEXT",
    "TISSUES",
    "ExonSpliceStrength",
    "PangolinUnavailable",
    "SpliceSiteFeatures",
    "SpliceSiteScanner",
    "load_models",
    "require_pangolin",
    "site_probabilities",
]
