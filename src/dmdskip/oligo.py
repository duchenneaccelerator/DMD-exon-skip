"""Antisense oligomer naming: parse a name, derive the sequence it denotes.

Exon-skipping ASOs are published far more often by *name* than by sequence.
The convention originates with Wilton and Fletcher's group at the University of
Western Australia and has been adopted widely enough that it turns up in other
labs' papers, in patents, and in the eSkip-Finder supplementary material.

A name such as ``H73A(+16+40)`` encodes everything needed to reconstruct the
oligomer from a reference sequence:

``H``
    Species prefix. ``H`` for human, ``M`` for mouse. Only ``H`` is in scope here.
``73``
    Target exon number.
``A`` or ``D``
    Which splice site the coordinates are counted from. ``A`` is the *acceptor*
    (the exon's 5' end); ``D`` is the *donor* (its 3' end).
``(+16+40)``
    The target window, as two signed offsets.

The two frames do not mirror each other, which is the trap:

Acceptor frame, ``H<exon>A(+m+n)``
    ``+1`` is the first nucleotide of the exon. Negative offsets run into the
    *upstream* intron, where ``-1`` is its final nucleotide. **There is no zero
    position** -- the numbering steps straight from ``-1`` to ``+1``.

Donor frame, ``H<exon>D(+x-y)``
    ``x`` counts exonic nucleotides back from the exon's 3' end, and ``y``
    counts nucleotides into the *downstream* intron. So the window is the last
    ``x`` bases of the exon followed by the first ``y`` bases of the intron.
    This rule was fitted empirically against printed patent sequences rather
    than taken from documentation; the obvious guess, that it mirrors the
    acceptor rule, is wrong.

Both conventions were verified character-for-character against sequences printed
in US9758783 -- H5A(+35+65), H12A(+52+75), H17A(-07+23), H58D(+17-07),
H66D(+13-17), H4D(+14-11), H68D(+23-03) -- and the acceptor rule independently
reproduces the three COL7A1 oligomers published in the eSkip-Finder supplement.

The ASO itself is the reverse complement of the target window. It is written as
RNA by convention for 2'-O-methyl chemistry and often for PMO too, even though a
morpholino has no ribose; ``as_rna`` controls that spelling and nothing else.
"""

from __future__ import annotations

import re
from dataclasses import dataclass

__all__ = [
    "OligoNameError",
    "OligoName",
    "parse_oligo_name",
    "reverse_complement",
]

# H73A(+16+40), H17A(-07+23), H58D(+17-07). Whitespace is tolerated because
# names copied out of PDFs frequently carry it.
_NAME_RE = re.compile(
    r"""^\s*
    (?P<species>[HM])
    (?P<exon>\d{1,2})
    (?P<frame>[AD])
    \s*\(\s*
    (?P<first>[+-]\d{1,4})
    \s*
    (?P<second>[+-]\d{1,4})
    \s*\)\s*$""",
    re.VERBOSE,
)

_COMPLEMENT = str.maketrans("ACGTUacgtu", "TGCAAtgcaa")


class OligoNameError(ValueError):
    """Raised when a name cannot be parsed, or denotes an impossible window."""


def reverse_complement(seq: str, *, as_rna: bool = False) -> str:
    """Reverse complement ``seq``, which may be DNA or RNA.

    ``as_rna`` spells the result with U in place of T. It changes nothing else:
    it is a notation choice, not a statement about the backbone chemistry.
    """
    if not seq:
        raise OligoNameError("cannot reverse complement an empty sequence")
    bad = set(seq.upper()) - set("ACGTU")
    if bad:
        raise OligoNameError(f"sequence contains non-nucleotide characters: {sorted(bad)}")
    out = seq.translate(_COMPLEMENT)[::-1]
    return out.replace("T", "U") if as_rna else out


@dataclass(frozen=True)
class OligoName:
    """A parsed oligomer name.

    ``first`` and ``second`` are kept as written, signs included, because their
    meaning depends on ``frame`` and discarding the sign would lose information.
    """

    species: str
    exon: int
    frame: str  # "A" (acceptor) or "D" (donor)
    first: int
    second: int
    text: str

    def __str__(self) -> str:
        return self.text

    @property
    def is_acceptor(self) -> bool:
        return self.frame == "A"

    def target(self, exon_seq: str, upstream_intron: str = "", downstream_intron: str = "") -> str:
        """Return the target window this name denotes.

        ``exon_seq`` is the exon. The intron arguments are needed only when the
        window reaches outside the exon, and each must extend far enough to
        cover that reach: ``upstream_intron`` is the intron 5' of the exon given
        in genomic orientation, so its *last* bases are the ones adjacent to the
        exon, and ``downstream_intron`` is the intron 3' of it, whose *first*
        bases are adjacent.
        """
        if not exon_seq:
            raise OligoNameError("exon sequence is empty")
        if self.is_acceptor:
            return self._acceptor_target(exon_seq, upstream_intron)
        return self._donor_target(exon_seq, downstream_intron)

    def aso(
        self,
        exon_seq: str,
        upstream_intron: str = "",
        downstream_intron: str = "",
        *,
        as_rna: bool = True,
    ) -> str:
        """Return the antisense sequence: the reverse complement of the target."""
        return reverse_complement(
            self.target(exon_seq, upstream_intron, downstream_intron), as_rna=as_rna
        )

    def _acceptor_target(self, exon_seq: str, upstream_intron: str) -> str:
        start, end = self.first, self.second
        if start == 0 or end == 0:
            raise OligoNameError(f"{self.text}: there is no position zero in the acceptor frame")
        if start > end:
            raise OligoNameError(f"{self.text}: window start {start} is after its end {end}")
        if end < 0:
            raise OligoNameError(
                f"{self.text}: window lies wholly in the upstream intron, which this "
                "naming convention is not used for"
            )

        if end > len(exon_seq):
            raise OligoNameError(
                f"{self.text}: window runs past the end of a {len(exon_seq)} nt exon"
            )
        exonic = exon_seq[:end] if end > 0 else ""
        if start > 0:
            window = exon_seq[start - 1 : end]
            if len(window) != end - start + 1:
                raise OligoNameError(
                    f"{self.text}: window runs past the end of a {len(exon_seq)} nt exon"
                )
            return window

        # start < 0: the window begins in the upstream intron. -1 is the last
        # base of that intron, so -n is n bases back from its 3' end.
        need = -start
        if len(upstream_intron) < need:
            raise OligoNameError(
                f"{self.text}: needs {need} nt of upstream intron, "
                f"only {len(upstream_intron)} supplied"
            )
        intronic = upstream_intron[len(upstream_intron) - need :]
        return intronic + exonic

    def _donor_target(self, exon_seq: str, downstream_intron: str) -> str:
        exonic_count, intronic_count = self.first, -self.second
        if exonic_count <= 0:
            raise OligoNameError(
                f"{self.text}: the donor frame expects a positive count of exonic bases"
            )
        if intronic_count < 0:
            raise OligoNameError(
                f"{self.text}: the donor frame expects the second offset to be negative"
            )
        if exonic_count > len(exon_seq):
            raise OligoNameError(
                f"{self.text}: asks for {exonic_count} exonic nt from a {len(exon_seq)} nt exon"
            )
        if len(downstream_intron) < intronic_count:
            raise OligoNameError(
                f"{self.text}: needs {intronic_count} nt of downstream intron, "
                f"only {len(downstream_intron)} supplied"
            )
        return exon_seq[len(exon_seq) - exonic_count :] + downstream_intron[:intronic_count]


def parse_oligo_name(name: str) -> OligoName:
    """Parse an oligomer name such as ``H73A(+16+40)``.

    Raises :class:`OligoNameError` rather than returning ``None``, because a
    name that silently fails to parse is a sequence silently dropped from a
    validation set.
    """
    match = _NAME_RE.match(name)
    if match is None:
        raise OligoNameError(f"not a recognised oligomer name: {name!r}")
    return OligoName(
        species=match["species"].upper(),
        exon=int(match["exon"]),
        frame=match["frame"].upper(),
        first=int(match["first"]),
        second=int(match["second"]),
        text=name.strip(),
    )
