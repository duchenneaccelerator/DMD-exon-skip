#!/usr/bin/env python3
"""Score every candidate window in several exons with the fitted model.

Usage::

    python scripts/compare_exons.py FEATURES.tsv --extra ESR.tsv --exons 23 34 35

**Read this before reading the output.** The model's *level* is not comparable
across exons. Held out by exon, its R² on absolute skipping percentage is
negative -- worse than predicting the mean -- because the measurements it was
fitted on carry a source confound large enough to swamp the signal. What the
model does well is *order* candidates inside one exon, at a within-panel
Spearman of about +0.33.

So this script deliberately does not emit "exon A is more skippable than exon
B". It emits, per exon, the shape of the predicted-score distribution over the
candidate windows that pass the design filters: how wide the band of good sites
is, and how far the best sites sit above the typical one. That is a statement
about design slack -- how much room a programme has to drop its lead oligomer
and keep going -- not about biology, and it should be quoted that way.

The spread statistics are length-independent by construction: scores are
converted to within-exon percentiles before the spread is measured, so an exon
with more windows does not score higher merely for having more draws.
"""

from __future__ import annotations

import argparse
import csv
import statistics as st
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from fit_eskip_model import (  # noqa: E402
    EXTRA_FEATURES,
    SEQUENCE_FEATURES,
    fit_with_source_offsets,
)

from dmdskip.candidates import generate  # noqa: E402
from dmdskip.features.accessibility import AccessibilityScanner  # noqa: E402
from dmdskip.features.eskip import features_for_window  # noqa: E402
from dmdskip.features import regulatory  # noqa: E402
from dmdskip.score import design_flags  # noqa: E402
from dmdskip.features.accessibility import self_structure_energy  # noqa: E402
from dmdskip.sequence import load_genome  # noqa: E402

ALL_FEATURES = SEQUENCE_FEATURES + EXTRA_FEATURES

#: The lengths the field actually uses: the 5th to 95th percentile of the
#: eSkip-Finder database is 18-30 nt with spikes at 20, 21, 22, 25 and 30.
#: ``candidates.DEFAULT_LENGTHS`` is a single length on this branch, which
#: would silently make every result a 25-mer result.
LENGTHS = (20, 21, 22, 25, 30)


#: Features whose training support we check before trusting a prediction. A
#: gradient-boosted tree extrapolates flat outside the range it was fitted on,
#: so a candidate in an unsampled corner gets the value of the nearest sampled
#: one and can be ranked top on no evidence at all. That is not hypothetical
#: here: windows starting at or past the donor site have three measurements in
#: the whole database, from two oligomers, both measuring 0% skipping -- and
#: distance_from_donor is the model's single most important feature.
SUPPORT_CHECKED = ["distance_from_donor", "distance_from_acceptor", "length"]

#: Minimum training rows in a feature's local band for a prediction to count as
#: supported.
MIN_SUPPORT = 20

#: Minimum exonic bases a window must cover to be ranked.
#:
#: This is the guard that matters, and it is empirical rather than cautious.
#: In the training data, windows covering 6 or more exonic bases are 94% of
#: rows and reach a median 12.7% skipping; wholly intronic windows are 97 rows
#: from 30 oligomers and reach a median of 2.9%. So intronic targeting is
#: sampled, and it is mostly bad. The model nonetheless ranks intronic windows
#: top when they are allowed -- their AT-rich composition flatters the GC and
#: energy features -- which is a miscalibration, not a discovery. Worse, windows
#: beginning *past the donor site* have three measurements in the entire
#: database, from two oligomers, both 0%, and distance_from_donor is the model's
#: single most important feature.
#:
#: Junction-spanning windows that still cover the exon are kept, because
#: casimersen crosses the intron 44 acceptor junction and is an approved drug.
MIN_EXONIC_BASES = 6


def training_support(rows: list[dict[str, str]]) -> dict[str, list[float]]:
    """Collect the observed values of each support-checked feature."""
    return {
        name: sorted(float(r[name]) for r in rows if r.get(name))
        for name in SUPPORT_CHECKED
    }


def supported(values: dict[str, list[float]], candidate: dict[str, float]) -> bool:
    """Is this candidate inside the region the training data actually covers?

    Checks, per feature, that at least ``MIN_SUPPORT`` training rows lie within
    a window around the candidate's value. A hard min/max range is not enough:
    the donor-side gap is interior to the observed range, not beyond its edge.
    """
    if candidate.get("exonic_bases", 0) < MIN_EXONIC_BASES:
        return False
    for name in SUPPORT_CHECKED:
        observed = values.get(name) or []
        if not observed:
            continue
        target = candidate[name]
        width = max(5.0, 0.02 * (observed[-1] - observed[0]))
        nearby = sum(1 for v in observed if abs(v - target) <= width)
        if nearby < MIN_SUPPORT:
            return False
    return True


def train(features_path: str, extra_path: str | None, holdout: list[int] | None = None):
    """Fit on located measurements, with per-source offsets.

    ``holdout`` drops those exons from training entirely, so that scoring them
    afterwards is a genuine out-of-sample demonstration rather than the model
    reciting data it was fitted on.
    """
    with open(features_path, newline="", encoding="utf-8") as handle:
        rows = [
            r
            for r in csv.DictReader(handle, delimiter="\t")
            if r["located"] == "yes" and r["pct_skipping"]
            and (not holdout or int(r["target_exon"]) not in holdout)
        ]
    if extra_path:
        with open(extra_path, newline="", encoding="utf-8") as handle:
            extra = {
                (r["aso_id"], r["target_exon"]): r
                for r in csv.DictReader(handle, delimiter="\t")
            }
        for row in rows:
            match = extra.get((row["aso_id"], row["target_exon"]), {})
            for name in EXTRA_FEATURES:
                row[name] = match.get(name, "")

    X = np.array(
        [[float(r.get(n) or "nan") for n in ALL_FEATURES] for r in rows], dtype=float
    )
    y = np.array([float(r["pct_skipping"]) for r in rows])
    sources = [r["source"] or "(unknown)" for r in rows]
    model, _ = fit_with_source_offsets(X, y, sources)
    print(f"trained on {len(rows)} measurements", file=sys.stderr)
    return model, training_support(rows)


def score_exon(
    genome,
    model,
    support: dict[str, list[float]],
    exon: int,
    lengths,
    region: str = "exon",
    intron_reach: int = 30,
    allow_extrapolation: bool = False,
) -> dict[str, object]:
    context = genome.exon_context(exon, 200)
    scanner = AccessibilityScanner(context.sequence)
    scores_table = regulatory.load_scores()

    rows = []
    for candidate in generate(
        genome, exon, lengths=lengths, region=region, intron_reach=intron_reach
    ):
        features = features_for_window(context, candidate.offset, candidate.length, scanner)
        reg = regulatory.features_for(candidate.target, scores_table).as_dict()
        vector = [features.as_dict().get(n, reg.get(n, float("nan"))) for n in ALL_FEATURES]
        flags = design_flags(candidate.aso, self_structure_energy(candidate.aso))
        in_support = allow_extrapolation or supported(support, features.as_dict())
        rows.append((candidate, vector, not flags and in_support))

    X = np.array([v for _, v, _ in rows], dtype=float)
    predictions = model.predict(X)

    passing = [(c, p) for (c, _, ok), p in zip(rows, predictions) if ok]
    if not passing:
        return {"exon": exon, "n": 0}

    values = sorted(p for _, p in passing)
    # Within-exon percentiles make the spread comparable between exons even
    # though the absolute level is not.
    # Guard against length re-entering by the back door: the model has length
    # as a feature and PMO gains slightly with it, so a raw ranking over a
    # mixed 20/21/22/25/30-mer pool can order by length rather than by site.
    # Ranking within each length group and comparing percentiles removes that.
    by_length: dict[int, list[float]] = {}
    for candidate, prediction in passing:
        by_length.setdefault(candidate.length, []).append(prediction)
    for values in by_length.values():
        values.sort()
    def percentile(candidate, prediction: float) -> float:
        values = by_length[candidate.length]
        below = sum(1 for v in values if v < prediction)
        return 100.0 * below / max(1, len(values) - 1)
    passing = [(c, percentile(c, p)) for c, p in passing]
    ordered = sorted(passing, key=lambda t: -t[1])
    best = ordered[0]
    median = st.median(values)
    p90 = values[int(0.9 * (len(values) - 1))]
    top_decile_gap = p90 - median
    return {
        "exon": exon,
        "exon_length": context.exon_end - context.exon_start,
        "n_candidates": len(rows),
        "n_passing": len(passing),
        "pass_rate": 100.0 * len(passing) / len(rows),
        "median": median,
        "p90": p90,
        "max": values[-1],
        "spread_p90_minus_median": top_decile_gap,
        "iqr": values[int(0.75 * (len(values) - 1))] - values[int(0.25 * (len(values) - 1))],
        "best_site": best[0].name,
        "best_aso": best[0].aso,
        "top": [(c.name, c.aso, c.length, float(p)) for c, p in ordered[:10]],
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("features")
    parser.add_argument("--extra")
    parser.add_argument("--exons", nargs="+", type=int, required=True)
    parser.add_argument("--report")
    parser.add_argument(
        "--region",
        default="exon",
        choices=["exon", "all", "acceptor", "donor"],
        help=(
            "search region. 'exon' is exonic windows only; 'all' also allows "
            "windows crossing into the flanking introns, which is not "
            "hypothetical -- casimersen crosses the intron 44 acceptor junction"
        ),
    )
    parser.add_argument("--intron-reach", type=int, default=30)
    parser.add_argument(
        "--allow-extrapolation",
        action="store_true",
        help="rank candidates the training data does not cover (not advised)",
    )
    parser.add_argument(
        "--holdout",
        nargs="*",
        type=int,
        help="exons to drop from training, making their scoring out-of-sample",
    )
    args = parser.parse_args()

    genome = load_genome()
    model, support = train(args.features, args.extra, args.holdout)
    if args.holdout:
        print(f"held out of training: exons {args.holdout}", file=sys.stderr)

    results = [
        score_exon(
            genome,
            model,
            support,
            exon,
            LENGTHS,
            args.region,
            args.intron_reach,
            args.allow_extrapolation,
        )
        for exon in args.exons
    ]

    lines = [
        "# Candidate-window score distributions, by exon",
        "",
        (
            f"Exons {args.holdout} were **held out of training**, so their rankings "
            "below are out-of-sample."
            if args.holdout
            else "_All exons were in the training data; rankings below are in-sample._"
        ),
        "",
        "**The level of these scores is not comparable between exons** -- the model's",
        "R² on absolute skipping in a held-out exon is negative. Read the spread",
        "columns, which describe design slack, and ignore the absolute values.",
        "",
        "| exon | nt | candidates | passing | pass % | median | p90 | max | p90−median | IQR | best site |",
        "| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |",
    ]
    for r in results:
        if not r.get("n_passing"):
            lines.append(f"| {r['exon']} | — | 0 | 0 | — | — | — | — | — | — | — |")
            continue
        lines.append(
            f"| {r['exon']} | {r['exon_length']} | {r['n_candidates']} | {r['n_passing']} | "
            f"{r['pass_rate']:.0f}% | {r['median']:.1f} | {r['p90']:.1f} | {r['max']:.1f} | "
            f"{r['spread_p90_minus_median']:.1f} | {r['iqr']:.1f} | `{r['best_site']}` |"
        )
    for r in results:
        if not r.get("n_passing"):
            continue
        lines += [
            "",
            f"## Exon {r['exon']}: top 10 passing candidates",
            "",
            "Ranked by the fitted model. Ranking inside one exon is the comparison",
            "the model was validated for (within-panel Spearman +0.33 on held-out",
            "exons); the score column is ordinal only.",
            "",
            "| rank | site | nt | ASO 5'->3' | score |",
            "| ---: | --- | ---: | --- | ---: |",
        ]
        for i, (name, aso, length, score) in enumerate(r["top"], 1):
            lines.append(f"| {i} | `{name}` | {length} | `{aso}` | {score:.1f} |")

    text = "\n".join(lines) + "\n"
    print(text)
    if args.report:
        Path(args.report).write_text(text, encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
