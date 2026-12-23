#!/usr/bin/env python3
"""Fit a skipping-efficacy model on the eSkip-Finder measurements.

Usage::

    python scripts/fit_eskip_model.py FEATURES.tsv [--report REPORT.md]

The question this script is built to answer honestly is **not** "how high an R²
can we reach". It is "does the sequence tell us anything beyond the experimental
conditions". The database makes that easy to get wrong, because concentration,
delivery method and the identity of the patent explain a great deal on their own.

Three design choices follow from that.

**Held out by exon, not by row.** Published panels micro-walk the same exon in
overlapping windows, so neighbouring rows share most of their sequence. A random
split lets the model memorise the exon; grouping by exon asks the question we
actually care about, which is predicting a new exon's best target.

**Per-source offsets, fitted and then discarded.** The same oligomer scores 0.1%
to 90.5% depending on whose patent reported it, because applicants show their own
molecule favourably and competitors' badly. A source indicator would be
unusable at prediction time -- a new design has no patent. So the offsets are
estimated by backfitting, removed during training, and set to zero when
predicting. The model learns what is left once each laboratory's house level is
taken out.

**Three nested feature sets.** Conditions only, sequence only, and both. If
"both" does not beat "conditions only", the sequence features are decoration.

Reported metrics are R² on held-out exons and, more usefully, the median
within-exon Spearman correlation: can we rank candidate windows inside an exon
we have never seen? That is the question a design pipeline asks.
"""

from __future__ import annotations

import argparse
import csv
import math
import statistics as st
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.model_selection import GroupKFold

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from dmdskip.stats import ranks  # noqa: E402

#: Filled in by ``evaluate`` and appended after the summary table, so that the
#: table stays contiguous.
IMPORTANCE_SECTIONS: list[str] = []

SEQUENCE_FEATURES = [
    "length",
    "exon_length",
    "distance_from_acceptor",
    "distance_from_donor",
    "exonic_bases",
    "intronic_bases",
    "pct_gc_oligo",
    "pct_gc_exon",
    "pct_gc_exon_blocked",
    "pct_gc_upstream_intron",
    "pct_gc_downstream_intron",
    "exon_v_intron_gc",
    "exon_v_intron_gc_blocked",
    "decrease_gc_blocking",
    "decrease_gc_ratio_blocking",
    "total_gc_exon",
    "gc_blocked_by_oligo",
    "exon_length_blocked",
    "dg_target",
    "dg_50_flanks",
    "opening_energy",
    "acc_last8",
    "acc_last15",
    "acc_best8",
    "acc_mean_per_base",
]

#: Features contributed by the tooling thread's scan pipeline, joined on
#: (aso_id, target_exon). Splice-site probabilities are deliberately left out:
#: that thread measured them at rho -0.005 and traced their apparent value on
#: the four approved drugs to n=4 overfitting.
EXTRA_FEATURES = [
    "esr_sum",
    "esr_mean",
    "ese_density",
    "ess_density",
    "ese_sum",
    "ess_sum",
]

CHEMISTRIES = ["PMO", "2OMe", "PMO_modified", "PMO_conjugated", "2OMe_modified"]
DELIVERIES = ["transfection", "electroporation", "naked"]


def condition_features(row: dict[str, str]) -> list[float]:
    """Experimental covariates: concentration, chemistry, delivery.

    Concentration enters as log10. Dose-response is roughly log-linear over the
    1.25-40 uM range the data spans, and on a linear scale a single 40 uM point
    would dominate the split finding.
    """
    concentration = float(row["concentration_uM"] or "nan")
    log_conc = math.log10(concentration) if concentration > 0 else float("nan")
    values = [log_conc]
    values += [1.0 if row["chemistry"] == name else 0.0 for name in CHEMISTRIES]
    values += [1.0 if row["delivery"] == name else 0.0 for name in DELIVERIES]
    return values


def spearman(xs: list[float], ys: list[float]) -> float:
    """Spearman's rho, with no scipy dependency. NaN for degenerate input."""
    n = len(xs)
    if n < 3:
        return float("nan")

    def ranks(values: list[float]) -> list[float]:
        order = sorted(range(n), key=lambda i: values[i])
        out = [0.0] * n
        i = 0
        while i < n:
            j = i
            while j + 1 < n and values[order[j + 1]] == values[order[i]]:
                j += 1
            average = (i + j) / 2.0
            for k in range(i, j + 1):
                out[order[k]] = average
            i = j + 1
        return out

    rx, ry = ranks(xs), ranks(ys)
    mx, my = st.mean(rx), st.mean(ry)
    num = sum((rx[i] - mx) * (ry[i] - my) for i in range(n))
    den = math.sqrt(
        sum((rx[i] - mx) ** 2 for i in range(n)) * sum((ry[i] - my) ** 2 for i in range(n))
    )
    return num / den if den > 0 else float("nan")


def fit_with_source_offsets(
    X: np.ndarray,
    y: np.ndarray,
    sources: list[str],
    rounds: int = 4,
    seed: int = 0,
) -> tuple[HistGradientBoostingRegressor, dict[str, float]]:
    """Backfit a regressor and a per-source offset.

    Alternates between fitting the model on the offset-corrected target and
    re-estimating each source's mean residual. Offsets are shrunk towards zero
    in proportion to how little data the source has, so that a patent
    contributing three rows cannot claim a large offset of its own.
    """
    offsets: dict[str, float] = defaultdict(float)
    model = HistGradientBoostingRegressor(
        max_iter=300, learning_rate=0.06, max_depth=4, l2_regularization=1.0,
        min_samples_leaf=20, random_state=seed,
    )
    index = defaultdict(list)
    for position, source in enumerate(sources):
        index[source].append(position)

    for _ in range(rounds):
        corrected = y - np.array([offsets[s] for s in sources])
        model.fit(X, corrected)
        residual = y - model.predict(X)
        for source, positions in index.items():
            count = len(positions)
            mean_residual = float(np.mean(residual[positions]))
            # James-Stein style shrinkage: 10 rows buys half the offset.
            offsets[source] = mean_residual * count / (count + 10.0)
    return model, dict(offsets)


def panel_normalised(rows: list[dict[str, str]], y: np.ndarray) -> np.ndarray:
    """Replace each value by its rank within its own experimental panel.

    A panel is one source reporting one exon at one concentration with one
    delivery method -- that is, a set of oligomers the same laboratory compared
    against each other under the same conditions. Within a panel the comparison
    is meaningful even though the absolute level is not, so ranking inside it
    strips out the house effect without needing to model it.

    The result is scaled to 0-100 so it stays comparable to a percentage.
    """
    panels: dict[tuple[str, ...], list[int]] = defaultdict(list)
    for i, row in enumerate(rows):
        panels[
            (row["source"], row["target_exon"], row["concentration_uM"], row["delivery"])
        ].append(i)

    out = np.full(len(rows), np.nan)
    for positions in panels.values():
        if len(positions) < 3:
            continue  # too small to rank meaningfully; left out of training
        tied = ranks([y[i] for i in positions])
        for k, rank in enumerate(tied):
            out[positions[k]] = 100.0 * rank / (len(positions) - 1)
    return out


def _weighted_panel_rho(rows, y, predictions, panels) -> float:
    """Panel-size-weighted mean Spearman of predictions against raw values."""
    total = 0.0
    weight = 0
    for positions in panels.values():
        if len(positions) < 5:
            continue
        rho = spearman([predictions[i] for i in positions], [y[i] for i in positions])
        if rho == rho:
            total += rho * len(positions)
            weight += len(positions)
    return total / weight if weight else float("nan")


def evaluate(
    rows: list[dict[str, str]],
    feature_set: str,
    report: list[str],
    *,
    target: str = "absolute",
    importance_names: list[str] | None = None,
) -> list[tuple[int, float, int]]:
    exons = [int(r["target_exon"]) for r in rows]
    y = np.array([float(r["pct_skipping"]) for r in rows])
    sources = [r["source"] or "(unknown)" for r in rows]

    columns: list[list[float]] = []
    for row in rows:
        values: list[float] = []
        if feature_set in {"conditions", "both"}:
            values += condition_features(row)
        if feature_set in {"sequence", "both", "sequence+esr"}:
            values += [float(row[name]) if row[name] else float("nan") for name in SEQUENCE_FEATURES]
        if feature_set == "sequence+esr":
            values += [
                float(row.get(name) or "nan") for name in EXTRA_FEATURES
            ]
        columns.append(values)
    X = np.array(columns, dtype=float)

    # What the model is trained on. Evaluation is always against the raw
    # percentage, so the two targets stay comparable.
    train_target = panel_normalised(rows, y) if target == "panel_rank" else y

    splitter = GroupKFold(n_splits=5)
    predictions = np.full_like(y, np.nan)
    folds: list[tuple[object, np.ndarray]] = []
    for train_idx, test_idx in splitter.split(X, y, groups=exons):
        usable = [i for i in train_idx if train_target[i] == train_target[i]]
        if not usable:
            continue
        model, _ = fit_with_source_offsets(
            X[usable], train_target[usable], [sources[i] for i in usable]
        )
        # Offsets are deliberately not applied: a new design has no patent.
        predictions[test_idx] = model.predict(X[test_idx])
        folds.append((model, test_idx))

    scored = ~np.isnan(predictions)
    ss_res = float(np.sum((y[scored] - predictions[scored]) ** 2))
    ss_tot = float(np.sum((y[scored] - y[scored].mean()) ** 2))
    r2 = 1.0 - ss_res / ss_tot if target == "absolute" else float("nan")

    per_exon = defaultdict(list)
    for i, exon in enumerate(exons):
        if scored[i]:
            per_exon[exon].append((predictions[i], y[i]))
    rhos = []
    for exon, pairs in per_exon.items():
        if len(pairs) < 10:
            continue
        rho = spearman([p for p, _ in pairs], [t for _, t in pairs])
        if rho == rho:
            rhos.append((exon, rho, len(pairs)))

    # The within-panel metric is the honest test of *sequence* signal: inside a
    # panel the source, exon, concentration and delivery are all held fixed, so
    # only the oligomer differs. Within-exon correlation does not control for
    # those, and a conditions-only model scores well on it without knowing any
    # sequence at all.
    panels: dict[tuple[str, ...], list[int]] = defaultdict(list)
    for i, row in enumerate(rows):
        if scored[i]:
            panels[
                (row["source"], row["target_exon"], row["concentration_uM"],
                 row["delivery"], row["chemistry"])
            ].append(i)
    panel_rhos = []
    weights = []
    for positions in panels.values():
        if len(positions) < 5:
            continue
        rho = spearman([predictions[i] for i in positions], [y[i] for i in positions])
        if rho == rho:
            panel_rhos.append(rho)
            weights.append(len(positions))
    weighted_panel = (
        sum(r * w for r, w in zip(panel_rhos, weights)) / sum(weights)
        if weights else float("nan")
    )

    median_rho = st.median([r for _, r, _ in rhos]) if rhos else float("nan")
    mae = float(np.mean(np.abs(y[scored] - predictions[scored])))

    extra_report: list[str] = []
    if importance_names:
        rng = np.random.default_rng(0)
        base = weighted_panel
        scores = []
        for position, name in enumerate(importance_names):
            drops = []
            for _ in range(3):
                permuted = np.full_like(y, np.nan)
                for model, test_idx in folds:
                    block = X[test_idx].copy()
                    block[:, position] = rng.permutation(block[:, position])
                    permuted[test_idx] = model.predict(block)
                drops.append(base - _weighted_panel_rho(rows, y, permuted, panels))
            scores.append((name, float(np.mean(drops))))
        extra_report += [
            "",
            f"## Permutation importance ({feature_set}, within-panel rho)",
            "",
            "Drop in within-panel Spearman when one feature's values are shuffled,",
            "averaged over three shuffles. A feature that matters is one the model",
            "misses when it is scrambled.",
            "",
            "| feature | drop in rho |",
            "| --- | ---: |",
        ]
        extra_report += [
            f"| {name} | {drop:+.4f} |"
            for name, drop in sorted(scores, key=lambda t: -t[1])[:15]
        ]
        IMPORTANCE_SECTIONS.extend(extra_report)

    label = feature_set if target == "absolute" else f"{feature_set} (panel-rank target)"
    r2_text = f"{r2:+.3f}" if r2 == r2 else "n/a"
    report.append(
        f"| {label} | {r2_text} | {mae:.1f} | {median_rho:+.3f} | "
        f"{weighted_panel:+.3f} | {len(panel_rhos)} |"
    )
    return rhos


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("features")
    parser.add_argument("--report")
    parser.add_argument(
        "--extra",
        help="optional TSV of further features, joined on (aso_id, target_exon)",
    )
    args = parser.parse_args()

    with open(args.features, newline="", encoding="utf-8") as handle:
        rows = [
            r
            for r in csv.DictReader(handle, delimiter="\t")
            if r["located"] == "yes" and r["pct_skipping"] and r["concentration_uM"]
        ]
    if args.extra:
        with open(args.extra, newline="", encoding="utf-8") as handle:
            extra = {
                (r["aso_id"], r["target_exon"]): r
                for r in csv.DictReader(handle, delimiter="\t")
            }
        joined = 0
        for row in rows:
            match = extra.get((row["aso_id"], row["target_exon"]))
            if match:
                joined += 1
                for name in EXTRA_FEATURES:
                    row[name] = match.get(name, "")
            else:
                for name in EXTRA_FEATURES:
                    row.setdefault(name, "")
        print(f"joined {joined}/{len(rows)} rows from {args.extra}", file=sys.stderr)

    print(f"{len(rows)} located measurements with a concentration", file=sys.stderr)

    lines = [
        "# Fitting a skipping model on the eSkip-Finder measurements",
        "",
        f"- measurements used: **{len(rows)}** (located, with a numeric concentration)",
        f"- unique oligomers: **{len({r['aso_id'] for r in rows})}**",
        f"- exons: **{len({r['target_exon'] for r in rows})}**",
        f"- sources: **{len({r['source'] for r in rows})}**",
        "",
        "Held out by exon (5-fold GroupKFold). Per-source offsets are fitted during",
        "training and set to zero when predicting, because a new design has no patent.",
        "",
        "| features | R² (held-out exon) | MAE | within-exon rho | **within-panel rho** | panels |",
        "| --- | ---: | ---: | ---: | ---: | ---: |",
    ]

    results: dict[str, list[tuple[int, float, int]]] = {}
    for feature_set in ("conditions", "sequence", "both"):
        results[feature_set] = evaluate(rows, feature_set, lines)
    results["panel"] = evaluate(rows, "both", lines, target="panel_rank")
    if any(EXTRA_FEATURES[0] in row for row in rows[:1]):
        results["sequence+esr"] = evaluate(
            rows,
            "sequence+esr",
            lines,
            importance_names=SEQUENCE_FEATURES + EXTRA_FEATURES,
        )

    lines += IMPORTANCE_SECTIONS
    lines += [
        "",
        "## Within-exon ranking, by exon (both features, panel-rank target)",
        "",
        "| exon | n | Spearman |",
        "| ---: | ---: | ---: |",
    ]
    for exon, rho, n in sorted(results["panel"], key=lambda t: -t[2])[:20]:
        lines.append(f"| {exon} | {n} | {rho:+.3f} |")

    text = "\n".join(lines) + "\n"
    print(text)
    if args.report:
        Path(args.report).write_text(text, encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
