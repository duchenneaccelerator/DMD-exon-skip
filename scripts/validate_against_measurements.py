#!/usr/bin/env python3
"""Validate the scoring function against measured skipping efficiencies.

Replaces the four-approved-drug benchmark with the eSkip-Finder measurement
table: thousands of oligomers with measured Skip[%] across most DMD exons.

Two confounds are handled explicitly, and both matter more than they look.

**Source.** Reported efficiency depends heavily on which patent a measurement
came from. The same oligomer is reported anywhere from 0.1% to 90.5% depending
on whether the filing's applicant owns it or is comparing against it. So
correlations are computed *within* each (source, exon, chemistry) block and
then pooled, which cancels any per-source offset. Pooling raw values across
sources would mostly measure who filed the patent.

**Length.** For PMO, measured skipping rises with oligomer length - roughly
+0.77 points per nucleotide, with a cliff below about 20 nt - whereas for
2OMe the length effect is nil. Our score ranks within length groups on
purpose, so it is answering "which site?" and not "how long?". Blocks are
therefore also split by length when `--within-length` is set, which separates
site quality from the length effect rather than letting length drive the
correlation.

Reports Spearman rho per block, then the sample-size-weighted mean.

Usage:
    python scripts/validate_against_measurements.py [--table PATH]
                [--min-block 5] [--within-length] [--chemistry PMO]
"""

from __future__ import annotations

import argparse
import csv
import statistics
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from dmdskip.features import regulatory  # noqa: E402
from dmdskip.features.accessibility import (  # noqa: E402
    AccessibilityScanner,
    features_for as accessibility_for,
)
from dmdskip.features.splicesite import SpliceSiteScanner, torch  # noqa: E402
from dmdskip.sequence import load_genome, reverse_complement  # noqa: E402

DEFAULT_TABLE = Path("/mnt/project-files/sequences/eskip/eskip_measurements.tsv")

# Candidate scoring functions, compared head to head on measured efficiency.
COMBOS = {
    "= ese+binding": ("ese", "binding"),
    "= ese+gc": ("ese", "gc"),
    "= ese+gc+binding": ("ese", "gc", "binding"),
    "= ese only": ("ese",),
    "= ese+pos": ("ese", "position"),
    "= ese+gc+pos": ("ese", "gc", "position"),
    "= ese+binding+pos": ("ese", "binding", "position"),
}


def spearman(xs: list[float], ys: list[float]) -> float | None:
    """Spearman rank correlation, with average ranks for ties."""
    n = len(xs)
    if n < 3:
        return None

    def rank(values: list[float]) -> list[float]:
        order = sorted(range(n), key=lambda i: values[i])
        ranks = [0.0] * n
        i = 0
        while i < n:
            j = i
            while j + 1 < n and values[order[j + 1]] == values[order[i]]:
                j += 1
            shared = (i + j) / 2 + 1
            for k in range(i, j + 1):
                ranks[order[k]] = shared
            i = j + 1
        return ranks

    rx, ry = rank(xs), rank(ys)
    mx, my = statistics.mean(rx), statistics.mean(ry)
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    dx = sum((a - mx) ** 2 for a in rx)
    dy = sum((b - my) ** 2 for b in ry)
    if dx == 0 or dy == 0:
        return None
    return num / (dx * dy) ** 0.5


def load_rows(path: Path, chemistry: str | None) -> list[dict]:
    with path.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))

    kept = []
    for row in rows:
        if row.get("usable") != "yes":
            continue
        if row.get("relation") not in ("=", "", None):
            continue
        if chemistry and row.get("chemistry") != chemistry:
            continue
        try:
            row["_pct"] = float(row["pct_skipping"])
            row["_exon"] = int(row["target_exon"])
            row["_length"] = int(row["length"])
        except (TypeError, ValueError):
            continue
        if not row.get("sequence"):
            continue
        kept.append(row)
    return kept


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table", type=Path, default=DEFAULT_TABLE)
    parser.add_argument("--min-block", type=int, default=5)
    parser.add_argument("--within-length", action="store_true")
    parser.add_argument("--chemistry", default=None)
    parser.add_argument("--no-splice", action="store_true")
    args = parser.parse_args()

    if not args.table.exists():
        raise SystemExit(f"measurement table not found at {args.table}")

    rows = load_rows(args.table, args.chemistry)
    print(f"{len(rows)} usable measurements", file=sys.stderr)

    genome = load_genome()
    use_splice = torch is not None and not args.no_splice

    # Score every measured oligomer by locating it in its target exon.
    scanners: dict[int, tuple] = {}
    scored_rows = []
    unlocated = 0

    for row in rows:
        exon = row["_exon"]
        if exon not in genome.exon_numbers:
            continue
        if exon not in scanners:
            context = genome.exon_context(exon)
            splice = None
            if use_splice:
                try:
                    splice = SpliceSiteScanner(genome, exon)
                except Exception:
                    splice = None
            scanners[exon] = (context, AccessibilityScanner(context.sequence), splice)
        context, accessibility, splice = scanners[exon]

        target = reverse_complement(row["sequence"].upper().replace("U", "T"))
        offset = context.sequence.find(target)
        if offset < 0:
            unlocated += 1
            continue

        acc = accessibility_for(
            accessibility, offset, row["sequence"].upper(), target
        )
        reg = regulatory.features_for(target)
        gc = sum(1 for b in row["sequence"].upper() if b in "GC") / len(
            row["sequence"]
        )
        features = {
            "position": abs(offset - context.exon_start),
            "binding": acc.binding_energy,
            "ese": reg.esr_sum,
            "gc": gc,
            "opening": acc.opening_energy,
            "ese_resid": reg.esr_sum - 2.0 * gc,
        }
        if splice is not None:
            features["splice"] = splice.features_for(offset, len(target)).max_site_prob
        scored_rows.append((row, features))

    print(
        f"located {len(scored_rows)}, could not locate {unlocated}",
        file=sys.stderr,
    )

    # Block by source and exon, so per-source reporting offsets cancel.
    blocks: dict[tuple, list] = defaultdict(list)
    for row, features in scored_rows:
        key = [row.get("source", ""), row["_exon"], row.get("chemistry", "")]
        if args.within_length:
            key.append(row["_length"])
        blocks[tuple(key)].append((row, features))

    feature_names = ["position", "binding", "ese", "gc", "opening", "ese_resid"] + (
        ["splice"] if use_splice else []
    )
    directions = {
        "position": -1,
        "binding": -1,
        "ese": 1,
        "gc": 1,
        "opening": -1,
        "ese_resid": 1,
        "splice": 1,
    }

    results: dict[str, list[tuple[float, int]]] = {name: [] for name in feature_names}
    usable_blocks = 0

    for members in blocks.values():
        if len(members) < args.min_block:
            continue
        usable_blocks += 1
        measured = [row["_pct"] for row, _ in members]

        for name in feature_names:
            values = [features[name] * directions[name] for _, features in members]
            rho = spearman(values, measured)
            if rho is not None:
                results[name].append((rho, len(members)))

        # Candidate scoring functions, as equal-weight rank sums within block.
        def rank_within(values: list[float]) -> list[float]:
            order = sorted(range(len(values)), key=lambda i: values[i])
            out = [0.0] * len(values)
            for position, index in enumerate(order):
                out[index] = position / max(1, len(order) - 1)
            return out

        for label, names in COMBOS.items():
            columns = [
                rank_within(
                    [features[n] * directions[n] for _, features in members]
                )
                for n in names
            ]
            pooled = [sum(c[i] for c in columns) for i in range(len(members))]
            rho = spearman(pooled, measured)
            if rho is not None:
                results.setdefault(label, []).append((rho, len(members)))

    print(
        f"\n{usable_blocks} blocks with >= {args.min_block} measurements "
        f"(blocked by source + exon + chemistry"
        f"{' + length' if args.within_length else ''})\n"
    )
    print(f"{'feature':14s}{'blocks':>8s}{'weighted rho':>15s}{'median rho':>13s}")
    print("-" * 50)
    for name in feature_names + [k for k in COMBOS if k in results]:
        pairs = results[name]
        if not pairs:
            print(f"{name:14s}{'0':>8s}{'-':>15s}{'-':>13s}")
            continue
        total = sum(n for _, n in pairs)
        weighted = sum(rho * n for rho, n in pairs) / total
        median = statistics.median([rho for rho, _ in pairs])
        print(f"{name:14s}{len(pairs):>8d}{weighted:>15.3f}{median:>13.3f}")

    # Partial correlation: does ESE still predict once GC is removed?
    partials = []
    for members in blocks.values():
        if len(members) < max(args.min_block, 5):
            continue
        measured = [row["_pct"] for row, _ in members]
        ese = [f["ese"] for _, f in members]
        gc = [f["gc"] for _, f in members]
        r_ey = spearman(ese, measured)
        r_gy = spearman(gc, measured)
        r_eg = spearman(ese, gc)
        if None in (r_ey, r_gy, r_eg):
            continue
        denom = ((1 - r_gy**2) * (1 - r_eg**2)) ** 0.5
        if denom <= 1e-9:
            continue
        partials.append(((r_ey - r_gy * r_eg) / denom, len(members)))

    if partials:
        total = sum(n for _, n in partials)
        weighted = sum(r * n for r, n in partials) / total
        median = statistics.median([r for r, _ in partials])
        print(
            f"{'ese|gc partial':14s}{len(partials):>8d}{weighted:>15.3f}{median:>13.3f}"
        )

    print()
    print("rho > 0 means the feature ranks better oligomers higher. Blocks are")
    print("small, so individual rho values are noisy; the weighted mean over many")
    print("blocks is the number to read.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
