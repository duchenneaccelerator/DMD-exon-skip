#!/usr/bin/env python3
"""Render every figure in docs/REPORT.md from committed data.

Nothing here reads the eSkip-Finder export. The derived tables it needs are
produced once by scripts/build_measurement_sites.py and committed, so a clean
clone can rebuild every figure without the non-redistributable source data.

Outputs, all SVG so the text stays selectable and the diff stays legible:

    docs/figures/feature-scoreboard.svg   what predicts skipping, what does not
    docs/figures/position-effect.svg      skipping by position within the exon
    docs/figures/content-features.svg     skipping by GC and by ESE density
    docs/figures/source-effect.svg        one oligomer, seven filings
    docs/figures/evidence-density.svg     measurements per exon
    docs/figures/exons/exon-NN.svg        the per-exon site map, all 79

The per-exon map is the figure to read first for any single exon: where our
ranked candidates sit relative to the acceptor, and where the published
measurements for that exon actually are. An exon whose top panel is empty has
no located measurement at all, and its ranking is an extrapolation.

Honesty rules enforced here rather than left to the caption:
  * no axis in any figure is labelled as predicted skipping percentage;
    the model's output is an ordinal within-exon rank and is drawn as one;
  * every panel built on measurements prints its own n;
  * reported skipping is drawn with its min-max spread, never as a point,
    because the same oligomer reads 0.06% to 90.50% across filings.

Usage:
    python scripts/build_figures.py [--out docs/figures] [--only exon-maps]
"""

from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

# Deterministic output. Without these, every rebuild rewrites every figure:
# matplotlib stamps the current time into the SVG metadata and salts its
# internal element ids randomly, so a no-op rebuild produced a 600-line diff
# across five committed files and buried any real change in it.
matplotlib.rcParams["svg.hashsalt"] = "dmd-exon-skip"
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
DEFAULT_OUT = ROOT / "docs" / "figures"

# Validated categorical palette, light surface. Slot order is the colourblind
# safety mechanism and is not cosmetic -- do not reorder or add a ninth hue.
BLUE = "#257de0"
ORANGE = "#f47230"
AQUA = "#00b894"
VIOLET = "#6a4ce2"
RED = "#ec4647"
INK = "#191919"
INK2 = "#666666"
GRID = "#e7e7e7"
AXIS = "#c2c2c2"
SURFACE = "#ffffff"

NAME = re.compile(r"^H(\d+)A\(([+-]\d+)([+-]\d+)\)$")

plt.rcParams.update(
    {
        "font.family": ["DejaVu Sans"],
        "font.size": 9,
        "axes.edgecolor": AXIS,
        "axes.labelcolor": INK2,
        "axes.titlecolor": INK,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "axes.grid": True,
        "axes.axisbelow": True,
        "grid.color": GRID,
        "grid.linewidth": 0.8,
        "xtick.color": INK2,
        "ytick.color": INK2,
        "xtick.labelcolor": INK2,
        "ytick.labelcolor": INK2,
        "figure.facecolor": SURFACE,
        "axes.facecolor": SURFACE,
        "savefig.facecolor": SURFACE,
        "legend.frameon": False,
        "svg.fonttype": "none",
    }
)


# --------------------------------------------------------------------------
# loading


def read_tsv(path: Path) -> list[dict[str, str]]:
    """Read a TSV, skipping the leading `#` provenance preamble."""
    with path.open(newline="") as fh:
        lines = [line for line in fh if not line.startswith("#")]
    return list(csv.DictReader(lines, delimiter="\t"))


def tidy(ax) -> None:
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


def save(fig, out: Path, name: str) -> None:
    out.mkdir(parents=True, exist_ok=True)
    path = out / name
    fig.savefig(path, bbox_inches="tight", metadata={"Date": None})
    plt.close(fig)
    print(f"wrote {path.relative_to(ROOT)}")


def coords(site_name: str) -> tuple[int, int] | None:
    """(start, end) in exon-relative numbering, which has no position 0."""
    match = NAME.match(site_name)
    if not match:
        return None
    return int(match.group(2)), int(match.group(3))


def to_axis(position: int) -> float:
    """Exon-relative coordinate -> a continuous axis with the acceptor at 0.

    +1 is the first exonic base and -1 the last intronic base before it, so the
    two halves of the scale are glued together with no 0 between them. Mapping
    +n to n-0.5 and -n to -n+0.5 removes the discontinuity without moving any
    base relative to its neighbour.
    """
    return position - 0.5 if position > 0 else position + 0.5


# --------------------------------------------------------------------------
# figure 1: the feature scoreboard


def feature_scoreboard(out: Path) -> None:
    rows = read_tsv(DATA / "predictions" / "feature_scoreboard.tsv")
    rows.sort(key=lambda row: float(row["rho"]))
    labels = [row["feature"] for row in rows]
    values = [float(row["rho"]) for row in rows]
    colours = [BLUE if value >= 0.1 else ORANGE for value in values]

    fig, ax = plt.subplots(figsize=(7.4, 4.0))
    bars = ax.barh(labels, values, color=colours, height=0.62)
    for bar, row in zip(bars, rows):
        value = float(row["rho"])
        ax.text(
            max(value, 0) + 0.006,
            bar.get_y() + bar.get_height() / 2,
            f"{value:+.3f}",
            va="center",
            ha="left",
            fontsize=8.5,
            color=INK,
        )
    ax.set_xlim(-0.02, 0.40)
    ax.set_xlabel("Spearman rho against measured skipping, inside matched blocks")
    ax.set_title("Where you bind beats what you bind")
    ax.grid(axis="y", visible=False)
    tidy(ax)
    ax.legend(
        handles=[
            Line2D([], [], color=BLUE, lw=6, label="predicts skipping"),
            Line2D([], [], color=ORANGE, lw=6, label="measured at zero"),
        ],
        loc="lower right",
        fontsize=8.5,
        labelcolor=INK2,
    )
    fig.text(
        0.0,
        -0.04,
        "Every value is a rank correlation inside blocks matched on source, exon, chemistry "
        "and length.\nStructure and splice-site features are not weak here; they are flat. "
        "Source: data/predictions/feature_scoreboard.tsv",
        fontsize=7.5,
        color=INK2,
        va="top",
    )
    save(fig, out, "feature-scoreboard.svg")


# --------------------------------------------------------------------------
# figures 2-3: blocked feature profiles


def _profile_panel(ax, rows: list[dict], xlabel: str, percent: bool) -> None:
    centres = [(float(r["bin_low"]) + float(r["bin_high"])) / 2 for r in rows]
    widths = [(float(r["bin_high"]) - float(r["bin_low"])) * 0.86 for r in rows]
    values = [float(r["mean_within_block_rank"]) for r in rows]
    counts = [int(r["n"]) for r in rows]

    ax.axhline(0.5, color=AXIS, lw=1.2, ls=(0, (4, 3)), zorder=1)
    ax.bar(
        centres,
        [value - 0.5 for value in values],
        bottom=0.5,
        width=widths,
        color=[BLUE if value >= 0.5 else ORANGE for value in values],
        zorder=2,
    )
    for centre, value, count in zip(centres, values, counts):
        ax.text(
            centre,
            value + (0.012 if value >= 0.5 else -0.012),
            f"n={count:,}",
            ha="center",
            va="bottom" if value >= 0.5 else "top",
            fontsize=7.5,
            color=INK2,
        )
    ax.set_ylim(0.30, 0.74)
    ax.set_ylabel("mean rank within its own block")
    ax.set_xlabel(xlabel)
    if percent:
        ax.xaxis.set_major_formatter(lambda value, _: f"{value * 100:.0f}%")
    tidy(ax)


def position_effect(out: Path) -> None:
    rows = [
        row
        for row in read_tsv(DATA / "eskip" / "feature_profile.tsv")
        if row["feature"] == "rel_pos"
    ]
    fig, ax = plt.subplots(figsize=(7.4, 3.9))
    _profile_panel(ax, rows, "position of the oligo's 5' end, as a fraction of the exon", True)
    ax.set_title("Oligos that sit near the acceptor beat their own block-mates")
    ax.text(
        -0.1,
        0.715,
        "upstream intron",
        fontsize=7.5,
        color=INK2,
        ha="center",
    )
    ax.axvline(0.0, color=INK, lw=1.0)
    fig.text(
        0.0,
        -0.06,
        "2,044 usable human measurements inside matched blocks of (source, exon, chemistry, "
        "length, concentration,\ndelivery, cell type). A bar above the dashed line means sites "
        "in that bin beat identically-treated block-mates.\nThe scale is ordinal: it says "
        "which site wins, never by how many percent. Two thirds of all measurements sit in "
        "the\nfirst 40% of their exon, so part of this is where the field has looked. "
        "Source: data/eskip/feature_profile.tsv",
        fontsize=7.5,
        color=INK2,
        va="top",
    )
    save(fig, out, "position-effect.svg")


def content_features(out: Path) -> None:
    profile = read_tsv(DATA / "eskip" / "feature_profile.tsv")
    fig, axes = plt.subplots(1, 2, figsize=(7.8, 3.6))
    _profile_panel(
        axes[0], [r for r in profile if r["feature"] == "gc"], "GC content", True
    )
    axes[0].set_title("GC content")
    _profile_panel(
        axes[1],
        [r for r in profile if r["feature"] == "ese_density"],
        "ESE density (ESRseq hexamers)",
        False,
    )
    axes[1].set_title("ESE density")
    axes[1].set_ylabel("")
    fig.text(
        0.0,
        -0.08,
        "The other two axes that survive blocking. They overlap: enhancer hexamers average "
        "0.609 GC against 0.422\nfor silencers, so part of GC's value runs through ESE "
        "content. ESE's lowest bins are not monotonic, which is\nwhy its cut point is the "
        "least trustworthy of the five design rules. Source: data/eskip/feature_profile.tsv",
        fontsize=7.5,
        color=INK2,
        va="top",
    )
    fig.subplots_adjust(wspace=0.28)
    save(fig, out, "content-features.svg")


# --------------------------------------------------------------------------
# figure 4: the source effect


SHORT_ASSIGNEE = [
    ("SAREPTA", "Sarepta"),
    ("NIPPON", "Nippon Shinyaku"),
    ("PROSENSA", "Prosensa"),
    ("BIOMARIN", "BioMarin"),
    ("WESTERN AUSTRALIA", "Univ. Western Australia"),
]


def short_assignee(name: str) -> str:
    upper = name.upper()
    for needle, label in SHORT_ASSIGNEE:
        if needle in upper:
            return label
    return name.split(";")[0].strip().title() or "unattributed"


def source_effect(out: Path, site: str = "H53A(+36+60)") -> None:
    rows = [
        row
        for row in read_tsv(DATA / "eskip" / "source_effect.tsv")
        if row["site_name"] == site
    ]
    rows.sort(key=lambda row: float(row["median_skip_pct"]))

    labels = [
        f"{short_assignee(row['assignee'])}  ({row['source'].split(',')[0]})" for row in rows
    ]
    fig, ax = plt.subplots(figsize=(7.4, 3.4))
    for index, row in enumerate(rows):
        low, high = float(row["min_skip_pct"]), float(row["max_skip_pct"])
        ax.plot([low, high], [index, index], color=AXIS, lw=3, solid_capstyle="round", zorder=1)
        ax.plot(
            [float(row["median_skip_pct"])],
            [index],
            "o",
            color=BLUE,
            markersize=8,
            zorder=2,
        )
        ax.text(
            high + 2,
            index,
            f"{low:.2f}–{high:.1f}%   n={row['n_measurements']}",
            va="center",
            fontsize=8,
            color=INK2,
        )
    ax.set_yticks(range(len(rows)), labels, fontsize=8.5)
    ax.set_xlim(-2, 128)
    ax.set_xticks([0, 20, 40, 60, 80, 100])
    ax.xaxis.set_major_formatter(lambda value, _: f"{value:.0f}%")
    ax.set_xlabel("reported skipping for one molecule, by the filing that reports it")
    ax.set_title(f"Golodirsen, {site}: the same 25-mer, seven filings")
    ax.grid(axis="y", visible=False)
    tidy(ax)
    fig.text(
        0.0,
        -0.08,
        "Dot is that filing's median, bar its full range. The spread is larger than any "
        "sequence feature in this\nrepository, which is why nothing here pools percentages "
        "across filings. It is NOT evidence that applicants\nflatter their own molecules: "
        "within an exon, the reporting document and the recorded conditions explain the\n"
        "same variance and cannot be separated. The 0.06% end is 2'-OMe in myoblasts at "
        "0.8 uM; the 85% end is\nPMO in RD cells at 25 uM, and is attributed to a molecule "
        "that filing never tested (docs/eskip-source-audit.md).\n"
        "Source: data/eskip/source_effect.tsv",
        fontsize=7.5,
        color=INK2,
        va="top",
    )
    save(fig, out, "source-effect.svg")


# --------------------------------------------------------------------------
# figure 5: where the evidence is


def evidence_density(out: Path) -> None:
    counts = {
        int(row["exon"]): int(row["measurements"])
        for row in read_tsv(DATA / "eskip" / "exon_measurement_counts.tsv")
    }
    exons = list(range(1, 80))
    values = [counts.get(exon, 0) for exon in exons]
    thin = sum(1 for exon in exons if 0 < counts.get(exon, 0) < 10)
    none = sum(1 for exon in exons if counts.get(exon, 0) == 0)

    fig, ax = plt.subplots(figsize=(7.8, 3.4))
    ax.bar(
        exons,
        values,
        color=[ORANGE if value < 10 else BLUE for value in values],
        width=0.78,
    )
    ax.set_yscale("symlog", linthresh=10)
    ax.set_yticks([0, 10, 100, 1000])
    ax.set_yticklabels(["0", "10", "100", "1,000"])
    ax.set_xlim(0, 80)
    ax.set_xlabel("exon")
    ax.set_ylabel("usable measurements (log)")
    ax.set_title("Four exons hold two thirds of everything ever measured")
    ax.axhline(10, color=AXIS, lw=1.0, ls=(0, (4, 3)))
    for exon in (44, 45, 51, 53):
        ax.annotate(
            str(exon),
            (exon, counts.get(exon, 0)),
            textcoords="offset points",
            xytext=(0, 4),
            ha="center",
            fontsize=8,
            color=INK,
        )
    for exon in (34, 35):
        ax.annotate(
            f"exon {exon}\n(our leads)",
            (exon, counts.get(exon, 0)),
            textcoords="offset points",
            xytext=(0, 26),
            ha="center",
            fontsize=7.5,
            color=ORANGE,
            arrowprops={"arrowstyle": "-", "color": ORANGE, "lw": 0.9},
        )
    tidy(ax)
    ax.legend(
        handles=[
            Line2D([], [], color=BLUE, lw=6, label="10 or more measurements"),
            Line2D([], [], color=ORANGE, lw=6, label=f"fewer than 10 ({thin} exons)"),
        ],
        loc="upper left",
        fontsize=8.5,
        labelcolor=INK2,
    )
    fig.text(
        0.0,
        -0.08,
        f"{none} exons have no usable measurement at all and {thin} more have fewer than ten. "
        "A high-ranking candidate in\none of those exons is an extrapolation, not a "
        "prediction, and the per-exon maps mark it as one. Exon 23's\ncount is inflated by "
        "mouse rows mislabelled as human in the export. "
        "Source: data/eskip/exon_measurement_counts.tsv",
        fontsize=7.5,
        color=INK2,
        va="top",
    )
    save(fig, out, "evidence-density.svg")


# --------------------------------------------------------------------------
# the per-exon site map


def load_exon_lengths() -> dict[int, int]:
    return {
        int(row["number"]): int(row["length"])
        for row in read_tsv(DATA / "reference" / "dmd_exons.tsv")
    }


def load_candidates() -> dict[int, list[dict]]:
    out: dict[int, list[dict]] = {}
    for row in read_tsv(DATA / "predictions" / "ranked_candidates.tsv"):
        out.setdefault(int(row["exon"]), []).append(row)
    return out


def load_measured() -> dict[int, list[dict]]:
    out: dict[int, list[dict]] = {}
    for row in read_tsv(DATA / "eskip" / "measured_sites.tsv"):
        out.setdefault(int(row["exon"]), []).append(row)
    return out


def load_leads() -> dict[int, str]:
    return {
        int(row["exon"]): row["documented_lead"]
        for row in read_tsv(DATA / "predictions" / "documented_lead_ranks.tsv")
    }


# The four approved drugs, each located in our own reference by reverse
# complement alone (see the README's validation table). Marked on their own
# exon's map because an approved molecule is the one landmark on these axes
# that is not ours.
APPROVED = {
    "H45A(-3+19)": "casimersen",
    "H51A(+66+95)": "eteplirsen",
    "H53A(+36+56)": "viltolarsen",
    "H53A(+36+60)": "golodirsen",
}


def exon_map(
    exon: int,
    length: int,
    candidates: list[dict],
    measured: list[dict],
    lead: str | None,
    out: Path,
) -> None:
    margin = max(40, int(length * 0.18))
    left, right = -margin, length + margin

    fig, (top, bottom) = plt.subplots(
        2,
        1,
        figsize=(7.6, 4.6),
        sharex=True,
        gridspec_kw={"height_ratios": [1.0, 1.25], "hspace": 0.16},
    )

    for ax in (top, bottom):
        ax.set_xlim(left, right)
        ax.axvspan(left, 0, color="#f4f4f4", zorder=0)
        ax.axvspan(length, right, color="#f4f4f4", zorder=0)
        ax.axvline(0, color=INK, lw=1.2, zorder=3)
        ax.axvline(length, color=AXIS, lw=1.2, zorder=3)
        # The acceptor zone of the design rules: 10 nt upstream to 20% in.
        ax.axvspan(-10, length * 0.2, color=AQUA, alpha=0.10, zorder=0)
        ax.grid(axis="x", visible=False)
        tidy(ax)

    # --- top panel: what has actually been measured here
    if measured:
        drugs_drawn = 0
        for row in measured:
            span = coords(row["site_name"])
            if span is None:
                continue
            start, end = to_axis(span[0]), to_axis(span[1])
            low, high = float(row["min_skip_pct"]), float(row["max_skip_pct"])
            median = float(row["median_skip_pct"])
            top.plot(
                [(start + end) / 2, (start + end) / 2],
                [low, high],
                color=AXIS,
                lw=1.6,
                zorder=2,
                solid_capstyle="round",
            )
            drug = APPROVED.get(row["site_name"])
            colour = VIOLET if drug else BLUE
            top.plot([start, end], [median, median], color=colour, lw=2.4, zorder=3)
            top.plot(
                [(start + end) / 2],
                [median],
                "o",
                color=colour,
                markersize=6.5 if drug else 4.5,
                zorder=5 if drug else 4,
            )
            if drug:
                # Two approved drugs can overlap to the base (exon 53 holds
                # viltolarsen and golodirsen, 21 and 25 nt from the same start),
                # so the labels are staggered with leaders rather than stacked.
                side = drugs_drawn % 2
                top.annotate(
                    drug,
                    ((start + end) / 2, median),
                    textcoords="offset points",
                    xytext=(-46 if side else 46, 26 if side else -26),
                    ha="right" if side else "left",
                    va="center",
                    fontsize=7.5,
                    color=VIOLET,
                    zorder=6,
                    bbox={"facecolor": SURFACE, "edgecolor": "none", "pad": 1.2},
                    arrowprops={"arrowstyle": "-", "color": VIOLET, "lw": 0.8},
                )
                drugs_drawn += 1
        top.set_ylim(-4, 104)
        top.set_yticks([0, 25, 50, 75, 100])
        top.yaxis.set_major_formatter(lambda value, _: f"{value:.0f}%")
        top.set_ylabel("reported skipping")
        n_sites = len(measured)
        n_rows = sum(int(row["n_measurements"]) for row in measured)
        top.set_title(
            f"Exon {exon}, {length} nt — {n_sites} measured site"
            f"{'' if n_sites == 1 else 's'}, {n_rows} measurement"
            f"{'' if n_rows == 1 else 's'}"
        )
    else:
        top.set_ylim(0, 1)
        top.set_yticks([])
        top.text(
            (left + right) / 2,
            0.5,
            "no located measurement for this exon —\nevery candidate below is an extrapolation",
            ha="center",
            va="center",
            fontsize=9,
            color=ORANGE,
        )
        top.set_title(f"Exon {exon}, {length} nt — no measured sites")

    # --- bottom panel: our ranked candidates
    shown = candidates[:25]
    for index, row in enumerate(shown):
        span = coords(row["name"])
        if span is None:
            continue
        start, end = to_axis(span[0]), to_axis(span[1])
        passes = row["passes"].lower() == "true"
        is_lead = lead is not None and row["name"] == lead
        colour = RED if is_lead else (BLUE if passes else ORANGE)
        bottom.plot(
            [start, end],
            [index, index],
            color=colour,
            lw=4.2,
            solid_capstyle="butt",
            zorder=3 if not is_lead else 4,
        )
        if is_lead:
            bottom.annotate(
                f"documented lead {row['name']}",
                ((start + end) / 2, index),
                textcoords="offset points",
                xytext=(0, 9),
                ha="center",
                fontsize=7.5,
                color=RED,
            )
    lead_outside = lead is not None and all(row["name"] != lead for row in shown)
    bottom.set_ylim(len(shown) + 0.6, -3.0 if lead_outside else -0.8)
    bottom.set_yticks([0, 4, 9, 14, 19, 24][: max(1, (len(shown) + 4) // 5)])
    bottom.set_yticklabels(
        [str(value + 1) for value in [0, 4, 9, 14, 19, 24][: max(1, (len(shown) + 4) // 5)]]
    )
    bottom.set_ylabel("within-exon rank")
    bottom.set_xlabel("position relative to the acceptor (nt); 0 is the first exonic base")

    if lead_outside:
        span = coords(lead)
        if span is not None:
            bottom.axvspan(
                to_axis(span[0]),
                to_axis(span[1]),
                color=RED,
                alpha=0.18,
                zorder=1,
            )
            bottom.annotate(
                f"documented lead {lead}\n(outside this exon's top 25)",
                ((to_axis(span[0]) + to_axis(span[1])) / 2, -2.8),
                ha="center",
                va="bottom",
                fontsize=7.5,
                color=RED,
            )

    handles = [
        Line2D([], [], color=BLUE, lw=5, label="passes the design filter"),
        Line2D([], [], color=ORANGE, lw=5, label="flagged by the design filter"),
        Rectangle((0, 0), 1, 1, color=AQUA, alpha=0.25, label="acceptor zone (design rule R3)"),
        Rectangle((0, 0), 1, 1, color="#f4f4f4", label="intron"),
    ]
    if lead is not None:
        handles.insert(0, Line2D([], [], color=RED, lw=5, label="documented lead"))
    if any(row["site_name"] in APPROVED for row in measured):
        handles.insert(
            0,
            Line2D([], [], color=VIOLET, lw=5, label="approved drug"),
        )
    bottom.legend(
        handles=handles,
        loc="lower center",
        bbox_to_anchor=(0.5, -0.62),
        ncols=3,
        fontsize=7.5,
        labelcolor=INK2,
    )

    fig.text(
        0.0,
        -0.14,
        "Top: every published oligomer we could locate in this exon — bar is the span of the "
        "oligo, whisker the full range\nreported across filings. Those ranges are not "
        "comparable between sites and are shown to say where the evidence\nis, not which site "
        "is better. Bottom: this repository's top 25 candidate windows, ranked within this "
        "exon only.\nRank is ordinal; nothing here is a predicted percentage.",
        fontsize=7,
        color=INK2,
        va="top",
    )
    save(fig, out / "exons", f"exon-{exon:02d}.svg")


def exon_maps(out: Path, only: list[int] | None = None) -> None:
    lengths = load_exon_lengths()
    candidates = load_candidates()
    measured = load_measured()
    leads = load_leads()
    for exon in sorted(lengths):
        if only and exon not in only:
            continue
        exon_map(
            exon,
            lengths[exon],
            candidates.get(exon, []),
            measured.get(exon, []),
            leads.get(exon),
            out,
        )


# --------------------------------------------------------------------------


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    parser.add_argument(
        "--only",
        choices=["summary", "exon-maps"],
        help="build only one group of figures",
    )
    parser.add_argument(
        "--exon", type=int, action="append", help="restrict the exon maps to these exons"
    )
    args = parser.parse_args()

    if args.only != "exon-maps":
        feature_scoreboard(args.out)
        position_effect(args.out)
        content_features(args.out)
        source_effect(args.out)
        evidence_density(args.out)
    if args.only != "summary":
        exon_maps(args.out, args.exon)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
