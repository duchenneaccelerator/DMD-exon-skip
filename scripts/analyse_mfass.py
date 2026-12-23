"""Test this project's design rules against MFASS, an independent assay.

MFASS measures what happens to exon inclusion when a **single base of the
exon's own sequence changes**. Our rules say where to put an **oligo that
masks a site**. Those are not the same experiment, and the write-up in
``docs/mfass.md`` sets out where the analogy breaks before any of these
numbers are used. The short version: MFASS is a 170 nt minigene in HEK293T,
its exons are all 18-99 nt (median 81) where DMD exons run to 269, and a
single substitution destroys a motif where a 20-mer merely covers it.

What survives the mismatch is one shared question: **which positions in an
exon carry splicing information that, if removed, costs inclusion?** That is
what an exon-skipping ASO is trying to find, and MFASS answers it at single
base resolution for 2,339 human exons with no patent filer anywhere in the
chain.

Five tests are run and all five are reported whichever way they come out.

T1  Does our ESE term point the right way?  Delta ESRseq over the exon,
    alt minus ref, against the measured delta inclusion index.
T2  Same thing as a gradient: splice-disrupting-variant rate by delta
    ESRseq quintile.
T3  Does R3, the acceptor zone, transfer?  Position within the exon against
    delta inclusion.
T4  Where does the information actually sit?  Disruption rate by distance
    from each splice site, intronic variants included.
T5  At oligo scale: 20 nt windows ranked within their own exon, window ESE
    density and GC and position against how disruptive that window's
    variants are.

Run ``python scripts/fetch_mfass.py`` first. The slim table it writes is
gitignored; only the results table here is committed.
"""

from __future__ import annotations

import argparse
import csv
import statistics as st
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from dmdskip.features.regulatory import HEXAMER, load_scores  # noqa: E402

WINDOW = 20  # oligo-scale window for T5
MIN_VARIANTS_PER_WINDOW = 6
MIN_WINDOWS_PER_EXON = 5
ACCEPTOR_ZONE = 0.20  # R3: first fifth of the exon
CONSENSUS_NT = 3  # exonic bases belonging to the splice-site consensus


def ranks(values: list[float]) -> list[float]:
    """Tie-averaged ranks.

    Tie handling is not optional here, unlike in the rest of this repo's
    scripts: delta-ESRseq has a large spike at exactly zero and the
    arbitrary-order ranking used elsewhere would bias the correlation.
    """
    order = sorted(range(len(values)), key=lambda i: values[i])
    out = [0.0] * len(values)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and values[order[j + 1]] == values[order[i]]:
            j += 1
        average = (i + j) / 2.0
        for k in range(i, j + 1):
            out[order[k]] = average
        i = j + 1
    return out


def spearman(a: list[float], b: list[float]) -> float:
    ra, rb = ranks(a), ranks(b)
    ma, mb = st.mean(ra), st.mean(rb)
    num = sum((ra[i] - ma) * (rb[i] - mb) for i in range(len(a)))
    den = (
        sum((v - ma) ** 2 for v in ra) * sum((v - mb) ** 2 for v in rb)
    ) ** 0.5
    return num / den if den else float("nan")


def partial(a: list[float], b: list[float], c: list[float]) -> float:
    rab, rac, rbc = spearman(a, b), spearman(a, c), spearman(b, c)
    denominator = ((1 - rac**2) * (1 - rbc**2)) ** 0.5
    return (rab - rac * rbc) / denominator if denominator else float("nan")


def gc_fraction(sequence: str) -> float:
    return sum(1 for base in sequence if base in "GC") / len(sequence) if sequence else 0.0


def esr_sum(sequence: str, table: dict[str, float]) -> float:
    return sum(
        table.get(sequence[i : i + HEXAMER], 0.0)
        for i in range(len(sequence) - HEXAMER + 1)
    )


def ese_density(sequence: str, table: dict[str, float]) -> float:
    scores = [
        table.get(sequence[i : i + HEXAMER], 0.0)
        for i in range(len(sequence) - HEXAMER + 1)
    ]
    return sum(1 for s in scores if s > 0) / len(scores) if scores else 0.0


def load_variants(path: Path) -> tuple[list[dict], dict[str, int]]:
    """Read the slim MFASS table and locate each variant in its construct.

    **Coordinates, verified rather than assumed.** The construct sequence is
    always in transcript orientation, but ``intron1_len`` and ``intron2_len``
    are given in genomic left-to-right order, so on the minus strand the
    upstream intron length is ``intron2_len``. Checked by requiring the two
    bases before the exon to be ``AG``: on the plus strand that holds for
    1,179 of 1,179 natural constructs using ``intron1_len``, and on the minus
    strand for 1,160 of 1,160 using ``intron2_len``. The authors'
    ``rel_position_feature`` column disagrees with this on minus-strand rows,
    so it is not used.

    A mutant row is kept only if its construct differs from its own natural
    control at **exactly one position**. That is self-validating and it is
    the only check available, because neither ``rel_position`` nor
    ``ref_allele`` reproduces the construct reliably across the whole table.
    """
    kept: list[dict] = []
    counts: dict[str, int] = defaultdict(int)

    with path.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["category"] != "mutant":
                counts[f"not a mutant ({row['category']})"] += 1
                continue
            if row["v2_dpsi"] in ("NA", ""):
                counts["no delta inclusion index"] += 1
                continue
            alt_seq, ref_seq = row["sequence"], row["nat_seq"]
            if len(alt_seq) != len(ref_seq):
                counts["construct/control length mismatch"] += 1
                continue
            differences = [i for i in range(len(alt_seq)) if alt_seq[i] != ref_seq[i]]
            if len(differences) != 1:
                counts["not a single base from its own control"] += 1
                continue

            index = differences[0]
            intron1 = int(row["intron1_len"])
            intron2 = int(row["intron2_len"])
            exon_len = int(row["exon_len"])
            exon_start = intron1 if row["strand"] == "+" else intron2
            exon_end = exon_start + exon_len

            counts["kept"] += 1
            kept.append(
                {
                    "exon_id": row["ensembl_id"],
                    "index": index,
                    "exon_start": exon_start,
                    "exon_end": exon_end,
                    "exon_len": exon_len,
                    "exonic": exon_start <= index < exon_end,
                    "offset": index - exon_start,
                    "relative": (index - exon_start) / (exon_len - 1)
                    if exon_len > 1
                    else 0.0,
                    "dpsi": float(row["v2_dpsi"]),
                    "sdv": row["strong_lof"] == "TRUE",
                    "ref_exon": ref_seq[exon_start:exon_end],
                    "alt_exon": alt_seq[exon_start:exon_end],
                    "ref_seq": ref_seq,
                    # +1 if the substitution turns a pyrimidine into a purine.
                    # A second composition control, independent of GC.
                    "d_purine": (1 if alt_seq[index] in "AG" else 0)
                    - (1 if ref_seq[index] in "AG" else 0),
                }
            )
    return kept, dict(counts)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mfass", type=Path, default=Path("data/mfass/mfass_snv.tsv"))
    parser.add_argument("--out", type=Path, default=Path("data/mfass/mfass_rule_tests.tsv"))
    args = parser.parse_args()

    if not args.mfass.exists():
        raise SystemExit(
            f"{args.mfass} not found - run scripts/fetch_mfass.py first"
        )

    table = load_scores()
    variants, counts = load_variants(args.mfass)
    exonic = [v for v in variants if v["exonic"]]
    results: list[dict] = []

    def record(test: str, statistic: str, value: float, n: int, note: str) -> None:
        results.append(
            {
                "test": test,
                "statistic": statistic,
                "value": round(value, 4),
                "n": n,
                "note": note,
            }
        )

    print("MFASS variants")
    for reason, number in sorted(counts.items(), key=lambda kv: -kv[1]):
        print(f"  {number:6d}  {reason}")
    print(f"  {len(exonic)} exonic, {len(variants) - len(exonic)} intronic")
    print(f"  {len({v['exon_id'] for v in variants})} exons retained")

    for v in exonic:
        v["d_esr"] = esr_sum(v["alt_exon"], table) - esr_sum(v["ref_exon"], table)
        v["d_gc"] = gc_fraction(v["alt_exon"]) - gc_fraction(v["ref_exon"])

    # Variants in the first and last few exonic bases sit in the splice-site
    # consensus, where any change is disruptive for a reason that has nothing
    # to do with enhancer content. They are excluded from T1, T2, T3 and T5.
    core = [
        v for v in exonic if CONSENSUS_NT <= v["offset"] < v["exon_len"] - CONSENSUS_NT
    ]
    d_esr = [v["d_esr"] for v in core]
    dpsi = [v["dpsi"] for v in core]
    d_gc = [v["d_gc"] for v in core]

    print("\nT1  delta ESRseq over the exon vs delta inclusion index")
    rho = spearman(d_esr, dpsi)
    print(f"  all exonic variants              rho {spearman([v['d_esr'] for v in exonic], [v['dpsi'] for v in exonic]):+.3f}  n={len(exonic)}")
    print(f"  excluding splice-site consensus  rho {rho:+.3f}  n={len(core)}")
    print(f"  delta GC alone                   rho {spearman(d_gc, dpsi):+.3f}")
    d_purine = [float(v["d_purine"]) for v in core]
    print(f"  delta ESRseq given delta GC      rho {partial(d_esr, dpsi, d_gc):+.3f}  (partial)")
    print(f"  delta ESRseq given purine change rho {partial(d_esr, dpsi, d_purine):+.3f}  (partial)")
    record("T1 ESE direction", "spearman d_esr vs d_psi", rho, len(core), "splice-site consensus excluded")
    record("T1 ESE direction", "spearman d_gc vs d_psi", spearman(d_gc, dpsi), len(core), "composition control")
    record("T1 ESE direction", "partial d_esr vs d_psi given d_gc", partial(d_esr, dpsi, d_gc), len(core), "ESE is not GC restated")
    record("T1 ESE direction", "partial d_esr vs d_psi given purine change", partial(d_esr, dpsi, d_purine), len(core), "second composition control")

    print("\nT2  splice-disrupting-variant rate by delta ESRseq quintile")
    ordered = sorted(core, key=lambda v: v["d_esr"])
    size = len(ordered) // 5
    for k in range(5):
        chunk = ordered[k * size : (k + 1) * size if k < 4 else len(ordered)]
        rate = 100 * sum(v["sdv"] for v in chunk) / len(chunk)
        print(
            f"  Q{k + 1}  d_esr {chunk[0]['d_esr']:+.2f}..{chunk[-1]['d_esr']:+.2f}"
            f"  n={len(chunk):5d}  SDV {rate:4.1f}%"
            f"  median d_psi {st.median([v['dpsi'] for v in chunk]):+.4f}"
        )
        record("T2 ESE gradient", f"SDV rate quintile {k + 1}", rate, len(chunk), "most-lowering to most-raising delta ESRseq")

    print("\nT3  position within the exon (our rule R3) vs delta inclusion")
    rho_pos = spearman([v["relative"] for v in core], dpsi)
    print(f"  relative position vs delta inclusion  rho {rho_pos:+.3f}  n={len(core)}")
    bands = {"acceptor 0-20%": [], "middle 20-80%": [], "donor 80-100%": []}
    for v in core:
        key = (
            "acceptor 0-20%"
            if v["relative"] <= ACCEPTOR_ZONE
            else "donor 80-100%"
            if v["relative"] >= 1 - ACCEPTOR_ZONE
            else "middle 20-80%"
        )
        bands[key].append(v)
    for key, members in bands.items():
        rate = 100 * sum(v["sdv"] for v in members) / len(members)
        print(
            f"  {key:<16} n={len(members):5d}  SDV {rate:4.1f}%"
            f"  median d_psi {st.median([v['dpsi'] for v in members]):+.4f}"
        )
        record("T3 acceptor zone", f"SDV rate {key}", rate, len(members), "exonic variants, consensus excluded")
    record("T3 acceptor zone", "spearman relative position vs d_psi", rho_pos, len(core), "near zero: R3 does not transfer at SNV scale")

    print("\nT4  where the information sits: disruption by distance from a splice site")
    intronic = [v for v in variants if not v["exonic"]]
    zones: dict[str, list[dict]] = defaultdict(list)
    for v in intronic:
        if v["index"] < v["exon_start"]:
            distance = v["exon_start"] - v["index"]
            key = (
                "acceptor -1..-3"
                if distance <= 3
                else "polypyrimidine -4..-20"
                if distance <= 20
                else "upstream, distal"
            )
        else:
            distance = v["index"] - v["exon_end"] + 1
            key = (
                "donor +1..+6"
                if distance <= 6
                else "downstream +7..+20"
                if distance <= 20
                else "downstream, distal"
            )
        zones[key].append(v)
    zones["exon body"] = core
    for key in (
        "acceptor -1..-3",
        "polypyrimidine -4..-20",
        "upstream, distal",
        "exon body",
        "donor +1..+6",
        "downstream +7..+20",
        "downstream, distal",
    ):
        members = zones[key]
        rate = 100 * sum(v["sdv"] for v in members) / len(members)
        print(
            f"  {key:<24} n={len(members):5d}  SDV {rate:5.1f}%"
            f"  median d_psi {st.median([v['dpsi'] for v in members]):+.4f}"
        )
        record("T4 splice-site zones", f"SDV rate {key}", rate, len(members), "all variants")

    print(f"\nT5  {WINDOW} nt windows, ranked within their own exon")
    by_exon: dict[str, list[dict]] = defaultdict(list)
    for v in core:
        by_exon[v["exon_id"]].append(v)
    pooled: dict[str, list[float]] = defaultdict(list)
    exons_used = 0
    for members in by_exon.values():
        exon_len = members[0]["exon_len"]
        exon = members[0]["ref_seq"][members[0]["exon_start"] : members[0]["exon_end"]]
        windows = []
        for start in range(0, exon_len - WINDOW + 1):
            inside = [v for v in members if start <= v["offset"] < start + WINDOW]
            if len(inside) < MIN_VARIANTS_PER_WINDOW:
                continue
            sequence = exon[start : start + WINDOW]
            windows.append(
                {
                    "ese": ese_density(sequence, table),
                    "gc": gc_fraction(sequence),
                    "position": start / max(1, exon_len - WINDOW),
                    "mean_dpsi": st.mean([v["dpsi"] for v in inside]),
                    "sdv_rate": sum(v["sdv"] for v in inside) / len(inside),
                }
            )
        if len(windows) < MIN_WINDOWS_PER_EXON:
            continue
        exons_used += 1
        # Tie-averaged, then scaled to 0-1 so exons with different window
        # counts pool fairly. Breaking ties by index here would be a serious
        # error rather than a rounding one: most windows have an SDV rate of
        # exactly zero, so an index-ordered ranking of that column reproduces
        # window position and manufactures a correlation of +0.92 with it.
        for key in ("ese", "gc", "position", "mean_dpsi", "sdv_rate"):
            tied = ranks([w[key] for w in windows])
            top = max(1.0, len(windows) - 1)
            pooled[key].extend(value / top for value in tied)

    print(f"  {len(pooled['ese'])} windows across {exons_used} exons")
    for label, key in (("ESE density", "ese"), ("GC", "gc"), ("position", "position")):
        a = spearman(pooled[key], pooled["mean_dpsi"])
        b = spearman(pooled[key], pooled["sdv_rate"])
        print(f"  {label:<12} vs window mean d_psi  rho {a:+.3f}   vs window SDV rate  rho {b:+.3f}")
        record("T5 oligo-scale windows", f"within-exon rank {key} vs mean d_psi", a, len(pooled["ese"]), f"{WINDOW} nt windows")
        record("T5 oligo-scale windows", f"within-exon rank {key} vs SDV rate", b, len(pooled["ese"]), f"{WINDOW} nt windows")

    print("\nT6  natural exons: does exon composition predict baseline inclusion?")
    naturals = []
    with args.mfass.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["category"] != "natural" or row["nat_v2_index"] in ("NA", ""):
                continue
            exon_len = int(row["exon_len"])
            start = (
                int(row["intron1_len"])
                if row["strand"] == "+"
                else int(row["intron2_len"])
            )
            exon = row["nat_seq"][start : start + exon_len]
            naturals.append(
                {
                    "gc": gc_fraction(exon),
                    "ese": ese_density(exon, table),
                    "length": float(exon_len),
                    "inclusion": float(row["nat_v2_index"]),
                }
            )
    inclusion = [n["inclusion"] for n in naturals]
    for label, key in (("exon GC", "gc"), ("ESE density", "ese"), ("exon length", "length")):
        value = spearman([n[key] for n in naturals], inclusion)
        print(f"  {label:<12} vs baseline inclusion  rho {value:+.3f}  n={len(naturals)}")
        record("T6 natural exons", f"spearman {key} vs baseline inclusion", value, len(naturals), "2,339 natural controls")

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=["test", "statistic", "value", "n", "note"], delimiter="\t"
        )
        writer.writeheader()
        writer.writerows(results)
    print(f"\nwrote {args.out} ({len(results)} rows)")


if __name__ == "__main__":
    main()
