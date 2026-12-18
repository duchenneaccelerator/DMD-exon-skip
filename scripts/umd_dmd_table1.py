"""Rebuild data/prevalence/umd_dmd_2024_table1.tsv and report exon frame structure.

Source of the percentages:
    Leckie J, Zia A, Yokota T. "An Updated Analysis of Exon-Skipping Applicability
    for Duchenne Muscular Dystrophy Using the UMD-DMD Database."
    Genes (Basel) 2024;15(11):1489. doi:10.3390/genes15111489. Table 1, N=1,717.

Columns are percentages WITHIN each mutation class. Blank means the paper
reported no value. Frame status is computed here from our own transcript model,
not taken from the paper -- which is what makes the cross-check in
docs/exon-prioritization.md section 2 meaningful.

Usage:  python3 scripts/umd_dmd_table1.py [--check]
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
EXONS = ROOT / "data" / "reference" / "dmd_exons.tsv"
OUT = ROOT / "data" / "prevalence" / "umd_dmd_2024_table1.tsv"

# Share of UMD-DMD records that are small lesions (small indels <1 exon,
# splice-site and point mutations). Leckie 2024 section 4.1.
SMALL_LESION_SHARE = 0.27

TABLE1 = """51|10.6|17.2|0.7|2.2
45|9.1|15.1|0.4|1.3
53|8.3|13.7||1.7
44|6.7|10.7|0.4|3.0
52|4.2|6.5||3.0
50|3.8|6.2||1.3
46|3.7|5.7||1.3
43|3.3|5.5||0.4
8|3.3|4.7||8.2
6&7|2.9|3.9||10.3
2|1.8|2.9||16.8
55|1.8|3.7|0.2|1.3
12|1.7|2.1|1.3|1.7
69&70|1.6||6.6|
53&54|1.5|1.8||0.4
45&51|1.3|1.8||
58&59|1.3||3.9|
19&20|1.3||3.7|
68&69|1.2||3.7|
11|1.2|1.6||0.4
20&21|1.1||3.5|
17|1.1|1.5||0.4
52&53|1.1||3.3|
21&22|1.0||3.1|
17&18|1.0||2.8|
35|1.0||2.8|
22|0.9|1.2||0.9
21|0.9|1.2||0.4
54|0.9|1.2||
11&12|0.9||2.6|
23|0.9||2.4|
51&52|0.8||2.4|
7|0.8|1.0||0.4
34|0.8||2.2|
43&44|0.8||2.2|
20|0.8|0.8|1.3|0.4
56|0.7|0.6||3.4
18|0.7|0.6||3.0
54&55|0.7||2.0|
55&56|0.6||2.0|
75&76|0.6||2.0|
19|0.6|0.8||
52&55|0.6|0.8||
15|0.6||1.8|
40|0.6||1.8|
47|0.6||1.8|
7&8|0.6|0.9||0.9
64|0.5||1.8|
46&47|0.5|0.7||
3|0.5|0.2|1.1|
10|0.5||1.5|
14|0.5||1.5|
26|0.5||1.5|
44&45|0.5||1.5|
12&13|0.5|0.6||0.9
18&19|0.5|0.6||
2&7|0.5|0.6||
16|0.5||1.3|
62|0.4|0.3|0.2|0.4
50&51|0.4||1.3|
59&60|0.4|0.5||
4|0.4||1.1|
9|0.4||1.1|
37|0.4||1.1|
39|0.3||1.1|
45&46|0.3||1.1|
56&57|0.3||1.1|
65&66|0.3||1.1|
69|0.3||1.1|
21&44|0.3|0.4||
50&55|0.3|0.4||
65|0.3|0.1|0.9|
25|0.3||0.9|
28|0.3||0.9|
30|0.3||0.9|
48|0.3||0.9|
62&63|0.3||0.9|
59|0.2|0.3|0.2|
24|0.2||0.7|
27|0.2||0.7|
33|0.2||0.7|
41|0.2||0.7|
42|0.2||0.7|
74|0.2||0.7|
6|0.2|0.1||1.7
10&11|0.2|||2.2
63|0.2|0.2||
8&9|0.1|0.2||
57&62|0.1|0.2||
5|0.1||0.4|
13|0.1||0.4|
36|0.1||0.4|
38|0.1||0.4|
60|0.1||0.4|
49&50|0.1|||1.7
61|0.1|0.1||
2&3|0.1|0.1||
42&43|0.1|0.1||
17&20|0.05|0.1||
17&22|0.05|0.1||
61&62|0.05|0.1||
50&57|0.05|0.1||
57&58|0.05|0.1||
64&65|0.05|0.1||
63&64|0.05|0.1||
66|0.05|0.1||
68|0.05|0.1||
66&67|0.05|0.1||
51&63|0.05|0.1||
29|0.05||0.2|
31|0.05||0.2|
32|0.05||0.2|
58|0.05||0.2|
60&61|0.05|||0.9"""


def exon_lengths() -> dict[int, int]:
    with EXONS.open() as fh:
        return {int(r["number"]): int(r["length"])
                for r in csv.DictReader(fh, delimiter="\t")}


def parse(target: str) -> list[int]:
    return [int(x) for x in target.split("&")]


def rows():
    for line in TABLE1.strip().splitlines():
        target, pct_all, pct_del, pct_small, pct_dup = line.split("|")
        yield target, pct_all, pct_del, pct_small, pct_dup


def write_tsv(lengths: dict[int, int]) -> int:
    OUT.parent.mkdir(parents=True, exist_ok=True)
    n = 0
    with OUT.open("w") as fh:
        fh.write("target\tn_exons\tcds_nt\tin_frame\tpct_all\tpct_deletions"
                 "\tpct_small_lesions\tpct_duplications\n")
        for target, a, d, s, u in rows():
            exons = parse(target)
            nt = sum(lengths[i] for i in exons)
            frame = "yes" if nt % 3 == 0 else "no"
            fh.write(f"{target}\t{len(exons)}\t{nt}\t{frame}\t{a}\t{d}\t{s}\t{u}\n")
            n += 1
    return n


def check(lengths: dict[int, int]) -> int:
    """Cross-check the paper's small-lesion column against our frame arithmetic.

    Every in-frame target must carry a small-lesion value: if skipping a block
    preserves the frame, patients with a point mutation in it are amenable.

    The converse does NOT hold. Twelve out-of-frame singles carry small-lesion
    values, because a small indel changes the exon's effective length -- e.g. a
    1-nt deletion in exon 12 (151 nt) makes the mutant exon 150 nt, and skipping
    it is then in-frame. Amenability for small lesions is patient-specific.
    """
    missing, compensating = [], []
    for target, _a, _d, small, _u in rows():
        nt = sum(lengths[i] for i in parse(target))
        if nt % 3 == 0 and not small:
            missing.append(target)
        if nt % 3 != 0 and small:
            compensating.append((target, nt % 3, small))

    print(f"in-frame targets lacking a small-lesion value: {len(missing)} {missing}")
    print(f"out-of-frame targets with a small-lesion value "
          f"(indel-compensated): {len(compensating)}")
    for t, phase, pct in compensating:
        print(f"    {t:>7}  phase {phase}  {pct}% of small lesions")
    return 1 if missing else 0


def minimal_blocks(x: int, lengths: dict[int, int], max_span: int = 4):
    """Minimal contiguous blocks containing exon x whose total length % 3 == 0."""
    found = []
    for a in range(max(1, x - max_span + 1), x + 1):
        for b in range(x, min(max(lengths), a + max_span - 1) + 1):
            nt = sum(lengths[i] for i in range(a, b + 1))
            if nt % 3 == 0:
                found.append((a, b, b - a + 1, nt))
    return sorted(found, key=lambda t: (t[2], t[3]))



# Domain zones, from the BMD structure-phenotype evidence summarised in
# docs/exon-prioritization.md section 5. Exon ranges, inclusive.
ZONES = [
    (24, 47, "R7-R18 often asymptomatic"),
    (11, 23, "R1-R6 mild"),
    (48, 61, "R19-R24 mild"),
    (1, 10, "ABD1/hinge1 cardiac risk"),
    (62, 79, "hinge4/CRD/C-term avoid"),
]


def zone(exon: int) -> str:
    for lo, hi, name in ZONES:
        if lo <= exon <= hi:
            return name
    return "?"


def in_frame_class(lengths: dict[int, int]) -> None:
    """Section 7b: the in-frame exons totalled up, by domain zone."""
    singles = [(int(t), float(s)) for t, _a, _d, s, _u in rows()
               if "&" not in t and s]
    inf = [(e, p) for e, p in singles if lengths[e] % 3 == 0]
    oof = [(e, p) for e, p in singles if lengths[e] % 3]
    tot = sum(p for _, p in inf)

    print(f"in-frame singles:               {len(inf):>2} exons, "
          f"{tot:>5.1f}% of small lesions")
    print(f"out-of-frame (indel-compensated): {len(oof)} exons, "
          f"{sum(p for _, p in oof):>5.1f}%")
    print(f"  -> in-frame class = {tot * SMALL_LESION_SHARE:.2f}% of all DMD")
    print("  (lower bound: Leckie Table 3 puts single-skip at 47.9% of small "
          "lesions; exons below the 0.05% reporting threshold are not in Table 1)")

    missing = [e for e in sorted(lengths)
               if lengths[e] % 3 == 0 and e not in {x for x, _ in inf}]
    print(f"  in-frame exons with no Table 1 row: {missing}")

    print("\nby domain zone:")
    for _lo, _hi, name in ZONES:
        sel = [(e, p) for e, p in inf if zone(e) == name]
        s_ = sum(p for _, p in sel)
        print(f"  {name:>26}: {len(sel):>2} exons, {s_:>5.1f}% of small lesions"
              f" = {s_ * SMALL_LESION_SHARE:.2f}% of all DMD")
        if name.startswith("R7-R18"):
            print(f"  {'':>26}  {sorted(e for e, _ in sel)}")


def main() -> int:
    lengths = exon_lengths()
    total = sum(lengths.values())
    assert total == 11058, f"CDS length {total}, expected 11058"

    n = write_tsv(lengths)
    print(f"wrote {OUT.relative_to(ROOT)} ({n} rows)\n")

    in_frame = [e for e in sorted(lengths) if lengths[e] % 3 == 0]
    print(f"in-frame exons ({len(in_frame)}/79, single-ASO targets): "
          f"{', '.join(map(str, in_frame))}\n")

    runs, run = [], []
    for e in sorted(lengths):
        if lengths[e] % 3:
            run.append(e)
        elif run:
            runs.append(run)
            run = []
    if run:
        runs.append(run)
    print("runs of consecutive out-of-frame exons (umbrella candidates):")
    for r in runs:
        print(f"    {r[0]:>2}-{r[-1]:<2}  ({len(r)} exons)")

    print("\nminimal in-frame skip blocks for the umbrella candidates:")
    for block in (range(17, 23), range(54, 60), range(65, 71)):
        print(f"  --- exons {block[0]}-{block[-1]} ---")
        for x in block:
            opts = minimal_blocks(x, lengths)[:3]
            txt = ", ".join(f"{a}-{b}" if a != b else str(a) for a, b, _, _ in opts)
            print(f"    exon {x:>2} ({lengths[x]:>3} nt, phase {lengths[x] % 3}): {txt}")

    print("\n--- in-frame exons as a class (section 7b) ---")
    in_frame_class(lengths)

    if "--check" in sys.argv:
        print()
        return check(lengths)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
