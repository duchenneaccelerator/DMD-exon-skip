# Ranking DMD exons by skippability

**Executive summary for a domain expert.** Written 2026-12-21. Every number here
is reproduced by `scripts/calibrate_skippability_rules.py`,
`scripts/build_exon_skippability.py` and `scripts/validate_exon_skippability.py`;
none is hand-copied. Numbers are tagged **[sourced]**, **[computed]** or
**[estimate]**.

---

## 1. The short version

"Skippability" is three different questions, and only two of them can be answered
from data that exists.

| Question | Can we rank exons on it? |
|---|---|
| **A. How readily will this exon skip, biologically?** | **No.** Not from any data we have, and not from any public data we know of. |
| **B. How many good ASO target sites does this exon offer?** | **Yes**, in absolute, cross-exon-comparable units. This is what the table below ranks. |
| **C. How much is skipping it worth therapeutically?** | **Yes** — prevalence, reading frame, protein domain. Ranked separately in `docs/exon-prioritization.md`. |

The table in `data/predictions/exon_skippability.tsv` answers **B**. It is a
designability ranking. Read it as *"this exon offers many good places to aim"*,
never as *"this exon will skip well"*.

The reason A is unanswerable is worth stating up front, because it is the single
most important finding of this project and it is a property of the field's data,
not of our modelling. Fitting on 3,587 measurements across 32 exons, held out
**by exon**, gives **negative R²** on held-out exons for every feature set —
worse than predicting the global mean. **[computed]** The cause is that the
reporting source dominates: golodirsen is reported anywhere from 0.1% to 90.5%
depending on whose patent filing the row came from, a systematic per-source
offset larger than any sequence feature we have measured. **[sourced,
eSkip-Finder export]** There is no stable absolute scale to learn. More
modelling will not fix this; more standardised wet-lab measurement would.

What *does* transfer is **ranking within one exon**: Spearman **+0.331** on
held-out exons inside panels where source, concentration, delivery and chemistry
are fixed so only the oligomer differs. **[computed]**

---

## 2. What the ranking is built from

Only sequence-intrinsic quantities can be compared across exons. The project's
candidate score cannot: it is a **rank sum computed inside one exon**, so the
best site in a poor exon and the best site in a good exon both score 1. Every
rule below reads only the oligo's own sequence and its position, so counts and
rates are comparable between exons.

### The five rules

| | Rule | Evidence |
|---|---|---|
| **R1** | Design filter: GC 0.30–0.70, no G-quadruplex motif, no homopolymer run > 4, self-structure ΔG > −8 kcal/mol | Bounds set so all four approved drugs pass. **[sourced]** |
| **R2** | At least 6 exonic bases in the window | Guards a known model failure (§5). Acceptor-crossing windows kept: casimersen crosses one. **[computed]** |
| **R3** | Window starts in the acceptor zone — from 10 nt upstream of the acceptor to 20% into the exon | Calibrated below. **[computed]** |
| **R4** | GC fraction ≥ 0.45 | Calibrated below. **[computed]** |
| **R5** | ESE density ≥ 0.40 (ESRseq enhancer hexamer fraction, Ke et al. 2011) | Calibrated below. **[computed]** |

A window meeting all five is a **high-quality site**.

### How R3–R5 were calibrated

4,084 usable human measurements with features, reduced to **2,044 inside matched
blocks** of (source, exon, chemistry, oligo length, concentration, delivery, cell
type). Response = each measurement's normalised rank within its own block,
0 to 1; above 0.5 means it beat its own block-mates. Blocking on source is not
optional, for the reason in §1.

**R3 — position of the window start, as a fraction of exon length** [computed]

| Band | n | Mean within-block rank |
|---|---|---|
| −0.30 to −0.10 | 44 | 0.595 |
| −0.10 to 0.00 | 167 | 0.447 |
| **0.00 to 0.10** | **399** | **0.574** |
| **0.10 to 0.20** | **472** | **0.603** |
| 0.20 to 0.30 | 198 | 0.392 |
| 0.30 to 0.50 | 320 | 0.429 |
| 0.50 to 1.00 | 393 | 0.437 |

Caveat that must travel with this: the field targets acceptor regions by
convention, so two thirds of all measurements sit in the first 40% of their exon.
Part of the position effect may be search effort rather than biology.

**R4 — GC fraction** [computed]: 0.335–0.395 below GC 0.40, rising to 0.517–0.588
above 0.40 and staying there to 0.65. Threshold set at 0.45 rather than 0.40
because the 0.45–0.65 range is where both the rank and the median percentage are
highest; the top bin (> 0.65) has n = 14 and is not relied on.

**R5 — ESE density** [computed]: 0.441 below 0.20, 0.506 at 0.20–0.30, 0.448 at
0.30–0.40, then 0.630 at 0.40–0.50 and 0.687 above 0.60 (n = 23). The step at
0.40 is the cut point. This is the least clean of the three — the relationship is
not monotonic below the threshold.

### What is deliberately *not* in the ranking

These were measured and dropped. Keeping them out is a finding, not an omission.

| Feature | Spearman vs measured skipping | Verdict |
|---|---|---|
| **RNA folding accessibility** (target-site opening energy) | **0.000 to 0.019** | Flat. Measured four times across three tools (OligoWalk, ViennaRNA, our fitted model), three datasets, three independent threads. The thing most ASO design tools are built around. Dropped; scan cost fell from ~1 min/exon to under a second with no loss. **[computed]** |
| **Pangolin splice-site probability** | **−0.005** | Worthless for scoring. Kept in the codebase only because it independently recovers exon 51's true boundaries, which cross-checks our annotation. **[computed]** |
| Exon-level acceptor/donor strength | −0.27 raw, unstable | A weak "weaker splice sites skip more easily" signal appears, but it collapses to −0.12 when exon number is controlled and flips sign on the better-measured half of the data. Not used. **[computed]** |
| Duplex binding energy | correlates **−0.993** with GC | Almost entirely GC content in disguise. Using GC directly costs ~0.01 rho and removes the folding dependency. **[computed]** |
| Best observed skipping % per exon | — | Measures research effort and reporting source, not biology: exon 45 has 251 oligomers tested, exon 35 has 3. Never rank on it. **[computed]** |

---

## 3. The ranking

Sorted by **HQ rate** — the fraction of an exon's acceptor-zone windows that are
high-quality sites. That is length-independent, so a 269 nt exon gets no
advantage over a 61 nt one. **Fallback blocks** counts *non-overlapping*
high-quality regions anywhere in the exon: a fallback oligo 14 nt from the lead
shares nearly every liability with it, so separated blocks are the design slack
that actually buys anything.

Top 20 of 79 **[computed]**:

| Rank | Exon | nt | Frame | Filter pass rate | HQ sites in zone | HQ rate | Fallback blocks | Best site | Slack |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 60 | 147 | in-frame | 0.984 | 172 | 0.878 | 2 | H60A(+19+48) | wide |
| 2 | 62 | 61 | out-of-frame | 0.902 | 81 | 0.818 | 1 | H62A(−4+21) | single site |
| 3 | 57 | 157 | out-of-frame | 0.900 | 154 | 0.794 | 2 | H57A(+15+44) | wide |
| 4 | 61 | 79 | out-of-frame | 0.904 | 63 | 0.708 | 1 | H61A(+2+31) | single site |
| 5 | 14 | 102 | in-frame | 1.000 | 107 | 0.690 | 1 | H14A(+5+24) | single site |
| 6 | 66 | 86 | out-of-frame | 0.980 | 75 | 0.547 | 1 | H66A(−1+29) | single site |
| 7 | 42 | 195 | in-frame | 0.974 | 128 | 0.512 | 3 | H42A(−4+21) | wide |
| 8 | 4 | 78 | in-frame | 0.711 | 20 | 0.465 | 1 | H4A(+10+34) | single site |
| 9 | 72 | 66 | in-frame | 0.738 | 10 | 0.455 | 2 | H72A(−6+14) | wide |
| 10 | 68 | 167 | out-of-frame | 0.845 | 88 | 0.406 | 2 | H68A(+12+33) | wide |
| 11 | 65 | 202 | out-of-frame | 0.874 | 95 | 0.388 | 2 | H65A(+21+45) | wide |
| 12 | 53 | 212 | out-of-frame | 0.877 | 82 | 0.347 | 2 | H53A(+33+57) | wide |
| 13 | 37 | 171 | in-frame | 0.880 | 74 | 0.336 | 1 | H37A(+9+33) | single site |
| 14 | 54 | 155 | out-of-frame | 0.839 | 58 | 0.309 | 2 | H54A(+3+22) | wide |
| 15 | 44 | 148 | out-of-frame | 0.785 | 53 | 0.272 | 3 | H44A(+6+35) | wide |
| 16 | 47 | 150 | in-frame | 0.765 | 24 | 0.261 | 2 | H47A(+2+21) | wide |
| 17 | 70 | 137 | out-of-frame | 0.568 | 41 | 0.253 | 3 | H70A(+5+26) | wide |
| 18 | 77 | 93 | in-frame | 0.771 | 15 | 0.246 | 2 | H77A(+1+22) | adequate |
| 19 | 59 | 269 | out-of-frame | 0.784 | 69 | 0.235 | 4 | H59A(+2+23) | adequate |
| 20 | 6 | 173 | out-of-frame | 0.776 | 22 | 0.232 | 2 | H6A(+24+48) | adequate |

Full table, all 79 exons: `data/predictions/exon_skippability.tsv`.

**28 of 79 exons have no high-quality site in the acceptor zone at all.**
**[computed]** That is the most useful thing in the table: it is a hard,
absolute, cross-exon statement about design options, and it does not depend on
which of our rankers is right.

Where the clinically relevant exons land **[computed]**:

| Exon | Rank | HQ rate | Note |
|---|---|---|---|
| 53 | 12 | 0.347 | two approved drugs bind here |
| 44 | 15 | 0.272 | |
| 55 | 24 | 0.219 | best-measured exon in the database (322 measurements) |
| 23 | 32 | 0.082 | |
| 35 | 43 | 0.020 | **our current first target** |
| 50 | 44 | 0.019 | |
| 51 | 45 | 0.018 | eteplirsen's exon, the largest franchise in DMD |
| 34 | 54 | 0.000 | our co-lead |
| 45 | 64 | 0.000 | casimersen's exon |
| 2 | 78 | 0.000 | 16.8% of duplications |

---

## 4. Read this before using the table

**The index does not predict measured skipping across exons, and is not offered
as doing so.** Against the per-exon measured response (mean within-source rank
of skipping, 49 exons with ≥ 5 measurements): raw rho **+0.145**, and **partial
rho −0.036 once exon number is controlled**. **[computed]** The raw figure is
carried by position along the gene, not by the index. For scale, the two
confounds in the same comparison are rho **+0.689** for exon number and
**−0.474** for measurement count: how much the field has studied an exon moves
the apparent response far more than anything we compute.

What the **−0.474** means in plain words: for each exon, count how many
measurements of it exist in the database, and separately take its average
measured skipping rank. Those two numbers move in opposite directions. The exons
the field has studied hardest — exon 51 with 606 measurements, exon 53 with 741,
exon 45 with 676 — sit in the middle of the measured range, while exons with
five measurements apiece land at the extremes, mostly high. That is not biology.
A heavily tested exon has been tested with every oligo someone could think of,
good and bad, so its average is dragged toward the middle; a barely tested exon
is represented by whichever few oligos someone bothered to publish, which are
usually the ones that worked. So the loudest pattern in the measured data is how
much attention an exon has received, and any cross-exon signal has to be larger
than that to be believed. Ours is not. **[computed]**

**The index is a genuinely new axis, not a repackaged one.** rho vs exon length
**+0.008**, vs the existing design-filter pass rate **+0.084**, vs exon number
**+0.210**. **[computed]**

**It is threshold-sensitive.** Loosening R4/R5 from "both" to "either" gives a
ranking that agrees with the strict one at Spearman **+0.519** — moderate, not
robust. **[computed]** Both columns are in the TSV so the sensitivity is visible
rather than hidden.

**The approved drugs do not all satisfy the rules** [computed]:

| Drug | R1 filter | R3 zone | R4 GC | R5 ESE |
|---|---|---|---|---|
| golodirsen H53A(+36+60) | pass | pass | 0.560 | 0.450 |
| viltolarsen H53A(+36+56) | pass | pass | 0.571 | 0.438 |
| casimersen H45A(−3+19) | pass | pass | 0.545 | **0.294 fail** |
| eteplirsen H51A(+66+95) | pass | **fail (+65 nt, 0.28)** | **0.433 fail** | **0.200 fail** |

Two of four pass everything. Eteplirsen failing three rules is recorded rather
than tuned away: it is the weakest of the four clinically (~1% dystrophin
restoration, contested accelerated approval), and published exon 51 panels
contain sequences that beat it in vitro. A scoring function that declines to
rank its site first may be right. Tuning the thresholds until n = 4 drugs all
pass would be overfitting in the open — a trap this project has already fallen
into once, with Pangolin.

---

## 4b. What each ranker was trained on, in plain terms

Three different bodies of evidence sit behind the three orderings, and they are
not interchangeable.

**The measurement database (eSkip-Finder export).** One row is one reported
number: this oligo, against this exon, in this chemistry, at this concentration,
delivered this way, into these cells, gave this percentage of skipped transcript.
9,064 rows in all, of which 4,084 are usable human measurements that we can also
attach sequence features to, covering 1,269 distinct oligomers across 77 exons.
The rows come overwhelmingly from **patent filings** — Nippon Shinyaku, Sarepta,
the University of Western Australia, Leiden — not from a standard assay run by
one group. **[sourced]**

What that data cannot see, and why it limits everything downstream:

- **It has no common yardstick.** Each filing measured skipping its own way, in
  its own cells, with its own PCR and its own definition of percent. The same
  molecule, golodirsen, appears at 0.1% in one filing and 90.5% in another. The
  filing a row came from explains more of the variation than anything about the
  sequence.
- **It is not a survey, it is a record of what people tried.** Exon 45 has 251
  oligomers tested, exon 35 has 3, and 49 of 79 exons have fewer than ten
  measurements. Nothing was sampled; the hotspot exons are over-represented
  because they are commercially valuable.
- **Negative results are mostly missing.** Patents describe what worked.
- **Round numbers recur.** Values of exactly 25.0 and 30.0 appear 155 times,
  which looks like figures read off a gel rather than measured.

**Ranker 1, the committed heuristic**, is not trained at all. It is three rules
added together with equal weight, and the only thing it was ever checked against
is the four approved drugs. Four molecules are four data points.

**Ranker 2, the fitted model**, is trained on 3,587 of those measurements, 717
oligomers across 32 exons, with a separate offset fitted for each reporting
source during training and set to zero when predicting, so that the model is
forced to learn sequence rather than authorship. It is held out **by exon**: all
measurements of a test exon are removed, because panels walk one exon in
overlapping windows and holding out individual oligos would leak.

**Ranker 3, the rules in this document**, uses the same measurements but takes
only cut points from them — where does skipping get better as GC rises, as the
window moves toward the acceptor, as ESE density rises. A cut point survives the
per-source distortion better than a fitted coefficient, which is why it can be
applied across exons at all.

---

## 4c. Is anything else known to predict skippability?

Yes, one thing, with real experimental support, and we had not used it.

**Goossens et al. 2023** (*RNA Biology* 20:1, doi:10.1080/15476286.2023.2254041,
PMC10481881, open access) tested 153 PMOs of deliberately matched physical
properties — matched length, GC, melting temperature and predicted secondary
structure — across 24 DMD exons, in human muscle cells, in one lab, by one
protocol. That is the protocol-matched panel section 6 of this document asks
for, and it already exists. **[sourced]**

Their finding: an out-of-frame exon whose **upstream intron is retained in the
transcript longer** — a "slow" intron, from the DMD splicing-order map in
Gazzoli et al. 2016, which showed that roughly 40% of DMD introns are removed
out of order — is skipped more efficiently than one preceded by a fast intron.
The downstream intron showed no effect. They also found that oligos nearer the
exon's 5' end skip better, with every regression slope negative, which is an
independent replication of our R3 from a different lab, a different chemistry
and a different assay. Their design filter (GC 40–60%, no runs of three or more
G/C) is close to our R1 and R4, arrived at independently. **[sourced]**

We tested what we could against our own data, by
`scripts/test_intron_architecture.py`:

| Test | Result | Verdict |
|---|---|---|
| Their Figure 1 classes vs our measured response | slow 0.650, fast 0.556, Mann-Whitney U = 9 of 15 | Direction agrees, three exons a side, no power **[computed]** |
| Their full exon set pooled | slow 0.484, fast 0.575, U = 11 of 36 | Direction reverses **[computed]** |
| Flanking intron length, all 49 measured exons | rho −0.368, −0.461 controlling for exon number | Looks like the strongest cross-exon signal we have **[computed]** |
| The same, on the 27 better-measured exons | rho **+0.183** | Sign flips. Not a finding. **[computed]** |

Intron length is only a proxy for retention time, and a poor one: the longest
introns in the gene flank the deletion hotspot, which is also where nearly all
the measurements are (rho +0.421 between upstream intron length and measurement
count). Our database cannot settle this, in either direction.

**The cheapest useful thing anyone could do with this project right now is ask
Goossens and Aartsma-Rus for their raw data.** The paper states that it is
available on request to the corresponding author. 153 oligos, matched
properties, 24 exons, one protocol: that is a cross-exon training set with no
source confound, which is the single thing missing from everything above. It
would test their intron-speed claim properly, test our five rules out of sample,
and arbitrate between the three rankers.

Other mechanisms in the literature that we have **not** tested, with an honest
note on each:

- **Exon definition and intron length thresholds.** Short introns are spliced by
  intron definition, long ones by exon definition, with the boundary around
  200–250 nt. Nearly every DMD intron is far above that, so the mechanism
  probably does not discriminate between DMD exons. Testable with what we hold;
  low expected value.
- **Transcription elongation rate and nucleosome positioning.** Slower
  polymerase changes splice-site competition. DMD takes about 16 hours to
  transcribe. Needs nascent-transcript data in muscle that we do not have.
- **Epigenetic marks, particularly H3K36me3**, reported to correlate with exon
  skipping genome-wide. Needs muscle ChIP-seq; a real possibility, but a
  different project.
- **SR and hnRNP binding site density beyond ESRseq hexamers.** Testable with
  what we hold, but our ESE term already carries much of this and overlaps GC.

---

## 5. Three rankers, and they disagree

This is the honest state of the project and the thing a reviewer should press on.
There are now three orderings in the repository and no established way to choose
between them:

1. **The committed rank-sum heuristic** (`src/dmdskip/score.py`) — unweighted sum
   of within-exon percentile ranks for binding, ESE and position. Validated
   against the four approved drugs only.
2. **The model fitted on the eSkip-Finder measurements** — the one the project's
   lead sequences came from. Fitted on thousands of measurements; within-exon
   rho +0.331 held out, +0.451 on the blind exon 55 test.
3. **The absolute rules in this document** — calibrated on the same measurements
   but as cut points rather than a fit, so they work across exons.

How far apart 1 and 2 are: the documented lead `H35A(+93+112)` ranks **295 of
959** passing candidates under the heuristic, `H34A(+37+56)` **342 of 931**.
**[computed]** All pass the design filter; none is near the heuristic's top 25.
And ranker 3 disagrees with ranker 2 too — both documented leads fail R3,
`H35A(+93+112)` sitting 51% of the way into its exon.

Which is right is **not established**. The fitted model remains the one to
synthesise from, because it was fitted on thousands of measurements while the
heuristic has only ever been checked against four drugs — that is a reason, not
evidence. A test pins the discrepancy so that a scoring change cannot quietly
erase it. **Resolving this is the most valuable in-silico work left in the
project, and it will probably take wet-lab data to resolve.**

### The failure mode worth knowing about

Given a wide search region, the fitted model promoted **entirely intronic
windows past the exon's far edge** to the top of every exon. Intron is AT-rich,
which flatters the composition and energy features. The database disagrees
flatly: windows overlapping the exon are 94% of measurements and reach a median
12.7% skipping; wholly intronic ones reach 2.9%, and windows beginning past the
donor have **three measurements in the entire database, from two molecules, both
at 0%** — while distance from that edge is the model's single most important
feature. **[computed]** It was most confident exactly where it had almost no
evidence, and a min/max range check misses it because the gap is interior to the
observed range. Hence R2. **Any use of this model needs a training-density check
on the region it has picked, not just the score.**

---

## 6. What would settle this

Cross-exon skippability cannot be resolved by more modelling of this database;
the source confound is in the data. It would take a panel measured under one
protocol: same chemistry, same delivery, same cell line, same dose series, same
readout (ddPCR), across a set of exons spanning the designability range — say
the top, middle and bottom thirds of this table. A dozen exons × a few oligomers
each would do more for this question than anything further in silico.

That panel would also arbitrate between the three rankers, which is the project's
largest open question.

Meanwhile the operating rule stands: **which exon to target is decided by
prevalence, domain biology and design slack, never by predicted skipping
efficiency.** The model's job starts after the exon is chosen, and picks the lead
oligomer within it. This table contributes the design-slack term, and nothing
else.

---

## 7. Reproducing everything here

```bash
pip install -e ".[dev]" && pip install ViennaRNA
python scripts/build_reference.py        # NM_004006 transcript
python scripts/build_sequences.py        # NG_012232 genomic sequence (2.2 MB, gitignored)

python scripts/calibrate_skippability_rules.py --measurements DIR   # §2 tables
python scripts/build_exon_skippability.py                           # the ranking, ~80 s
python scripts/validate_exon_skippability.py --measurements DIR     # §4 numbers
python scripts/test_intron_architecture.py --measurements DIR       # §4c numbers
```

`DIR` is the directory holding the eSkip-Finder export. That export is **not** in
this repository and is not redistributable until its authors reply; the derived
statistics here are.

Prevalence figures referenced in §1 come from Leckie, Zia & Yokota 2024,
*Genes* 15:1489 (UMD-DMD, N = 1,717). **[sourced]**
