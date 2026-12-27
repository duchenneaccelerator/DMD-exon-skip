# Ranking DMD exons by skippability

**Executive summary for a domain expert.** Written 2026-12-21. Every number here
is reproduced by `scripts/calibrate_skippability_rules.py`,
`scripts/build_exon_skippability.py` and `scripts/validate_exon_skippability.py`;
none is hand-copied. Numbers are tagged **[sourced]**, **[computed]** or
**[estimate]**.

> **The corpus changed on 2026-12-23.** The pipeline now runs on the
> **corrected** eSkip-Finder corpus: the source audit's exclusions applied by
> `scripts/build_corrected_measurements.py`, leaving **4,058 usable valued rows
> of 5,021** (530 censored "No skipping" table cells, 100 rows that are COL7A1
> or mouse, 333 family duplicates). Every committed table and figure in this
> repository is built from that corpus. Counts of 5,021 rows, 77 exons or 1,269
> oligomers in the prose below describe the **uncorrected export** and are kept
> so the correction stays visible; see
> [`corrected-corpus-rerun.md`](corrected-corpus-rerun.md) for what moved and
> what did not. The headline +0.331 did not move.
>
> **Read every cross-exon number below with this in front of it:** the
> correction cuts the per-exon measured response from **49 exons to 17**, far
> more than the 19% of rows removed, because dropping rows takes whole sources
> below the five-row floor that response needs. No cross-exon claim here has
> the power it looks like it has.

---

## 1. The short version

"Skippability" is three different questions, and only two of them can be answered
from data that exists.

| Question | Can we rank exons on it? |
|---|---|
| **A. How readily will this exon skip, biologically?** | **No.** Not from any data we have, and not from any public data we know of. |
| **B. How many good ASO target sites does this exon offer?** | **Yes**, in absolute, cross-exon-comparable units. This is what the table below ranks. |
| **C. How much is skipping it worth therapeutically?** | **Yes** — prevalence, reading frame, protein domain. Ranked separately in `docs/exon-prioritization.md`. |

**One fact about the evidence belongs at the top, not in a methods note.** The
commonest cell type across the whole measurement database is **RD cells, a
rhabdomyosarcoma line, at 2,199 of 5,021 usable rows** — not muscle, and not
patient-derived. Almost nothing here was measured in patient cells, almost
nothing by digital PCR, and all of it in vitro. Every correlation in this
document is a correlation about how oligos behave in transfected immortalised
cells, mostly reported in patent filings. **[computed]**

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

| | Rule | Where the clause comes from |
|---|---|---|
| **R1a** | GC fraction 0.30–0.70 | **Ours.** Direction published: GC was significantly higher in the 104 effective of 156 dystrophin AONs than in the 52 ineffective ([Aartsma-Rus et al. 2009, Mol Ther 17:548, PMC2835096, PMID 18813282](https://pmc.ncbi.nlm.nih.gov/articles/PMC2835096/)). Bounds are ours, set so all four approved drugs pass (they span 0.43–0.57). Goossens 2023 used a tighter 0.40–0.60. |
| **R1b** | No G-quadruplex motif (no run of 4+ G) | Standard oligonucleotide hygiene, **not** a DMD-specific published threshold. G-runs of four or more can form quadruplexes that aggregate and bind protein non-specifically. Goossens 2023 used a stricter rule: no run of 3+ G or C. |
| **R1c** | No homopolymer run > 4 | Same basis; **ours** by calibration against the approved drugs, whose longest run is 3. |
| **R1d** | Self-structure ΔG > −8 kcal/mol | **Ours.** Direction published in the same 2009 retrospective, where AON–AON binding energies separated effective from ineffective. The cut-off is ours. |
| **R2** | At least 6 exonic bases | **Ours**, from our own failure analysis (§5). Acceptor-crossing windows kept: casimersen crosses one. |
| **R3** | Window starts between 10 nt upstream of the acceptor and 20% into the exon | **Direction published twice, cut point ours.** Aartsma-Rus 2009: effective AONs significantly closer to the acceptor splice site. Goossens et al. 2023 (RNA Biol 20:1, PMC10481881): every position regression slope negative toward the 5′ end, in a different lab, chemistry and assay. |
| **R4** | GC fraction ≥ 0.45 | **Our calibration**, consistent with the 2009 finding. |
| **R5** | ESE density ≥ 0.40 (ESRseq enhancer hexamer fraction) | Hexamer scores from [Ke et al. 2011, Genome Res 21:1360, PMID 21659425](https://pubmed.ncbi.nlm.nih.gov/21659425/). Direction published: Aartsma-Rus 2009 found effective AONs enriched for predicted ESEs. The 0.40 cut point is **ours**. |

**One published detail we had not used — now tested, and it does not reproduce.**
In that 2009 retrospective, predicted binding sites for the SR protein **Tra2β were
enriched in the INEFFECTIVE AONs**, the opposite direction to every other ESE class.
**[sourced]** Since our ESE term pools all enhancer hexamers into one number, a class
carrying the opposite sign would be invisible to it, and a site rich in Tra2β motifs
would look good to us and behave badly. `scripts/test_tra2beta.py` counts the
CLIP-derived Tra2β motifs of [Grellscheid et al. 2011](https://pmc.ncbi.nlm.nih.gov/articles/PMC3240583)
— AGAAGA, core AGAA, essential GAA — on the target strand, inside the same matched
blocks. Every one comes out **positive**, not negative: AGAAGA +0.036, AGAA +0.103,
GAAG +0.005, GAA +0.081, against +0.158 for our own pooled ESE density. **[computed]**
Two caveats keep this from closing the question. The full AGAAGA consensus appears in
only 40 of 2,751 sites, so the specific motif is badly underpowered; and AGAA and GAA
correlate with our pooled ESE term at +0.494 and +0.512, so they are substantially the
same signal. A clean test needs ESEfinder's Tra2β position weight matrix, which is what
the 2009 paper used and which we do not have. On the evidence we can bring, **there is
no sign that Tra2β motifs mark bad target sites.**

A window meeting all five is a **high-quality site**.

### How R3–R5 were calibrated

The measurements come from the eSkip-Finder export, 9,064 cleaned rows, reduced in
three stated steps rather than for convenience **[computed]**:

| Step | Rows left | What is dropped and why |
|---|---|---|
| Cleaned export | 9,064 | |
| Usable as a numeric percent | 5,021 | 1,624 report no standard measurement type; 781 have a non-numeric value ("strong skipping", "faint"); 551 contain non-nucleotide characters in the sequence; 459 name more than one target exon; 331 report something other than percent skipping; 260 are cocktails; 28 are in vivo; 9 are linked oligos |
| Oligomer located in our own reference | 4,084 | 937 rows / 421 distinct oligos whose sequence does not occur within 200 nt of the exon they claim to target. Four were checked against the whole 2.2 Mb human DMD gene and appear nowhere in it, so they are another species (most likely mouse) or carry transcription errors from the patent text |
| Inside a matched block of ≥ 4 | 2,044 | see below |

**A block is one experiment:** same filing, exon, chemistry, oligo length,
concentration, delivery method and cell type. Inside a block the only thing that
differs between rows is which oligomer was used, so the comparison is fair. There
are 1,685 blocks; **1,019 hold a single measurement** and carry no comparison at
all, and **220 hold four or more**, which is where the 2,044 rows live.

**Normalised rank within its own block:** sort a block's measurements worst to
best and score them 0 to 1. A measurement at 0.8 beat 80% of the oligos tested
beside it, under identical conditions, by the same people. A percentage in one
filing is never compared to a percentage in another.

**What the reduction costs:** the surviving rows lean toward exons somebody tested
in panels, which means the hotspot exons. It is a deliberate trade — pooling all
5,021 usable rows would measure who wrote the patent rather than what the oligo does.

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

**What HQ rate counts, in full:** take every window in the exon that starts in the
acceptor zone and passes the design filter — the `acceptor_zone_windows` column —
then count how many of those also clear the GC and ESE thresholds, which is
`hq_zone_sites`. The rate is the second divided by the first. Exon 60's 0.878 means
172 of its 196 acceptor-zone windows are high-quality sites; exon 51's 0.018 means 5
of 234 are. It is a **hit rate, not a score**, and it answers one question: if you
aim where oligos work best in this exon, how much of what you find there is worth
synthesising?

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

**30 of 79 exons have no high-quality site in the acceptor zone at all.** (Was 28 before the common-variant filter; exon 23 lost its whole zone. See [`exons-1-25.md`](exons-1-25.md).)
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
of skipping, 49 exons with ≥ 5 measurements): raw rho **+0.152**, and **partial
rho −0.032 once exon number is controlled**. **[computed]** The raw figure is
−0.121, which is also nothing. For scale, the two confounds in the same
comparison are rho **−0.341** for exon number and **−0.127** for measurement
count.

**These three confound figures were recomputed on 2026-12-23 and two of them
moved a long way.** The per-exon measured response ranks each source's
measurements against each other, and **45% of those measurements sit in a tie
group** — percent-skipping is full of exact zeros, exact hundreds and round
figure-read values. The old code broke those ties by row order, and the export
is 97.7% sorted by exon number within each source, so tied measurements were
being ranked *in exon-number order*. That manufactured the previously reported
rho **+0.689** between exon number and measured response; tie-averaged it is
−0.341. Measurement count fell from −0.474 to −0.127 for the same reason. The
conclusion below is unchanged — the index still does not predict measured
skipping across exons — but the old claim that research effort was the loudest
pattern in the data rested partly on an artefact and is withdrawn.

**What controlling for exon number means.** Exon number is the exon's position along
the gene, 1 to 79, and here it is a **covariate**: a third variable that moves with
both quantities of interest. It stands in for several real things at once — which
protein domain the exon encodes, whether it sits in the deletion hotspot (exons
44–55), how much commercial attention it has had, and which era of oligo chemistry
was used on it. Measured skipping falls along the gene at −0.341, while our index
drifts up along it at +0.196, so the two share a trend without either causing the
other. Controlling for it asks the question again *within* position: among exons at
a similar point in the gene, does a higher index still go with better measured
skipping? **−0.121 becomes −0.032, which is zero either way.** **[computed]**

What the **−0.127** means in plain words: for each exon, count how many
measurements of it exist in the database, and separately take its average
measured skipping rank. Those two numbers move weakly in opposite directions. A
heavily tested exon has been tested with every oligo someone could think of,
good and bad, so its average is dragged toward the middle; a barely tested exon
is represented by whichever few oligos someone bothered to publish, which are
usually the ones that worked. **That mechanism is real, but at −0.127 the effect
is small — an earlier version of this document put it at −0.474 and called it
the loudest pattern in the measured data. That figure was a tie-breaking
artefact and the claim is withdrawn.** What survives is that any cross-exon
signal still has to clear the exon-number trend, and ours does not.
**[computed]**

**Correction, re-run on the corrected corpus.** Re-running this comparison with
the source audit's exclusions applied (`docs/corrected-corpus-rerun.md`) moves
**−0.127 to +0.032** — the sign flips. Both values are nothing, so the
paragraph above survives as a mechanism and the conclusion is unchanged, but
**the number itself should not be quoted in either direction.** The same re-run
leaves the index's own figures where they are: raw −0.121 to −0.126, partial
−0.032 to +0.018. It also cuts the comparison from 49 exons to **17**, because
removing a few hundred rows takes whole sources below the five-row floor this
response is built on. **[computed]**

**The index is a genuinely new axis, not a repackaged one.** rho vs exon length
**+0.076**, vs the existing design-filter pass rate **+0.134**, vs exon number
**+0.196**. **[computed]**

**It is threshold-sensitive.** Loosening R4/R5 from "both" to "either" gives a
ranking that agrees with the strict one at Spearman **+0.551** — moderate, not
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
| Their Figure 1 classes vs our measured response | slow 0.472, fast 0.428, Mann-Whitney U = 12 of 15 | Direction agrees, three exons a side, no power **[computed]** |
| Their full exon set pooled | slow 0.477, fast 0.450, U = 25 of 36 | Direction still agrees, still no power **[computed]** |
| Flanking intron length, all 49 measured exons | rho −0.112, −0.137 controlling for exon number | Near zero **[computed]** |
| The same, on the 27 better-measured exons | rho **−0.078** | Also near zero. Not a finding. **[computed]** |

Intron length is only a proxy for retention time, and a poor one: the longest
introns in the gene flank the deletion hotspot, which is also where nearly all
the measurements are (rho +0.435 between upstream intron length and measurement
count). Our database cannot settle this, in either direction.

**All four rows were recomputed on 2026-12-23 and all four moved**, because the
per-exon measured response they are built on was being ranked with ties broken
by row order (see section 4). Two things change. The intron-length correlation
drops from −0.368 to −0.112, so it is no longer "the strongest cross-exon signal
we have" and no longer flips sign on the better-measured half — it was never a
signal. And the pooled comparison, which previously *reversed* the published
direction, now agrees with it weakly. **Our replication attempt therefore
contradicts Goossens et al. less than this document used to say it did.** It
still has no power at three to six exons a side, so it is not support either.

**Correction, re-run on the corrected corpus.** With the source audit's
exclusions applied the intron-length correlation moves again, **−0.112 to
+0.076**, flipping sign for the second time, and the pooled Goossens comparison
falls to three exons against four with a Mann-Whitney U of **6 of 12 — exactly
the null value**. This is no longer a replication attempt in either direction;
it is a sample too small to carry the question, and it should stop being
presented as one. See `docs/corrected-corpus-rerun.md`. **[computed]**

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

## 4d. Should skippability just be the peak skipping for that exon?

It is the obvious index, so we built it rather than argued about it:
`scripts/peak_skipping_index.py` ranks the 77 exons with any usable human
measurement by the highest skipping percentage ever reported, and writes
`data/predictions/exon_peak_skipping.tsv` with an evidence column. Three things
then decide whether that number means anything. **[computed]**

**It partly measures how often an exon has been tried.** The maximum of N draws
rises with N whatever the biology. Peak correlates with number of measurements at
**+0.372**, with distinct oligomers at **+0.328**, with distinct reporting sources
at **+0.333**. Exon 45 has 251 oligomers on record; exon 35 has 3.

**It saturates at the top and is anecdotal at the bottom.** Eight exons report a
peak of exactly 100.0%, so the index cannot separate them at all:

| Exon | Measurements | Oligomers | Sources |
|---|---|---|---|
| 36 | 6 | 3 | 2 |
| 74 | 17 | 5 | 5 |
| 43 | 91 | 37 | 10 |
| 46 | 114 | 51 | 16 |
| 51 | 632 | 100 | 22 |
| 53 | 746 | 167 | 26 |
| 45 | 1,024 | 251 | 33 |
| 44 | 1,036 | 182 | 20 |

Exon 36 at "100%" on three oligomers from two filings is not the same measurement
as exon 44 at 100% on 182 oligomers from twenty, and a reported 100% is a band read
off a gel in a patent, not a calibrated number. At the other end five exons have a
peak of 0% and would rank as unskippable: 20, 21, 65, 68, 70. Exon 65 rests on two
measurements from one oligomer; exon 21 on six from one oligomer. Nobody skipped
them because almost nobody tried. **One deserves to be taken seriously anyway:**
Goossens et al. independently found no skipping for exon 65 with their own matched
PMOs, so two independent sources now agree on that exon.

**Correction: those five zeros are withdrawn.** Re-running on the corrected
corpus (`docs/corrected-corpus-rerun.md`) leaves **no exon with a peak of 0%**,
because **every valued row for all five is a censored UWA table cell** — 22, 6,
2, 4 and 12 rows, 46 in all, 100% of them the word "No skipping" rendered as
0.00%. After correction those exons have no measurement at all, which is a
different and more honest statement than a zero. The note about exon 65 stands
on its own: it rests on Goossens et al., an independent source. What is
withdrawn is this corpus's apparent corroboration of it, which turns out to be
one word in one patent table. **[computed]**

**Most exons cannot support it.** Requiring ≥ 5 distinct oligomers from ≥ 3
independent sources leaves **30 of 79 exons**. For the other 49 a peak is one
person's best result.

**And the two indices measure unrelated things:** peak against designability scores
**−0.026** over 76 exons, **−0.083** on the 30 well-evidenced ones. (On the
corrected corpus, +0.162 over 71 exons and −0.051 on the 14 that still qualify —
the same verdict from a thinner sample. What sharpens there is why: peak against
the number of reporting sources rises from +0.333 to **+0.512**.) That is not a
contradiction to resolve. Peak answers "has anyone managed it here yet",
designability answers "how many places are there to aim", and neither answers "will
this exon skip well".

---

## 4e. Where the data comes from

**105 distinct reporting sources.** The ten largest account for **49% of all rows**,
and every one is a patent filing **[computed]**:

| Rows | Oligomers | Exons | Date | Filed by |
|---|---|---|---|---|
| 719 | 616 | 13 | 2009-10-23 | Sarepta Therapeutics |
| 517 | 444 | 64 | 2019-08-29 | University of Western Australia |
| 508 | 446 | 64 | 2012-10-25 | University of Western Australia |
| 448 | 423 | 7 | 2021-01-07 | not stated |
| 413 | 200 | 43 | 2016-09-23 | University of Western Australia |
| 405 | 86 | 1 | 2017-09-06 | Nippon Shinyaku / NCNP |
| 381 | 52 | 1 | 2019-12-19 | Sarepta Therapeutics |
| 363 | 100 | 4 | 2022-06-02 | not stated |
| 350 | 101 | 4 | 2020-07-30 | Nippon Shinyaku |
| 340 | 96 | 4 | 2017-05-08 | Nippon Shinyaku / NCNP |

Full table, one row per source with exon coverage and assay conditions:
`data/predictions/measurement_provenance.tsv`, from
`scripts/describe_measurement_provenance.py`. Aggregate counts only; the export
itself stays out of this repository.

**What kind of experiment produced the 5,021 usable rows** **[computed]**:
chemistry PMO 2,507 / 2′-OMe 1,753 / modified PMO 375 / conjugated PMO 260 /
modified 2′-OMe 68. Delivery transfection 2,000 / electroporation 1,828 /
unspecified 1,064 / naked 129. All in vitro; the 28 in vivo rows were excluded.
The commonest cell type by a wide margin is **RD cells**, a rhabdomyosarcoma line,
at 2,199 rows, then healthy human myoblasts and primary myoblast cultures from
muscle biopsies. Almost nothing was measured in patient-derived cells, and almost
nothing by digital PCR.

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

How far apart 1 and 2 are: the documented lead `H35A(+93+112)` ranks **182 of
755** passing candidates under the heuristic, `H34A(+37+56)` **341 of 931**.
(Exon 35's passing pool fell from 959 when the common-variant filter was
added — see [`variant-filter.md`](variant-filter.md). Exon 34's did not move.)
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
python scripts/build_sequences.py        # optional: refetch NG_012232 (2.2 MB, committed)

python scripts/calibrate_skippability_rules.py --measurements DIR   # §2 tables
python scripts/build_exon_skippability.py                           # the ranking, ~80 s
python scripts/validate_exon_skippability.py --measurements DIR     # §4 numbers
python scripts/test_intron_architecture.py --measurements DIR       # §4c numbers
python scripts/peak_skipping_index.py --measurements DIR \
    --out data/predictions/exon_peak_skipping.tsv                   # §4d numbers
python scripts/describe_measurement_provenance.py --measurements DIR  # §4e numbers
python scripts/test_tra2beta.py --measurements DIR                  # the Tra2β test
```

`DIR` is the directory holding the eSkip-Finder export. That export is **not** in
this repository and is not redistributable until its authors reply; the derived
statistics here are.

Prevalence figures referenced in §1 come from Leckie, Zia & Yokota 2024,
*Genes* 15:1489 (UMD-DMD, N = 1,717). **[sourced]**

---

## 8. Terms

The biology and feature terms used here — acceptor and donor, splice site strength,
duplex binding energy, folding accessibility, Pangolin, ESE density, and why candidate
windows reach into the flanking introns — are explained with diagrams in the project's
[visual explainer](https://claude.ai/artifact/VfJLTJRHUypbSHASQF9K5Z).

Two statistical terms, because they carry the argument in this document:

**Spearman correlation (rho).** A number from −1 to +1 for how well two quantities agree
in rank order, not in value. Used throughout because our scores are ordinal: they say
which site is better, never by how much.

**R² on held-out exons.** How much of the variation a model explains on data it never
saw. Zero means no better than always guessing the average; negative means worse than
that, which is what every feature set achieves when asked to predict a new exon's
absolute skipping percentage.
