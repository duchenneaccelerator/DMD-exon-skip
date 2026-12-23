# Picking ASO target sites in DMD: how the model works, where the data comes from, and what it says about each exon

A long-form report over this repository, 23 December 2026.

Tags, as elsewhere in this project: **[S]** sourced from a document ·
**[C]** computed here · **[E]** estimate, with the inference stated.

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

**This is the report with the figures in it.** For the topline findings on their
own, read [`SYNTHESIS.md`](SYNTHESIS.md) first — it is shorter and it is the
canonical statement of what we found. This document is the layer underneath:
how the ranking is actually computed, what the evidence behind it looks like
when you plot it, and what the per-exon output does and does not support.

---

## The one-paragraph version

There is no installable exon-skipping predictor, so this repository builds one
out of open parts and tests it against 5,021 measured skipping values curated
from other people's patent filings. Three cheap things predict skipping —
**where** the oligo sits in the exon, its **GC content**, and its **ESE
content** — and the expensive thing everyone builds these tools around, RNA
folding accessibility, predicts nothing at all. The ranking those features
produce transfers to unseen exons as an **ordering** (Spearman +0.331 [C]) and
not as a **scale**: predicting an absolute skipping percentage has negative R²
on held-out exons for every feature set tried [C], because the same molecule is
reported from 0.06% to 90.50% depending on which company filed the patent. The
output is therefore a shortlist to test, never a number to believe, and its
weakest point is not the method but the coverage: four exons hold 68% of all
the evidence, and the two exons we most want to act on hold five and nine
measurements between them.

---

## Contents

1. [What the pipeline is for](#1-what-the-pipeline-is-for)
2. [How the model works](#2-how-the-model-works)
   - [2.1 The reference, and why it is fetched rather than typed](#21-the-reference-and-why-it-is-fetched-rather-than-typed)
   - [2.2 Candidate generation](#22-candidate-generation)
   - [2.3 The score: three ranks, summed, within one exon and one length](#23-the-score-three-ranks-summed-within-one-exon-and-one-length)
   - [2.4 The design filter, and where its numbers come from](#24-the-design-filter-and-where-its-numbers-come-from)
   - [2.5 Why nothing is fitted](#25-why-nothing-is-fitted)
   - [2.6 There are three rankers in this project, and they disagree](#26-there-are-three-rankers-in-this-project-and-they-disagree)
3. [What predicts skipping, measured](#3-what-predicts-skipping-measured)
   - [3.1 The scoreboard](#31-the-scoreboard)
   - [3.2 Position](#32-position)
   - [3.3 Content: GC and ESE](#33-content-gc-and-ese)
   - [3.4 Length, and the trap it set](#34-length-and-the-trap-it-set)
4. [Where the data comes from](#4-where-the-data-comes-from)
   - [4.1 One source of twenty-three](#41-one-source-of-twenty-three)
   - [4.2 The source effect, and why it is the assay](#42-the-source-effect-and-why-it-is-the-assay)
   - [4.3 Coverage](#43-coverage)
   - [4.4 Blocking, and what it costs](#44-blocking-and-what-it-costs)
   - [4.5 The derived tables committed to this repository](#45-the-derived-tables-committed-to-this-repository)
   - [4.6 What is simply unknown](#46-what-is-simply-unknown)
5. [The per-exon results](#5-the-per-exon-results)
   - [5.1 How to read an exon map](#51-how-to-read-an-exon-map)
   - [5.2 Exon 45: what a well-evidenced exon looks like](#52-exon-45-what-a-well-evidenced-exon-looks-like)
   - [5.3 Exon 53: two approved drugs sharing a start codon's worth of sequence](#53-exon-53-two-approved-drugs-sharing-a-start-codons-worth-of-sequence)
   - [5.4 Exon 35: our lead exon, and the rankers disagreeing in public](#54-exon-35-our-lead-exon-and-the-rankers-disagreeing-in-public)
   - [5.5 All 79 exons](#55-all-79-exons)
6. [Where the model is wrong](#6-where-the-model-is-wrong)
7. [What the deliverable actually is](#7-what-the-deliverable-actually-is)
8. [What would settle the open questions](#8-what-would-settle-the-open-questions)
9. [Reproducing every figure in this report](#9-reproducing-every-figure-in-this-report)

---

## 1. What the pipeline is for

Antisense exon skipping works by sticking a short synthetic oligonucleotide to
a pre-mRNA exon so the spliceosome leaves that exon out. For Duchenne, leaving
the right exon out of dystrophin can restore the reading frame and convert a
lethal frameshift into a milder in-frame protein. Four such drugs are approved,
all of them PMO chemistry, all of them aimed at exons 45, 51 or 53.

Two separate decisions sit behind any such drug:

1. **Which exon to skip** for a given patient's mutation. That is reading-frame
   arithmetic plus prevalence plus protein-domain biology, and it is answered in
   [`exon-prioritization.md`](exon-prioritization.md). It does not need a model.
2. **Which twenty-odd bases inside that exon to aim at.** That is what this
   pipeline does, and it is the only thing it does.

Keeping those apart matters, because the pipeline's score is a rank computed
*inside* one exon. The best site in a hopeless exon and the best site in an
excellent exon both score 1. **No cross-exon claim may rest on the score** —
that constraint shows up repeatedly below, and a third ranker exists
specifically because of it ([§2.6](#26-there-are-three-rankers-in-this-project-and-they-disagree)).

There is no off-the-shelf tool to do this with [S]. eSkip-Finder (Yokota lab,
*NAR* 2021, doi:10.1093/nar/gkab442) is web-only with no released source and no
licence; its successor eSkip2 (bioRxiv 2026.05.05.722571) has released neither
code, weights nor curated data. That absence is the reason this repository
exists in the form it does.

---

## 2. How the model works

### 2.1 The reference, and why it is fetched rather than typed

`scripts/build_reference.py` fetches RefSeq **NM_004006** and
`scripts/build_sequences.py` fetches genomic **NG_012232.1**. `load_transcript()`
refuses to return data unless exon numbering is gapless and the CDS is exactly
11,058 nt [C]. Seventy-nine exon lengths transcribed by hand is precisely the
error that corrupts every frame call downstream without ever raising an
exception, so the loader treats it as a hard failure rather than a warning.

Coordinates follow the ASO literature's `H<exon>A(start end)` convention: `+1`
is the first exonic base, `−1` the last intronic base before the acceptor, and
**there is no position 0**. A negative start means the window reaches upstream
into the intron; an end past the exon length means it reaches downstream past
the donor.

The convention is validated, not assumed. All four approved drugs are located
in our own reference by reverse complement alone, and each reproduces its
published coordinate name exactly [C]:

| drug | exon | coordinate name recovered |
|---|---|---|
| eteplirsen | 51 | `H51A(+66+95)` |
| viltolarsen | 53 | `H53A(+36+56)` |
| golodirsen | 53 | `H53A(+36+60)` |
| casimersen | 45 | `H45A(-3+19)` |

Getting those four names out independently confirms exon spans, record
orientation, sense/antisense convention and exon-relative numbering in a single
check. Casimersen's `-3` start is load-bearing in its own right: it binds
*across* the intron 44 acceptor junction, so a scan restricted to exonic
sequence cannot propose the molecule at all. A test asserts this.

### 2.2 Candidate generation

`src/dmdskip/candidates.py` slides a window across the exon and a configurable
reach of flanking intron (CLI default `--region all --intron-reach 30`), at
lengths 20, 21, 22, 25 and 30 nt. The odd lengths are not decoration:
viltolarsen is 21 nt and casimersen 22 nt, and an earlier default of 20/25/30
could not generate either molecule.

Two gotchas live here, both of which have bitten:

- `candidates.DEFAULT_LENGTHS` is a single length (25) in the library, while the
  CLI passes five. Anything calling the library with defaults silently produces
  25-mer-only results. **Pass lengths explicitly.**
- Exonic-only and junction-inclusive scopes differ by exactly 300 candidates per
  exon (5 lengths × 60 intronic starts). Two threads once compared candidate
  counts that differed by exactly that and spent effort reconciling a
  non-discrepancy. State the scope before comparing any count.

### 2.3 The score: three ranks, summed, within one exon and one length

Each surviving window gets three numbers, each converted to a **percentile rank
inside its own exon and its own oligo length group**, then summed. Lower is
better.

| term | what it is | source |
|---|---|---|
| ESE content | sum of ESRseq hexamer scores over the window | Ke et al. 2011, *Genome Res* 21:1360, vendored with provenance [S] |
| binding energy | ViennaRNA oligo:target duplex energy | computed [C] |
| distance from the acceptor | nt from the exon's 5′ end | computed [C] |

**Ranking within length is load-bearing, not a nicety.** Both content terms
scale with oligo length — a 30-mer simply has more hexamers to sum and more base
pairs to form. The first genome-wide run pooled 20/25/30-mers on raw summed
features and returned **30-mers in all of the top 30 slots**, dropping
golodirsen from 2nd to 65th [C]. Ranking within length asks "which site?" and
leaves "how long?" as a separate question — for PMO, longer, down to a floor
around 20 nt ([§3.4](#34-length-and-the-trap-it-set)). Regression tests pin this.

RNA folding was in the scoring path and was **removed** after it measured zero
([§3.1](#31-the-scoreboard)). Cost fell from roughly a minute per exon to under a
second, with no loss of correlation. The folding code is still there and still
tested; it is just not in the score.

### 2.4 The design filter, and where its numbers come from

A separate, purely sequence-intrinsic filter marks windows that look like bad
molecules regardless of where they sit: GC outside 0.30–0.70, a G-quadruplex
motif (`GGGG`), a homopolymer run over 4, self-structure below −8 kcal/mol.
Flagged candidates are **kept and marked, never dropped** — a flag is a reason
to look twice. Homodimer energy is reported but not filtered on, because
golodirsen homodimerises at −17.4 kcal/mol and is an approved drug [C].

**The numeric cut-offs are ours, from n = 4, and this must not be dressed up.**
The code comment says so outright: the bounds were chosen so that all four
approved drugs pass, and those four span GC 0.43–0.57 with a longest homopolymer
run of 3. What *is* published is the **direction** of the three main axes, in
Aartsma-Rus et al. 2009 (*Mol Ther* 17:548, PMC2835096) [S], a retrospective of
156 dystrophin AONs in which the 104 effective ones had higher GC, sat
significantly closer to the acceptor, and were enriched for predicted ESEs. The
nearest published filter, Goossens et al. 2023 [S], is **tighter** than ours on
GC (0.40–0.60) and carries a constraint we lack (no run of three G or C).

The filter's one real advantage over the score: because it reads only the
oligo's own sequence, **pass rate is comparable across exons** in a way the score
never is, and it survives the scoring function changing. We watched exactly that
happen — the score changed twice in one afternoon as folding and then splice
terms were dropped, and the passing-candidate counts came back identical for all
21 exons both times while the rankings moved [C].

### 2.5 Why nothing is fitted

With the labels available at the time — four approved drugs — any weighting
would have been overfitting in the open. That is not a hypothetical; it has a
worked example. Pangolin's splice-site probability looked excellent on the
four-drug benchmark, correctly identifying casimersen as acceptor-spanning and
moving it from the 7.4th percentile to the 1.4th. Against 3,754 real
measurements it scores **−0.005** [C]. The committed score is a deliberately
unweighted rank sum for this reason.

Equal weighting is not free either. GC + position scores +0.436; adding length
drops it to +0.401 and adding ESE to +0.400 [C]. That is a verdict on *equal
weighting*, not on the features: length acts only on PMO so pooling chemistries
adds noise to half the rows, and ESE double-counts part of what GC carries. A
fitted, chemistry-aware model should beat any hand-weighted sum, and does
(the fitted model reaches +0.331 on the harder held-out-exon comparison).

### 2.6 There are three rankers in this project, and they disagree

This is the largest open methodological problem here, and it is stated rather
than resolved.

| ranker | what it ranks | where it lives |
|---|---|---|
| **A. The committed heuristic** | windows within one exon, unweighted rank sum | `src/dmdskip/score.py`, `data/predictions/exon_summary.tsv` |
| **B. The fitted model** | windows within one exon, fitted on 5,021 measurements | `scripts/fit_eskip_model.py`; produced the documented leads |
| **C. The designability rules** | *exons*, by how many good sites each offers, in absolute units | `docs/exon-skippability.md`, `data/predictions/exon_skippability.tsv` |

A and B are near-unrelated on the exon that matters most to us. Measured by
`scripts/locate_documented_leads.py` [C]:

| exon | documented lead (ranker B) | its rank under ranker A |
|---|---|---|
| 35 | `H35A(+93+112)` | 295 of 959 passing candidates |
| 34 | `H34A(+37+56)` | 341 of 931 |
| 55 | `H55A(-1+20)` | 73 of 1,010 |

All three pass the design filter; none is near the heuristic's top 25. This is
not a tie-break between neighbours — they are two different orderings.
`data/predictions/exon_priority.tsv` carries both columns side by side rather
than quietly picking one. **Where they differ, the fitted model's lead is the
one to synthesise**, because it was fitted on thousands of measurements while
the heuristic has only ever been checked against four approved drugs. That is a
reason, not evidence.

Ranker C disagrees with both: **both our leads fail its acceptor-zone rule**
(`H35A(+93+112)` sits 51% into its exon, `H34A(+37+56)` at 21%), and so do two
of the four approved drugs (casimersen fails the ESE rule at 0.294; eteplirsen
fails three of five) [C]. Those failures are recorded, not tuned away — tuning
them away on n = 4 is the Pangolin trap again.

One claim survives whichever ranker is right, because it is a statement about
absolute sequence properties: **28 of 79 exons contain no high-quality site in
the acceptor zone at all** [C].

---

## 3. What predicts skipping, measured

### 3.1 The scoreboard

![Spearman rho of each candidate feature against measured skipping, inside matched blocks. GC content, oligo length for PMO, position from the acceptor and ESE content all land near +0.25; the combined rank sum and the fitted model both reach +0.331. ViennaRNA opening energy scores +0.003, OligoWalk's break_target +0.000, and Pangolin's splice-site probability −0.005.](figures/feature-scoreboard.svg)

**Figure 1.** Every feature tried, against real measured skipping, inside blocks
matched on source, exon, chemistry and length. Per-feature n in
`data/predictions/feature_scoreboard.tsv`; the largest comparison is 3,754
measurements over 118 blocks and the smallest 565 over 58 groups. [C]

The shape of this chart is the project's main scientific result, and it was not
the expected one.

**Thermodynamic accessibility — the thing nearly every ASO design tool is built
around — is flat.** Not weak: flat. It has now been measured four ways, across
three tools, three datasets and three independent workstreams [C]:

| What was tested | Against | Result |
|---|---|---|
| OligoWalk `break_target` | "was it patented", 8,570 windows | 31st percentile — **worse than random** |
| OligoWalk `break_target` | measured skipping, 565 measurements / 58 groups | **+0.000** |
| ViennaRNA opening energy | measured skipping, 3,754 measurements / 118 blocks | **+0.003** |
| ViennaRNA opening energy | fitted model, held-out exons, 31 features | **+0.019, 8th of 31** |

What looked like a thermodynamic signal was base composition. OligoWalk's duplex
term correlates with GC content at **−0.993** [S] and our independent ViennaRNA
duplex term at **−0.992** [C]. One correction worth preserving, because an
earlier framing of this got it half wrong: calling the duplex signal "GC in
disguise" is right about the mechanism and wrong about the implication. GC
genuinely predicts skipping. It is the *folding computation* that adds nothing
on top of it.

**Pangolin scores −0.005** and is off by default. The sweep since found a clean
explanation [S]: a 2026 MFASS benchmark has Pangolin as the *best* of four
splice predictors at AUROC 0.888, but **19% of disrupting variants are missed by
every tool, concentrated in exon interiors**. Pangolin is strong near splice
sites, and we were asking it about interiors. Both our own leads are
exon-interior.

### 3.2 Position

![Mean within-block rank of measured oligos, binned by where the oligo's 5-prime end sits as a fraction of exon length. The bin from 0 to 20 percent into the exon scores 0.590 on 871 measurements; every other bin sits below the 0.5 line, with 20-40 percent at 0.415 on 440 measurements and 60-80 percent at 0.390 on 151.](figures/position-effect.svg)

**Figure 2.** Position of the oligo's 5′ end against measured skipping, 2,044
usable human measurements inside matched blocks of four or more. The y-axis is a
**normalised rank inside each block**, so 0.5 means "no better than the oligos
tested beside it under identical conditions by the same people". It carries no
percentage scale. [C]

Oligos that start in the first fifth of the exon beat their own block-mates;
everything else loses to them. Measured on the raw percentages instead, median
skipping falls monotonically across position quintiles — **17.3% → 13.7% → 8.1%
→ 6.0% → 1.2%** — a fourteen-fold gradient with the opposite sign in only 32% of
225 matched groups [C]. In the fitted model, distance from the donor and
distance from the acceptor rank **first and fifth of 31 features**, ahead of
every thermodynamic term. Where you bind beats what you bind.

Two caveats travel with this figure permanently.

- **The field targets acceptor regions by convention**, so two thirds of all
  measurements sit in the first 40% of their exon. Part of this gradient is
  where people have looked. The within-block design and the monotonic gradient
  argue against that being all of it, but not against it being some of it.
- **It is DMD-specific.** eSkip2's own saliency analysis puts the best target
  position at the 3′ splice site for *COL7A1* exon 73, the **exon centre** for
  *CLN3* exon 5, and the donor plus interior for the *ATM* pseudoexon [S]. Do
  not export the acceptor rule to another gene.

Crossing an exon–intron boundary is exactly neutral (+0.000) [C]. So intronic
windows must be **allowed but not rewarded**: allowed because casimersen needs
one, unrewarded because nothing in the data says crossing helps.

### 3.3 Content: GC and ESE

![Two panels showing mean within-block rank against GC content and against ESE density. GC rises from 0.335 below 35 percent GC to around 0.52-0.60 above 45 percent. ESE density is non-monotonic in its lower bins — 0.441, 0.506, 0.448 — then rises to 0.630 in the 0.4 to 0.5 band and 0.687 in the top band, which holds only 23 measurements.](figures/content-features.svg)

**Figure 3.** The other two axes that survive blocking, same method and same
2,044 measurements as Figure 2. [C]

GC is clean and close to monotonic. **ESE is not**: its three lowest bins go
0.441 → 0.506 → 0.448, and its highest bin rests on 23 measurements. That is why
R5, the ESE cut-off in the designability rules, is the least trustworthy of the
five, and it is why casimersen fails it without that being evidence the rule is
wrong.

The two overlap and the overlap has a direction. The ESRseq table carries real
GC loading — enhancer hexamers average 0.609 GC against 0.422 for silencers,
correlating at +0.47 [C] — but ESE is not GC renamed. Controlling for GC, ESE
falls only from +0.385 to +0.348; controlling for ESE, GC falls further, from
+0.344 to +0.250 [C]. The asymmetry says part of GC's value runs *through* ESE
content, which is what you would expect if SR proteins binding GC- and
purine-rich enhancers are the mechanism.

The honest framing is therefore **two semi-independent axes — content and
position — plus one chemistry-specific term**, not four comparable features.

### 3.4 Length, and the trap it set

Within matched conditions, PMO skipping rises about **+0.77 percentage points
per nucleotide**, with efficiency collapsing below roughly 20 nt. For 2′-OMe the
length effect is **zero** (median slope 0.00, only 16 of 51 groups positive)
[C]. Length is a **floor, not an optimum**.

This contradicts two published design rules from the same lab [S] — Harding and
Wilton 2007 found 25–31 nt better empirically, while Aung-Htut 2019 recommends
"typically 20 to 25 mers" on experience and synthesis cost, contradicting their
own earlier finding. Our data supports neither strongly. No 2024–2026 paper
retests it, so this remains **unverified rather than confirmed**.

Length is absent from Figure 2 and Figure 3 on purpose. It is part of the block
key, so it is held constant inside every block and its within-block rank is 0.5
by construction. Plotting it there would produce a flat null that is an artefact
of the method rather than a result. It is estimated separately, across blocks and
per chemistry, by `scripts/analyse_length_effect.py`.

---

## 4. Where the data comes from

The full accounting is [`data-provenance.md`](data-provenance.md), over the
machine-generated tables in `data/provenance/`. This section is the part that
bears directly on the figures.

### 4.1 One source of twenty-three

Of the 23 sources behind this project, nine contribute data we hold, three are
software, and eleven are documents read for a claim. **Of the nine that
contribute data, exactly one carries measured skipping efficiency: the
eSkip-Finder export** [C]. Everything else is reference sequence, annotation,
prevalence, a motif table from a different gene, or our own derived output.

That is the single most important sentence in this report. The project's entire
quantitative model of what makes an ASO work rests on **one curation of numbers
reported in other people's patent filings** — 105 source documents, of which 97
are patent filings and 7 are journal articles [C]. The top ten documents supply
49% of exported rows and 56% of usable ones; say which denominator you mean.

By assignee, over usable rows [C]: Nippon Shinyaku (with NCNP) 1,765; Sarepta /
AVI 1,064; no assignee recorded 752; University of Western Australia 543;
Charlotte-Mecklenburg 217; Leiden 203; Alberta 145; BioMarin 117; Prosensa 93;
Avidity 63. Two commercial rivals supply over half the corpus — the same two
parties who litigated *Nippon Shinyaku v. Sarepta* to a $115.2M verdict in
December 2024 [S].

### 4.2 The source effect, and why it is the assay

![Golodirsen, a single fixed 25-mer, as reported by seven separate patent filings. Nippon Shinyaku's filings put its median at 86.9 percent and Sarepta's own originating filing at 85.1 percent with a range of 59.9 to 90.5. Prosensa puts it at 23.3 percent. Sarepta's two later filings, where it is the comparator, put it at 5.9 and 5.3 percent. BioMarin puts it at 0.10 percent with a range of 0.06 to 0.21.](figures/source-effect.svg)

**Figure 4.** One molecule, `H53A(+36+60)`, 54 measurements, seven filings. The
dot is that filing's median and the bar its full reported range. [C] from
`data/eskip/source_effect.tsv`.

**Revised December 2026 after reading the original filings** — see
[docs/eskip-source-audit.md](eskip-source-audit.md). This section used to read
the spread as an *authorship* effect, and pointed at the pattern inside
Sarepta's own filings (60–90% when golodirsen is the invention, 1–26% when it
is the thing being beaten) as the cleanest evidence for it. That attribution
does not survive the audit. The same flip is a difference in conditions: the
high value is a PMO electroporated into RD cells at 25 µM, the low one free
uptake into healthy myoblasts. Across 5,021 usable rows the reporting document
and the recorded conditions (chemistry, delivery, cell type) absorb **the same**
0.250 of the variance in logit Skip[%], and each adds only ~0.03 over the other
[C]. Nearly every document uses one chemistry in one cell type, so "who filed
it" and "what they did" are the same column wearing two names, and no amount of
further modelling will separate them. The top of golodirsen's range is worse
than confounded: the four values 59.9–90.5% are attributed to a sequence that
US 2014/0315977 A1 never reports testing.

Two further things the audit turned up travel with this figure [S]:

- **Within one source, the same oligo is reported twice at 50% and at 5%**
  (US 9,078,911 B2, Table 4, `HE51(+68+95)`; both rows are in the corpus). That
  is a ten-fold spread with the author, the exon, the chemistry and the cell
  type all held constant — larger than most effects we model.
- **The corpus records no assay and no time point anywhere.** So part of what
  the source column stands for is method that was never written down, and no
  column in the data can be substituted for it.

So read the figure as: **absolute percentages in this corpus are not comparable
across rows that differ in source, and the source column cannot be decomposed
into intent versus method.** Keep the blocking; drop the story.

Three consequences follow, and none of them depends on which reading is right:

1. Every correlation here is computed **inside blocks that hold the source
   fixed**, with chemistry, length, concentration, delivery and cell type fixed
   too. Pooling absolute percentages across filings measures the filing.
=======
1. Every correlation in this report is computed **inside blocks that hold the
   source fixed**. Pooling absolute percentages across filings measures assay
   conditions, with the source standing in for the ones that were never
   recorded.
>>>>>>> origin/main
2. The fitted model has **negative R² on held-out exons** for every feature set
   tried (−0.047 to −0.091) [C]. There is no stable absolute scale to learn, and
   no further modelling on this corpus will create one.
3. **Every predicted "percent skipping" is ordinal** — ours, and eSkip-Finder's
   own web output. "Ranks 3rd of 215 windows in exon 45" is a defensible
   sentence. "Will give 40% skipping" is not.

157 oligomers in the corpus are reported by three or more separate filings;
`data/eskip/source_effect.tsv` carries all 542 of those filing-level rows, so
Figure 4 can be redrawn for any of them.

### 4.3 Coverage

![Usable measurements per exon on a log scale, exons 1 to 79. Exons 44, 45, 51 and 53 tower over everything else at between six hundred and one thousand measurements each. Forty-six exons sit below ten, marked in orange, and exons 1, 11 and 79 have none at all. Exons 34 and 35, the project's leads, are annotated near the bottom of the scale.](figures/evidence-density.svg)

**Figure 5.** Usable measurements per exon, from
`data/eskip/exon_measurement_counts.tsv`. Log scale, with the ten-measurement
line marked. [C]

- **Four exons — 44, 45, 53 and 51 — hold 68.6% of all usable measurements**
  (1,036 / 1,024 / 746 / 632 by the provenance table; 3,438 of 5,009 by the
  committed counts table) [C]. They are the four commercial targets.
- **46 exons have fewer than ten measurements**; three (1, 11 and 79) have none
  at all [C].
- **Ten exons are covered by a single source document**, so their numbers carry
  that source's offset with no way to see it [C].
- **Exon 35, our lead exon, has 5 measurements from 2 documents. Exon 34, the
  co-lead, has 9 from 2.** Exon 55, the blind-validation exon, has 322 from 10
  [C].

A bookkeeping note kept rather than smoothed: the committed counts table totals
5,009 measurements over 76 exons, while the provenance report states 5,021 over
77. The 12-row, one-exon gap is a filter difference between the two scripts and
has not been chased down. It changes nothing above, but it should not be hidden
by quoting whichever figure is convenient.

Effort, not biology, drives these *counts*: exon 45 has a thousand rows because
four companies have a commercial reason to walk it. That is why "best observed
skipping per exon" measures research attention rather than skippability, and
why no cross-exon ranking can be read off this corpus — a point tested directly
and rejected ([§6](#6-where-the-model-is-wrong)). The stronger version of this
claim, that effort *correlates with measured skipping* and so beats everything
we compute, was withdrawn: it was a ranking artefact, and the withdrawal is set
out in §6.

**This, not the method, is where the lead sequences are weakest.** The ranking
method is validated at +0.331 on held-out exons; the exons we are applying it to
are nearly unmeasured.

### 4.4 Blocking, and what it costs

A **block** is one experiment: same filing, exon, chemistry, oligo length,
concentration, delivery method and cell type. Inside a block the only thing that
varies is which oligomer was used, so a difference in skipping is attributable to
the sequence.

The chain from export to the rows behind Figures 2 and 3 [C]:

| step | rows left | what drops, and why |
|---|---|---|
| cleaned export | 9,064 | |
| usable as a numeric percent | 5,021 | no standard type 1,624 · non-numeric value 781 · non-nucleotide characters 551 · no single target exon 459 · not percent-skipping 331 · cocktail 260 · in vivo 28 · linked oligo 9 |
| oligomer located in our own reference | 4,084 | 937 rows / 421 oligos whose sequence does not occur near the exon they name. Four were checked against the whole 2.2 Mb DMD gene and appear nowhere in it — another species, most likely mouse, or transcription errors from patent text |
| inside a matched block of ≥ 4 | 2,044 | 1,019 of 1,685 blocks hold a single measurement and carry no comparison at all |

The last step halves the data and it is worth being explicit about why: it is
**not** data cleaning. Roughly half the usable human measurements are the only
row their filing reported under those exact conditions, so they have nothing to
rank against. Dropping them is the price of refusing to compare across sources.
What it costs is a lean toward exons somebody tested in panels — which means the
hotspot exons again.

### 4.5 The derived tables committed to this repository

The eSkip-Finder database carries **no licence**. The copy we work from was
exported by the project owner through the site's own export button, as a human
user of the site; that is legitimate but gives no redistribution rights. The raw
CSV and the cleaned table therefore live in project files, **not in this
repository**, and an email to the authors asking for terms is drafted and
pending. Cite Chiba et al., *NAR* 2021;49(W1):W193–W198.

Derived statistics are fine to publish, and `scripts/build_measurement_sites.py`
produces the ones this report needs. **No oligo sequence leaves the export** —
only coordinate names, features and aggregates:

| file | rows | what it holds |
|---|---|---|
| `data/eskip/measured_sites.tsv` | 1,027 | one row per located oligomer per exon: coordinate name, offset, length, GC, ESE density, chemistry, measurement and source counts, and the median/min/max reported skipping |
| `data/eskip/feature_profile.tsv` | 20 | the blocked feature profile behind Figures 2 and 3 |
| `data/eskip/source_effect.tsv` | 542 | 157 oligomers reported by three or more filings, split by filing — Figure 4 |
| `data/eskip/exon_measurement_counts.tsv` | 79 | per-exon measurement, oligomer and peak counts — Figure 5 |
| `data/predictions/feature_scoreboard.tsv` | 9 | Figure 1, hand-transcribed from the named analysis scripts, each row carrying the script that is its authority |

`scripts/build_figures.py` reads **only committed data**, so every figure in this
report rebuilds from a clean clone even though the export does not ship with it.

One caution that travels with `measured_sites.tsv` and with the top panel of
every exon map: its `median_skip_pct` pools filings, and Figure 4 is what that
means. It is there to show **where the evidence is**, never to rank two
oligomers against each other. The min and max columns ship beside it so the
width is always visible.

### 4.6 What is simply unknown

Stated rather than filled in [C/E]:

- **The assay.** There is no assay column anywhere in the corpus. Inferred from
  the document types: overwhelmingly nested or semi-quantitative RT-PCR read off
  gel images with densitometry. **ddPCR and RNA-seq appear nowhere.** The CRO
  specification this project wrote recommends ddPCR, so our planned measurements
  will not be on the training data's scale.
- **What "Skip[%]" was normalised against** — skipped band over total, over
  unskipped, or over a housekeeping control. Not recorded, and it differs
  between labs.
- **Time point after delivery.** Never recorded. Apparent splicing rescue lags
  true rescue because existing transcripts must first be degraded, and the lag
  differs per exon [S], so this is a real unmeasured confound.
- **529 usable rows carry no concentration**, and some carry a literal 0 whose
  meaning is stated nowhere.
- **Patent family structure.** 97 patent sources collapse to an unknown smaller
  number of distinct specifications, so per-source offsets may be double-counted
  across continuations.
- The curator's confidence flag marks 93.4% of usable rows confident, **including
  the 155 values that are exactly 25.0 or 30.0** and are clearly read off a
  figure. It does not separate table-read from figure-read numbers.
- The commonest cell type in the whole corpus is **RD cells, a rhabdomyosarcoma
  line, at 2,199 rows** — not muscle, not patient-derived. Roughly 200 rows are
  in DMD patient lines. All of it is in vitro.

Also: the export arrives **silently corrupted**. 133 of 9,064 rows carry a stray
empty field at an inconsistent position, shifting every later column so that
assignees land in the figure column and figure labels in the confidence column;
one row splits into 34 fields from unescaped quotes. `scripts/eskip_export.py`
repairs both by anchor validation. Anyone re-exporting this database must repair
it the same way or they will fit a model on shifted columns without ever seeing
an error.

---

## 5. The per-exon results

### 5.1 How to read an exon map

There is one of these for every exon, in `docs/figures/exons/`. Both panels
share an x-axis in nucleotides, with **0 at the acceptor** — the first exonic
base — grey shading over the flanking introns, and a pale band marking the
acceptor zone used by designability rule R3 (10 nt upstream to 20% into the
exon).

- **Top panel — the evidence.** Every published oligomer we could locate in that
  exon. The horizontal bar is the oligo's actual span; the vertical whisker is
  the **full range reported for it across filings**. Approved drugs are labelled.
  An empty top panel means no located measurement at all, and the figure says so
  in words.
- **Bottom panel — our output.** This repository's top 25 candidate windows,
  ordered by within-exon rank, coloured by the design filter, with the
  documented lead in red where there is one.

The one thing the map will not do is put a predicted number on a candidate.
Rank is ordinal, and the two panels are deliberately on different scales so they
cannot be read as a fit.

### 5.2 Exon 45: what a well-evidenced exon looks like

![Exon 45, 176 nucleotides, 135 measured sites and 676 measurements. The top panel is a dense cloud of oligomers concentrated in the first 40 nucleotides, with reported skipping spanning zero to a hundred percent in the same region; casimersen is marked near the acceptor. Beyond about position 50 the measured sites thin out and sit near zero. The bottom panel shows all 25 candidates clustered in the acceptor zone.](figures/exons/exon-45.svg)

**Figure 6.** Exon 45, the casimersen exon: 135 located oligomers and 676
measurements, among the best-covered exons in the gene. [C]

Three things are visible here that no summary statistic shows as well.

**The evidence is a wall, and it is all in one place.** Essentially every
oligomer anyone has tested in exon 45 starts in the first third of the exon.
Past about position 60 the measurements thin out and sit near zero — which is
both the position effect and the search-effort confound, rendered as the same
picture. You cannot separate them from this figure, and neither can the model.

**Vertical whiskers do most of the talking.** Several sites span nearly the full
0–100% range on their own. That is Figure 4 repeated 135 times.

**Casimersen ranks 8th of the 1,067 windows generated for exon 45** under the
current committed scoring, and starts at `-3`, inside the intron [C]. The figure
recorded in `SYNTHESIS.md` and the README — 1st of 215 — comes from the earlier
exonic-scope run; widening candidate generation to include junction windows
changes both the denominator and the rank. Neither number is wrong; they are
answers to different questions, and the scope has to be stated with the rank.
Exon 45 is also a useful corrective in the other direction: it is **64th of 79
on designability**, with zero high-quality sites in its acceptor zone, and it
carries an approved drug anyway.

### 5.3 Exon 53: two approved drugs sharing a start codon's worth of sequence

![Exon 53, 212 nucleotides, 165 measured sites and 741 measurements. Golodirsen and viltolarsen are marked at almost the same position, around 36 to 60 nucleotides into the exon, inside a dense cluster of measured oligomers whose reported skipping spans the full range. The bottom panel's 25 candidates sit between roughly 20 and 60 nucleotides, overlapping the drugs.](figures/exons/exon-53.svg)

**Figure 7.** Exon 53: 165 located oligomers, 741 measurements, and two approved
drugs — viltolarsen `H53A(+36+56)` and golodirsen `H53A(+36+60)` — starting at
the same base and differing only in length. [C]

That coincidence is the cleanest natural experiment in the corpus: same exon,
same start, 21 nt against 25 nt, both PMO. The 4-nt difference predicts roughly
3 points of skipping under the PMO length slope; the observed gap between them
in the literature is far larger and is a source artefact [C].

Golodirsen ranks **18th of the 1,247 windows generated for exon 53** under the
current committed scoring [C] (recorded as 14 of 1,003 under the earlier exonic
scope). Exon 53 is 12th of 79 on designability, with 82 high-quality sites in its
acceptor zone — one of the rare cases where the evidence, the commercial
attention and our own design metrics all point the same way.

### 5.4 Exon 35: our lead exon, and the rankers disagreeing in public

![Exon 35, 180 nucleotides, 3 measured sites and 5 measurements. The top panel is nearly empty: two sites around position 30 to 40, one near 30 percent skipping and one at zero, and a third near position 125 at zero. The bottom panel shows the top 25 candidates clustered between positions 10 and 50 inside the acceptor zone, while the documented lead H35A plus 93 to 112 is marked in a red band near position 100, labelled as outside the exon's top 25.](figures/exons/exon-35.svg)

**Figure 8.** Exon 35, the project's first target: **3 located oligomers, 5
measurements** — against 676 for exon 45 in Figure 6. The red band marks the
documented lead `H35A(+93+112)`, which the committed heuristic ranks 295th. [C]

This single figure contains most of what is uncomfortable about the project, and
it is the reason the per-exon maps exist at all.

The top panel is nearly empty. Three oligomers have ever been located in exon 35:
one reaching about 30% and two at zero. Everything we say about this exon rests
on a model fitted elsewhere and applied here.

The bottom panel shows the committed heuristic piling all 25 of its candidates
into the acceptor zone, exactly as rule R3 and Figure 2 would predict — and the
fitted model's lead sitting more than 90 nt away, at 51% into the exon, in a
region with one measured oligomer reading zero. **The two rankers are not
disagreeing about a detail. They are pointing at opposite ends of the exon.**

The leads to synthesise, unchanged and both out-of-sample [C]:

| exon | site | nt | sequence 5′→3′ |
|---|---|---|---|
| 35 | `H35A(+93+112)` | 20 | `GTTTATCTTCCACCAACGTC` |
| 34 | `H34A(+37+56)` | 20 | `CGCATCTTACGGGACAATTT` |

Exon 35 keeps two genuinely independent sites, 32 nt apart and non-overlapping,
which is the operationally useful form of design slack: a real fallback if the
lead fails on off-targets, immunogenicity or manufacturing. **Exon 34 does
not** — its lead overlaps what had looked like a separate second site by 14 nt,
so that exon offers one region wearing two names. Site independence is the
better measure than pass rate, because a fallback 14 nt away shares nearly every
liability with the lead.

Two things found since are worth carrying beside this figure [S]. Avidity's
pending US2025/0302979A1 expressly lists DMD exon 35 among its exon-skipping
targets; the claims are not yet readable, so exon 35 should be docket-monitored
rather than called clear. And a 2026 case report (Sunami et al., *IJMS*,
doi:10.3390/ijms272210110) describes a DMD variant that activates a **cryptic
acceptor inside exon 34** rather than skipping it — a class of variant a
coordinate-based pipeline cannot see at all.

### 5.5 All 79 exons

Every exon has a map in [`figures/exons/`](figures/exons/), named
`exon-NN.svg`. The same maps are also browsable interactively — pick an exon,
hover any window for its sequence, features and flags, hover any measured site
for its reported range and how many filings it came from:

```bash
python scripts/build_exon_dashboard.py --out /tmp/exon_dashboard.html
```

The rendered page is not committed, on the same reasoning as these figures'
source tables: it would be a second copy of the data, free to drift. Rebuild it
from the current tables. The machine-readable results behind both:

| table | one row per | what it carries |
|---|---|---|
| `data/predictions/ranked_candidates.tsv` | candidate | top 25 windows for each of the 79 exons, with every feature |
| `data/predictions/exon_summary.tsv` | exon | the heuristic's per-exon summary |
| `data/predictions/exon_priority.tsv` | exon | prevalence, frame, domain, design slack, measurement support and tier, joined — see [`exon-priority-table.md`](exon-priority-table.md) |
| `data/predictions/exon_skippability.tsv` | exon | the absolute designability ranking — see [`exon-skippability.md`](exon-skippability.md) |
| `data/eskip/measured_sites.tsv` | measured oligomer | the evidence in the top panels |

Read across them with the support column in hand. Of the 79 exons, **46 are
banded "very thin"** (fewer than ten measurements), 19 "thin", 5 "moderate", 6
"strong" and 3 have none [C]. Six exons out of seventy-nine have evidence worth
the name.

A last cross-exon observation that does not depend on which ranker is right: the
designability ranking's top of the table is exons **60, 62, 57, 61 and 14** [C] —
the distal and C-terminal region, where skipping is therapeutically close to
useless. Being easy to design against and being worth designing against are
unrelated properties, and this is the measurement of that.

---

## 6. Where the model is wrong

Collected deliberately, because the failures are more useful than the successes
and most of them cost a feature we expected to work.

**It is most confident exactly where it is least informed.** Given a widened
candidate scope, the fitted model promoted **wholly intronic windows past the
donor** to the top of every exon. The data flatly disagrees: windows carrying six
or more exonic bases are 94% of training rows at a median 12.7% skipping, wholly
intronic windows are 97 rows from 30 oligomers at a median 2.9%, and windows
beginning past the donor have **three measurements in the entire database, both
oligomers at zero** — while distance-from-donor is the model's single most
important feature [C]. AT-rich intron flatters the composition and energy terms.
A min/max range check does not catch this, because the unobserved gap is
*interior* to the observed range. The guard is rule R2: a candidate must overlap
the exon by at least 6 nt, with junction-spanning windows kept because casimersen
crosses one. **Any use of this model needs the support check, not just the
score.**

**Calibration does not transfer.** Negative R² on held-out exons, every feature
set. Covered in [§4.2](#42-the-source-effect-and-why-it-is-the-assay); repeated here because it is the
single constraint most likely to be dropped when a number gets quoted onward.

**Cross-exon skipping efficiency is not predictable, and we tested it three
ways rather than assuming it.** The designability ranking correlates with
measured per-exon skipping at −0.121 raw and **−0.032 partial given exon
number** [C]. In the same comparison exon number itself scores −0.341 and
measurement count −0.127 — **both withdrawn from an earlier version of this
report, which put them at +0.689 and −0.474 by breaking rank ties with the
array index** (see [docs/exon-skippability.md](exon-skippability.md)). The
claim that research effort beats everything we compute rested on those figures
and is withdrawn; the mechanism is still real, the effect is just small. A
"peak skipping" index was built and **rejected**: eight exons tie at exactly
100% (one of them on three oligomers from two filings), five sit at 0% (one of
them on a single oligomer), and only 30 of 79 exons have five or more oligomers
from three or more sources [C]. Do not revive it. **Correction: those five
zeros are withdrawn** — re-running on the corpus the source audit leaves
behind, every valued row for all five exons is a censored "No skipping" table
cell, so after correction no exon has a peak of 0% at all
([docs/corrected-corpus-rerun.md](corrected-corpus-rerun.md)). Measurement
count moves from −0.127 to +0.032 in the same re-run, flipping sign; both are
nothing, and it should not be quoted in either direction. The headline +0.331
is unchanged by that re-run, to three decimal places.

**Exon-level splice-site strength looked real and collapsed.** −0.27 raw, −0.12
given exon number, sign-flipped on the better-measured half [C]. Not used. Do
not reopen it without a protocol-matched panel.

**The intron-kinetics result does not replicate.** Goossens / Aartsma-Rus 2023
report that an out-of-frame exon whose upstream intron is removed late skips
better [S]. We could not replicate it in either direction: their own figure
classes agree in direction on three exons a side with no power, pooling their
full exon set **reverses** it, and our intron-length proxy flips sign on the
better-measured half because long introns flank the deletion hotspot where the
measurements are [C]. **Do not quote this as support either way.** Two other
findings in the same paper *do* corroborate us independently — 5′-proximal
oligos skip better, and their design filter landed on GC 40–60%.

**The generator cannot express the designs that are currently winning.** It emits
single contiguous windows. Meanwhile [S]: a BioMarin/VICO matched comparison put
chemistry on the eteplirsen exon 51 site at 15×, an alternative site at 65×, and
**one AON hitting both sites at 100×**; brogidirsen is two linked 12-mers;
eSkip2 validates with dual 24-mers of two 12-nt segments; the 5D-ASO design
appends an 8-nt tail that decoys the exon's own donor from U1. Paired-site
generation is the cheapest real upgrade available and it ranks with the features
we already have.

**Four things it cannot do at all.** Rank one exon against another. Predict
duplication stoichiometry — whether an ASO skips one copy of a duplicated exon
or both, which is frame-determining and has gone both ways in published cases
[S]. Model PMO chemistry, for which no nearest-neighbour parameters exist,
although all four approved drugs are PMO. Say anything about delivery.

---

## 7. What the deliverable actually is

A **site, under an assumed chemistry**. Not a molecule.

The evidence for that framing is a gap of roughly an order of magnitude [S].
EXPLORE44 (del-zota / AOC 1044, an antibody–oligo conjugate carrying an exon 44
PMO) reported 36.6% skipping at 5 mg/kg and 43.4% at 10 mg/kg, with dystrophin
at about 25% of normal, n = 19, against placebo at 1.6%. Approved **naked** PMOs
sit at roughly 1% dystrophin. Same oligo chemistry, around 25× the protein, from
delivery alone. BMN 351 corroborates it; a conjugate toxicity study inverts it,
with high in-vitro skipping and systemic immune reactions up to death in vivo.

So the honest statement of what this repository produces is: *given that you have
solved delivery and chosen a chemistry, here are the twenty bases most worth
aiming at inside this exon, ranked ordinally, with the evidence density behind
that ranking made visible.* Site selection is a real contribution and it is the
smaller of the two problems.

Two further constraints on what can be claimed [S]:

- Our bare sequences are probably unpatentable by anyone. UWA's 2004 family
  discloses oligos across exons 19–40 without claiming most of them, and no
  granted patent claims an in-silico method for predicting exon-skipping ASOs.
  A defensible position has to sit in chemistry, conjugate, indication or
  dosing. That is desk research, not an FTO opinion.
- UWA-style claims read on any 20–50 nt oligo sharing **≥17 consecutive
  nucleotides** with a named sequence, same chemistry, same exon. Novel
  coordinates are not a defence; overlap arithmetic is. That is buildable as a
  repo filter once a claimed-sequence corpus exists, and it is not built yet.

---

## 8. What would settle the open questions

In order of value per unit of effort.

**1. The Goossens / Aartsma-Rus 153-PMO panel.** *RNA Biology* 20:1,
PMC10481881: 153 PMOs across 24 DMD exons, deliberately matched for length, GC,
Tm and secondary structure, in human muscle cells, **one lab, one protocol** [S].
It is the only cross-exon dataset in existence without the patent-source
confound, and the paper offers the raw data on request to the corresponding
author at LUMC. It would arbitrate all three rankers at once, test the five
designability rules out of sample, and settle the intron-kinetics replication.
Nothing else available comes close to this ratio. It needs the project owner to
send one email.

**2. A protocol-matched wet-lab panel on our own leads.** Twenty candidates per
exon is a panel, not a decision. The first experiment does not need a patient
cell line. Note the scale mismatch flagged in [§4.6](#46-what-is-simply-unknown):
the ddPCR assay the CRO specification calls for will not be on the training
data's gel-densitometry scale, and the specification needs a **time course** or
the cross-exon comparison is biased from the start.

**3. The eSkip-Finder NI-score hexamer dictionary and folding parameters.** Two
of their published features cannot be reimplemented — one needs a hexamer table
from a 2006 paper we do not have, the other is never defined in the paper. Both
are flagged in code rather than quietly skipped. An email asking for exactly
these is drafted and pending.

**4. MFASS (GEO GSE120695).** 27,733 exonic variants with measured
inclusion outcomes, public and never pulled [S]. It tests the ESE/ESS term
rather than the pipeline — a variant effect is not an ASO effect — but it is
free and it is large.

**5. Paired-site candidate generation.** Cheap, ranks with the features we
already have, and it is where the field has moved ([§6](#6-where-the-model-is-wrong)).

What will *not* help: more modelling on the existing corpus. The constraint is
not the model class. It is that one curation of patent-reported numbers cannot
yield an absolute scale, and no amount of fitting changes that.

---

## 9. Reproducing every figure in this report

All five summary figures and all 79 exon maps rebuild from committed data alone:

```bash
pip install -e ".[dev,figures]"
python scripts/build_reference.py     # NM_004006 transcript, exon lengths
python scripts/build_sequences.py     # NG_012232 genomic sequence and spans
python scripts/build_figures.py       # docs/figures/*.svg and docs/figures/exons/*.svg
```

`--only summary` and `--only exon-maps` build one group; `--exon 35 --exon 45`
restricts the maps. The whole set takes about 12 seconds.

Regenerating the ranked candidates behind the bottom panels (about 80 seconds
for all 79 exons):

```bash
python scripts/rank_all_exons.py --top 25
```

Rebuilding the derived measurement tables behind the top panels and Figures 2–5
additionally needs the eSkip-Finder export, which is **not** in this repository
(see [`eskip-data.md`](eskip-data.md)). Given a directory holding
`eskip_measurements.tsv` and `eskip_sequence_features.tsv`:

```bash
python scripts/build_measurement_sites.py --measurements DIR
python scripts/build_eskip_exon_counts.py DIR/eskip_measurements.tsv
```

The outputs of those two scripts are committed, which is why everything above
reproduces without them.

---

## Related documents

- [`SYNTHESIS.md`](SYNTHESIS.md) — the topline findings, including every negative result
- [`data-provenance.md`](data-provenance.md) — where every number comes from, source by source
- [`exon-prioritization.md`](exon-prioritization.md) — which exon to target, and why
- [`exon-priority-table.md`](exon-priority-table.md) — the joined per-exon table and its rules
- [`exon-skippability.md`](exon-skippability.md) — the cross-exon designability ranking
- [`eskip-data.md`](eskip-data.md) — the measurement database, its licence position and its defects
- [`literature-and-patent-sweep.md`](literature-and-patent-sweep.md) — the December 2026 field sweep
- [`fto-duplication-exons.md`](fto-duplication-exons.md) — the patent landscape for duplication exons
- [`cro-playbook.md`](cro-playbook.md) — what testing this costs and who can run it
