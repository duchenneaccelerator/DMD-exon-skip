# DMD exon skipping: what we found

A topline synthesis across four workstreams, 18 December 2026.

Tags: **[S]** sourced from literature or patents · **[C]** computed in this
repository · **[E]** estimate with stated assumptions.

Where each of these numbers comes from, what assay produced it, and which numbers
may be compared with which: **[docs/data-provenance.md](data-provenance.md)**, over
the machine-generated tables in `data/provenance/`.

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

**The honest state of things: we have a shortlist worth testing, not a
predictor worth trusting.** Every negative result below is kept intact,
because most of them cost us a feature we expected to work.

---

## The five findings that should change your mind

### 1. Reported skipping efficiency depends more on the assay than on the sequence [S][C]

> **Revised December 2026 after reading the original filings.** This finding
> used to read "depends more on who filed the patent". That attribution does
> not survive the audit — see **[docs/eskip-source-audit.md](eskip-source-audit.md)**.

Golodirsen appears 54 times in the eSkip-Finder database and is reported
anywhere from **0.06% to 90.5%** skipping. But the extremes are not the same
experiment. Sarepta's 90.5% is a **PMO** in **RD cells** at **25 µM**;
BioMarin's 0.06% is a **2'OMe** in **immortalised myoblasts** at **0.8 µM**.
Different molecule class, different cells, a 30-fold dose gap — all of it
recorded in the export itself.

Within exon, across 5,021 usable rows, the reporting document absorbs 0.250 of
the variance in logit Skip[%] and the recorded conditions (chemistry, delivery,
cell type) absorb **the same** 0.250; each adds only ~0.03 over the other. The
two are collinear to the point of being interchangeable, because nearly every
document uses one chemistry in one cell type. **The data cannot tell
"who filed it" apart from "what they did", and we should stop claiming it can.**

The top end of that Golodirsen range is worse than confounded: the four values
59.9–90.5% are attributed to a sequence US 2014/0315977 A1 never reports
testing. Golodirsen's 25-mer is SEQ ID NO: 14 there, and SEQ ID NO: 14 appears
only in the claims — not in Example 1's panel, not in any figure legend.

The practical consequence is unchanged and still the operative rule:
**published skipping percentages are not comparable across papers or patents,
and should not be used to rank molecules from different filings against each
other.** Everything downstream in this repo blocks on
`(source, exon, chemistry, length)` and correlates within blocks for this
reason. What has changed is why: it is the assay, not the author.

### 2. Thermodynamic accessibility does not predict skipping [C]

This was the expected core of the pipeline, and it is worth nothing.

| What was tested | Against | Result |
|---|---|---|
| OligoWalk `break_target` | "was it patented", 8,570 windows | 31st percentile (**worse than random**) |
| OligoWalk `break_target` | measured skipping, 565 measurements / 58 groups | **rho +0.000** |
| ViennaRNA opening energy | measured skipping, 3,754 measurements / 118 blocks | **rho +0.003** |
| ViennaRNA opening energy | fitted model, held-out exons, 31 features | **+0.019, 8th of 31** |

Four independent measurements across three tools, three datasets and three
teams, including one fitted model with held-out exons. The same answer every
time: zero. It is not that accessibility is weak — it is flat.

A first pass using "was this sequence patented?" as the label had already
shown known-good ASOs sitting at the *31st* percentile of openability, worse
than random. Re-testing against real measured percentages confirmed the
negative rather than dissolving it.

What looked like a thermodynamic signal was base composition. OligoWalk's
duplex term correlates with GC content at **-0.993** [S]; our independent
ViennaRNA duplex term at **-0.992** [C]. OligoWalk's headline score (+0.266)
does not beat plain GC content (+0.270) while costing about a minute of
compute per exon.

**Recommendation: drop RNA folding from the scoring path.** Done — scoring
runs without it, and the cost falls from minutes to under a second per exon.

A correction worth preserving: an earlier framing called the duplex signal
"GC content in disguise", implying it was empty. The first half is right and
the second is wrong. GC genuinely predicts skipping (rho +0.258 across 2,459
length-matched measurements). GC is one of the better cheap features we have,
not a confound to strip out. It is the *folding computation* that adds
nothing on top of it.

### 3. Oligo length is a floor, not an optimum, and only for PMO [S/C]

Within matched conditions, PMO skipping rises about **+0.77 percentage points
per nucleotide**, with efficiency collapsing below roughly 20 nt. For 2'-OMe
the length effect is **zero**.

This contradicts both published design rules from the same lab. It also means
length is chemistry-specific: a single pooled length term adds noise to half
the data.

It bites on method too. Our first genome-wide run ranked a pooled set of
20/25/30-mers on raw summed features and returned 30-mers in **all** of the
top 30 slots, dropping golodirsen from 2nd to 65th, because both features
scale with length. Scoring now ranks within length groups, so it answers
"which site?" and leaves "how long?" as a separate decision — for PMO, longer,
subject to manufacturing.

### 4. Position within the exon predicts skipping [C]

ASOs nearer the **acceptor** (exon 5' end) work better: rho **-0.251** across
225 matched groups and 2,762 measurements, with the opposite sign in only 32%
of groups. Median skipping by position quintile falls monotonically:

**17.3% → 13.7% → 8.1% → 6.0% → 1.2%**

A fourteen-fold gradient across the exon.

Crossing an exon–intron boundary is exactly neutral (rho +0.000), so intronic
windows should be **allowed but not rewarded**. They must be allowed:
casimersen binds across the intron 44 acceptor junction and an exon-only scan
cannot propose it at all.

Caveat to carry: the field targets acceptor regions by convention, and 2,603
of 3,747 measurements sit in the first 40% of their exon. Part of this may be
search effort rather than biology. The within-group design and the monotonic
gradient argue against that being all of it.

### 4b. Ranking transfers; calibration does not [C]

A fitted model on the eSkip-Finder measurements returns **negative R² on
absolute Skip[%] for every feature set tried**, on held-out exons. The source
confound is large enough that no absolute scale exists to predict.

Within-panel rank correlation, by contrast, does transfer: +0.271 for an
eSkip-Finder reimplementation alone, rising to **+0.331** once ESE features
are added, with `ese_sum` ranking second of 31 features by permutation
importance behind only distance-from-donor.

The operational rule: **a score here is ordinal and must never be quoted as a
predicted percentage.** "This site ranks 3rd of 215 in exon 45" is supported.
"This site will give 40% skipping" is not, and no amount of further modelling
on this data will make it so.

Out-of-sample sanity check: with all 322 of exon 55's measurements held out of
training, the top candidate at each of five lengths lands on the site where
all six best-measured published oligomers start [C]. Read that as evidence the
ranking transfers to an unseen exon, **not** that we would have found the site
before the field did — the feature set was built knowing which features
eSkip-Finder's own selection chose, and that selection was informed by the
same literature.

### 5. The clinical ordering is not the obvious one [C/S/E]

The strategy that falls out of the frame map is **not** the umbrella trials we
started from.

| Programme | Share of all DMD | US patients [E] | ASOs needed |
|---|---|---|---|
| **In-frame rod platform** (20 exons, 24–47) | **5.37%** | 430–640 | 1 per patient |
| **Duplications** (exons 2, 6&7, 8) | **4.77%** | 380–570 | 1 per patient |
| Umbrella 17–22 | 2.6% | — | 2 per patient |
| Umbrella 54–59 | 1.9% | — | 2 per patient |
| Run 65–70 | largest | — | deferred |

All 40 in-frame exons together are 36.3% of small lesions, about **9.8% of all
DMD** [C/S] — the same order as the entire exon 51 franchise, reachable one
ASO at a time. The 20 that sit in R7–R18 (exons 24–47), the stretch often
asymptomatic when deleted [S], beat either umbrella on patient numbers while
needing one ASO rather than two and avoiding the combination-approval burden
entirely. The catch is that it is 20 products under a master protocol rather
than one trial — a platform, not an umbrella.

**Duplications deserve more attention than they get.** The mechanism is the
easiest in the gene: skip one copy and you get *full-length wild-type*
dystrophin, with no truncation and no domain argument. It is already proven in
humans with already-approved drugs — casimersen and golodirsen in 3 patients
with exon 45/53 duplications over 48 weeks took dystrophin from 0.94% to 5.1%
of normal and positive fibres from 14% to 50% [S, Nicolau 2024,
doi:10.3233/JND-230107] — higher than these same PMOs reach in deletion
patients, which is what the mechanism predicts.

The risk moves rather than vanishes: an ASO cannot tell the two copies apart
and may skip both, which is frame-disrupting. An exon 44 duplication did
exactly that and needed exon 43 co-skipped; exon 45 did not; a 52–62
multi-exon duplication failed outright [S, Aartsma-Rus 2007]. **Our pipeline
cannot predict this** — it ranks binding sites, not splicing stoichiometry.

Exon 2 is already taken (scAAV9.U7.ACCA, Nationwide Children's, Phase 1/2) [S].
A patent landscape review has since been done — see
[`docs/fto-duplication-exons.md`](fto-duplication-exons.md). In short: exon 2 is
blocked for the AAV/U7 route by three granted Nationwide Children's patents, the
latest running to 2034 [S]; exons 6 and 7 have no granted claim to skipping them
that I could find [S]; exon 8 is crowded, with one UWA patent live to 2031 on a
specific site [S]. It is a landscape review, not legal advice, and it cannot see
applications filed in the last 18 months.

**Proof of principle: exon 35**, the largest member of the in-frame platform,
with exon 34 a genuine co-lead and exon 23 third on design slack. Pass rate —
an absolute sequence filter, and so cross-exon valid in a way the scores are
not — runs 34 at 89%, 35 at 88%, 23 at 72% with junction windows, and
99/94/89% exonic-only. Same ordering under both scopes.

**Lead sequences to test first** [C], both out-of-sample, verified against
this repo's own reference:

| exon | site | nt | sequence 5'->3' |
|---|---|---|---|
| 35 | `H35A(+93+112)` | 20 | `GTTTATCTTCCACCAACGTC` |
| 35 | `H35A(+81+110)` | 30 | `TTATCTTCCACCAACGTCTCCTTCTTGCCC` |
| 35 | `H35A(+19+48)` | 30 | `GATACTCTTCAGGTGCACCTTCTGTTTCTC` |
| 34 | `H34A(+37+56)` | 20 | `CGCATCTTACGGGACAATTT` |

Each was derived twice, independently, from this repo's reference and from the
prioritization thread's, and agrees character for character.

**Exon 35 keeps two genuinely independent sites** — `H35A(+81+110)` and
`H35A(+19+48)`, 32 nt apart and non-overlapping — which is the operationally
useful form of design slack: a real fallback, not a shifted window on the same
site. **Exon 34 does not.** Its lead `H34A(+37+56)` overlaps what had looked
like a separate second site by 14 nt, so that exon offers one region, not two.
Exon 34 remains a co-lead on pass rate and is weaker on site independence.

> **Walked back, December 2026, by the common-variant filter.** `H35A(+19+48)`
> covers **rs61733574** at exon 35 position +33, allele frequency 0.0039 in
> gnomAD `gnomad_r4`. One ASO goes to every patient, so a polymorphic site is
> a mismatched oligo for some of them. Exon 35's fallback is therefore
> **`H35A(+81+110)` only**, which overlaps the lead — the same shape of
> problem exon 34 already had. Both leads and all four approved drugs are
> themselves clear. The pass rates quoted just above (34 at 89%, 35 at 88%,
> 23 at 72%) are **pre-filter**: with it they are **34 at 89.3%, 35 at 69.5%,
> 23 at 53.4%**, which reverses the ordering of the two lead exons. See
> [`docs/variant-filter.md`](variant-filter.md).

**Corrections to the earlier arithmetic [E]:** rare exons are 0.05–1.8% of
DMD, not >2%. The 450-patient figure implies a 15,000 US denominator; at a
more defensible 8,000–12,000 it is 240–360. Sarepta's PMO franchise (~$1.0B/yr
across ~28% of DMD) implies roughly **$105M** for a 3% target, not $150–300M.
Exon 8 has zero small-lesion applicability [S] and belongs in the duplication
programme, not the deletion one.

---

## What predicts skipping, and how much

All measured the same way: Spearman rho against real measured skipping
percentages, within groups matched on source, chemistry, exon and length.

| Feature | rho | Cost |
|---|---|---|
| GC content | 0.223–0.258 | free |
| Oligo length (PMO only; 0 for 2'-OMe) | 0.258 | free |
| Position from acceptor | 0.178–0.251 | free |
| ESE content (ESRseq hexamers) | 0.254 | free |
| ESE given GC (partial) | 0.177–0.348 | free |
| **Combined rank sum (ESE + binding + position)** | **0.331** | seconds |
| Fitted model, held-out exons, with ESE | **0.331** | minutes to train |
| RNA folding accessibility | **0.000–0.019** | ~1 min/exon |
| Pangolin splice-site probability | **-0.005** | ~2 s/exon |
| phyloP100way conservation | **+0.053** (**-0.004** given ESE) | one UCSC call |

**Where you bind beats what you bind.** In the fitted model, distance from the
donor and from the acceptor rank first and fifth of 31 features. The
thermodynamics of the duplex matter less than the position of the site.

The honest framing is **two semi-independent axes plus one chemistry-specific
term**, not four comparable features:

- **Content** — GC and ESE, overlapping. The ESRseq table carries real GC
  loading: corr(hexamer GC, ESRseq) = +0.47, and enhancer hexamers average
  0.609 GC against 0.422 for silencers. But ESE is not GC renamed. Controlling
  for GC, ESE falls only from +0.385 to +0.348; controlling for ESE, GC falls
  further, from +0.344 to +0.250. The asymmetry suggests part of GC's value
  runs *through* ESE content, which fits SR proteins binding purine- and
  GC-rich enhancers.
- **Position** — largely independent of content (GC vs position +0.200).
- **Length** — PMO only, zero for 2'-OMe.
- **Accessibility** — nothing.

A caution on combining them: equal-weight rank sums are not automatically
better. Adding length or ESE to a GC+position sum makes it slightly *worse*
(+0.401 and +0.400 against +0.436), almost certainly because equal weighting
pools chemistries for a chemistry-specific term and double-counts what GC
already carries. Our combined score does gain from each term it includes
(0.254 → 0.299 → 0.331), but a fitted, chemistry-aware model should beat any
hand-weighted sum.

### Pangolin: a worked example of overfitting to n=4

Splice-site probability looked valuable on the four-approved-drug benchmark.
It moved casimersen from the 7.4th percentile to the 1.4th by correctly
identifying it as acceptor-spanning, and lifted the mean from 20.6% to 16.6%.

Against 3,754 real measurements it scores **-0.005**.

Four labels was never enough to choose a feature on, and this is what that
looks like in practice. It is also why nothing in the scoring function is
fitted: with the labels we had, any weighting would have been overfitting in
the open.

---

## What exists now

**No installable, open-source, exon-skipping-specific predictor exists** [S].
eSkip-Finder (Yokota lab, NAR 2021) is web-only with no released source, no
licence and a model last updated in 2020. Its successor eSkip2 (HyenaDNA-based,
bioRxiv May 2026) has a data repository holding only a README and one example.
That absence is why this repository builds its own pipeline from open parts
rather than cloning one.

The components that earned their place: **ViennaRNA** (features, though not
the scoring ones), **ESRseq hexamer scores** (Ke et al. 2011, vendored with
provenance), and the **DMD RefSeq references**. The components that did not:
**OligoWalk / RNAstructure folding**, **Pangolin**, and **SpliceAI** (archived
April 2026, non-commercial licence).

**The evidence base is now real.** 9,063 rows exported from eSkip-Finder,
cleaned to **5,021 usable measurements over 1,269 oligomers and 77 exons**,
with chemistry, concentration, cell line and source per row. That replaced a
four-drug benchmark, and the replacement overturned two conclusions the four
drugs supported.

Independent corroboration worth noting: two pipelines built from different
references and different folding engines produced the same drug ordering
(golodirsen and viltolarsen strong, casimersen strong, eteplirsen weak) and
the same accessibility null. Those are separate measurements, not one repeated.

---

## Two methodological traps worth naming

Both cost us real work, and both are easy to walk into again.

**Equal weighting is not free.** Adding a feature to a rank sum can make it
worse. GC + position scores +0.436; adding length drops it to +0.401 and
adding ESE to +0.400. Neither feature is worthless — length acts only on PMO
and is zero for 2'-OMe, so pooling chemistries adds noise to half the rows,
and ESE double-counts part of what GC carries. A fitted, chemistry-aware model
should beat any hand-weighted sum, and does.

**A model is most confident exactly where it is least informed.** Widening
candidate scope to include junction windows promoted wholly intronic windows
past the donor to the top of both lead exons — and the database says that is
miscalibration, not discovery. Wholly intronic windows are 97 rows from 30
oligomers at a median 2.9% skipping, against 12.7% for windows carrying six or
more exonic bases. Windows beginning past the donor have **three measurements
in the entire database**, both oligomers at 0% — while distance-from-donor is
the fitted model's single most important feature. A min/max range check does
not catch this, because the unobserved gap is interior to the observed range.
Check training density per region, not just whether a value is in range.

**Cross-exon claims move when the model moves.** Any statement comparing one
exon to another that is built on the score will change when the scoring
changes. Statements built on the design *filter* will not. This is not a
theoretical distinction — we watched it happen twice in one afternoon. The
scoring function changed underneath a running analysis on two separate
occasions, as folding and then splice terms were dropped, and the
passing-candidate counts came back identical for all 21 exons both times
while the rankings moved. Prefer filter-based claims for anything
strategic. Which exon to target is decided by prevalence, domain biology and
design slack — never by predicted efficiency, which is not comparable across
exons.

## Pipeline status

All 79 exons are scored and ranked (`data/predictions/`), about 80 seconds end
to end. All four approved drugs are located by reverse complement alone and
reproduce their published coordinate names exactly — eteplirsen
`H51A(+66+95)`, viltolarsen `H53A(+36+56)`, golodirsen `H53A(+36+60)`,
casimersen `H45A(-3+19)` — which validates the exon spans, orientation,
sense/antisense convention and exon-relative numbering in one go.

Casimersen ranks 8th of 1,067 candidates in exon 45 and golodirsen 18th of
1,247 in exon 53 [C] — generated into
`data/predictions/approved_drug_ranks.tsv` by `scripts/locate_approved_drugs.py`
rather than quoted, because the earlier hand-written pair (1 of 215, 14 of
1,003) was computed under an exon-only candidate scope and went stale when the
scan started searching into the introns, which it must do for casimersen to be
generated at all. **Eteplirsen ranks near the 64th percentile under every scheme tried**,
and that is probably correct rather than a failure: eteplirsen is the weakest
of the four clinically, with dystrophin restoration around 1% of normal and a
contested accelerated approval, and published exon 51 panels contain sequences
that beat it in vitro.

### What the pipeline cannot do

- Rank one exon against another. Scores are within-exon only.
- Predict duplication stoichiometry (whether both copies get skipped).
- Account for chemistry beyond ranking within it. There are no
  nearest-neighbour parameters for PMO, the chemistry of all four approved
  drugs.
- Predict anything about delivery, which is the actual bottleneck in the clinic.

---

## What to do next

1. **Finish the fitted model** (+0.331 and rising), with per-source offsets
   and chemistry-specific length terms, held out **by exon** — overlapping
   windows walking one exon make an ASO-level split leak badly. Report ranks,
   never percentages.
2. **Weight candidate generation toward the acceptor.** The 3' half of an exon
   returns roughly a seventh as much skipping.
3. **Test the shortlist.** The ranking is a hypothesis generator at rho ≈ 0.29.
   Twenty candidates per exon is a wet-lab panel, not a decision.
4. **Chase the eSkip2 dataset and weights** from the authors rather than
   waiting for publication. The eSkip2 preprint appeared in May 2026
   (bioRxiv 2026.05.05.722571); code, weights and curated data are still
   unreleased. See `docs/literature-and-patent-sweep.md`.
5. **Price the duplication programme properly.** It is the strongest
   mechanism, has human proof with approved drugs, and two of its three exons
   appear unclaimed.

---

## Later reading

A broad sweep of the literature and patent space, done in December 2026, is in
`docs/literature-and-patent-sweep.md`. Three things in it bear on the list
above: delivery format now outweighs site choice by roughly an order of
magnitude in vivo; paired-site and bipartite ASO designs beat single-site ones
by 65–100× in one matched comparison; and MFASS (GEO GSE120695) is a large
public splicing dataset we have not used.
