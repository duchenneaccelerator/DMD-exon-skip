# Where this project's data comes from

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

Every number, sequence and claim in this repository traces back to one of 23 sources.
This document is the report over them. The machine-generated tables behind it are:

| File | What it holds | Rebuild with |
|---|---|---|
| `data/provenance/sources.tsv` | one row per source: what it is, who produced it, citation, access route, licence, record count, assay, cell system, delivery, concentration, what the number means, key limitation | `python scripts/build_provenance.py` |
| `data/predictions/measurement_provenance.tsv` | one row per *document* behind the eSkip-Finder measurements: 105 patent filings and papers, each with its counts, exons, chemistries, delivery, cell types, concentration range and summary statistics | `python scripts/describe_measurement_provenance.py --measurements DIR` |

`build_provenance.py` takes `--check`, which fails if the committed table has drifted from
what is on disk; `describe_measurement_provenance.py` needs the export, which is not in git,
and also prints the filtering chain from the raw export down to the rows the calibration
uses. Record counts in `sources.tsv` are recomputed from the files themselves on every run,
so the table cannot quietly go stale; counts for the two files that are deliberately not in
git (the eSkip export and the 2.2 Mb genomic FASTA) fall back to the recorded value and are
tagged as such.

Every number below is tagged **sourced** (read from a document), **computed** (calculated
here from data we hold) or **estimate** (inferred, with the inference stated).

Standing rules this respects: the eSkip-Finder export was obtained by the project owner
through the site's own export button as a human user and was never scraped; its raw rows stay
in `/mnt/project-files` and out of this repository; Leiden LOVD is excluded entirely because
its terms prohibit systematic use. `data/predictions/measurement_provenance.tsv` contains only aggregate
statistics and public bibliographic metadata — no oligo sequence and no individual measurement.

---

## 1. The shape of the evidence base

**computed.** Of 23 sources, 9 contribute data we hold, 3 are software, and 11 are documents
read for a claim rather than for rows. Of the 9 that contribute data, exactly **one** carries
measured skipping efficiency: the eSkip-Finder export. Everything else is reference sequence,
annotation, prevalence, a motif table from a different gene, or our own derived output.

That is the single most important fact in this report. **The project's entire quantitative
model of what makes an ASO work rests on one curated database**, and that database is a
curation of numbers reported in other people's patent filings.

| Layer | Source | Independent of eSkip? |
|---|---|---|
| Which exon to target | UMD-DMD prevalence (Leckie 2024) | yes |
| Exon coordinates and reading frame | RefSeq NM_004006, NG_012232.1 | yes |
| Whether a window is designable | GC, homopolymer, self-structure filters | yes (sequence only) |
| **Which window inside an exon is best** | **eSkip-Finder export** | **no** |
| Whether the pipeline's coordinates are right | the four approved drugs | yes |
| Whether accessibility matters | eSkip-Finder export + OligoWalk benchmark | partly |

---

## 2. The eSkip-Finder corpus, in detail

**What one row is.** One reported value of "Skip[%]" from one document, for one oligo, under
one stated condition. A dose series is several rows for the same molecule, so the table must
never be deduplicated on oligo id.

**sourced/computed.** 9,064 exported rows; 5,021 pass the usability filter. The 4,043 excluded
break down as: no standard type recorded 1,624; value not numeric 781; non-nucleotide
characters in the sequence 551; no single identifiable target exon 459; the value is not a
percent-skipping figure 331; cocktail of several oligos 260; in vivo 28; linked oligo 9. The
usable set is 1,269 unique oligomers over 77 exons.

**Assay — the honest answer is that it is not recorded.** The export has no assay column.
*Estimate, from reading the underlying document types:* the overwhelming majority are nested or
semi-quantitative RT-PCR read from gel images with densitometry, which is the standard method
in this literature and in these patent filings. **ddPCR and RNA-seq are not in evidence
anywhere in the corpus.** This matters because the project's CRO specification recommends
ddPCR, so our planned measurements will not be on the same scale as our training data.

A corroborating signal, **computed**: 155 values in the corpus are exactly 25.0 or 30.0, mostly
from two sources, despite carrying the curator's confidence flag of 1. Those are figures read
off a chart, not numbers taken from a table.

**Cell systems, computed over usable rows:** RD rhabdomyosarcoma cells 2,567 rows; healthy
primary human myoblasts and myotubes roughly 1,900; DMD patient-derived lines roughly 200.
A further 64 rows are H2K *mdx* **mouse** cells, named `DmdE23D(...)`, yet carry
`species=human` — the export's species field is unreliable and was corrected to 'human'
uniformly during cleaning.

**Delivery, computed:** transfection 2,000, electroporation 1,828, unspecified 1,064, naked 129.

**Concentration, computed:** 0 to 40 µM as recorded. 2,528 of the 4,492 rows carrying a value
lie between 1 and 10 µM. 529 usable rows carry no concentration at all, and some carry a
literal 0 whose meaning is not stated anywhere.

**The export arrives silently corrupted.** 133 of the 9,064 rows carry a stray empty field at
an inconsistent position (seen at indices 5 and 28), which shifts every later column:
assignees land in the figure column, figure labels in the confidence column. One row splits
into 34 fields from unescaped quotes. `scripts/eskip_export.py` repairs both by anchor
validation. Before repair the species field held 'None' values and the confidence field held
'15C' and 'Figure 2a'. Anyone re-exporting this database must repair it the same way.

### 2.1 Who actually produced these numbers

**computed, from `data/predictions/measurement_provenance.tsv`.** 105 source documents: 97 patent filings
or families, 7 journal articles, 1 unattributed. Ten documents supply 49% of all exported rows and 56% of the
usable measurements — say which denominator you mean. By assignee:

| Assignee | Usable rows |
|---|---|
| Nippon Shinyaku (with NCNP) | 1,765 |
| Sarepta / AVI BioPharma | 1,064 |
| no assignee recorded (mostly journal articles) | 752 |
| University of Western Australia | 543 |
| Charlotte-Mecklenburg Hospital Authority | 217 |
| Leiden / Academisch Ziekenhuis | 203 |
| BioMarin | 117 |
| University of Alberta | 145 |
| Prosensa | 93 |
| Avidity Biosciences | 63 |

Two commercial rivals supply more than half the corpus. They are the same two parties who
litigated *Nippon Shinyaku v. Sarepta* to a $115.2 M verdict in December 2024.

### 2.2 The source effect, measured

**computed.** Golodirsen — one molecule, one fixed sequence — appears 54 times in the corpus:

| Reported by | n | Range (% skipping) |
|---|---|---|
| Sarepta, US/2014/315977 (its own originating filing) | 4 | 59.90 – 90.50 |
| Nippon Shinyaku, JP/6867636 and JP/2018/027083 | 7 | 73.34 – 87.42 |
| Prosensa, WO/2013/112053 | 3 | 12.86 – 35.95 |
| Sarepta, US/2018/271993 (where it is a comparator) | 12 | 0.80 – 26.50 |
| Sarepta, US/2020/0377886 (where it is a comparator) | 24 | 1.21 – 26.26 |
| BioMarin, JP/2019/522972 | 4 | 0.06 – 0.21 |

A spread of nearly four orders of magnitude for the same twenty-five bases, larger than every
sequence feature we have measured put together. There is a pattern inside Sarepta's own filings
— 60–90% when the molecule is the invention, 1–26% when it is the thing being beaten — and an
earlier version of this document called that an **authorship** effect. **That reading is
withdrawn.** The same flip is a difference in conditions: the high value is a PMO electroporated
into RD cells at 25 µM, the low one free uptake into healthy myoblasts. Which document a row
came from and what conditions it records absorb the *same* 0.250 of the variance in logit
Skip[%] and cannot be separated, so the honest claim is narrower: **compare nothing across
filings.** See [eskip-source-audit.md](eskip-source-audit.md).

This is why the fitted model has a negative R² on held-out exons, and why no amount of further
modelling on this corpus will fix it. There is no stable absolute scale to learn.

### 2.3 Coverage is wildly uneven

**computed.** Four exons — 44, 45, 53 and 51 — hold 68% of all usable measurements
(1,036 / 1,024 / 746 / 632). They are the four commercial targets. Meanwhile:

- 46 of the 77 covered exons have fewer than ten measurements.
- 10 exons are covered by a single source document, so their numbers carry that source's
  offset with no way to see it.
- **Exon 35, our lead exon, has 5 measurements from 2 documents. Exon 34, the co-lead, has 9
  from 2.** Exon 55, our blind-validation exon, has 322 from 10.

Effort, not biology, drives those counts, which is why "best observed skipping per exon" is
not a measure of how skippable an exon is, and why no cross-exon ranking can be built from
this corpus.

---

## 3. What may be compared with what

The corpus supports comparison at three tiers, and breaks at the fourth.

**Tier 1 — within a block. Reliable.** A *block* is a set of measurements in which everything
except the oligo sequence is held fixed: same source document, same target exon, same
chemistry, same concentration, same delivery method, same cell type. Inside a block the only
thing that varies is which twenty-odd bases the oligo covers, so a difference in skipping is
attributable to the sequence. **computed:** blocking on source + exon + chemistry +
concentration + delivery + cell type yields 856 blocks, of which 534 contain two or more
measurements, covering 4,699 of the 5,021 usable rows. Adding oligo length to the block key —
which is necessary whenever a length-scaling feature is involved — tightens this to 1,886
blocks, 773 of them with two or more rows, covering 3,908 rows. Blocks of size one carry no
within-block information and drop out of any paired comparison, which is where the reductions
in the feature analyses come from. Nothing is being discarded for being inconvenient; a block
of one has nothing to compare against.

**Tier 2 — within an exon, across blocks. Usable, ordinally.** Ranking windows inside one exon
transfers to held-out exons at Spearman +0.331. This is what the lead sequences rest on.

**Tier 3 — across exons, same source. Weak.** Ten exons have only one source; most have two or
three. Any cross-exon statement is a statement about which companies filed which patents.

**Tier 4 — absolute percentages, across sources. Does not work.** See §2.2. Treat every
predicted "percent skipping" from anyone, including eSkip-Finder's own web output, as ordinal.

**Across data sources entirely — does not work, and is not attempted.** The ESRseq hexamer
scores were measured in a reporter minigene in a non-muscle cell line in a different gene; the
UMD-DMD percentages are patient counts; the approved-drug figures are dystrophin protein as a
percentage of normal in a human muscle biopsy. **Skip[%] in a transfected RD cell and
dystrophin-percent-of-normal in a patient are different quantities, and the gap between them is
where most of the field's disappointment lives**: approved naked PMOs achieve ~1% dystrophin
despite respectable in-vitro skipping, while a conjugated exon 44 PMO reaches ~25%.

---

## 4. Where each conclusion actually rests

| Conclusion | Rests on | Strength |
|---|---|---|
| Position from the acceptor is the strongest single feature | eSkip corpus, 225 matched blocks, 2,762 measurements; monotonic 17.3 → 1.2% across quintiles | strong *within* the corpus; partly confounded because the field targets acceptor regions by convention, so two thirds of measurements sit in the first 40% of their exon |
| GC content predicts skipping (ρ ≈ 0.26) | eSkip corpus, 2,459 measurements in 229 length-matched blocks | strong within corpus |
| Folding accessibility does **not** | four independent measurements, three tools, three datasets; OligoWalk benchmark over 8,570 windows is independent of eSkip | **the best-supported finding in the project**, because it was reproduced across independent data and tools |
| PMO gains ~0.77 points per nt, 2'-OMe gains nothing | eSkip corpus, 89 and 51 matched blocks | moderate; contradicts both published rules from the same lab, and no 2024-26 paper retests it |
| Ranking transfers but calibration does not | eSkip corpus, held out by exon | strong, and independently echoed by eSkip2's own benchmark |
| The exon 55 blind test | 322 measurements from 10 sources, all removed from training | the best external check we have — but a *consistency* check, not a prospective prediction, because the feature set was built knowing which features eSkip-Finder's own selection chose |
| Which exon to target first | UMD-DMD (Leckie 2024, N=1,717), frame arithmetic from RefSeq | independent of all skipping data, and the most solid layer in the project |
| The lead sequences `H35A(+93+112)` and `H34A(+37+56)` | a model fitted on 5,021 measurements, applied to exons holding **5 and 9 measurements respectively** | **this is the weakest link.** The ranking method is validated; the exons it is applied to are nearly unmeasured |
| Delivery outweighs site choice ~10x | cross-trial comparison, EXPLORE44 vs approved PMOs | **estimate** — different trials, patients and endpoints, not one experiment |

---

## 5. What is unknown, stated rather than filled

- **The assay behind almost every number.** Not a field in the export. Inferred as RT-PCR with
  densitometry; not verifiable per row.
- **What "Skip[%]" was normalised against** in each document — skipped band over total, over
  unskipped, or over a housekeeping control. Not recorded, and it differs between labs.
- **Time point after delivery.** Never recorded. Splicing rescue lags true rescue, and the lag
  differs per exon, so this is a real unmeasured confound.
- **529 usable rows have no concentration**, and some carry a literal 0.
- **The curator's confidence flag** marks 93.4% of usable rows as confident, including the
  rounded figure-read values, so it does not separate table-read from figure-read numbers.
- **Patent family structure.** 97 patent sources collapse to an unknown smaller number of
  distinct specifications; family members are not resolved, so per-source offsets may be
  double-counted across continuations of one filing.
- **The eSkip-Finder NI-score hexamer dictionary** (Stadler 2006) and the exact
  ViennaRNA/RNAstructure invocations behind their accessibility terms. Two of their published
  features therefore cannot be reimplemented, and are flagged in code rather than quietly
  skipped. An email asking the authors is drafted and awaiting the project owner.
- **The published eSkip-Finder model's own training set** was 7 DMD exons for PMO and 5 for
  2'-OMe. Exon 51 contributed four PMO values and no 2'-OMe values. Everything outside those
  exons — which is everything we care about — is extrapolation.

## 6. The three datasets we do not have, in order of value

1. **Goossens / Aartsma-Rus 2023, 153 PMOs across 24 exons** (RNA Biology, PMC10481881). One
   lab, one protocol, matched for length, GC, Tm and folding. **The only cross-exon dataset in
   existence without the patent-source confound.** The paper offers the raw data on request.
   It would settle which of the project's three disagreeing rankers is right. We attempted to
   replicate its intron-kinetics claim from the published summary figures and failed in both
   directions — which is itself a reason to want the rows.
2. **MFASS, 27,733 exonic variants** (Cheung 2019, GEO GSE120695). Public, downloadable, never
   pulled. Tests the ESE/ESS feature, not the pipeline — a variant effect is not an ASO effect.
3. **The eSkip-Finder per-ASO records with assay metadata.** The supplement does not contain
   them; they exist only behind the website. The export we hold is the database, but without
   the per-row provenance the curators themselves have.

---

## 7. How to use these tables

Before quoting any number out of this project, look up its source row and carry its
`key_limitation` with it. Two rules follow directly from the table:

- A within-exon rank is supported. "Ranks 3rd of 215 windows in exon 45" is a defensible
  sentence. "Will give 40% skipping" is not, and no further modelling on this corpus will make
  it one.
- Before trusting a model output for an exon, check the **support**, not just the score. Look
  up that exon in `measurement_provenance.tsv` and count the measurements and the distinct documents
  behind them. The model is most confident precisely where it has least evidence — which is how
  it came to promote wholly intronic windows, backed by three measurements from two molecules
  both reading zero, to the top of every exon.

## Audit of the sources themselves (December 2026)

This document says where the numbers come from. A follow-up,
**[docs/eskip-source-audit.md](eskip-source-audit.md)**, went back to the
original filings and asked whether the numbers say what the filings say. It
revises headline finding 1, identifies 100 usable rows that are not human DMD,
530 that are a categorical "No skipping" rendered as a measured 0.00%, and 517
that are the same measurement counted twice across one patent family.
