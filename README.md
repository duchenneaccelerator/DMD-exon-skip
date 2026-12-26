# DMD-exon-skip

In silico ranking of antisense oligonucleotide (ASO) target sites for exon
skipping in the human *DMD* gene, across all 79 exons, benchmarked against
thousands of measured skipping efficiencies.

**The honest state of things: this is a shortlist worth testing, not a
predictor worth trusting.**

| Read this | For |
|---|---|
| **[docs/SYNTHESIS.md](docs/SYNTHESIS.md)** | the findings, including every negative result |
| **[docs/REPORT.md](docs/REPORT.md)** | the long report with the figures: how the model works, where the data comes from, what each exon looks like |
| **[docs/data-provenance.md](docs/data-provenance.md)** | where every number came from and which numbers may be compared |
| the **exon dashboard** | all 79 exons interactively, one at a time (`scripts/build_exon_dashboard.py`) |

---

## The short version

There is no installable, open-source, exon-skipping-specific predictor
available anywhere. eSkip-Finder is web-only with no released source; its
successor eSkip2 is a preprint whose model code is not public. So this repo
builds its own pipeline from open components and validates it against real
measurements.

What that validation found is mostly that the obvious ideas do not work.
RNA folding accessibility — the thing most ASO design tools are built around —
correlates with measured skipping at **zero**. What does work is cheap: GC
content, oligo length (for PMO only), position within the exon, and exonic
splicing enhancer content.

![What predicts skipping and what does not](docs/figures/feature-scoreboard.svg)

The combined ranking correlates with measured efficiency at **rho 0.331**.
That is a useful hypothesis generator and not a predictor. Treat its output as
a wet-lab panel to test, not a decision.

**Position from the acceptor is the strongest single factor**, and it is the
one the dashboard is built around:

![Skipping by position within the exon](docs/figures/position-effect.svg)

## What you may and may not say with the output

These are the project's rules, and the code, the report and the dashboard are
all written to hold to them.

1. **Scores are ordinal ranks computed inside one exon.** "Ranks 3rd of 215 in
   exon 45" is supported. "Will give 40% skipping" is not, and more modelling
   on the available data will not fix that: predicting an absolute percentage
   has negative R² on held-out exons for every feature set tried.
2. **Reported skipping is not comparable across filings.** The same molecule
   is reported from 0.06% to 90.50% across filings — a per-source offset larger
   than any sequence feature measured here. It is an assay effect, not an
   authorship effect: source and recorded conditions explain the same variance
   and the data cannot tell them apart.
   Everything downstream blocks on `(source, exon, chemistry, length,
   concentration, delivery, cell type)` for that reason.
3. **Check the evidence before trusting a rank.** Four exons hold about two
   thirds of all usable measurements; 46 of the covered exons have fewer than
   ten, and our own lead exons 35 and 34 have five and nine.
4. **A site is not a molecule.** In vivo, delivery chemistry outweighs site
   choice by roughly an order of magnitude. What this repo produces is a
   target site under an assumed conjugate chemistry.

## Install

```bash
pip install -e ".[dev]"
pip install ViennaRNA                # needed by the scoring scan
pytest
```

**No network call is needed.** Both reference records are committed: the
NM_004006 transcript tables and the 2.2 MB NG_012232 RefSeqGene FASTA that the
candidate scan reads. `scripts/build_reference.py` and
`scripts/build_sequences.py` refetch them from NCBI and are worth running only
to check the committed copies against the current records.

Optional extras: `.[model]` for the fitted model and feature benchmarks,
`.[figures]` to rebuild the figures, `.[fold]` for ViennaRNA.

Pangolin is optional and **not recommended** — its splice-site feature scores
rho -0.005 against real data. See the synthesis.

## Use

### Rank candidates for every exon

```bash
python scripts/rank_all_exons.py --top 25
```

About 80 seconds for all 79 exons. Writes:

- `data/predictions/ranked_candidates.tsv` — top 25 candidates for every one of the 79 exons, with
  every feature
- `data/predictions/exon_summary.tsv` — one row per exon

### Browse one exon at a time

```bash
python scripts/build_exon_dashboard.py --out /tmp/exon_dashboard.html
```

One self-contained page covering all 79 exons: for whichever exon you pick, a
site map of every ranked candidate window and every published measurement
located in that exon, drawn against the same axis with the acceptor at zero,
plus the top 25 windows with sequence, GC, ESE and design-filter flags. The
rendered page is deliberately **not** committed — it would be a second copy of
the data, free to drift — so rebuild it from the current tables and republish.

The same map is also committed as a static figure for every exon, in
[`docs/figures/exons/`](docs/figures/exons/):

![Exon 35 site map](docs/figures/exons/exon-35.svg)

Exon 35 is worth looking at first, because it is where the project's two
rankers disagree in public: the committed heuristic fills its top 25 with
windows in the acceptor zone, while the documented lead `H35A(+93+112)` — from
the model fitted on measured data — sits at +93 and ranks 295th. Which is
right is not established.

### Which exons should we go after first?

```bash
python scripts/build_eskip_exon_counts.py /path/to/eskip_measurements.tsv
python scripts/build_exon_priority.py
```

Writes `data/predictions/exon_priority.tsv` (and the same rows as `.json`):
**one row per exon, joining prevalence, frame, domain, design slack and
measurement support into a single sortable table**, with a tier under the
current strategy. See [`docs/exon-priority-table.md`](docs/exon-priority-table.md)
for what each column means and what it may not be used for.

The first script needs the eSkip-Finder export, which is not in this repository
(see [`docs/eskip-data.md`](docs/eskip-data.md)); the derived counts it writes
are committed, so the second script runs from a clean clone.

### Which exon should I skip for this patient?

```python
from dmdskip.reference import load_transcript
from dmdskip.frame import Deletion, describe

print(describe(load_transcript(), Deletion(48, 50)))
# del48-50: removes 397 nt, frame shift 1
#   skip 51 (in-frame)
```

### Candidates for one exon

```python
from dmdskip.sequence import load_genome
from dmdskip.score import top_candidates

genome = load_genome()
for c in top_candidates(genome, 45, n=5, lengths=(22, 25)):
    print(c.name, c.aso, round(c.score, 3))
```

## How scoring works

A **percentile rank sum** over three terms, each ranked within the candidate's
own exon *and its own oligo length*: ESE content, binding energy, and distance
from the acceptor. Lower is better.

Ranking within length is load-bearing. Both content features scale with oligo
length, so a pooled ranking of 20/25/30-mers returns 30-mers in every one of
the top 30 slots. Ranking within length asks "which site?" and leaves "how
long?" as a separate decision — for PMO, longer, down to a floor around 20 nt.

Nothing is fitted. With the labels available, any weighting would be
overfitting; the measured gains from each term are in `src/dmdskip/score.py`.

Candidates that trip a design filter — GC outside 30–70%, a G-quadruplex
motif, a homopolymer run over 4, self-structure below −8 kcal/mol — are **kept
and marked**, not dropped. A flag is a reason to look twice. Homodimer energy
is reported but not filtered on: golodirsen homodimerises at −17.4 kcal/mol
and is an approved drug.

Those four numeric cut-offs are **ours, chosen so that all four approved drugs
pass**, which is n=4 envelope-fitting. Only the *direction* of the GC,
position and ESE effects is published (Aartsma-Rus 2009, 156 AONs). The
nearest published filter, Goossens 2023, is tighter on GC than ours and
carries a constraint we do not have. Do not read the cut-offs as literature.

## Validation

All four approved drugs are located in our own reference by reverse complement
alone, and each reproduces its published coordinate name exactly:

| drug | exon | coordinates | rank in its exon | of candidates passing the filter |
|---|---|---|---|---|
| casimersen | 45 | `H45A(-3+19)` | 8 of 1,067 | 6 of 546 |
| golodirsen | 53 | `H53A(+36+60)` | 18 of 1,247 | 18 of 932 |
| viltolarsen | 53 | `H53A(+36+56)` | 27 of 1,247 | 27 of 932 |
| eteplirsen | 51 | `H51A(+66+95)` | 857 of 1,352 | 837 of 1,058 |

Reproducing those four names validates the exon spans, record orientation,
sense/antisense convention and exon-relative numbering in one go. UCSC's
NM_004006.3 blocks now confirm all 79 exon lengths independently; see
[`docs/variant-filter.md`](docs/variant-filter.md).

The passing-candidate column shrank in December 2026 when the common-variant
filter was added. All four drugs are themselves clear of common variants.

Those ranks are **generated, not quoted**: `data/predictions/approved_drug_ranks.tsv`,
written by `scripts/locate_approved_drugs.py`. An earlier hand-written version
of this table went stale when the candidate scan started searching into the
introns, which it must do — casimersen begins three bases upstream of its own
acceptor and an exon-only scan cannot propose it at all.

Eteplirsen's low rank is probably correct rather than a failure: it is the
weakest of the four clinically, and published exon 51 panels contain sequences
that beat it in vitro. Four molecules are four weak labels, and this table is a
coordinate check rather than evidence that the ranking works.

```bash
python scripts/validate_against_measurements.py --within-length
python scripts/benchmark_features.py
python scripts/locate_approved_drugs.py
```

## Layout

```
src/dmdskip/
  reference.py            DMD transcript model (NM_004006, 79 exons, 11,058 nt CDS)
  frame.py                reading-frame rescue arithmetic
  sequence.py             exon + intron sequence, H-notation coordinates
  candidates.py           sliding-window candidate generation
  score.py                combined ranking and design filters
  features/
    accessibility.py      ViennaRNA energies (kept; not in the score)
    regulatory.py         ESE/ESS from ESRseq hexamers
    splicesite.py         Pangolin (optional; does not predict)

scripts/
  build_reference.py                  fetch transcript from NCBI
  build_sequences.py                  fetch genomic sequence from NCBI
  rank_all_exons.py                   the deliverable
  validate_against_measurements.py    score vs measured skipping
  benchmark_features.py               feature families vs approved drugs
  locate_approved_drugs.py            where the four approved drugs rank
  locate_documented_leads.py          where the fitted model's leads rank
  export_features_for_measurements.py features keyed on aso_id
  build_measurement_sites.py          per-site and blocked derived tables
  umd_dmd_table1.py                   UMD-DMD prevalence parsing
  calibrate_skippability_rules.py     thresholds, derived from measurements
  build_exon_skippability.py          cross-exon designability ranking
  validate_exon_skippability.py       what that ranking does and does not support
  build_provenance.py                 the source registry
  fetch_mfass.py                      download the MFASS variant table
  analyse_mfass.py                    our design rules vs an independent assay
  build_figures.py                    every figure in docs/REPORT.md
  build_exon_priority_page.py         the browsable priority table
  build_exon_dashboard.py             the per-exon dashboard

docs/
  SYNTHESIS.md            the findings
  REPORT.md               the long report, with the figures
  figures/                committed SVGs, including a site map per exon
  exon-prioritization.md  which exons to target first, and why
  exon-skippability.md    ranking all 79 exons by design options, and why
                          cross-exon skipping efficiency is not predictable
  data-provenance.md      where every number comes from, and what may be
                          compared with what
  mfass.md                an independent assay's verdict on our design rules:
                          the ESE term holds, the acceptor-zone rule does not
                          transfer at single-base scale
  dataset-shortlist.md    public datasets worth going and getting, ranked by
                          what each would actually settle

data/
  reference/              DMD transcript and genomic references
  esr/                    ESRseq hexamer scores, with provenance
  validation/             known-ASO set and the OligoWalk benchmark
  prevalence/             UMD-DMD mutation prevalence
  predictions/            ranked candidates for all 79 exons
  mfass/                  MFASS rule-test results (the variant table itself
                          is gitignored; scripts/fetch_mfass.py pulls it)
  provenance/             one row per source: citation, licence, assay,
                          and what each number means
  eskip/                  derived aggregates of the measurement database:
                          per-exon counts, located sites, blocked feature
                          profiles, and the per-filing spread
```

## Design notes

- **Reference data is fetched, not hardcoded.** Seventy-nine exon lengths
  typed from memory is exactly the error that would corrupt every frame call
  downstream. `load_transcript()` validates gapless numbering and the known
  CDS length on load and refuses to return bad data.
- **Exon numbering follows RefSeq NM_004006**, which clinical variant reports
  and the Leiden LOVD database use.
- **Coordinates follow the ASO literature**: `H<exon>A(start end)`, with +1
  the first exonic base, −1 the last intronic base before it, no position 0.
- **Evaluation splits by exon, never by ASO.** Published panels walk one exon
  in overlapping windows, so an ASO-level split leaks badly.
- **Measurements block on source.** The same oligomer is reported from 0.06%
  to 90.50% depending on whose patent reports it. Absolute percentages are not
  comparable across filings.
- **Numbers that could go stale are generated, not typed.** Anything quoted in
  prose that depends on the code has a script that rewrites it and a table it
  is read from.
- **The measurement database is not redistributed.** It carries no licence and
  the export was made by the project owner as a user of the site. Derived
  aggregates are committed — counts, located sites, blocked profiles, per-filing
  spreads — and no oligo sequence from it appears in this repository.

## What this cannot do

Rank one exon against another — scores are within-exon only. Predict whether
an ASO will skip both copies of a duplicated exon. Model PMO chemistry, for
which no nearest-neighbour parameters exist. Say anything about delivery,
which is the real bottleneck in the clinic.

Nothing here substitutes for experimental validation.
