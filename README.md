# DMD-exon-skip

Exon skip prediction for Duchenne muscular dystrophy.

In silico ranking of antisense oligonucleotide (ASO) target sites for
exon skipping in the human *DMD* gene, across all 79 exons, benchmarked
against thousands of measured skipping efficiencies.

**Start here: [docs/SYNTHESIS.md](docs/SYNTHESIS.md)** — what we found, including
the negative results.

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

The combined ranking correlates with measured efficiency at **rho 0.331**.
That is a useful hypothesis generator and not a predictor. Treat its output as
a wet-lab panel to test, not a decision.

## Install

```bash
pip install -e ".[dev]"
pip install ViennaRNA                # optional, for folding features
python scripts/build_reference.py    # NM_004006 transcript, exon lengths
python scripts/build_sequences.py    # NG_012232 genomic sequence and spans
pytest                               # 178 tests
```

Both build scripts fetch from NCBI. The genomic FASTA is 2.2 MB and
gitignored; everything else they write is committed.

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

## Validation

All four approved drugs are located in our own reference by reverse complement
alone, and each reproduces its published coordinate name exactly:

| drug | exon | coordinates | our rank in its exon |
|---|---|---|---|
| casimersen | 45 | `H45A(-3+19)` | 1 of 215 |
| golodirsen | 53 | `H53A(+36+60)` | 14 of 1,003 |
| viltolarsen | 53 | `H53A(+36+56)` | 25 of 1,003 |
| eteplirsen | 51 | `H51A(+66+95)` | ~60th percentile |

Reproducing those four names validates the exon spans, record orientation,
sense/antisense convention and exon-relative numbering in one go.

Eteplirsen's low rank is probably correct rather than a failure: it is the
weakest of the four clinically, and published exon 51 panels contain sequences
that beat it in vitro.

```bash
python scripts/validate_against_measurements.py --within-length
python scripts/benchmark_features.py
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
  export_features_for_measurements.py features keyed on aso_id
  umd_dmd_table1.py                   UMD-DMD prevalence parsing
  calibrate_skippability_rules.py     thresholds, derived from measurements
  build_exon_skippability.py          cross-exon designability ranking
  validate_exon_skippability.py       what that ranking does and does not support
  build_provenance.py                 the source registry
  fetch_mfass.py                      download the MFASS variant table
  analyse_mfass.py                    our design rules vs an independent assay

docs/
  SYNTHESIS.md            start here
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
- **Measurements block on source.** The same oligomer is reported from 0.1% to
  90.5% depending on whose patent reports it. Absolute percentages are not
  comparable across filings.

## What this cannot do

Rank one exon against another — scores are within-exon only. Predict whether
an ASO will skip both copies of a duplicated exon. Model PMO chemistry, for
which no nearest-neighbour parameters exist. Say anything about delivery,
which is the real bottleneck in the clinic.

Nothing here substitutes for experimental validation.
