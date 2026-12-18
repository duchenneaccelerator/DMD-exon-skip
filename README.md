# DMD-exon-skip

Exon skip prediction for DMD.

Target discovery for antisense-mediated exon skipping in Duchenne muscular
dystrophy.

## What this is

A pipeline for predicting antisense oligonucleotide (ASO) target sites that
induce exon skipping in the human *DMD* gene, benchmarked against ASOs with
published skipping efficiencies.

**Why build rather than clone:** there is no installable, open-source,
exon-skipping-specific predictor available today. eSkip-Finder (Yokota lab) is
web-only with no released source; its successor eSkip2 is a 2026 preprint whose
model code is not yet public. So this repo assembles its own pipeline from open
components, with published ASOs as the evaluation set.

## Status

Early. Working today:

- `dmdskip.reference` — the DMD transcript model (RefSeq NM_004006, Dp427m,
  79 exons, 11,058 nt CDS), built from NCBI and validated on load.
- `dmdskip.frame` — reading-frame arithmetic: which exon to skip to rescue a
  given out-of-frame deletion. Validated against the approved drugs' own
  indications.
- `dmdskip.sequence` — exon and flanking-intron sequence from RefSeqGene
  NG_012232, with the exon-relative `H51A(+66+95)` coordinate convention.
- `dmdskip.candidates` — sliding-window candidate ASOs over an exon, its
  splice junctions, or both.
- `dmdskip.features.accessibility` — ViennaRNA opening, duplex, binding,
  self-structure and homodimer energies.
- `dmdskip.features.regulatory` — ESE/ESS content from ESRseq hexamer scores
  (Ke et al. 2011), vendored locally with provenance in `data/esr/README.md`.
- `dmdskip.score` — combined ranking with manufacturability filters.
- `scripts/rank_all_exons.py` — ranked predictions for all 79 exons.

Not built yet: splice-site strength (Pangolin), a fitted model.

## Quick start

```bash
pip install -e ".[dev]" ViennaRNA
python scripts/build_reference.py   # NM_004006 transcript, exon lengths
python scripts/build_sequences.py   # NG_012232 genomic sequence and spans
pytest                              # 100 tests
```

```python
from dmdskip.reference import load_transcript
from dmdskip.frame import Deletion, describe

dmd = load_transcript()
print(describe(dmd, Deletion(48, 50)))
# del48-50: removes 397 nt, frame shift 1
#   skip 51 (in-frame)
```

```python
from dmdskip.sequence import load_genome
from dmdskip.candidates import generate

genome = load_genome()
print(genome.exon_context(51).describe_site(
    genome.find_target("CTCCAACATCAAGGAAGATGGCATTTCTAG", 51), 30))
# H51A(+66+95)   <- eteplirsen's published coordinates, reproduced

for candidate in generate(genome, 51, lengths=(25,), region="all"):
    ...
```

## What the validation shows

All four approved drugs are located in our own reference purely by reverse
complement, and every one reproduces its published coordinate name:
eteplirsen `H51A(+66+95)`, viltolarsen `H53A(+36+56)`, golodirsen
`H53A(+36+60)`, casimersen `H45A(-3+19)`. Casimersen's name starts at -3
because it spans the intron 44 acceptor junction, which is why candidate
generation can search introns and not only exons.

`scripts/benchmark_features.py` then asks where each drug's real site ranks
among all same-length candidates in its exon, under several scoring schemes.
Lower is better; 0% would mean the drug is the top-ranked candidate.

| scoring | eteplirsen | golodirsen | viltolarsen | casimersen | mean |
|---|---|---|---|---|---|
| binding energy | 68.9% | 8.1% | 11.1% | 22.3% | 27.6% |
| ESE sum | 63.6% | 11.3% | 11.5% | 12.6% | 24.7% |
| ESE density | 60.2% | 9.7% | 12.7% | 20.0% | 25.7% |
| **binding + ESE sum** | 71.6% | **0.8%** | **2.4%** | **7.4%** | **20.6%** |
| binding + ESE density | 70.8% | 0.8% | 2.4% | 10.2% | 21.1% |
| all three | 67.8% | 1.6% | 4.0% | 7.4% | 20.2% |

Combining accessibility with enhancer content is a large win for three of the
four: golodirsen and viltolarsen reach the top few percent of their exon,
casimersen the top ten.

**Eteplirsen is the stubborn exception** and moves the wrong way under every
scheme. Before reading that as a modelling failure, note that eteplirsen is
the weakest of the four clinically — dystrophin restoration around 1% of
normal, and a contested accelerated approval — and published exon 51 panels
contain sequences that beat it in vitro. A scoring function that declines to
rank `H51A(+66+95)` first may be right rather than wrong.

So: **treat the four approved drugs as four weak labels, not as ground
truth.** A real benchmark needs ASOs with measured percent-skipping across
many exons. Combined scores above are unweighted rank sums on purpose; with
n=4 anything fitted would be overfitting in the open.

## Ranked predictions for every exon

```bash
python scripts/rank_all_exons.py --top 20
```

Takes about 80 seconds for all 79 exons and writes
`data/predictions/ranked_candidates.tsv` (top candidates per exon, with every
feature) and `data/predictions/exon_summary.tsv` (one row per exon).

The score is a **percentile rank sum**: each candidate's accessibility rank
plus its ESE rank, both computed within its own exon *and its own ASO length*.
Lower is better, bounded 0 to 2.

Ranking within length is not cosmetic. Both features scale with oligo length,
so a pooled ranking of 20/25/30-mers returns 30-mers in all of the top 30
slots and drops golodirsen from 2nd to 65th. `tests/test_score.py` has
regression tests for this.

Candidates that trip a design filter — GC outside 30-70%, a G-quadruplex
motif, a homopolymer run over 4, or self-structure below -8 kcal/mol — are
**kept and marked**, not dropped. A flag is a reason to look twice, not proof
a sequence cannot work. Homodimer energy is reported but deliberately not
filtered on: golodirsen homodimerises at -17.4 kcal/mol and is an approved
drug, so a dimer cutoff would reject something known to work.

## Design notes

- **Reference data is fetched, not hardcoded.** Seventy-nine exon lengths typed
  from memory is exactly the kind of silent error that would corrupt every
  downstream frame call. `load_transcript()` validates gapless numbering and
  the known CDS length on every load and refuses to return bad data.
- **Exon numbering follows RefSeq NM_004006**, which is what clinical variant
  reports and the Leiden LOVD database use.
- **Coordinates follow the ASO literature.** Sites are named
  `H<exon>A(start end)` with +1 the first exonic base, -1 the last intronic
  base before it, and no position 0.
- **Evaluation splits are by exon, not by ASO.** Published ASO panels walk the
  same exon in overlapping windows, so a random ASO-level split leaks and
  flatters the model. Predicting a *new* exon's best target is the actual task.

## Planned stack

| Purpose | Tool | Licence |
|---|---|---|
| Local accessibility scan | ViennaRNA (RNAplfold, RNAup) | permissive |
| Interpretable ΔG decomposition | RNAstructure (OligoWalk) | GPL |
| Splice site strength | Pangolin | GPL-3.0 |
| ESE/ESS content | local hexamer tables | n/a |

Deliberately **not** used: OligoWalk's efficacy SVM (trained on siRNA
knockdown, not steric-block exon skipping), ASOptimizer (CC BY-NC-ND forbids
derivatives), SpliceAI (archived, non-commercial licence).

Full survey and rationale live in the project's research notes.

## Caveat

No tool here knows anything about splicing regulation on its own.
Thermodynamic accessibility is one feature among several and, on the published
evidence, not the strongest. Nothing this repo outputs is a substitute for
experimental validation.
