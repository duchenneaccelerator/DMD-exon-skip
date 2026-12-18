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

Not built yet: splice-site strength, regulatory-element content, scoring,
model.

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

`scripts/benchmark_accessibility.py` then asks how well folding energy alone
ranks those four sites among all same-length candidates in their exons:

| drug | site | rank | percentile |
|---|---|---|---|
| eteplirsen | H51A(+66+95) | 182/264 | 68.9% |
| golodirsen | H53A(+36+60) | 20/248 | 8.1% |
| viltolarsen | H53A(+36+56) | 28/252 | 11.1% |
| casimersen | H45A(-3+19) | 48/215 | 22.3% |

Three of four land in the top quartile; eteplirsen sits below the median.
**Accessibility is informative but not sufficient**, which is the empirical
case for building the splice-site and regulatory-element features next.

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
