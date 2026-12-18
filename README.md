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

Not built yet: candidate generation, accessibility features, splice-site
features, regulatory-element features, scoring, model.

## Quick start

```bash
pip install -e ".[dev]"
python scripts/build_reference.py   # fetches NM_004006 from NCBI
pytest
```

```python
from dmdskip.reference import load_transcript
from dmdskip.frame import Deletion, describe

dmd = load_transcript()
print(describe(dmd, Deletion(48, 50)))
# del48-50: removes 397 nt, frame shift 1
#   skip 51 (in-frame)
```

## Design notes

- **Reference data is fetched, not hardcoded.** Seventy-nine exon lengths typed
  from memory is exactly the kind of silent error that would corrupt every
  downstream frame call. `load_transcript()` validates gapless numbering and
  the known CDS length on every load and refuses to return bad data.
- **Exon numbering follows RefSeq NM_004006**, which is what clinical variant
  reports and the Leiden LOVD database use.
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
