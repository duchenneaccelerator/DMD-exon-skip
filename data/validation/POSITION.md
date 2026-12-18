# Position within the exon predicts skipping efficiency

A positive result, and a usable one: candidate generation currently searches
whole exons evenly, and it should not.

Run 2026-12-18, against measured skipping from the eSkip-Finder export.

## Method

3,747 measurements were uniquely mapped to a genomic position by reverse
complement search against `NG_012232.1`. Sequences matching more than once, or
matching nowhere, were dropped, as were deep-intronic ASOs whose match lies far
outside the stated target exon.

Source is a large confound in this dataset, so Spearman correlations are
computed **within groups matched on source, chemistry, exon, concentration,
cell type and delivery**, then aggregated across 225 groups covering 2,762
measurements.

## Result

| Feature | median rho | groups positive |
|---|---|---|
| distance from the acceptor (exon 5' end) | **-0.251** | 32% |
| distance from the donor (exon 3' end) | +0.251 | 66% |
| crosses an exon/intron boundary (0/1) | +0.000 | 41% |

**ASOs closer to the exon's acceptor end skip better.** The effect is consistent:
only 32% of the 225 matched groups show the opposite sign.

The raw gradient, not confound-controlled and shown only for shape:

| Relative position (0 = 5' end) | n | median skipping |
|---|---|---|
| 0.0 – 0.2 | 1352 | **17.3%** |
| 0.2 – 0.4 | 1251 | 13.7% |
| 0.4 – 0.6 | 314 | 8.1% |
| 0.6 – 0.8 | 306 | 6.0% |
| 0.8 – 1.0 | 472 | **1.2%** |

Monotonic, and a factor of fourteen between the first fifth and the last.

## How this sits against the other features

At rho ≈ 0.25 the position effect is the same size as the two other simple
features measured in this project:

| Feature | median rho (matched groups) |
|---|---|
| position (distance from acceptor) | 0.251 |
| GC content (length-matched) | 0.258 |
| oligo length | 0.258 |
| OligoWalk accessibility | 0.000 |

Three cheap sequence-level features of comparable strength, and one expensive
thermodynamic one worth nothing.

## What to do with it

- **Weight candidate windows by distance from the acceptor site.** Searching the
  3' half of an exon evenly is spending effort where the measured return is
  roughly a seventh.
- **Keep searching introns.** Crossing the boundary is neither good nor bad on
  its own (rho 0.000), but casimersen crosses one, so the search must allow it.
  "Allow, don't reward" is the right treatment.
- Do not drop the 3' half. The gradient is strong but not absolute, and some
  exons will break the pattern.

## The caveat that matters

This could be partly self-fulfilling. The field targets acceptor regions by
convention, so those sites are far more densely sampled — 2,603 of 3,747
measurements sit in the first 40% of their exon. If early sites are better
explored, the best-performing ones found there may reflect search effort rather
than biology.

Two things argue against that being the whole story. The comparison is **within**
matched groups, so it asks where a given lab's own panel performed better in a
given exon under one assay, not whether acceptor-targeting labs do better. And
the gradient is monotonic across all five quintiles, which effort bias alone
would not obviously produce.

It is still an observational finding from patent-derived data, not an experiment.

## Reproducing

```bash
python3 scripts/position.py
```
