# Conditioning on assay conditions, against blocking on source

Computed by `scripts/test_condition_conditioning.py` over **3071**
located measurements of the corrected corpus that carry a concentration.
Held out by exon (5-fold GroupKFold); evaluated against the raw reported
percentage in every arm, averaged over 2 random states. The
regressor turns out to be deterministic on this data -- the states agree
to three decimal places -- so the uncertainty below is the eleven exons,
not the fit.

Correlations are over **11** held-out exons with at least ten scored
rows and **160** panels with at least five. 11 exons is thin;
the paired tables below are there so that a gap can be checked against how
many units actually moved, rather than read off two medians.

| arm | R² (held-out exon) | MAE | within-exon rho | **within-panel rho** | median panel rho |
| --- | ---: | ---: | ---: | ---: | ---: |
| sequence | -0.114 | 22.4 | +0.191 | +0.190 | +0.265 |
| sequence+source | -0.004 | 21.3 | +0.292 | +0.317 | +0.449 |
| sequence+dose | -0.110 | 22.7 | +0.288 | +0.192 | +0.286 |
| sequence+conditions | -0.137 | 22.8 | +0.198 | +0.193 | +0.313 |
| sequence+conditions+cell | -0.149 | 23.0 | +0.308 | +0.206 | +0.283 |
| sequence+conditions+cell+source | -0.050 | 21.8 | +0.324 | +0.264 | +0.346 |
| conditions+cell (no sequence) | -0.005 | 22.4 | +0.257 | +0.206 | +0.324 |
| sequence, panel-rank target | n/a | 29.3 | +0.135 | +0.259 | +0.289 |

## Paired comparisons

Per-exon and per-panel differences between two arms, so that a change is
not read off two medians computed over different sets. `p` is a two-sided
exact sign test on the count of panels improved: where it is large, the
size-weighted gap in the table above is carried by the biggest panels and
the typical panel cannot tell the two arms apart.

| comparison | exons improved | median Δ rho (exon) | panels improved | median Δ rho (panel) | p (panels) |
| --- | ---: | ---: | ---: | ---: | ---: |
| sequence+conditions+cell − sequence+source | 6/11 | +0.038 | 84/160 | +0.010 | 0.580 |
| sequence+conditions+cell − sequence | 7/11 | +0.118 | 93/160 | +0.072 | 0.048 |
| sequence+conditions+cell+source − sequence+conditions+cell | 9/11 | +0.052 | 92/160 | +0.024 | 0.069 |
| sequence+conditions+cell − sequence+conditions | 7/11 | +0.028 | 78/160 | +0.000 | 0.813 |
| sequence+dose − sequence | 7/11 | +0.097 | 85/160 | +0.023 | 0.477 |
| sequence+source − sequence | 9/11 | +0.089 | 84/160 | +0.026 | 0.580 |
| conditions+cell (no sequence) − sequence | 6/10 | +0.086 | 11/16 | +0.134 | 0.210 |

## How far each condition is from being the filing's name

Cramér's V between a condition and the reporting document, and between a
condition and the target exon. A condition near 1 against source is not
separable from who reported it; near 1 against exon it is not separable
from which exon was being worked on, and cannot help rank a new exon.

| condition | V vs source | V vs exon |
| --- | ---: | ---: |
| chemistry | 0.864 | 0.352 |
| delivery | 0.810 | 0.436 |
| concentration | 0.516 | 0.347 |
| cell_lineage | 0.855 | 0.440 |
| differentiation | 0.989 | 0.538 |
| genotype | 0.833 | 0.496 |

## What this says

**Conditioning does not beat blocking.** On the metric that holds the
conditions fixed and therefore tests the sequence features, source-blocking
reaches +0.317 and the fully conditioned model
+0.206, against +0.190
for sequence alone. Panel by panel the two are near a coin flip (84 of 160 panels, p = 0.58), so the size-weighted gap is carried
by the largest panels -- but it runs in favour of blocking, and nowhere in
favour of conditioning. Putting both in does not recover it either
(+0.264).

**The within-exon number is the one to distrust.** Conditioning raises it
from +0.191 to +0.308, which
looks like the headline result and is not. A model given the conditions and
**no sequence at all** reaches +0.257 on the same
metric. Most of the rise is the model sorting an exon's panels against each
other by dose and chemistry, which a design pipeline already knows and never
asks. Quote the within-panel column.

**Why it fails is in the last table.** Every condition except concentration
sits at Cramér's V 0.81-0.99 against the reporting document. Conditioning on
chemistry, delivery or cell type *is* blocking on source, with fewer degrees
of freedom and no ability to absorb the conditions nobody wrote down --
time point, readout, normalisation, replicates. Those five are 0% covered,
and they are the ones that move a reported percentage by tens of points.

Keep blocking on source. It is still standing in for the unrecorded
conditions, and this says the stand-in works better than the record.

