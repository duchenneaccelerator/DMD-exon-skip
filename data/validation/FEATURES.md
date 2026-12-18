# Do the features stack, or are they one signal in three costumes?

Two questions, both answered against measured skipping within groups matched on
source, chemistry, exon, concentration, cell type and delivery. 3,747 mapped
measurements, 290 groups, median group size 7.

Run 2026-12-18.

## Q1. GC, length and position scored 0.258, 0.258 and 0.251. Suspicious?

**No — they are largely independent, and combining them helps.**

How correlated the features are *with each other*, within matched groups:

| Pair | median rho |
|---|---|
| GC vs length | **-0.025** |
| GC vs position | +0.200 |
| length vs position | +0.179 |

Nothing above 0.20. These are not three measurements of one thing.

Partial correlations with skipping, each controlling for the other:

| | raw | controlling for the other |
|---|---|---|
| GC, controlling for position | +0.354 | **+0.371** |
| position, controlling for GC | +0.300 | **+0.364** |

Both survive intact. Position's partial is slightly *higher* than its raw
correlation — a mild suppression effect, since GC and position are positively
correlated while both predict skipping.

Combined scores, as equal-weight sums of within-group ranks:

| Score | median rho |
|---|---|
| position alone | +0.251 |
| GC alone | +0.390 |
| **GC + position** | **+0.436** |
| GC + position + length | +0.401 |
| GC + position + length + ESE | +0.400 |

So **GC + position is the best simple combination**, and it beats either alone.

### Why adding length and ESE makes it slightly worse

Not because they are worthless, but because an equal-weight rank sum is a blunt
instrument. Two specific reasons:

- **Length's effect is chemistry-specific.** It was measured earlier in this
  project at ~+0.77 points per nt for PMO and **zero for 2'-OMe**. Pooling
  chemistries and giving it equal weight adds noise to half the rows.
- **ESE overlaps GC** (next section), so adding it double-counts part of what
  GC already contributes.

A fitted model with per-chemistry weights would likely recover both. This says
don't add features at equal weight, not don't use them.

## Q2. Do the ESRseq hexamer scores carry GC loading?

**Yes, substantially — but ESE is not merely GC renamed.**

In the hexamer table itself (2,272 hexamers):

```
corr(hexamer GC, ESRseq score)   = +0.47
mean GC of 1,182 enhancer hexamers = 0.609
mean GC of 1,090 silencer hexamers = 0.422
```

Enhancer hexamers are materially GC-richer than silencer hexamers. The loading
is real and it was worth checking.

At the ASO level the overlap persists but is moderate: within matched groups,
corr(ESE sum, GC) = +0.300.

The question that matters is whether either survives controlling for the other:

| | raw | controlled |
|---|---|---|
| ESE sum, controlling for GC | +0.385 | +0.348 |
| GC, controlling for ESE sum | +0.344 | +0.250 |

Both lose something; neither collapses. ESE keeps most of its signal. GC loses
proportionally more, which suggests **part of GC's predictive value runs through
ESE content rather than the other way round** — mechanistically plausible, since
SR proteins bind purine- and GC-rich enhancers, so GC-rich sites being better
skipping targets is partly a statement about ESE density.

The honest summary is that they are **overlapping but not redundant**. Do not
count them as two independent features; do not discard either.

## Where this leaves the feature set

Roughly **two semi-independent axes, not four features**:

1. **Content** — GC and ESE, overlapping, together the stronger axis.
2. **Position** — distance from the acceptor, essentially independent of content.

Plus **length**, independent of GC but only acting on PMO, so it needs a
per-chemistry weight rather than a seat at the same table.

And OligoWalk accessibility at 0.000, still worth nothing.

## Robustness

Partial correlations can inflate when groups are small, since the denominator
shrinks as the controlled correlation approaches 1. Checked by recomputing at
three group-size thresholds:

| | n>=4 (214 grp) | n>=8 (120 grp) | n>=15 (60 grp) |
|---|---|---|---|
| position, controlling for GC | +0.364 | +0.383 | +0.337 |
| GC, controlling for position | +0.371 | +0.398 | +0.314 |
| ESE, controlling for GC | +0.348 | +0.371 | +0.259 |
| GC, controlling for ESE | +0.250 | +0.250 | +0.267 |

Stable. No runaway inflation.

## Caveats

- These are medians of per-group correlations with the share of groups showing
  the right sign. No significance testing, and the groups are not independent of
  one another.
- Equal-weight rank sums are deliberately crude, to avoid fitting weights to
  this data and then reporting the fit as a result.
- Observational patent-derived data throughout, with the source confound
  controlled by matching rather than by design.

## Reproducing

```bash
python3 scripts/redundancy.py
```
