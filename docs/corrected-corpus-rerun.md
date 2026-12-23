# Re-running every correlation on the corrected corpus

December 2026.

`docs/eskip-source-audit.md` went back to the original filings behind the
eSkip-Finder export and found that some of it is not a measurement: 530 rows
are a categorical "No skipping" table cell turned into 0.00%, 100 rows are
COL7A1 or mouse, and several hundred are the same measurement counted again
under another member of the same patent family.

That audit produced findings and recommendations. It did not change anything.
Every correlation the project quotes was still being computed over the
uncorrected table. This document applies the audit's own exclusions and
re-runs the lot, so that each number is either confirmed on the corpus we
believe in or withdrawn.

`scripts/build_corrected_measurements.py` writes the corrected table beside
the export in project files. It drops, in the audit's numbering:

| exclusion | rows | why |
|---|---:|---|
| `censored` | 530 | the three UWA filings report skipping in words; only the negative words parse, so the corpus keeps their failures and none of their successes |
| `not_dmd` | 100 | EP/3279324 is COL7A1 in keratinocytes; 29246294 is mouse *Dmd* in H2K mdx cells |
| `redundant` | 333 | one row survives per (sequence, exon, value, concentration, chemistry); the rest are family repeats or in-source duplicates |

**5,021 usable valued rows become 4,058.** The redundancy count is lower than
the audit's 517 because redundancy is judged after the first two cuts and
counts rows removed rather than rows participating, so a censored row never
knocks out the copy we keep.

Every number below is in `data/eskip/corrected_corpus_rerun.tsv`, with the
script that produced it. Nothing was edited in place; the before values stay
on the page beside the after values.

---

## What held

**The headline did not move at all.** The committed scoring function,
`ese+binding+pos` ranked within blocks of source, exon, chemistry and length,
is **+0.331 before and +0.331 after**. Every other feature in that table moves
by less than 0.012: ESE alone 0.254 to 0.256, GC 0.223 to 0.215, position
0.178 to 0.179. Accessibility stays at nothing, 0.003 to 0.027.

That is the strongest thing in this document. The one number the whole project
rests on is indifferent to a fifth of its corpus being removed as unreliable,
including 530 rows that all pointed the same way.

**The five rules keep their cut points.** `calibrate_skippability_rules.py`
puts R3's acceptor zone, R4's GC 0.45 and R5's ESE density 0.40 exactly where
they were, and every bin keeps its direction. R1 to R5 need no recalibration.

**Ranking transfers, calibration does not — still.** Held-out R² stays at or
below zero for every feature set (sequence −0.063 to −0.004, both −0.091 to
−0.075) while within-panel rho rises (sequence +0.271 to +0.317). The sequence
R² of −0.004 is close enough to zero to be worth saying plainly: on the
corrected corpus the sequence model is now indistinguishable from predicting
the mean, rather than worse than it. It is still not positive, so the claim is
unchanged.

**Tra2-beta is still no evidence either way.** All four motif correlations move
by 0.01 or less, and the overlap with our own ESE term stays at +0.36 to +0.52.

**The designability index still does not predict cross-exon skipping.** Raw
−0.121 to −0.126, partial given exon number −0.032 to +0.018. Both are nothing,
before and after.

## What is withdrawn

**The five "unskippable" exons were never measured.** `peak_skipping_index.py`
reported exons 20, 21, 65, 68 and 70 with a peak skipping of 0%, which would
rank them as the hardest exons in the gene. **Every valued row for all five is
a censored UWA table cell** — 22, 6, 2, 4 and 12 rows, 46 in all, 100%
categorical. After correction those exons have no measurement at all, which is
a different and more honest statement than a zero.

The standing note that exon 65's zero is probably real does not depend on this:
it rests on Goossens et al. finding no skipping for exon 65 with matched PMOs,
which is an independent source and still stands. What is withdrawn is the
corpus's own apparent corroboration of it, which turns out to be one word in
one patent table.

**`rho(measurement count, measured response) = −0.127` becomes +0.032.** The
sign flips. Both values are nothing, so the conclusion — that research effort
is not the loudest pattern in the data — is unaffected, but the number should
not be quoted in either direction.

**Flanking intron length: −0.112 becomes +0.076.** This was already walked back
once, from −0.368 after the tie-breaking fix. It now flips sign as well. The
honest summary is that our database cannot test the Goossens intron-kinetics
claim at all, and never could.

## What got weaker, which is its own finding

The corrected corpus is not just smaller, it is thinner in the places that
carry cross-exon claims:

| comparison | exons before | exons after |
|---|---:|---:|
| per-exon measured response (`validate_exon_skippability.py`) | 49 | 17 |
| intron-architecture test | 49 | 17 |
| exons in the fitted model | 32 | 22 |
| exons rankable on peak skipping | 30 | 14 |

The drop is much larger than the 19% of rows removed, because the per-exon
response requires five ranked measurements from a source holding at least five
rows. Removing a few hundred rows takes whole sources below that floor, and
each one takes its exons with it.

So the Goossens replication, which already had no power, now runs on three
exons against four and returns a Mann-Whitney U of exactly 6 of 12 — the null
value. **We should stop presenting that comparison as a replication attempt in
either direction.** It is not evidence; it is a sample too small to carry the
question.

`rho(peak, designability)` moves from −0.026 to +0.162 across 71 exons, and
from −0.083 to −0.051 on the 14 that can support the comparison. Both are the
same verdict — peak skipping and designability measure unrelated things — and
peak skipping remains built-and-rejected. What the correction sharpens is why:
`rho(peak, reporting sources)` rises from +0.333 to **+0.512**. On the
corrected corpus, how high an exon's best reported skipping is tracks how many
documents reported it more strongly than before.

## The pipeline now runs on the corrected corpus

Originally this change stopped at the analysis, leaving the repository's
committed evidence tables built from the uncorrected export. That gap is
closed: `data/eskip/measured_sites.tsv`, `feature_profile.tsv`,
`source_effect.tsv`, `exon_measurement_counts.tsv` and
`data/predictions/measurement_provenance.tsv` are all regenerated from the
corrected corpus, and each one now carries a header line saying so. The
figures built over them were rebuilt with them: `content-features.svg`,
`position-effect.svg`, `evidence-density.svg` and all 78 per-exon site maps.

`scripts/build_corrected_measurements.py` writes a whole corrected directory
laid out exactly like the export's own, so pointing `--measurements` at it is
the only change any script needs; none was modified.

What moved, and what did not:

- **`feature_profile.tsv` bin means move by at most 0.028**, and the shape of
  every feature is preserved: the GC step at 0.45 and the ESE step at 0.40 are
  still where they were, and the acceptor zone still beats the exon body.
  **Two bins do cross the 0.5 line**, and both were sitting on it already:
  the intronic `rel_pos` bin −0.2 to 0.0 moves 0.4951 → 0.5232, and the
  `ese_density` bin 0.2 to 0.3 moves 0.5078 → 0.4982. Neither carries a claim —
  0.495 and 0.508 were never "above" or "below" anything — but a reader
  comparing the old figure with the new one would see those two bars swap
  sides, so it is recorded here rather than left to be noticed.
- `source_effect.svg` is **byte-identical**, because it plots golodirsen's site
  and none of golodirsen's rows were excluded.
- `feature-scoreboard.svg` is unchanged: it is built from the prediction
  tables, not from the corpus.
- The per-exon site maps lose the sites that were censored, non-DMD or
  duplicated. Exon 79 is the only map that does not change.
- **`exon_measurement_counts.tsv` falls hard in places**, and that is the point
  of the exercise. Exon 3 goes from 17 measurements to 1, exon 10 from 22 to 8,
  exon 2 from 96 to 45. Those exons were never as well evidenced as the counts
  said.

The candidate shortlist, the exon priority table and the approved-drug ranks
are **untouched**, because the scoring function reads sequence only and never
reads a measurement.

## Method, and what it cannot see

The before values are main's committed numbers, re-run here rather than copied,
so they include the tie-averaged ranking fix from PR #24. The after values come
from the same scripts with `--measurements` or `--table` pointed at the
corrected directory. No script was modified. The corrected table is a
derivative of the eSkip-Finder export and stays in project files, never the
repository.

The exclusions are the audit's, which means they are as good as the documents
the audit could reach. Google Patents rate-limits hard and omits the sequence
listing from most EP and WO pages, so roughly half the corpus by row count was
never read against its source. There are almost certainly more censored
categorical entries and more family duplicates in the half that was not
checked, and they will be pointing the same way as the ones that were.
