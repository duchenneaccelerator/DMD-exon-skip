# Exons 1-25, read in depth

December 2026. Tags: **[S]** sourced · **[C]** computed here · **[E]** estimate.
Table: [`data/predictions/exons_1_25.tsv`](../data/predictions/exons_1_25.tsv),
by `scripts/build_exons_1_25.py`.

Every filter this repository has, applied to the first quarter of the gene at
once: the intronic-window guard, the design filter, the new common-variant
filter, the absolute calibrated cut points, prevalence, and the measured
evidence. Twenty-five exons covering ABD1 and hinge 1, the R1-R6 rod repeats,
the umbrella 17-22 block, three of the four duplication exons, and the first
two members of the in-frame rod platform.

**Read the verdict column as designability and nothing else.** It says how
much room a programme has to choose a site and keep a fallback. Nothing here
ranks these exons by predicted skipping efficiency, and nothing could: held
out by exon, R² on absolute Skip[%] is negative.

---

## The finding that matters most: there is almost no evidence here [C]

**Twenty of the 25 exons have no measured skipping value at all** once
inequality-bounded rows are set aside. Only exons 2, 10, 16, 23 and 25 have
a real number, and three of those have one or two rows.

The corpus appears to say otherwise. Fourteen of these exons carry a
measurement of exactly **30.00%**, and those twelve-odd identical values are
one paper: *Antisense Oligonucleotide-induced Exon Skipping Across the Human
Dystrophin Gene Transcript*, Mol Ther 15(7) 2007 [S]. It contributes **54
rows across 54 exons and reports only two distinct values, 10 and 30** —
with the recorded relation `<` and `>`. They are **bounds presented as
points**: ">30%" and "<10%" stored as 30.00 and 10.00.

This is the same class of error the source audit caught in the UWA
categorical cells, and the corpus already carries the column that reveals
it. **273 of 4,058 usable valued rows (6.7%) are inequality-bounded and
stored as point values** [C]: 104 `<`, 85 `>`, 77 `<=`, 7 `>=`. **39 of 79
exons have no unbounded measurement at all**, and exon 35 — our lead — is
one of them, which independently corroborates what the audit found by
reading its filings.

Nothing downstream of this treats a bound as censored. That is a correction
worth making, and it is not made here; this document only records it. It
does not move the headline +0.331, which is a within-block rank correlation
over blocks dominated by sources that report real numbers.

**So every ranking below is a designability ranking.** For exons 1-25 there
is no measured alternative, and the 17-exon cross-exon power limit is not
even the binding constraint: **only exons 2 and 10 have a single source
block of five or more rows** [C].

---

## What to pursue

### The three strongest, on design alone [C]

| exon | zone sites | sites anywhere | fallback blocks | pass rate | common variants |
|---|---|---|---|---|---|
| **14** | 75 | 120 | 2 | 83.1% | 2 |
| **10** | 53 | 151 | 3 | 87.0% | **0** |
| **21** | 36 | 236 | 3 | 56.1% | 2 |

**Exon 10 is the one to look at first.** It is the only exon in this block
with good design slack *and* real evidence: three independent fallback
blocks, 151 high-quality sites, **no common variant anywhere in it**, and
seven unbounded measurements from two sources reaching 79% [C/S]. Nothing
else in 1-25 has both. Its catch is prevalence — 0.405% of all DMD as a
single in-frame skip [E], about a seventh of exon 45's franchise.

**Exon 14** has the widest acceptor zone in the block and two fallback
blocks, with the same 0.405% prevalence. Its only evidence is one bounded
">30%" row, so it is a design bet, not an evidence-backed one.

**Exon 21** is designable but needs a partner: it is out-of-frame and sits
in the 17-22 umbrella, so it costs two ASOs per patient.

### Worth pursuing, with a named weakness

Exons **6, 9, 13, 18, 20** clear the bar with two or more fallback blocks and
at least one acceptor-zone site. **Exon 6 is the pick of the duplication
exons**: 22 zone sites, two fallback blocks, **no common variant**, and the
FTO review found no granted claim to skipping it [S,
[`fto-duplication-exons.md`](fto-duplication-exons.md)]. Exon 9 carries
**eight common variants**, the most in the block, which is a real constraint
on where its ASO can sit even though sites remain.

Exons **3, 4, 24** are single-site exons: one fallback block each. Exon 4 has
26 high-quality sites in total and exon 24 has 77, so neither has the slack
to lose a lead in the wet lab and keep going.

---

## What not to pursue

### Three exons have no good site at all [C]

| exon | high-quality sites in the whole exon | note |
|---|---|---|
| **2** | **0** | 45 measurements, the best-measured exon here, and no designable site |
| **15** | 1 | 44.0% pass rate, the second-lowest in the block |
| **5** | 5 | two fallback blocks, but only five sites to fill them |

**Exon 2 is the sharpest result in this document.** It is the most-measured
exon in 1-25 by a factor of five, it is 1.8% of all DMD as a duplication
[E], and the pipeline finds **zero** high-quality sites in it under the
absolute cut points. It is also the one exon here already taken — Nationwide
Children's scAAV9.U7.ACCA is in Phase 1/2 and three granted patents block
the AAV/U7 route to 2034 [S]. Two independent reasons, from different
directions, to leave it alone.

### Ten exons are off-zone only

Exons **7, 8, 11, 12, 16, 17, 19, 22, 23, 25** have high-quality sites but
**none in the acceptor zone**, where measured skipping runs about fourteen
times what it does at the far end of an exon. They are designable from a
worse starting position. That is a handicap, not a disqualification: the
position effect is a within-exon gradient, and two of the four approved
drugs fail a cut-point rule themselves.

**Exon 23 changed under the variant filter and the change is large.** It had
**20 acceptor-zone sites; it now has 0** [C]. Two common variants,
rs72468667 at `+22` and rs1800268 at `+72` (af 0.018), fall where almost
every acceptor-zone window must cross them. Exon 23 was named third on
design slack in `SYNTHESIS.md` after 35 and 34, and it is **0.648% of all
DMD as a single in-frame skip — the largest single-skip prize in exons
1-25** [E]. It keeps three fallback blocks and 92 sites off-zone, so the
exon is not dead; its acceptor zone is.

Across the whole gene the same rebuild moves the standing claim: **30 of 79
exons have no high-quality acceptor-zone site, not 28** [C]. Exons 23 and 14
account for the change at the top; exon 14 lost 32 zone sites and kept 75.

---

## Against the earlier strategy

The in-frame rod platform was argued for exons 24-47. **Its first two
members are the weakest part of it**: exon 24 is a single-site exon and exon
25 is off-zone only with one fallback block and four common variants. The
platform's case rests on exons 34 and 35 and on the block further along; it
does not rest on 24-25, and nothing in 1-25 displaces 34 as the lead.

The umbrella 17-22 block holds the two widest exons in the region, 20 and
21, but every one of its members needs a partner ASO. Exons 17, 19 and 22
are off-zone only, so the block's two good exons cannot be used alone.

**What would change these answers** is measurement, and specifically
measurement that is not a bound. Exons 10 and 14 are the two worth a wet-lab
panel from this block, exon 10 first because it is the only one where the
design and the evidence point the same way.

---

## What this cannot say

- Nothing here compares predicted efficiency between two exons. The cut
  points measure designability, and they do not predict skipping across
  exons (partial -0.032, +0.018 on the corrected corpus) [C].
- The common-variant filter reads gnomAD frequencies over all samples, so a
  window it calls clear is not clear for every ancestry group [S,
  [`variant-filter.md`](variant-filter.md)].
- Prevalence figures are estimates over a contested denominator; see
  [`exon-prioritization.md`](exon-prioritization.md).
- Duplication stoichiometry — whether an ASO skips one copy or both — is
  outside this pipeline entirely, and it is the live risk for exons 2, 6, 7
  and 8 [S].
