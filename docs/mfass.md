# MFASS: an independent test of the design rules

Everything this project knows about what makes an exon-skipping ASO work comes
from **one** source of measured numbers: the eSkip-Finder export, itself curated
from other people's patent filings, where the source document explains as much of
the variance in reported efficiency as any sequence feature — because source
stands in for assay conditions that the corpus never records (see
[data-provenance.md](data-provenance.md)). That is a bad position to be in. This
document brings in a second, wholly independent measurement set and asks what it
does and does not say about our rules.

- **Data:** MFASS, a multiplexed functional assay of splicing by Sort-seq.
  Cheung R, Insigne KD, Yao D, Burghard CP, Wang J, Hsiao Y-HE, Jones EM,
  Goodman DB, Xiao X, Kosuri S. *A multiplexed assay for exon recognition
  reveals that an unappreciated fraction of rare genetic variants cause
  large-effect splicing disruptions.* Mol Cell 2019;73(1):183-194.
  PMID 30503770, doi:10.1016/j.molcel.2018.10.037.
- **Where we got it:** GEO **GSE120695** holds per-bin read counts only. The
  processed table the authors tell readers to use is
  `processed_data/snv/snv_data_clean.txt` in their own repository,
  `github.com/KosuriLab/MFASS`, fetched over `raw.githubusercontent.com`.
  That repository carries **no licence file**; the data are public and the paper
  is the thing to cite.
- **Scripts:** `scripts/fetch_mfass.py`, `scripts/analyse_mfass.py`.
  Results table: `data/mfass/mfass_rule_tests.tsv`. The slim variant table is
  gitignored, like the eSkip-Finder export.

---

## Read this before using any number below: where the analogy breaks

MFASS changes **one base of an exon's own sequence** and measures what that does
to inclusion. We are choosing where to put **an oligo that masks 20-25 bases**.
Those are different experiments and they fail to line up in at least six ways.

1. **Destroying a motif is not covering it.** A substitution can abolish an
   enhancer hexamer outright. An oligo occludes a stretch of pre-mRNA; whether
   that removes the same recognition event depends on the protein, its
   footprint and its kinetics. MFASS measures the first, we need the second.
2. **It is a 170 nt minigene in HEK293T.** Each construct is upstream intron +
   exon + downstream intron and nothing else. Real exon definition in DMD runs
   across introns of tens to hundreds of kilobases, with splicing order,
   elongation rate and chromatin all in play. None of that exists here. The
   cells are not muscle, so the muscle-specific splicing factors are absent and
   SR/hnRNP stoichiometry is wrong.
3. **The exons are too small.** MFASS exons run 18-99 nt, median 81. DMD's
   internal exons run far longer, so "the first 20% of the exon" means about
   16 nt here and up to 54 nt there. Any positional rule is being tested on a
   much shorter ruler than the one it was written for.
4. **DMD is barely in it.** Exactly **two** DMD exons are present, verified by
   exact sequence match against NG_012232.1: **ENSE00001614720 = DMD exon 3**
   (93 nt, NG 494,790-494,882) and **ENSE00001640206 = DMD exon 4** (78 nt,
   NG 499,750-499,827). 24 rows between them, 2 exonic variants surviving QC, no
   splice-disrupting variants. This is a test of the rules on other people's
   exons, not a test on ours.
5. **The readout is not percent skipping.** It is a sorted-bin inclusion index
   on a reporter, and the delta is against that exon's own natural control. It
   is not on the same scale as an RT-PCR skipping percentage and must never be
   pooled with one.
6. **The library is variant-driven, not design-driven.** Positions are sampled
   where ExAC happened to record a variant, not uniformly, so coverage within an
   exon is uneven and the window-level tests below inherit that unevenness.

What survives all six is one shared question, and it is the right one:
**which positions in an exon carry splicing information that costs inclusion
when it is removed?** That is what an exon-skipping ASO is hunting for.

## What we kept

Of 32,669 rows: 2,339 natural controls, 1,358 controls, and 28,972 mutants, of
which 1,239 carry no delta inclusion index. A mutant row is kept only if its
construct differs from its own natural control at **exactly one position**.

**7,770 mutant rows fail that check and are dropped.** They come from 725 exons
whose stored natural control is a wholly different sequence (12+ differences),
and neither `rel_position` nor `ref_allele` reproduces the construct reliably
enough to recover them — `sequence[rel_position-1]` matches the alt allele for
only 22,778 of 28,972 mutant rows. Dropping them is conservative and it costs
27% of the data; it also removes those 725 exons entirely rather than sampling
them thinly, which is a selection we cannot rule out as benign.

**19,963 variants kept, across 1,639 exons**: 10,143 exonic, 9,820 intronic.

Coordinates were verified rather than assumed. The construct sequence is always
in transcript orientation, but `intron1_len` and `intron2_len` are given in
genomic left-to-right order, so **on the minus strand the upstream intron length
is `intron2_len`**. Requiring `AG` immediately before the exon holds for
1,179/1,179 plus-strand natural constructs using `intron1_len` and 1,160/1,160
minus-strand ones using `intron2_len`. The authors' own `rel_position_feature`
column disagrees with this on minus-strand rows and is not used.

Variants in the first and last three exonic bases sit in the splice-site
consensus and are excluded from every exonic test, leaving 9,434.

---

## T1 — the ESE term points the right way. This is the real result.

Delta ESRseq over the exon (alt minus ref, using the same
`data/esr/esrseq_scores.tsv` table the scoring pipeline uses) against the
measured delta inclusion index:

| | rho | n |
|---|---|---|
| all exonic variants | **+0.188** | 10,143 |
| excluding the splice-site consensus | **+0.200** | 9,434 |
| delta GC alone | +0.090 | 9,434 |
| delta ESRseq given delta GC (partial) | **+0.181** | 9,434 |
| delta ESRseq given purine change (partial) | +0.201 | 9,434 |

A variant that lowers the ESRseq score lowers inclusion, in the direction and
roughly the magnitude our pipeline assumes, and it is **not base composition
restated** — it survives conditioning on the GC change almost intact.

This matters because the ESE term is the single feature carrying our fitted
model (`ese alone` scores rho 0.254 against eSkip-Finder, more than GC, position
or binding energy), and until now it had only ever been validated against
patent-derived numbers. It now holds on a different assay, a different readout,
a different cell type and 1,639 other people's exons.

## T2 — the same thing as a gradient, and it is monotone

Splice-disrupting-variant rate by delta ESRseq quintile, most-lowering first:

| quintile | delta ESRseq | n | SDV rate | median delta inclusion |
|---|---|---|---|---|
| Q1 | -5.13 .. -1.53 | 1,886 | **7.7%** | +0.0150 |
| Q2 | -1.53 .. -0.71 | 1,886 | 4.1% | +0.0236 |
| Q3 | -0.71 .. +0.06 | 1,886 | 2.1% | +0.0305 |
| Q4 | +0.06 .. +1.00 | 1,886 | 1.5% | +0.0371 |
| Q5 | +1.00 .. +6.33 | 1,890 | **0.7%** | +0.0439 |

An **eleven-fold** spread in the rate of large-effect splicing disruption,
monotone across all five bins, ordered by a hexamer table published in 2011 and
used here with no refitting.

**The honest caveat on T1 and T2:** ESRseq (Ke et al. 2011) was itself derived
from a minigene splicing reporter. MFASS is a different library, different lab,
different exons and a different readout, but it is the *same experimental
paradigm*. This is an out-of-sample confirmation, not an out-of-paradigm one.

## T3 — the acceptor zone does not transfer. Negative result.

Rule R3 says a good target window starts between 10 nt upstream of the acceptor
and 20% into the exon. The MFASS analogue — are exon-body variants in the first
20% more disruptive? — says no.

| band | n | SDV rate | median delta inclusion |
|---|---|---|---|
| acceptor 0-20% | 1,593 | 2.9% | +0.0319 |
| middle 20-80% | 6,131 | 3.5% | +0.0303 |
| donor 80-100% | 1,710 | 2.5% | +0.0304 |

Relative position against delta inclusion: **rho +0.011**. Flat.

Two readings, and we cannot separate them here. Either acceptor proximity is not
about enhancer content in the exon body at all, or MFASS cannot see the thing
R3 is actually exploiting — because the strongest version of R3 puts the oligo's
5' end *upstream of the exon*, covering the 3' splice site and polypyrimidine
tract, which no exonic substitution can touch. T4 says the second reading has
teeth.

## T4 — where the information actually sits

All variants, by distance from a splice site:

| zone | n | SDV rate | median delta inclusion |
|---|---|---|---|
| acceptor -1..-3 | 203 | **39.4%** | -0.0175 |
| polypyrimidine -4..-20 | 2,193 | 4.7% | +0.0314 |
| upstream intron, distal | 3,079 | 1.6% | +0.0338 |
| exon body | 9,434 | 3.2% | +0.0305 |
| donor +1..+6 | 480 | **30.6%** | +0.0059 |
| downstream +7..+20 | 2,160 | 0.6% | +0.0333 |
| downstream intron, distal | 1,705 | 0.2% | +0.0343 |

The splice sites themselves hold an order of magnitude more information than
anything in the exon body. A base at the acceptor is 12x more likely to be
disruptive than a base in the exon body and 25x more likely than one 20 nt
further into the intron.

Read as ASO advice this says: **cover the 3' splice site**. It supports the
shape of R3 — reach upstream of the acceptor — while T3 removes the support for
the exon-body half of the same rule. It is also an independent confirmation of
the intronic-window guard: a window parked wholly in the distal intron sits in
the two zones with SDV rates of 1.6% and 0.2%, the least informative sequence in
the construct.

## T5 — at oligo scale, nothing we use transfers. Negative result.

The closest analogue to an actual design decision: 20 nt windows, each scored
for the disruptiveness of the variants that fall inside it, ranked within their
own exon (so exon-to-exon differences cannot carry the correlation) and pooled.
1,948 windows across 153 exons.

| window feature | vs window mean delta inclusion | vs window SDV rate |
|---|---|---|
| ESE density | -0.036 | +0.052 |
| GC | +0.035 | -0.006 |
| position in exon | -0.131 | +0.008 |

All flat. The one term pointing anywhere is position against mean delta
inclusion at -0.131, and it points **the wrong way for R3** — later windows,
nearer the donor, are the more disruptive ones.

This is the most useful negative in the document, because it isolates what T1
actually established. **Our ESE term is validated as "this change destroys an
enhancer", not as "this 20 nt window is enhancer-rich".** The second is what the
design pipeline computes. A window's static ESE density tells you little here
about how much splicing information that window holds; what predicted
disruption was the *delta* a specific substitution made.

Two caveats keep this from being fatal. Window coverage is uneven, because ExAC
variants are not spread evenly across an exon, and 20 nt is a quarter of a
median MFASS exon where it is a tenth of a DMD exon — the windows overlap each
other heavily and there is little room for a positional rule to show itself.

**Method note worth carrying.** The first version of T5 broke rank ties by array
index. Most windows have an SDV rate of exactly zero, so an index-ordered
ranking of that column reproduced window position and manufactured a correlation
of **+0.917** between position and SDV rate. Tie-averaged ranks give +0.008. Any
within-group ranking in this repo over a mostly-tied column needs the same care.

## T6 — exon-level composition and baseline inclusion

Across the 2,339 natural controls, against the exon's own baseline inclusion
index: exon GC **-0.018**, ESE density **+0.101**, exon length +0.049. ESE
density points the right way again, weakly; GC is flat. Note that baseline
inclusion is near the ceiling for most of these exons, so the dynamic range is
small.

---

## Verdict

| rule | MFASS says |
|---|---|
| ESE term, direction and magnitude | **confirmed**, rho +0.200, 11x gradient, survives a GC control |
| ESE term as static window content | **not supported**, rho +0.05 at oligo scale |
| R3, acceptor zone inside the exon | **not supported**, rho +0.011 |
| R3, reaching upstream over the 3' splice site | **supported indirectly**, 39.4% vs 3.2% SDV rate |
| R4, GC | **not tested** — GC enters our scheme through duplex stability, which MFASS cannot see. For what it is worth, exon GC against baseline inclusion across 2,339 natural exons is rho -0.018 |
| R2, intronic-window guard | **supported**, distal intron is the least informative sequence in the construct |

What MFASS does not do, and what no amount of further work on it will do: it
cannot calibrate a skipping percentage, cannot rank DMD exons against each
other, cannot see chemistry or delivery, and cannot break the
source/conditions confound in the eSkip-Finder numbers. It replaces none of that. It is a second
opinion on one feature, and that feature passed.

## Prior art worth knowing about

**eSkip2 has already done the obvious next step.** Chiba S, Kunitake K, et al.,
*eSkip2 prioritizes exon-skipping antisense oligonucleotide target regions
across exon-intron contexts*, preprint, doi:10.64898/2026.05.05.722571 — from
the eSkip-Finder group — reports a genome-pretrained foundation model
**jointly trained on ASO activity data and SNV-derived splicing perturbation
data**, with prospective dual-targeting ASO design for DMD exon 46 and
dose-dependent dystrophin restoration. The abstract was read directly this
session and confirms the joint-training design; the per-dataset counts — **568
filtered ASO examples and 30,015 MFASS variants** — were recorded in this
project's earlier literature sweep (PR #15) from the preprint itself. Their data
repository is promised "upon publication" and is not yet populated.

So combining MFASS with eSkip-Finder is not a new idea, and anyone presenting it
as one will be corrected. What is ours is the audit above: which of our specific
rules survives contact with it, and which does not.
