# The common-variant design filter, and conservation as a non-feature

December 2026. Tags: **[S]** sourced · **[C]** computed here · **[E]** estimate.

Three things came out of reaching public genome annotation for the first
time: a filter that is worth having, a feature that is worth nothing, and an
inconsistency in our own reference that nobody had noticed. The filter is the
only one that changes a recommendation.

## 1. Common variants in the target window [S/C]

One ASO is given to every patient. Where the target window covers a common
polymorphism, some of those patients receive a mismatched oligo.

That belongs in the **design filter and not in the score**, and the
distinction is load-bearing here. Scores in this repository are within-exon
rank sums; every cross-exon claim built on them moves when the model moves,
and we have watched that happen twice. Claims built on the filter do not,
because the filter reads an absolute property of the window. Folding variant
overlap into the score would quietly convert a hard, transferable fact into
one more soft, exon-local one. So it emits a flag and never a rank term.

**The table** [S]: `data/reference/dmd_common_variants.tsv`, from gnomAD
`gnomad_r4` on GRCh38 by `scripts/fetch_gnomad_common_variants.py`. Short
variants over the DMD coding exons and 75 nt of flanking intron with allele
frequency 0.001 or more, over the exome and genome allele counts added.
**122 variants over 55 of 79 exons**, out of 16,637 gnomAD returns. Positions
are stored exon-relative in the literature's notation, so nothing downstream
carries genomic coordinates.

**What it changes** [C], scoring 20/21/22/25/30-mers over the whole window
including junctions:

| exon | candidates | pass rate before | after | windows on a variant | variants in exon |
|---|---|---|---|---|---|
| 34 | 1,042 | 89.3% | **89.3%** | 0 | 1 |
| 35 | 1,087 | 88.2% | **69.5%** | 236 | 2 |
| 23 | 1,252 | 72.1% | **53.4%** | 236 | 2 |
| 45 | 1,067 | 64.2% | 51.2% | 143 | 2 |
| 51 | 1,352 | 84.6% | 78.3% | 208 | 4 |
| 53 | 1,247 | 80.4% | 74.7% | 118 | 2 |

The before column reproduces the committed pass rates exactly, which is the
check that the rest of the pipeline did not move.

**Two consequences worth stating plainly.**

The lead exons swap order. Exon 34's single common variant sits at `-53`,
deep in the upstream intron where almost nothing reaches, so it costs that
exon nothing; exon 35 loses nearly a fifth of its candidate windows. On pass
rate, **34 now clearly beats 35** rather than tying it.

Exon 35 loses its fallback. `H35A(+19+48)`, one of the two genuinely
independent sites that was exon 35's design-slack argument, covers
**rs61733574** at `+33` (af 0.0039). What remains is `H35A(+81+110)`, which
overlaps the lead. **Both leads and all four approved drugs are clear**, and
a test pins that so it cannot change quietly when the table is refreshed.

**Three cautions that travel with any use of it.**

- The frequency is over all gnomAD samples. A variant that is rare overall
  can be common in one ancestry group, and gnomAD's grouped frequencies are
  not in this table. A window this filter calls clear is **not thereby clear
  for every population** — this is the filter's biggest weakness, and closing
  it needs the grouped frequencies, not more code.
- gnomAD's rows do not mark which variants failed its quality filters, so a
  flagged site should be confirmed before it is used to reject a lead.
- The 75 nt reach is a bound. A window reaching further into an intron is
  **not covered**, which is different from being clear; those get an advisory
  `variant_coverage_unknown` flag that does not fail them.

## 2. Conservation: flat [C]

The obvious feature a genome browser unlocks, and one we had never been able
to compute. The premise was reasonable: a window on a conserved exonic
enhancer should disrupt splicing more than one on a tolerant stretch.

Mean phyloP100way over each measured oligo's genomic window, against measured
Skip[%] on the corrected 4,058-row corpus, within blocks of (source, exon,
chemistry, length), minimum 5 per block, sample-size weighted, tie-averaged
ranks. 3,278 rows located, 145 blocks.
`scripts/analyse_conservation.py`, table in
`data/eskip/conservation_feature_test.tsv`.

| Feature | weighted rho | blocks | rows |
|---|---|---|---|
| **phyloP100way (conservation)** | **+0.053** | 106 | 2,241 |
| GC content | +0.216 | 96 | 2,153 |
| ESE sum (ESRseq) | +0.256 | 100 | 2,176 |
| position, toward acceptor | +0.168 | 106 | 2,241 |
| phyloP given GC (partial) | +0.020 | 72 | 1,886 |
| phyloP given ESE (partial) | **-0.004** | 72 | 1,847 |

**Do not add it to the scoring path.** Third null beside accessibility and
Pangolin, and the same shape: not weak, flat.

Two things make the null trustworthy rather than a pipeline bug. The GC, ESE
and position columns from the same run reproduce the committed +0.215 /
+0.256 / +0.179 to within 0.011, so the method is the usual one. And phyloP
over these windows has real spread — median 2.99, range 0.01 to 7.09 — so the
feature is flat, not constant.

## 3. The exon model, checked against a second source [C]

UCSC's `ncbiRefSeqSelect` entry for **NM_004006.3** on hg38 is an
independently curated view of the transcript our reference comes from.
`data/reference/dmd_exons_hg38.tsv`, by `scripts/fetch_ucsc_exon_spans.py`.

**All 79 transcript exon lengths agree exactly** with `dmd_exons.tsv`. Until
now the exon model rested on NG_012232 alone, and this is the first outside
confirmation of it.

**But it disagrees with `dmd_exon_spans.tsv`, the table scoring actually runs
on, at two exons:** exon 1 is seven nucleotides longer there (275 against
268) and exon 79 six shorter (2,703 against 2,709). The repository's two
reference tables were already inconsistent with each other and nothing had
noticed. Both differences are at the exon's 3' end, so **no exon-relative
offset moves** and no site name changes; neither exon is a skipping target.
`tests/test_hg38_exon_spans.py` pins both so a third cannot appear quietly.

A separate check, worth keeping: three common variants sit where NG_012232
carries the **alternate** hg38 allele rather than the reference one —
rs228406 (exon 21 `+23`, af 0.68), rs1800275 (exon 48 `+184`, af 0.22) and
rs1800280 (exon 59 `+142`, af 0.92). Our reference is one haplotype among
several, and at exon 48 `+184` it is the 22% one. The other 103 single-base
variants match the reverse complement of our reference exactly, which is what
validates the whole exon-relative mapping.

## Reproducing any of this

All three scripts need the Claude Science plugin's skill folders for their
service calls and are not run in CI, because they need the network:

```
python scripts/fetch_ucsc_exon_spans.py       --skill-dir <sci-bio-gene-regulation> --write
python scripts/fetch_gnomad_common_variants.py --skill-dir <sci-bio-human-genetics> --write
python scripts/analyse_conservation.py        --skill-dir <sci-bio-gene-regulation> --write
```

The committed tables are what the offline tests check, so a clean clone needs
none of this.
