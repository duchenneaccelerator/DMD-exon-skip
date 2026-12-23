# The eSkip-Finder database export

> **The corpus changed on 2026-12-23.** The pipeline now runs on the
> **corrected** eSkip-Finder corpus: the source audit's exclusions applied by
> `scripts/build_corrected_measurements.py`, leaving **4,058 usable valued rows
> of 5,021** (530 censored "No skipping" table cells, 100 rows that are COL7A1
> or mouse, 333 family duplicates). Every committed table and figure in this
> repository is built from that corpus. Counts of 5,021 rows, 77 exons or 1,269
> oligomers in the prose below describe the **uncorrected export** and are kept
> so the correction stays visible; see
> [`corrected-corpus-rerun.md`](corrected-corpus-rerun.md) for what moved and
> what did not. The headline +0.331 did not move.
>
> **Read every cross-exon number below with this in front of it:** the
> correction cuts the per-exon measured response from **49 exons to 17**, far
> more than the 19% of rows removed, because dropping rows takes whole sources
> below the five-row floor that response needs. No cross-exon claim here has
> the power it looks like it has.

## Where the data is, and why it is not here

The eSkip-Finder database (https://eskip-finder.org) carries no licence, and we
do not crawl it. The copy we work from was exported by the project owner through
the site's own export button, as a human user of the site. That is legitimate,
but it does not give us redistribution rights.

**We have never read the site's `robots.txt`.** An earlier version of this
paragraph stated its contents as fact. It does not describe anything anyone here
has seen: the host is unreachable from this environment, the container proxy
blocks it, and `WebFetch` returned `robots_disallowed` without content. The rule
not to crawl the site stands on the absence of a licence and on the export route
already being the sanctioned one, not on a file nobody has opened.

**The raw CSV and the cleaned table therefore live in project files, not in this
repository**, under `sequences/eskip/`. Only the code and the derived statistics
are versioned here. Revisit this if the authors grant terms; an email asking for
exactly that is drafted in `research/eskip-finder-author-email-draft.md`.

Cite: Chiba S, et al. eSkip-Finder: a machine learning-based web application and
database to identify the optimal sequences of antisense oligonucleotides for exon
skipping. *Nucleic Acids Res* 2021;49(W1):W193–W198. doi:10.1093/nar/gkab442

## Pipeline

```
python scripts/clean_eskip_export.py EXPORT.csv OUT.tsv --report REPORT.md
python scripts/analyse_length_effect.py
```

`scripts/eskip_export.py` repairs the export's CSV damage before anything else
reads it. Two defects, both of which corrupt data silently rather than loudly:

1. 133 of 9,064 rows carry an extra empty field at an inconsistent position, so
   every column after it shifts by one. Repaired by anchor validation against the
   columns with closed vocabularies.
2. One row's free-text appendix contains unescaped quotes around a comma and
   splits into 34 fields; the overflow belongs to the final column.

`scripts/clean_eskip_export.py` then normalises chemistry, parses the skipping
value (keeping qualitative statements separate from numbers), converts
concentration to micromolar, labels delivery method, and marks each row usable or
not with a reason.

## What came out

5,021 usable measurements, 1,269 unique oligomers, 77 exons — roughly nine times
the 566 values the 2021 paper fitted on.

## Traps, in order of how much they will cost you

1. **Source is a confound larger than any sequence feature.** These are mostly
   patent tables. An applicant reports its own molecule under favourable
   conditions and a competitor's under the house assay. Golodirsen ranges from
   0.1% to 90.5% depending on whose filing the row comes from. Fit per-source
   offsets; never pool absolute percentages across sources.
2. **Delivery and concentration dominate sequence.** The same oligomer moves from
   1% to 27% across a 1.25–40 µM series.
3. **Best-observed skipping per exon measures effort, not biology.** Exon 45 has
   251 oligomers tested and reaches 100%; exons with one or two oligomers tested
   top out at a suspiciously round 25% or 30%. Do not read a cross-exon
   skippability ranking off this table.
4. **Some rows are not human.** Exon 23 is dominated by mouse *Dmd* exon 23 work
   in H2K mdx cells (oligomer names like `DmdE23D(-3-14)`), while the export
   labels every row `human`.
5. **Round values are often figure-read.** Values of exactly 25.0 and 30.0 cluster
   in two sources and are mostly bins, despite carrying confidence flag 1.
6. **Split by exon, not by oligomer.** Published panels micro-walk the same exon
   in overlapping windows, so an oligomer-level split leaks heavily.
