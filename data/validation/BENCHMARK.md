# Does OligoWalk accessibility pick out known-good ASOs?

Short answer: **no, and that is worth knowing before we build on it.**

Run 2026-12-18. RNAstructure 6.4 OligoWalk, GPLv2, from bioconda.

## What was tested

The hypothesis behind using a folding engine for ASO design is that effective
exon-skipping oligos bind *accessible* regions of the pre-mRNA. If that holds,
the 66 known-good sequences in `dmd_aso_validation_set.tsv` should score better
than arbitrary windows in the same exon.

Method:

- For each of the 39 exons carrying a known ASO, take the exon plus 50 nt of
  flanking intron on each side.
- Walk a 25-mer across every position with `OligoWalk -m 2 -s 0` (refold whole
  target, optimal structure). 8,570 windows in total.
- For each known ASO, find the window best matching its target site and rank it
  against all windows in that exon.

Three terms were ranked separately, so that a positive result could be
attributed to something:

| Term | Meaning |
|---|---|
| `overall` | OligoWalk's headline number: duplex plus structure penalties |
| `break_target` | Cost of opening the target's own structure — pure accessibility |
| `duplex` | Oligo:target affinity alone, ignoring structure |

Because the patent oligos cluster near the exon 5' end **by design** rather than
by thermodynamics, every ASO was also ranked against a **position-matched null**:
only windows at a similar relative position within the same exon.

## Results

Percentile rank of known ASOs. 50 means no better than a random window.

| Term | vs all windows | vs position-matched |
|---|---|---|
| `overall` | 63.8 | 55.9 |
| `duplex` | 79.4 | 62.5 |
| `break_target` (accessibility) | **31.4** | **39.1** |

Read that bottom row carefully. Accessibility does not merely fail to separate
the known-good sequences — it points the **wrong way**. Known ASOs sit in regions
that are *harder* to open than about two thirds of the alternatives.

### The apparent signal is mostly GC content

Across all 8,570 windows:

```
corr(duplex, GC)            -0.993
corr(overall, GC)           -0.695
corr(duplex, break_target)   0.484
```

`duplex` is GC content wearing a thermodynamic hat — the correlation is -0.993.
So the strongest-looking column in the table above is close to saying "known ASOs
are GC-rich", which we did not need a folding engine to discover. And because
GC-rich regions are also more structured, the duplex and accessibility terms
partly cancel inside `overall`.

### The four approved drugs

| Drug | Exon | `overall` pct | position-matched | accessibility pct |
|---|---|---|---|---|
| eteplirsen | 51 | 26.6 | **1.7** | 31.8 |
| golodirsen | 53 | 91.3 | 76.8 | 64.1 |
| viltolarsen | 53 | 85.7 | 66.1 | 64.1 |
| casimersen | 45 | 85.7 | 78.0 | 27.1 |

This is the one genuinely encouraging line in the whole benchmark, and it needs
stating carefully because n=4. Three of the four approved drugs rank high. The
one that ranks at the very bottom — 1.7th percentile against its position-matched
null — is eteplirsen, whose clinical benefit is the most contested of the four.

That is suggestive, not evidence. With four data points and one striking case it
would be easy to tell ourselves a story. But it is the kind of pattern worth
holding onto and re-testing once we have efficiency data attached to more rows.

## Follow-up: tested against MEASURED skipping, not just "was patented"

Everything above used a weak label — a sequence counts as good if someone
patented or approved it. The eSkip-Finder export gives real skipping
percentages, so the same terms were re-tested against those.

That dataset carries a large source confound (each applicant shows its own
molecule favourably), so correlations are computed **within groups matched on
source, chemistry, exon, concentration, cell type and delivery**, then
aggregated. Spearman rho, oriented so positive means the feature helps.

On the 565 measurements that map to a scanned 25-mer window, across 58 groups:

| Feature | median rho | groups positive |
|---|---|---|
| `overall` (OligoWalk headline) | +0.266 | 79% |
| **GC content alone** | **+0.270** | 71% |
| `duplex` | +0.205 | 72% |
| `break_target` (accessibility) | **+0.000** | 40% |

Two things follow, and the second one corrects what I wrote above.

**1. The negative result holds, and is now much stronger.** Accessibility sits
at exactly zero against real efficiency data. The earlier finding was against a
weak label and could have been an artefact of how patents get written; it isn't.

**2. OligoWalk buys nothing over counting G and C.** Its headline score (+0.266)
does not beat plain GC content (+0.270) on the same measurements. All of the
apparent predictive value is base composition.

**But GC content is real signal, not a confound.** My framing above — "GC content
wearing a thermodynamic hat" — was half right. It is correct that `duplex` is
essentially GC. It was wrong to imply that made the signal empty. Across 2,459
measurements in 229 length-matched groups, GC content predicts skipping at
rho = +0.258, the same effect size as oligo length (+0.258) measured separately
in this project. GC is one of the better simple features we have.

The right conclusion is therefore sharper than the one I first drew: **use GC
content directly and skip the folding engine**, rather than treating GC as noise
to be controlled away.

## What this changes

- **Do not build a ranking on OligoWalk's accessibility term.** It is flat
  against measured efficiency and points the wrong way against the patent label.
- **Do not run OligoWalk for scoring at all.** It costs about a minute per exon
  and does not beat GC content, which is free.
- **Do use GC content as a feature**, at an effect size comparable to length.
- Thermodynamics alone looks insufficient for splice-switching ASOs. This is
  consistent with eSkip-Finder's own design, which leans on sequence and
  splicing features rather than folding energy.
- The next thing worth building is **ESE/ESS motif scoring plus splice-site
  strength**, with structure as at most a secondary filter. Worth checking
  whether the ESE hexamer scores carry the same GC confound, since GC-rich
  hexamers are common in ESE tables — if they do, part of their apparent value
  is the GC effect rediscovered.
- OligoWalk stays useful for what it actually does well: checking shortlisted
  candidates for self-structure and oligo-oligo dimerisation, which the
  `intra_oligo` and `inter_oligo` columns give directly.

## Caveats

- OligoWalk's nearest-neighbour parameters are RNA/DNA only. There are no 2'-OMe
  or PMO parameters, so these are within-chemistry relative rankings, not
  affinities for the real molecules.
- Only the optimal structure was used (`-s 0`). Suboptimal sampling (`-s 3`) is
  more thorough but took over 10 minutes per exon, versus ~1 minute.
- 50 nt of intron flank is a modest approximation of pre-mRNA context.
- Known-good here means "disclosed in a patent or approved", not "high skipping
  efficiency". Almost no efficiency values are attached yet. A set of sequences
  someone thought worth patenting is a weaker label than a measured one, and
  some patented sequences are presumably poor.

## Reproducing

```bash
python3 scripts/scan.py 51 53 45     # scan given exons, cached per exon
python3 scripts/analyse.py           # ranks and correlations
```

Per-ASO output is in `benchmark_results.tsv`.
