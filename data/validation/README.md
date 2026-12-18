# DMD exon-skipping ASO validation set (v1)

`dmd_aso_validation_set.tsv` — 66 antisense oligonucleotide sequences with provenance,
for validating exon-skipping target predictions.

Built 2026-12-18.

## What's in it

| Source | Rows |
|---|---|
| FDA-approved drugs (eteplirsen, golodirsen, viltolarsen, casimersen) | 4 |
| US9758783B2 (Univ. of Western Australia / Wilton et al.), SEQ ID 1–62 | 62 |

Covering 39 distinct DMD exons. No duplicate sequences.

## How the sequences were obtained — and why this way

The obvious route (download the patent, copy the sequence table) does not work here:

- `patents.google.com` refuses automated downloads from this network.
- The USPTO full patent PDFs are **scanned page images**, so text extraction returns
  nothing and OCR would be unreliable for nucleotide strings — exactly the kind of
  data where a single misread character is both silent and fatal.

So the sequences are **derived from the reference genome, not transcribed.**

The UWA oligo names encode everything needed. `H5A(+35+65)` means: human DMD,
exon 5, Acceptor frame, nucleotides +35 to +65. The ASO is the reverse complement
of that window. So the pipeline is:

1. Fetch `NG_012232.1` (DMD RefSeqGene) from NCBI — 79 annotated exons.
2. Read only the short oligo **names** out of the patent.
3. Compute each sequence from the reference.

This replaces human/OCR transcription with a deterministic computation, and it
gives exact genomic coordinates for free.

### Coordinate conventions

- `H<exon>A(+m+n)` — acceptor frame. `+1` = first nucleotide of the exon.
  Negative values run into the upstream intron (`-1` = last nucleotide of that
  intron). There is no zero position.
- `H<exon>D(+x-y)` — donor frame. `x` exonic nucleotides counted back from the
  exon's 3' end, plus `y` nucleotides into the downstream intron.

The donor-frame rule is **empirically fitted**, not taken from documentation. See
the verification below.

### Verification

Derivation rules were checked against sequences actually printed in US9758783,
retrieved individually as short excerpts. All matched character for character:

| Oligo | Frame tested |
|---|---|
| H5A(+35+65) | acceptor, exon-internal |
| H12A(+52+75) | acceptor, exon-internal |
| H17A(-07+23) | acceptor, negative/intronic |
| H58D(+17-07) | donor |
| H66D(+13-17) | donor |
| H4D(+14-11) | donor |
| H68D(+23-03) | donor |

Two further independent checks fell out of the data rather than being arranged,
which is the kind of evidence worth more than a deliberate test:

- **Golodirsen** and **viltolarsen** are both exact substrings of the window derived
  for patent SEQ ID 59, `H53A(+33+65)`.
- **Casimersen** is an exact substring of the window derived for SEQ ID 55,
  `H45A(-03+25)`, sharing its start coordinate exactly.

The four approved-drug sequences were each confirmed to be the reverse complement
of a **unique** contiguous window in `NG_012232.1`, inside the expected exon. Any
single-character error would have broken that match.

Casimersen turns out to span the intron 44 / exon 45 boundary — `H45A(-03+19)`,
3 intronic + 19 exonic nucleotides — not wholly exonic as is often assumed.

## Honest limitations

- **Skipping efficiency is empty for nearly every row.** The patent text extracted
  did not state efficiencies. Do not treat absence as zero.
- **Table 1A vs 1B assignment** for SEQ IDs 31–51 and 60–62 is marked lower
  confidence; those rows appear to come from the "cocktail" (combination) tables,
  and the group headers were read indirectly.
- **Chemistry for the patent rows** is the 2'-O-methyl / phosphorothioate chemistry
  described in the specification generally. Individual rows were not confirmed.
- **Exon numbering** follows the 79 exon features annotated on `NG_012232.1`. This
  matched the patent on every oligo tested, but is worth re-checking if a row ever
  looks wrong.
- The approved-drug sequences were recalled from public knowledge and then verified
  computationally as described. They are not transcribed from a retrieved FDA label.

## Not yet done

- Family members `US10287586B2`, `US10781450B2`, `US11447776B2`, `US12709749B2`,
  `US8637483`, `US20160177301A1` are continuations sharing one specification with
  US9758783, so they likely add little new sequence. Other UWA families (the
  exon-51 and exon-53 specific ones) are the better next target.
- ASOs from the eSkip-Finder paper and wider literature.
- The Leiden LOVD database is **deliberately excluded**: its terms prohibit scraping.

## Reproducing

```bash
# needs NG_012232.1 at /tmp/pat/NG_012232.gb
python3 scripts/make_tsv.py out.tsv

# spot-check any oligo name
python3 scripts/build_table.py "H53A(+33+65)" "H45A(-03+25)"
```

`scripts/names.tsv` holds the SEQ ID / exon / oligo-name list read from the patent —
the only hand-copied input, and all of it short tokens rather than sequences.
