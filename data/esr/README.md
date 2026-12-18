# ESRseq hexamer scores

`esrseq_scores.tsv` — 2,272 hexamers with their ESRseq scores, tab separated,
no header: `hexamer<TAB>score`.

## Provenance

Ke S, Shang S, Kalachikov SM, Morozova I, Yu L, Russo JJ, Ju J, Chasin LA.
**Quantitative evaluation of all hexamers as exonic splicing elements.**
*Genome Research* 2011;21(8):1360-74. doi:10.1101/gr.119628.110
PMC3149502. Supplementary Table 1.

Obtained via the mirror in `PedroBarbosa/Prepare_SplicingPredictors`
(`src/ESRseq/scores.tsv`, GPL-3.0), because the authors' own distribution host
(www.columbia.edu) is not reachable from this project's build environment.

## Why we trust this copy

The paper reports 1,182 ESEseq hexamers (positive score) and 1,090 ESSseq
hexamers (negative score). This file contains exactly 2,272 unique 6-mers over
the ACGT alphabet, splitting 1,182 positive and 1,090 negative, with no zeros.
Those counts match the publication exactly, which is strong evidence the
mirror is faithful. `tests/test_regulatory.py` asserts all of it, so a
substituted or corrupted file fails the suite.

The remaining 1,824 of the 4,096 possible hexamers are absent because they did
not reach significance in the original assay. They are scored 0.

## Interpretation

Positive = exonic splicing enhancer (ESE), promotes exon inclusion.
Negative = exonic splicing silencer (ESS), promotes exon skipping.

For exon-skipping ASO design the sign matters: an ASO that blocks an
ESE-dense region should promote skipping, while one blocking an ESS-dense
region could make inclusion *more* likely. Scores run -1.061 to +1.034.
