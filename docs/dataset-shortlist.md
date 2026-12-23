# Public datasets worth going and getting

Swept 2026-12-23. A ranked shortlist, not a catalogue: each entry says what it
would settle for *this* project and what it would not, and entries that look
attractive but settle nothing are included so they are not rediscovered later.

Two findings frame everything below.

**First: no independent, non-patent curation of DMD ASO skipping measurements
exists in the open.** It was searched for directly and nothing was found. The
confound in our one measurement set — the source document explains as much of
the variance as any sequence feature, because it stands in for assay conditions
the corpus never records — cannot be fixed by sourcing a cleaner curation of the
same documents. It can only be addressed by **single-lab, single-protocol
panels** (#2, #7) or by moving to an orthogonal assay (#1, #3, #5).

**Second: the obvious next modelling step has already been taken, by the
eSkip-Finder group.** See #4. Combining MFASS with eSkip-Finder is prior art
with a wet-validated result behind it.

Availability and licence were checked this session where marked. Entries marked
**UNVERIFIED** are ones where the claim — usually whether a supplementary table
holds per-oligo numbers — could not be confirmed.

---

## 1. MaPSy hotspot exons, with a matched ASO rescue arm

1,074 clinically actionable exons from 71 genes, 32,112 QC-passing variants, a
massively parallel splicing assay in HEK293T with an RNA-seq readout — and then,
in the same paper and the same cells, ASOs tiled to the splice sites and
branchpoints of the hotspot exons, with RT-PCR quantified reversion.

- Zenodo **10.5281/zenodo.14860734** ("Dataset for One-Size-Fits-Many…",
  12 Feb 2025, 860.7 MB across five files). Preprint bioRxiv
  **10.1101/2024.12.07.627366**; published PNAS 2025,
  **doi:10.1073/pnas.2425659122**. Fairbrother lab / Geisinger.
- **Available now:** yes, Zenodo, open access, no account. Record confirmed
  this session. **No licence is stated on the record** — open access status
  only. NIH-funded.
- **Would settle:** it is the only resource found that puts a splicing assay and
  an ASO panel in the same paper and the same cells. That is the bridge this
  project needs — it lets you ask whether an assay-derived measure of where an
  exon is weak predicts where a steric-block ASO works. MFASS gives us the first
  half of that and nothing of the second.
- **Would not settle:** HEK293T minigenes, not muscle; not DMD; the ASO arm is
  tens of oligos read off gels, and **no per-ASO numeric supplementary table was
  confirmed** (UNVERIFIED) — the numbers may have to come off figures.
- **Verdict: top pick. Small effort, and the only MPSA-to-ASO link available.**

## 2. The Wilton/Fletcher whole-dystrophin AO walk

One lab designed and tested AOs excising 77 of 79 DMD exons individually, on one
protocol throughout: primary human myogenic cultures, Lipofectamine 2000, nested
RT-PCR densitometry, with dense microwalks on individual exons.

- Wilton SD et al., Mol Ther 2007;15(7):1288-96, **PMID 17285139**.
  Adams AM, Harding PL, Iversen PL, Coleman C, Fletcher S, Wilton SD,
  BMC Mol Biol 2007;8:57, **doi:10.1186/1471-2199-8-57**, PMC1933433 — its
  Additional files list AO sequences per exon and score removal efficiency
  **with asterisks, i.e. categorically, not numerically**.
- **Available now:** the BMC paper and its additional files, yes. The Mol Ther
  supplementary tables: UNVERIFIED, possibly paywalled.
- **Would settle:** the closest thing in existence to a protocol-matched
  cross-exon DMD panel from one lab. If per-AO efficiencies can be recovered it
  tests directly whether our exon-to-exon ordering survives with the assay
  conditions held constant.
- **Would not settle, and this is the catch:** much of this work is the source
  material for the UWA/Prosensa/Sarepta patent families **already inside our
  eSkip-Finder export**. It is partly the same measurements, not an independent
  replicate. De-duplication by oligo sequence against the export is a mandatory
  first step before any claim of independence. Reporting is largely categorical
  or figure-bound; still gels, no ddPCR, no time point.
- **Verdict: highest-value DMD-specific item, but expect manual extraction and
  do the de-duplication first.**

## 3. SpliceRUSH — a 1 nt-step steric tiling walk over SMN2 exon 7

Catalytically dead RfxCas13d plus a pooled guide library tiling an SMN2 exon 7
minigene at **1 nt steps: 1,937 guides** (814 × 22 nt, 811 × 25 nt on-target,
312 non-targeting), FACS on a splicing reporter, top/bottom 5% bins sequenced.
Validated downstream with ASOs on endogenous SMN2.

- Recinos Y, Ustianenko D, Yeh Y-T, Wang X, Jacko M, Yesantharao LV, Wu Q,
  Zhang C. Nat Commun 2024;15:3839, **doi:10.1038/s41467-024-47140-8**.
  SRA **PRJNA1052769**; code github.com/chaolinzhanglab/rush; Source Data with
  the paper. CC BY 4.0.
- **Available now:** yes for SRA and Source Data. Some raw data is "on request".
- **Would settle:** dCas13d binding is a steric block, so this is effectively a
  **saturating ASO-like walk at single-nucleotide resolution with a
  sequencing-based, non-gel readout**. It is the right dataset for the one
  question MFASS could not answer: how sharply does efficacy depend on target
  position, and over what length scale. That is the feature our model leans on
  hardest and has never been able to calibrate.
- **Would not settle:** a dCas13d RNP footprint is not a 20-30mer PMO; one exon,
  one gene, a minigene. Any positional kernel is a prior, not a transfer.
- **Verdict: under-appreciated. The best available calibration of the position
  term.**

## 4. eSkip2 — read it, then reproduce its filter on our own export

- Chiba S, Kunitake K, Shirakaki S, Haque US, Wilton-Clark H, Shah MNA,
  Leckie JN, Matsui K, Uno-Ono F, Yokota T, Aoki Y, Okuno Y. *eSkip2 prioritizes
  exon-skipping antisense oligonucleotide target regions across exon-intron
  contexts.* Preprint, **doi:10.64898/2026.05.05.722571**.
- The abstract was read directly this session and confirms: a genome-pretrained
  foundation model, **jointly trained on ASO activity and SNV-derived splicing
  perturbation data**, benchmarked across genes, chemistries and cell types, with
  prospective dual-targeting ASO design for **DMD exon 46** and dose-dependent
  dystrophin restoration.
- The counts — **568 ASO examples** over 6 DMD exons plus one MSTN exon, after
  filtering eSkip-Finder to human RD cells, PMO and 2'-OMe only at specific
  concentrations, plus **30,015 MFASS SNV examples** — were already recorded in
  this project's literature sweep (PR #15) from the preprint itself. Its Table S4
  of cross-gene ASO-walk benchmarks (two COL7A1 exons, CLN3 exon 5, the SCN1A
  pseudoexon, the ATM c.5763-1050A>G pseudoexon, NF1 exon 17) is **UNVERIFIED
  here** — the bioRxiv supplementary endpoint returned an error.
- **Available now:** no. The promised repository
  (github.com/riken-yokohama-AI-drug/eskip-data) is a commitment, not a deposit.
- **Would settle:** two things without waiting for anything. Their filtering
  recipe is a published, defensible way to carve a protocol-homogeneous subset
  out of the same export we hold — and if the answer really is ~568 rows out of
  5,021, that is a number we should know. And their benchmark table is a
  ready-made index of the cross-gene ASO walks in #7.
- **Would not settle:** same group, same underlying patent-derived corpus. No
  independent measurements.
- **Verdict: highest information per hour on this list even though nothing is
  downloadable.**

## 5. Saturation mutagenesis of WT1 exon 5, by the ESRseq authors

All single and double substitutions at positions 2-47 of a 51 nt exon in a
three-exon minigene: 555 mutants plus 10 Hexmut variants, 5,560 molecules, in
HEK293, with read counts per mutant.

- Ke S et al. *Saturation mutagenesis reveals manifold determinants of exon
  definition.* Genome Res 2018;28(1):11-24, **doi:10.1101/gr.219683.116**.
  GEO **GSE105785**; per-variant phenotypes in Supplemental Table S2.
- **Available now:** yes, GEO open, Genome Research supplements free. Terms not
  individually stated (UNVERIFIED).
- **Would settle:** an audit of our ESE term by the lab that produced the
  ESRseq scores we use. MFASS gave that term rho +0.200; this would say at
  single-nucleotide saturation, with no assay heterogeneity at all, how much of
  it is composition and how much is position.
- **Would not settle:** one exon, HEK293, no cross-exon generalisation, nothing
  about steric block or chemistry. And it is the *same lab* as the score we are
  auditing, which is the weakest form of independent check.
- **Verdict: cheap confirmation of the one feature now carrying the model. Low
  risk, low ceiling.**

## 6. FAS exon 6 combinatorial mutagenesis — read for the scaling law

- Baeza-Centurion P, Miñana B, Schmiedel JM, Valcárcel J, Lehner B.
  *Combinatorial genetics reveals a scaling law for the effects of mutations on
  splicing.* Cell 2019;176(3):549-563, **PMID 30661752**. GEO **GSE111316**.
- **Would settle:** the one entry that could change the **model form** rather
  than the features. The scaling law says a mutation's effect peaks at
  intermediate inclusion. Mapped onto our problem that predicts the same oligo
  quality yields very different measured skipping depending on the exon's
  baseline inclusion — a concrete alternative explanation for part of our
  cross-exon variance, and an argument for fitting on a transformed response
  rather than raw percent skipping.
- **Would not settle:** one exon, one background, mutations not oligos.
- **Verdict: read the paper and re-fit on a logit scale. The raw data are
  secondary.**

## 7. Single-lab ASO walks in other genes, as held-out validation

The COL7A1 walk is the worked example: Ham KA, Aung-Htut MT, Fletcher S,
Wilton SD, Int J Mol Sci 2020;21(20):7705, **doi:10.3390/ijms21207705**,
PMC7590164 — 27 oligomers (3 on exon 10, 24 on a 201 nt exon 73) in primary
dermal fibroblasts, 2'-OMe and PMO, one lab, one protocol, CC BY 4.0. Same
family: CLN3 exon 5 (Centa JL et al., Nat Med 2020;26:1444-1451,
**doi:10.1038/s41591-020-0986-1**), and the SCN1A and ATM pseudoexon walks.

- **Would settle:** a dense walk across one long exon from the same lab and
  protocol as the DMD panels, in a different gene and cell type — a genuine
  held-out test of whether a positional/ESE model fitted on DMD transfers, free
  of the confound because one lab reports its own gels on one protocol.
- **Would not settle:** **no per-ASO numeric supplementary table** — hand
  extraction from figures, ~27 noisy points. Too small to fit anything, just
  big enough to falsify.
- **Verdict: an afternoon of manual extraction for an external validation set.
  Never train on it.**

## 8. Vex-seq — for a transferability bound, not for training

2,059 human variants across 110 alternative exons in barcoded reporters, with
ΔPSI measured in **two cell backgrounds, K562 and HepG2**, plus a UPF1-knockdown
arm.

- Adamson SI, Zhan L, Graveley BR. Genome Biol 2018;19:71,
  **doi:10.1186/s13059-018-1437-x**, PMC5984807. GEO **GSE113163**; code
  github.com/scottiadamson/Vex-seq; Zenodo 10.5281/zenodo.1217642. CC BY 4.0.
- **Would settle:** the two-cell-line design is the asset. It is the only entry
  that measures how much of a variant's splicing effect is cell-context
  dependent — a quantitative bound on how far anything trained in RD cells can
  transfer to muscle, a question we currently cannot answer at all.
- **Would not settle:** small, no muscle, no ASOs, 110 exons is too few for an
  exon-level prior.
- **Verdict: take it for the transferability estimate only.**

## 9. Retrainable splice-site models — before accepting the Pangolin null

**OpenSpliceAI** (github.com/Kuanhao-Chao/OpenSpliceAI, a retrainable PyTorch
reimplementation of SpliceAI), **SPLAM**, **SpliceTransformer**,
**Spliceformer**. All downloadable, licences per-repo and UNVERIFIED
individually.

- **Would settle:** we measured Pangolin at rho -0.005 and dropped splice-site
  strength. The open question is whether that is a property of splice-site
  models or of using a *frozen, genome-pretrained* model on a task it was never
  trained for. OpenSpliceAI is the direct test because it is built to be
  fine-tuned — and eSkip2 (#4) reports foundation-model transfer working on
  exactly this problem, which is independent reason to suspect the null was an
  artefact of the setup.
- **Would not settle:** none of these has ever seen an ASO. No oligo properties,
  no help with the patent confound.
- **Verdict: the cheapest route to reopening a feature we have written off.**

## 10. GTEx / ASCOT exon-level PSI for DMD in skeletal muscle

- ASCOT: Ling JP et al., Nat Commun 2020;11:137,
  **doi:10.1038/s41467-019-14020-5**, github.com/jpling/ascot; also recount3.
  Plus GEO **GSE175861**, DMD/BMD muscle biopsies with intron mutations and
  pseudoexons (sample count UNVERIFIED).
- **Would settle:** one narrow but real thing — **baseline natural inclusion for
  each DMD exon in actual human skeletal muscle**, an exon-level covariate we do
  not have, free, in the right tissue, and the covariate #6's scaling law says
  should matter.
- **Would not settle:** no ASO anywhere in it. Natural PSI for DMD exons in
  muscle is near-ceiling for most, so the dynamic range may be small.
- **Verdict: cheap covariate, worth adding. GSE175861 itself ranks low for us.**

---

## Attractive and not worth ingesting

**ASO Atlas / OligoAI** — *Accurately modelling RNase H-mediated antisense
oligonucleotide efficacy*, bioRxiv 10.1101/2025.10.29.685292, journal version
**doi:10.1016/j.omtn.2026.103004**. 188,521 gapmer ASOs from 417 USPTO patents
across 334 genes with knockdown efficacy; web tool at sitlabs.org/OligoAI, no
weights or data URL and no data-availability statement (UNVERIFIED). Wrong
mechanism — RNase-H knockdown, not steric-block splice switching — and **built
from patents with efficacy recorded as either "% inhibition" or "% UTC" with no
stated harmonisation**: it is our own confound at 37x the scale, unflagged — the
same mixing of incomparable conditions across documents. Its
only real use to us is rhetorical: a citable demonstration that the field's
largest ASO resource shares the problem. One paragraph in a write-up, not one
row in a training set.

**MaPSy v1** (Soemedi R et al., Nat Genet 2017;49(6):848-855,
doi:10.1038/ng.3837, PMC6679692) — predecessor to #1, superseded by it. Listed
only so it is not rediscovered.

**Rosenberg et al. 2015** (Cell 2015;163(3):698-711, PMID 26496609, GEO
GSE74070) — millions of random sequences in splicing reporters. The largest
training signal available for a learned k-mer splicing-strength model that could
replace ESRseq. But it is **random sequence, not human exons**: nothing about
DMD exon architecture and nothing about steric blocking. Feature pretraining
corpus at best.

## Looked for, does not exist

- **An independent non-patent curation of DMD ASO skipping measurements.**
  Nothing in the open.
- **Clinical-trial dystrophin quantification as a deposited, reusable table.**
  No deposit found; these live inside publication figures and regulatory
  submissions. It is per-patient protein anyway, not per-oligo skipping, so it
  would not arbitrate oligo ranking.
- **A muscle-cell exon-skipping MPRA.** Every massively parallel splicing assay
  found runs in HEK293/HEK293T, K562 or HepG2. Nothing in myotubes or muscle.
  This is a real gap and arguably the most valuable experiment nobody has done.

## Still the best single thing to ask for

Unchanged by this sweep: the **153-PMO panel behind Goossens, Verwey, Ariyurek,
Schnell & Aartsma-Rus 2023** (RNA Biology 20:1, doi:10.1080/15476286.2023.2254041,
PMC10481881) — matched physical properties, 24 DMD exons, human muscle cells, one
lab, one protocol. The paper offers the raw data on request to the corresponding
author. It is the only cross-exon DMD training set without the source/conditions
confound, and nothing public found in this sweep replaces it.

## Not touched

eskip-finder.org was not fetched, and Leiden LOVD was not scraped. Both are
standing project rules.
