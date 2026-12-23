# Literature and patent sweep, December 2026

A broad read of the field outside the sources this project has already used,
done to find out what we are wrong about and what we are missing.

Tags: **[S]** sourced · **[C]** computed here · **[E]** estimate.

**The patent half is a literature read, not a freedom-to-operate opinion.** It
was built from patent documents on public databases. No sequence-level search
(ST.26, GenomeQuest, STN) was run, so it cannot see claims that reach our
sequences without naming the exon we searched for.

Builds on, and does not repeat: `docs/fto-duplication-exons.md`,
`docs/exon-skippability.md`, `docs/SYNTHESIS.md`, `docs/exon-prioritization.md`.

---

## The three findings that change what we do

### 1. Delivery, not site choice, now sets the ceiling — by about an order of magnitude [S]

EXPLORE44, the phase 1/2 trial of delpacibart zotadirsen (del-zota, AOC 1044,
Avidity/Novartis), an antibody–oligonucleotide conjugate carrying an exon
44-skipping PMO, reported mean increases from baseline of **36.6% exon 44
skipping at 5 mg/kg and 43.4% at 10 mg/kg**, with **dystrophin up 25.0% and
25.6% of normal** respectively, in 19 treated participants (Lancet Neurol 2026;
25:983–996, NCT05670730). Placebo: 1.6% skipping, −0.7% dystrophin. Two
participants discontinued for anaphylactic and infusion-related reactions.

For comparison, the four approved unconjugated PMOs produce roughly 1% of
normal dystrophin. Same mechanism, same chemistry of the oligo itself, ~25×
the protein, achieved entirely by how it is delivered.

The same conclusion arrives from three other directions. BioMarin's BMN 351
(2'OMePS/LNA) reached 44.3% skipped transcripts and 21.8% of wild-type
dystrophin **in the heart** of hDMDdel52/mdx mice eight weeks after the last
dose, beating a clinically relevant PPMO comparator (Nucleic Acid Ther 2025;
35:68–80). Tricyclo-DNA continues to show CNS and systemic reach that PMO does
not. And the negative control on the same axis: cholesterol- and
docosanoic-acid-conjugated LNA/2'F AONs induced high skipping in vitro but
caused systemic immune reactions **up to and including death** in hDMDdel52/mdx
mice with no appreciable in vivo skipping gain (Nucleic Acid Ther 2026;
36:100–108, titled "A Cautionary Study" by its authors).

**What this changes for us.** This project ranks binding sites. Our best
documented within-exon effect is a fourteen-fold gradient in median skipping
across an exon [C], which is real but is measured in a cell assay at fixed
delivery. Delivery format is worth more than site choice *in vivo*, and the two
are not independent — del-zota, BMN 351 and the tcDNA programmes each re-picked
their binding site under their own chemistry. We should stop describing the
output as "the molecule to synthesise" and start describing it as "the site to
test, in the chemistry you have chosen first."

### 2. One site per exon is the wrong design unit [S]

Four independent groups, four chemistries, same result: the conventional single
annealing site is beatable, and two sites beat one.

- **VICO/BioMarin**, >100 AONs screened for exon 51: precision chemistry on the
  drisapersen/eteplirsen site gave 15× drisapersen in hDMDdel52/mdx mice; an
  **alternative site in the same exon gave 65×**; a single AON targeting
  **both** sites gave **100×**, restoring dystrophin to ~40% of healthy control
  (Nucleic Acid Ther 2023; 33:193–208).
- **BioMarin/BMN 351**: "first-generation exon 51-skipping ASOs targeted the
  same binding site, with limited clinical efficacy"; a novel site within exon
  51 was markedly better (Nucleic Acid Ther 2025; 35:68–80).
- **Nanjing Antisense/Krainer lab, 5D-ASO**: append an 8-nt tail that decoys the
  exon's own 5' splice site away from U1 snRNA. Bipartite, not a longer oligo.
  Pronounced increases in exon 51 skipping in mice, dystrophin restoration,
  phenotype improvement, and effect in monkeys (PNAS 2026; 123:e2606494123).
  A patent application on this was filed.
- **UCLA/Guo lab, 3D-bridge ASO**: dual-targeting ASO engineered with tertiary
  interactions so it binds two splicing regulatory sequences at once; LNA/DNA
  mixmer most potent, beats previously reported exon 44 ASOs in patient-derived
  myotubes (bioRxiv 2026.10.01.754576).
- **eSkip2** itself (below) validates prospectively with **dual-targeting
  24-mers built from two 12-nt segments**.

**What this changes for us.** Our candidate generator emits single contiguous
windows of one length. It cannot express any of: a paired-site oligo, a 12+12
bipartite design, or a decoy tail. Adding paired-site generation is cheap — it
is a second pass over the ranked window list with a spacing constraint — and it
is the only change on this list that our existing scoring could rank today.
This also reframes the "28 of 79 exons have no high-quality acceptor-zone site"
result [C]: a second-best site elsewhere in the exon may be a partner rather
than a consolation.

### 3. Two public datasets we never used, and a blind spot that is ours too [S]

**eSkip2 is now a preprint** (bioRxiv 2026.05.05.722571): "eSkip2 prioritizes
exon-skipping antisense oligonucleotide target regions across exon–intron
contexts". It fine-tunes HyenaDNA (160k-context variant) on just **568 ASO
examples** from the eSkip-Finder database (six DMD exons plus one MSTN exon,
human RD cells only) — **plus 30,015 SNV examples from MFASS**, a massively
parallel splicing assay. Input is the exon plus 50 nt of flanking intron each
side, with the ASO site masked, so exonic, junction-spanning and intronic
windows are scored in one representation. Reported median AUROC 0.76, against
0.69 (PMO) and **0.41 (2'OMe — worse than chance)** for eSkip-Finder on the
same held-out loci. Code and model weights are not released; the curated data
"will be deposited… upon acceptance". No licence stated.

Three things follow. First, **the authors' own benchmark says the published
eSkip-Finder 2'OMe model does not generalise**, which is a stronger statement
than anything we concluded about it. Second, they solved the small-ASO-dataset
problem by borrowing a splicing dataset that is 50× larger and fully public:
**MFASS, 27,733 exonic SNVs with measured exon-inclusion outcomes** (Cheung et
al., Mol Cell 2019; GEO GSE120695). Our ESE/ESS term is ESRseq hexamer scores
from 2011; MFASS is a direct measurement of what disrupts exon recognition and
is available today. Third, they report that **GC alone does not explain their
predictions**, and that the model is a *region-level* prioritizer that cannot
reliably rank ASOs differing by one or two nucleotides — the same ordinal
limitation we hit from a different direction [C].

**The blind spot.** A 2026 reproducible benchmark of splice-disruption
predictors on MFASS (bioRxiv 2026.07.21.739871) finds Pangolin best at AUROC
0.888 / AP 0.421, ahead of SpliceAI (0.819/0.321), SpliceTransformer
(0.786/0.317) and MMSplice (0.758/0.256) — but **19% of disrupting variants are
missed by every tool, and the shared misses are predominantly exon-interior**,
with recall declining sharply with distance from the splice site. MMSplice,
built for modular exonic effects, shows the same decline.

This matters to us specifically: **both of our leads are exon-interior** —
`H35A(+93+112)` sits 51% into its exon and `H34A(+37+56)` at 21% [C]. The whole
class of tools, ours included, is weakest exactly where our leads live. It is
also a clean explanation for our own negative result that Pangolin splice-site
probability scored rho −0.005 against measured skipping [C]: Pangolin is strong
near splice sites and we were asking it about exon interiors.

---

## Part 1 — Literature

### 1.1 What is genuinely newer than our current sources

| Topic | Our source until now | What is newer |
|---|---|---|
| Predictor | eSkip-Finder, NAR 2021 (trained on 7 DMD exons) | eSkip2 preprint, May 2026; ensemble/feature-selection refit (Pharmaceutics 2023; 15:1808) |
| Design rules | Aartsma-Rus/Goossens 2023; UWA conventions | Maruyama & Yokota, Methods Mol Biol 2025; 2964:97–108 |
| Clinical ceiling | Four approved PMOs, ~1% dystrophin | EXPLORE44, Lancet Neurol 2026 |
| Cross-exon panel | Goossens 2023, 153 PMOs, 24 exons | **Nothing newer found** |
| Splicing-order map | Gazzoli 2016 | **Nothing newer found for muscle/DMD** |
| Exonic-element data | ESRseq hexamers (2011) | MFASS (2019, public), used by eSkip2 in 2026 |

### 1.2 Determinants of skipping efficiency: what the field now says

The 2023 ensemble paper (Zhu, Chiba, Okuno, Aoki, Yokota — the eSkip-Finder
authors themselves) refits their own data with random forest / gradient
boosting / XGBoost three-way voting, cutting inference to **under ten seconds**
and improving R², with feature importances "in good agreement with previously
published results". Note what that means: **the eSkip-Finder authors replaced
their own SVR with tree ensembles on the same features and got a better model.**
Our reimplementation targeted the SVR. If we ever refit, the tree ensemble is
the better target, and the per-exon compute cost argument for dropping folding
[C] is one the original authors reached too.

The two Yokota-lab reviews (Genes 2025; 16:185 and Genes 2025; 16:1468) are the
field's own assessment of ML-based ASO design, and they are unflattering in a
way that matches ours: platforms "show considerable promise" but suffer "a lack
of comprehensive validation" and "the absence of integrated safety
considerations", and their generalisability to targets outside their training
set "remains limited". Nobody in the field is claiming a calibrated predictor
exists. Our position — ranking transfers, calibration does not [C] — is the
field's position, stated less plainly.

ASOG (Comput Struct Biotechnol J 2025; 27:4145–4150, asog.iecb.u-bordeaux.fr) is
a new generalist web pipeline: generates ASOs, predicts target structure,
predicts splice-site masking, detects off-targets, computes hybridisation
thermodynamics. It is a superset of what our generator does, is web-only, and
rests on the same structural assumptions we measured at zero.

### 1.3 Splicing kinetics and intron removal order: still one paper deep [S]

A dedicated search for work after Gazzoli 2016 and Goossens 2023 connecting
splicing order, intron retention or co-transcriptional kinetics to **muscle or
DMD** returned nothing new. The 2023 Goossens paper (RNA Biol; 20:1,
"DMD antisense oligonucleotide mediated exon skipping efficiency correlates with
flanking intron retention time and target position within the exon") remains the
only direct test, and our attempt to replicate it failed in both directions [C].
There is no second dataset to settle it with, which is why requesting their raw
153-PMO panel is still the highest-value cheap action available to this project.

Related work exists but is not transferable: promoter identity shapes splicing
outcomes (Nat Commun 2026), co-transcriptional splicing enforces microexon
definition (bioRxiv 2026). Neither gives a DMD-applicable feature.

### 1.4 An assay caution we should carry into the wet lab [S]

Entrada/University of Florida (Mol Ther 2026; 34:4844–4855) show that **apparent
splicing rescue lags true rescue because pre-existing transcripts must first be
degraded**; the lag is set by transcript turnover rate and differs between exons.
Measured in DM1, not DMD, but the mechanism is generic. Our CRO playbook
specifies a dose series and ddPCR; it should also specify a **time course**, or
a single-timepoint readout will under-report and will do so unequally across
exons — which would corrupt exactly the cross-exon comparison we most need.

### 1.5 Also worth knowing

- **Timing matters**: exon skipping is most effective when started early in mdx
  mice (Mol Ther Nucleic Acids 2026; 37).
- **A full lead-selection methodology was published for an ultra-rare target**:
  SQY Therapeutics screened a 59-member tcDNA library for DMD exon 16, then
  filtered on IV compatibility and serum protein binding before animal work
  (Mol Ther Nucleic Acids 2026; 37:103048). This is the closest published
  analogue to what our pipeline is for, and **serum protein binding is a filter
  we do not have**.
- **G-quadruplex-based splice switching** in DMD (ACS Chem Biol 2025) — an
  orthogonal mechanism our sequence model would score as unremarkable.
- A 2026 systematic review of the approved drugs' RCTs (Eur J Med Genet; 84)
  finds heterogeneous trials and contested clinical benefit, consistent with the
  framing we already use.

---

## Part 2 — Patent space beyond the duplication exons

Method: Google Patents and secondary claim databases, reading granted claims
where available. **Espacenet and WIPO PATENTSCOPE remain outside this
container's network allowlist**, and Google Patents' structured search endpoint
is blocked here, so this is a keyword-and-citation read, not a systematic
search. EP and JP claim text is largely unread.

### 2.1 The shape of the landscape

Four blocks, with different logic.

**a) University of Western Australia, 2004 priority family**
("Antisense oligonucleotides for inducing exon skipping", WO2006000057, priority
2004-06-28). The specification tables sequences for **exons 3–8, 10–16, 19–40,
42–44, 46, 47 and 50–53** — nearly the whole gene. But the granted members we
read have each been narrowed to one commercially live exon:

| Patent | Claims | Note |
|---|---|---|
| USRE48960E1 | exon 45, site H45A(−06+20), ≥17 consecutive nt of SEQ ID NO:207, 20–50 nt morpholino | reissue of US8524880 |
| US10968450B2 | exon 53, ≥20 consecutive bases of SEQ ID NO:193, 25-mer morpholino | |
| US10995337B2 | exon 53, same sequence, PEG-linked, method of treatment | |
| US10781451B2 | one 30-mer, SEQ ID NO:181 (exon not named on the claim page) | |

**b) UWA, 2009 priority family** ("Antisense molecules and methods for treating
pathologies", US9758783B2, priority 2009-11-12, **anticipated expiration
2030-11-12**, status Active). Its specification lists exons **5, 12, 17, 21, 22,
24, 43–47, 49, 50, 54–64, 66, 67, 70, 72**. Its sibling **US10287586B2 claims a
22-base morpholino 100% complementary to H45A(−03+19)** — casimersen's site.

**c) Leiden/BioMarin (ex-Prosensa).** US9243245B2 (LUMC + BioMarin Technologies)
claims **exon 51 only**, as a composition of an exon-51-skipping ASO plus a
steroid. The family also includes "Methods and means for efficient skipping of…
exons 43, 46, 50–53" (WO2010050802) and the long-running "Modulation of exon
recognition in pre-mRNA by interfering with the secondary RNA structure" line
(US7534879, US10113165, US10544416, US11208657) — a **method** family claiming
ASO design against RNA secondary structure. Claim text for US11208657 could not
be retrieved; flagged as unread.

**d) Chemistry and modality, cutting across every exon.** Sarepta PPMO
(US11932851B2), Avidity AOC, Dyne anti-TfR, cell-penetrating-peptide conjugate
families (WO2022171972, WO2025030099, WO2023194729), tcDNA, and now method-level
filings on structure-based ASO design (WO2023009396A2) and, pending, the 5D-ASO
decoy tail. Recent exon-specific filings cluster on the commercial exons:
WO2025072246 (exon 50), CA3229661 (exon 44), US20240368596 (exon 53, 2'-MOE).

### 2.2 The claim style that matters more than the exon list

UWA's composition claims read on **any oligonucleotide of 20–50 nt sharing ≥17
(or ≥20) consecutive nucleotides with a named sequence, of a named chemistry,
that induces skipping of that exon.** A 17-of-20 overlap requirement means a
design need only sit within a few nucleotides of the claimed window to fall
inside it. Novel-looking coordinates are not a defence; overlap arithmetic is.

**This is checkable mechanically and we should check it.** We hold the four
approved drugs' sequences and our own candidates in the repo. A script that
flags any candidate sharing ≥17 consecutive nt with a published claimed sequence
would turn this from an opinion into a filter. We do not currently have the
claimed-sequence corpus to run it against — assembling it is the work.

### 2.3 Exon-by-exon read — a literature read, not FTO

- **Encumbered, commercially and in claims:** 44, 45, 50, 51, 53. These carry
  approved or late-stage products, live granted claims naming the exon, and new
  filings. Exon 45 is claimed twice over on two different sites (RE48960 to the
  acceptor region; US10287586 to casimersen's exact site, to 2030-11-12).
- **Blocked for one route only:** exon 2, for the AAV/U7 route (Nationwide
  Children's; see `docs/fto-duplication-exons.md`). Unchanged by this sweep.
- **Named in a live specification but not in any claim we read:** 24, 43, 46,
  47, 49, 54–64, 66, 67, 70, 72 (the US9758783 list, live to 2030-11-12). A
  specification listing is **not** a claim, but it is where continuations come
  from, and this family is prosecuting.
- **Our leads' exons, 34 and 35:** appear in the **expired** 2004 UWA
  specification (Table 1A covers exons 19–40) and in **no live claim we found**.
  They are also absent from the 2009 family's exon list. On what was read, exons
  34 and 35 look clear, and the expired 2004 disclosure is useful prior art
  against anyone else's later claim to them.
  **Qualified 2026-12-23**, from a second sweep run in parallel with this one:
  **Avidity's pending US2025/0302979A1** (priority 2021-04-02, anti-CD71
  antibody–oligonucleotide conjugates) **expressly lists DMD exon 35** among its
  exon-skipping targets. It is an application, its claims were not readable, and
  a pending application is not a live claim — but it is the single most relevant
  live filing to our lead exon, and it should be docket-monitored rather than
  filed away as "clear".
- **The in-frame rod platform (exons 24–47)** straddles both states: the
  in-frame targets in 24–42 look clear on this read; 43–47 sit inside the live
  2009 specification.

**What this cannot see**, repeated from the earlier memo because it has not
changed: the 18-month publication window, non-publication requests, where
pending claims will land, and anything reachable only by sequence search.

### 2.4 A correction to our own earlier patent work [S]

`docs/fto-duplication-exons.md` reasons from PCT filing date to expiry at the
**family** level, concluding the 2004 UWA family expired 2025-06-28. That is
unsafe. **USRE48960E1, from that same 2004 priority, shows an adjusted
expiration of 2029-02-16** — nearly four years later, through term adjustment on
a continuation. The exon 8 verdict in that memo rested on US9175286B2 having
0 days PTA, which was checked for that patent specifically and still stands; but
the general inference does not. **Compute expiry per patent, from its own term
adjustment, never per family.** This strengthens the existing instruction to
verify in USPTO Patent Center before relying on any expiry here.

---

## Ranked: what this sweep actually changes

1. **Add paired-site and bipartite candidate generation.** Cheap, uses the
   ranker we have, and is the single design change with four independent
   published demonstrations behind it (65–100× in one matched comparison).
2. **Build the ≥17-consecutive-nucleotide overlap filter**, and the corpus of
   claimed sequences to run it against. It converts the patent question from
   prose into a repo check, and it runs before synthesis, not after.
3. **Pull MFASS (GSE120695) and test our ESE/ESS term against it.** 27,733
   measured exon-recognition outcomes, public, already proven useful by eSkip2.
   It is also the only dataset that can tell us how bad the exon-interior blind
   spot is for *our* features — which matters because both our leads are
   exon-interior.
4. **Re-frame the deliverable as a site under a chosen chemistry, not a
   molecule.** Delivery is worth ~25× and site choice ~14× at best, and the
   ordering of sites is not stable across chemistries.
5. **Add a time course to the CRO assay spec**, so transcript turnover does not
   silently bias the cross-exon comparison.
6. **Still blocked on the same thing:** the Goossens 153-PMO panel. Nothing
   published since 2023 replaces it, and this sweep found no second
   protocol-matched cross-exon dataset anywhere.

What this sweep did **not** change: the exon ordering, the prevalence
arithmetic, the five scoring findings, or which 20 bases we would synthesise
first. `H35A(+93+112)` and `H34A(+37+56)` stand, and the patent read is mildly
reassuring about both.

---

## Sources

Literature, by PMID or DOI:
42874619 (EXPLORE44, Lancet Neurol 2026) ·
42574620 (5D-ASO, PNAS 2026) ·
42926403 (3D-bridge, bioRxiv 2026.10.01.754576) ·
37036788 (next-generation exon 51, Nucleic Acid Ther 2023) ·
39916530 (BMN 351, Nucleic Acid Ther 2025) ·
41814159 (conjugate toxicity, Nucleic Acid Ther 2026) ·
37513994 (ensemble refit, Pharmaceutics 2023) ·
40004514 and 41465141 (Yokota-lab ML reviews, Genes 2025) ·
41050468 (ASOG, CSBJ 2025) ·
40720012 (design tips, Methods Mol Biol 2025) ·
42662226 (exon 16 selection scheme, Mol Ther Nucleic Acids 2026) ·
42163456 (transcript turnover, Mol Ther 2026) ·
42568847 (timing, Mol Ther Nucleic Acids 2026) ·
42971320 (systematic review, Eur J Med Genet 2026) ·
37667454 (Goossens, RNA Biol 2023) ·
30503770 (MFASS, Mol Cell 2019; GEO GSE120695) ·
bioRxiv 2026.05.05.722571 (eSkip2) ·
bioRxiv 2026.07.21.739871 (MFASS predictor benchmark).

Patents read: US9758783B2, US10287586B2, USRE48960E1, US10968450B2,
US10995337B2, US10781451B2, US9243245B2, WO2006000057A1, WO2010050802A2,
US11932851B2, WO2023009396A2, WO2025072246A9, CA3229661A1, US20240368596A1.
