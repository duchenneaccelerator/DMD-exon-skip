# Getting the leads measured: vendors and a testing playbook

**Status:** a plan to act on, not a commitment to any vendor. Nobody has been
contacted. Every cost and turnaround below is either quoted from a published
page (marked **sourced**) or flagged as not published. Nothing here is a quote
we have been given.

**Why this document exists.** The pipeline has produced two lead sequences and
a ranked exon list. Neither can go further in silico. The model ranks binding
sites within an exon; it does not predict how much skipping a sequence will
produce, and more modelling on the data we have will not change that. The next
real information comes from a cell.

---

## Part 0 — The one-line version

Order three 25-nt-or-shorter PMOs from Gene Tools (~$450 each, **sourced**),
buy normal human skeletal myoblasts off the shelf, nucleofect them, and read
exon 35 skipping by ddPCR against a dose series. That is roughly a $3–6k
experiment (**estimate**) that answers whether our top-ranked site works at
all. A patient cell line is **not** needed for this first test, and chasing one
is the most common way this experiment gets delayed by six months. Reason:
exon 35 is in-frame, so skipping it is measurable in a normal transcript.

---

## Part 1 — The vendor shortlist

### 1a. Oligo synthesis — PMO (morpholino)

PMO is the chemistry of all four approved DMD drugs and the chemistry our
length finding applies to (~+0.77 points of skipping per nt, with a cliff below
20 nt; see `docs/SYNTHESIS.md`). Start here.

| Vendor | What it is good for | Cost | Turnaround |
|---|---|---|---|
| **[Gene Tools, LLC](https://gene-tools.com/)** (Philomath, OR) | The originator of the chemistry and the default research supplier. Custom PMO, Vivo-PMO, and the standard control PMO everyone uses. | **Sourced**, [price list](https://gene-tools.com/current_price_list): $450 for 300 nmol up to 25 bases; $50 per extra base; $1,010 for 1,000 nmol. Min order 300 nmol. Max length 30 nt (28 with an end modification). | **Not published** on the price list. |
| **[Bio-Synthesis Inc.](https://www.biosyn.com/tew/Phosphorodiamidate-Morpholinos-and-Thiomorpholinos-for-Therapeutic-Oligonucleotides.aspx)** (Lewisville, TX) | Second source for PMO, and thiomorpholino if we ever want to compare backbones. | **Not published.** | **Not published.** |
| **[Biosynth](https://www.biosynth.com/blog/morpholinos)** | Research through larger scale; useful if we later need more than Gene Tools' 30,000 nmol tier. | **Not published.** | **Not published.** |
| **[Creative Biolabs](https://www.creative-biolabs.com/gene-therapy/custom-phosphorodiamidate-morpholino-oligomer-synthesis-service.htm)** | PMO synthesis plus conjugation/delivery work in one place. | **Not published.** | **Not published.** |
| **[GeneBiotic](https://www.genebiotic.com/custom-synthesis)** | Advertises research-to-gram scale custom morpholino. | **Not published.** | **Not published.** |

**Length constraint that bites us.** Gene Tools tops out at 30 nt, and at 28 nt
with an end modification. Our 30-mer exon 35 sites (`H35A(+81+110)`,
`H35A(+19+48)`) sit exactly at that ceiling — orderable, but confirm before
designing anything longer. The 20-mer lead is comfortably inside it.

### 1b. Oligo synthesis — 2'-O-methyl phosphorothioate

Secondary. Our own data says oligo length does **nothing** for 2'OMe skipping
(slope ≈ 0) while it matters for PMO, so the leads were chosen on PMO logic. Use
2'OMe only if a collaborator's assay is built around it.

- **[Eurogentec](https://www.eurogentec.com/en/custom-aso-manufacturing)** —
  explicit custom ASO line, 2'-O-Me bases with PTO linkages orderable
  individually. Cost **not published** at the page level.
- **[Gene Link](http://www.genelink.com/newsite/products/antisense2ORNA.asp)** —
  long-standing antisense 2'-O-methyl RNA product line. Cost **not published**.
- **[IDT](https://www.idtdna.com/pages/products/custom-dna-rna/custom-rna-oligos/rna-oligos)** —
  2'-O-methyl bases are orderable on the standard custom RNA configurator;
  convenient, fast, and the cheapest route to a scrambled control. Phosphorothioate
  throughout a 20–25-mer is at the edge of what the standard configurator handles;
  confirm with them.
- **[Horizon Discovery](https://horizondiscovery.com/custom-synthesis/custom-aso-synthesis)** —
  custom ASO synthesis service. Cost **not published**.

### 1c. Cells

Two different asks, and conflating them is what costs time.

**For the first experiment — normal human myoblasts, off the shelf.**

| Source | Notes |
|---|---|
| **[Lonza HSMM](https://knowledge.lonza.com/cell?id=1485)** | Normal human skeletal muscle myoblasts, catalogue item, differentiate to myotubes with their medium. The ENCODE HSMM protocols are public, so the culture conditions are not guesswork. |
| **[Cook MyoSite](https://www.biocompare.com/107247-Cook-MyoSite/)** | Human skeletal muscle-derived cells at scale; the usual source when a lab wants a lot of consistent primary myoblasts. Cost **not published** publicly. |
| **[Thermo Gibco human skeletal myoblasts](https://commerce.thermofisher.com/my/en/home/life-science/cell-culture/primary-cell-culture/gibco-human-skeletal-myoblasts.html)** | Advertises differentiated myotubes within ~48 h of thawing. Fastest start. |

**For patient-line work later — biobanks.**

| Source | What they have | Access |
|---|---|---|
| **[Institut de Myologie, Paris (MyoLine / Mouly–Bigot platform)](https://www.institut-myologie.org/en/expertises/platforms-technology-units/myoline/)** | The best catalogue in the field: **immortalised** DMD myoblasts, MyoD-fibroblasts and FAPs. Their published list ([PDF](https://www.institut-myologie.org/wp-content/uploads/2024/08/2024-Cells-Myoline-1.pdf)) includes del45, del45-50, del45-52, del48-50, del51, del51-54, del51-55, del52, dup10-11, and two nonsense lines (exon 26 `p.Glu1186X`, exon 59 `p.Arg2905X`). | By email to Anne Bigot / Vincent Mouly; other lines available on request. Terms and cost **not published**. |
| **[Coriell / NIGMS Human Genetic Cell Repository](https://www.nigms.nih.gov/Research/SpecificAreas/HGCR/Pages/default.aspx)** | Large DMD collection, mostly fibroblasts and lymphoblasts, catalogued by mutation. Fibroblasts need MyoD transdifferentiation to become myotubes — an extra, well-published step. | Catalogue ordering, modest per-vial fees. |
| **[MRC CNMD Biobank London](https://www.ucl.ac.uk/population-health-sciences/child-health/research/developmental-neurosciences/dubowitz-neuromuscular-centre/mrc-cnmd-biobank-london)** and **[Newcastle NBR-NMD](https://www.ncl.ac.uk/biobanks/collections/nbrnmd/)** | UK neuromuscular biobanks, part of EuroBioBank. Muscle, DNA and some cell cultures. | Application with a scientific case; no catalogue price. |
| **[UT Southwestern Wellstone Myoediting Core](https://www.utsouthwestern.edu/research/wellstone/cores/myoediting/)** | iPSC-derived "DMD-in-a-dish" skeletal and cardiac cultures, plus CRISPR myoediting. | Described as a Wellstone Network resource; external access terms **not stated**. Contact Rhonda Bassel-Duby. |

**The gap, stated plainly.** No public catalogue we found lists a cell line
carrying a point mutation *in exon 35 or exon 34*. That is the line that would
let us show dystrophin protein restoration rather than just transcript
skipping. Finding one is a patient-registry question, not a vendor question,
and it should run in parallel rather than block the transcript experiment.

### 1d. CROs that will run the assay

Honest summary: there is no CRO advertising "DMD exon skipping assay" as a
catalogue product. The commercial options are generalist oligo CROs who will
build the assay, and they do not publish prices.

| Organisation | What they actually offer | Cost / turnaround |
|---|---|---|
| **[Axolabs](https://www.axolabs.com/)** (Kulmbach, DE) | The closest thing to a specialist: an oligonucleotide-therapeutics CRO covering synthesis, in vitro functional work and delivery. Their site was intermittently unreachable when we checked, so the service list here is from search results, not a page we read end to end. | **Not published.** |
| **[IQVIA / Charles River ASO screening](https://labs.iqvia.com/discovery-sciences/design-developability/hit-id/high-throughput-screening)** | Charles River's ASO screening page now redirects to IQVIA Discovery Sciences, which describes HTS assays "to measure specific mechanisms of gene knockdown and splicing". No assay formats, readouts or cell types are named. Treat as a conversation, not a product. | Fast-track described as "fixed-cost"; **no figures**, **no timeline**. |
| **[Creative Biolabs](https://www.creative-biolabs.com/gene-therapy/phosphorodiamidate-morpholino-oligomer-development-platform.htm)** | PMO development platform — synthesis and delivery in one vendor, which removes a handoff. | **Not published.** |
| **[Pharmaron](https://www.pharmaron.com/)** | Full-service; has oligonucleotide capability and in vitro biology. Would need the assay specified by us. | **Not published.** |

### 1e. Academic labs — the better first call

These labs run this exact assay as routine work. For a three-oligo pilot an
academic collaboration is usually faster, cheaper and better-executed than a
CRO, and it comes with people who have seen the failure modes.

- **[Molecular Therapy Laboratory, Murdoch University / Perron Institute](https://www.murdoch.edu.au/research/hfi/our-centres/personalised-medicine-centre/molecular-therapy-laboratory)**
  (Steve Wilton, Sue Fletcher, May Aung-Htut), Perth. **The first call.** They
  invented the `H35A(+93+112)` naming convention our whole pipeline uses, they
  published the PMO in-vitro validation protocol this playbook leans on, and
  they run an [ASO acceleration programme](https://www.murdoch.edu.au/research/hfi/our-centres/personalised-medicine-centre/accel-aso)
  for exactly this kind of request.
- **[Annemieke Aartsma-Rus, LUMC Leiden](https://www.lumc.nl/en/afdelingen/human-genetics/a-aartsma/)** —
  originated DMD exon skipping, and led the multicentre quantification study
  that sets the standard for how skipping percentage should be measured.
- **[Toshifumi Yokota, University of Alberta](https://www.ualberta.ca/en/medical-genetics/people/faculty/toshifumi-yokota.html)** —
  eSkip-Finder's authors. We are already drafting to them about the model;
  assay capability is a natural second ask, and our blind exon 55 result is a
  credible opener.
- **[Institut de Myologie, Paris](https://www.institut-myologie.org/en/expertises/platforms-technology-units/myoline/)** —
  has both the cells and the assay, which collapses two vendors into one.

---

## Part 2 — The playbook

### Step 1: What to order, in what order

**Order these four PMOs together** (one Gene Tools order, **$2,050** at the
300 nmol tier — $450 each for the three oligos of 25 nt or under, plus $700 for
the 30-mer at $50 per base over 25; arithmetic ours, **sourced** unit prices):

| # | Role | Name | Sequence (5'→3') |
|---|---|---|---|
| 1 | **Lead** | `H35A(+93+112)` | `GTTTATCTTCCACCAACGTC` |
| 2 | **Independent second site** | `H35A(+19+48)` | `GATACTCTTCAGGTGCACCTTCTGTTTCTC` |
| 3 | **Positive control** | `H53A(+36+56)` (viltolarsen) | derive from `NG_012232.1`; see `data/validation/` |
| 4 | **Negative control** | scrambled `H35A(+93+112)` | same base composition, shuffled, BLAT-checked for no human match |

Add the **[Gene Tools standard control PMO](https://gene-tools.com/)** — their
catalogue β-globin oligo, the one the protocol literature uses — as a fifth if
budget allows: it is the control reviewers expect to see. Catalogue control
pricing is listed per item on their price list; confirm at order time.

Deliberately **not** in the first order: exon 34. Exon 35's two sites are 32 nt
apart and non-overlapping, so exon 35 alone gives an internal replication that
exon 34 cannot. Exon 34's lead overlaps its own fallback by 14 nt — one region
wearing two names. Add exon 34 in round two.

### Step 2: The first experiment

Based on the Wilton-lab protocol (Aung-Htut et al., *Molecules* 2019;24:2922,
[PMC6719133](https://pmc.ncbi.nlm.nih.gov/articles/PMC6719133/)).

1. **Cells:** normal human skeletal myoblasts, ~30,000/well in 24-well plates on
   poly-D-lysine/Matrigel, differentiated in 5% horse serum.
2. **Delivery — this is the step people get wrong.** PMO is uncharged, so it
   does not complex with cationic lipids the way siRNA does. The protocol paper
   compares Lipofectamine 3000/2000, Lipofectin, Endo-Porter and nucleofection,
   and **prefers nucleofection** (4D-Nucleofector, P3 kit) for efficiency and
   reproducibility, using less PMO: 1 µL of 1 mM PMO into a 20 µL cuvette
   (50 µM in-cuvette). Lipid routes use 10 µM. Include a **gymnotic
   (uncomplexed) PMO** arm — it is the honest baseline for how much of any
   effect is the delivery reagent.
3. **Dose series, not a single dose.** This is non-negotiable and it comes
   directly from our own data: concentration is one of the variables that makes
   published skipping percentages incomparable across sources. Run at least four
   points — e.g. 0 / 5 / 10 / 25 / 50 µM for nucleofection — in triplicate. A
   single-concentration result is close to uninterpretable and cannot be
   compared to anything in the literature.
4. **Harvest:** total RNA at 24 h (48 h as a second timepoint if wells allow).
5. **Readout:** see Step 3.

### Step 3: The readout to insist on

| Method | What it does | Verdict |
|---|---|---|
| **ddPCR** | Absolute counts of skipped and unskipped transcript | **Insist on this.** Two independent labs agreed to within 0.4% (5.8% vs 6.2% skipping). |
| Single-round PCR on a Bioanalyzer | Sizing + relative quantification | Acceptable fallback. **Overestimates skipping by ~2.3×** vs ddPCR. |
| Nested PCR + ImageJ gel densitometry | The classic method; most published numbers | **Overestimates by ~2.6×**, highest operator-to-operator variability. Accept only alongside ddPCR. |
| qPCR | — | **Reject.** Ran 13- to 174-fold above the ddPCR reference in the multicentre study; the authors excluded it from their statistics. |

Source: Aartsma-Rus et al., *PLOS ONE* 2018;13(10):e0204485,
[PMC6168132](https://pmc.ncbi.nlm.nih.gov/articles/PMC6168132). Six labs, five
methods, blinded RNA.

**Write this into the contract or the collaboration agreement.** If a CRO quotes
gel densitometry, the number they return will be roughly 2.5× too high, and the
whole point of this exercise is to stop inheriting other people's measurement
bias. The patent-source offset we found in the published data — golodirsen
reported anywhere from 0.1% to 90.5% depending on whose filing reports it — is
precisely this problem at scale.

**Specify the primers too.** Forward and reverse primers in flanking exons, so
that skipped and unskipped products differ in size and amplify from the same
template. Skipping % = skipped / (skipped + unskipped), with the formula stated
in the report, not implied. Ask for the raw droplet counts, not just the
percentage.

### Step 4: How to read the result

This is where the model's limits have to be stated honestly, before the data
arrives rather than after.

**If `H35A(+93+112)` produces dose-dependent skipping, and the scrambled
control does not:**

- Licensed: "our site-ranking transfers to a previously untested exon." That is
  a real and publishable claim, and it is the first external validation the
  pipeline has had on a sequence not in any training set.
- Also licensed: exon 35 becomes a live programme rather than a shortlist entry.
- **Not** licensed: any statement about how well it will work in a patient, or
  any comparison to an approved drug's efficacy. Our R² on absolute skipping
  percentage is negative for every feature set we tried. We rank; we do not
  calibrate. "Ranks 3rd of 215 in exon 45" is supportable; "will give 40%
  skipping" is not, and a positive assay does not change that.

**If the second site `H35A(+19+48)` also works:** strongest possible result.
Two non-overlapping sites in the same exon both working is evidence about the
*method*, not just about one lucky 20-mer.

**If the lead shows nothing but the positive control works:**

- The assay is sound and the prediction failed. That is a clean negative and
  should be recorded unsoftened — it is exactly the kind of result this project
  has kept intact before.
- It falsifies the ranking for exon 35. It does **not** falsify the ranking
  globally, because position-from-acceptor, GC/ESE content and length are
  measured effects across hundreds of molecules, not inventions of this exon.
- Next move is the second site, then exon 34, then a re-examination of whether
  exon 35 has an unusual splicing architecture — not a model re-tune. Tuning on
  n=1 is how the intronic-window fault got in.

**If nothing works, including the positive control:** a delivery or cell
problem, not a sequence problem. Check the gymnotic arm and the nucleofection
efficiency before touching any sequence.

**Always check support before quoting a score.** Our model was most confident
precisely where it had almost no evidence — it promoted entirely intronic
windows to the top of every exon on the strength of three measurements from two
molecules, both showing zero skipping. Any candidate going into synthesis needs
the database-support check, not just the rank.

---

## Part 3 — The duplication assay, flagged separately

This is a **different question with a different experiment**, and it should not
be folded into the exon 35 work.

For exons 2, 6, 7 and 8, the therapeutic idea is that skipping one copy of a
duplicated exon restores full-length wild-type dystrophin — mechanically the
cleanest target in the gene, and already demonstrated in humans: casimersen plus
golodirsen in three patients with exon 45/53 duplications took dystrophin from
0.94% to 5.1% of normal over 48 weeks (Nicolau et al. 2024,
[doi:10.3233/JND-230107](https://doi.org/10.3233/JND-230107)).

**The risk:** the ASO cannot tell the two copies apart, and may skip both,
which disrupts the frame. This is exon-specific and has gone both ways — an
exon 44 duplication skipped both copies in patient myotubes and needed exon 43
co-skipped; an exon 45 duplication did not (Aartsma-Rus et al. 2007,
*BMC Med Genet* 8:43).

**Our pipeline cannot predict this.** It ranks binding sites; it says nothing
about splicing stoichiometry. Only a cell assay answers it, and it is
plausibly dose-dependent — which would invert the usual "more potency is
better" assumption.

**What the assay needs that the exon 35 assay does not:**

1. **A patient-derived line carrying the duplication.** No normal-cell
   substitute exists, because the question is about two copies. MyoLine lists a
   `dup10-11` line, which is the right *shape* of control but not one of our
   targets; dup2, dup6-7 and dup8 lines would have to be sought through the
   biobanks or a registry.
2. **A readout that counts copies, not just skipping.** The informative outcome
   is single-copy skipping (restores full-length) versus double-copy skipping
   (frame-disrupting) versus no skipping — three states, not two. ddPCR with
   junction-spanning assays, plus long-read or full-length cDNA sequencing to
   confirm which junctions formed.
3. **A wide dose range,** precisely because the single/double ratio is likely
   dose-dependent.
4. **Protein confirmation.** For duplications the protein endpoint is
   unambiguous and worth the cost: full-length dystrophin by western blot.

**Before any money goes into exons 6, 7 or 8**, the freedom-to-operate question
is still open (exon 2 is already taken by a Nationwide Children's AAV-U7
programme). We established only that nothing is *published*, which is not the
same as nothing being *filed*. That search is running separately.

---

## What to do this week

1. Email the Murdoch/Perron Molecular Therapy Laboratory with the one-page
   case: the blind exon 55 validation, the two exon 35 sites, and a request to
   run the pilot. They are the highest-probability fast route.
2. In parallel, price a Gene Tools order for the four PMOs so the sequences are
   ready to ship the moment a lab says yes. Nothing about that order depends on
   which lab runs it.
3. Keep the patient-line search and the duplication FTO search running
   separately. Neither should hold up step 1.

Nobody has been contacted. All of the above is a plan.
