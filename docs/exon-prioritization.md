# Which DMD exons to target first

Strategy analysis sitting above the scoring pipeline. Written 2026-12-18.

**How to read the numbers.** Anything tagged **[S]** is sourced and traceable to a
citation at the bottom. Anything tagged **[C]** is computed here from our own
transcript model (`data/reference/dmd_exons.tsv`, derived from RefSeq NM_004006)
and is reproducible. Anything tagged **[E]** is my estimate, with the assumption
stated. Clinical and commercial projections are **[E]** throughout and should be
treated as order-of-magnitude only.

---

## 0. Summary of conclusions

1. **The sketch's strike-throughs are exactly the in-frame exons.** The partition
   is real and the arithmetic checks out. **[C]**
2. **But the in-frame exons are the easiest targets, not the ones to discard.** A
   nonsense mutation in an in-frame exon needs *one* ASO and leaves the frame
   intact by construction. Half the small-lesion population (47.9%) is reachable
   by single-exon skipping. **[S]** Totalled up they are **9.8% of all DMD**, and
   the 20 of them sitting in the often-asymptomatic R7–R18 stretch are **5.37%**
   — twice either umbrella, at one ASO per patient instead of two. This is the
   largest finding in the analysis and it reorders the strategy. **§7b.**
3. **Both proposed umbrellas are sound.** 17–22 and 54–59 are each a run of
   consecutive out-of-frame exons sitting in a region where truncated dystrophin
   is known to be tolerated. Valid pairings exist for every member. **[C]**
4. **There is a third run he did not propose: 65–70.** It is the largest of the
   three by prevalence and the worst by biology. Discussed in §4.
5. **For a stop-codon proof of principle, go early or mid-rod, not late.** §5.
6. **The prevalence arithmetic is roughly 1.5–2.5× optimistic**, and the rare
   exons are nowhere near 2–3% individually — they are 0.05–1.7%. Only as
   umbrella *blocks* do they reach ~2–2.6%. §6.
7. **Exon 8 is not a bubble case; it is a different case.** It has zero
   small-lesion applicability in UMD-DMD. Its 3.3% is deletions and duplications.
   §7.
8. **Duplications are the second-biggest opportunity and the most de-risked.**
   Exon 2, exons 6&7 and exon 8 are 4.77% of all DMD, the mechanism restores
   full-length protein, and approved PMOs already raised dystrophin from 0.94% to
   5.1% in duplication patients. Exon 2 is taken; 6&7 and 8 appear open. **§7c.**

---

## 1. What the sketch actually encodes

Computed exon phases from our transcript model (`length % 3`, CDS 11,058 nt,
3,686 aa — both check out against RefSeq). **[C]**

In-frame exons (length divisible by 3), **40 of 79**:

> 3, 4, 5, 9, 10, 13, 14, 15, 16, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34,
> 35, 36, 37, 38, 39, 40, 41, 42, 47, 48, 49, 60, 64, 71, 72, 73, 74, 77, 79

The exons struck through in the sketch are this set, near enough exactly (exon 77
is the one unstruck in-frame exon I can see). So the sketch is a frame map.

The exons left unstruck are the out-of-frame ones, and they fall into runs:

| run | length of run | notes |
|---|---|---|
| 1–2 | 2 | start codon is in exon 1 |
| 6–8 | 3 | ABD1 / hinge 1 |
| 11–12 | 2 | R1–R2 |
| **17–22** | **6** | **proposed umbrella** |
| 43–46 | 4 | deletion hotspot, commercially taken |
| 50–59 | 10 | 50–53 taken; **54–59 is the proposed umbrella** |
| 61–63 | 3 | hinge 4 / WW domain |
| **65–70** | **6** | **not proposed — see §4** |
| 75–76, 78 | 2, 1 | C-terminal |

Both of his proposed umbrellas are maximal runs of consecutive out-of-frame
exons. That is the right structural instinct: a run of out-of-frame exons is
exactly the set of patients for whom no single-ASO product can ever exist, so
they are the natural unit for a cocktail-based umbrella protocol.

**Important caveat on "no need to skip".** If the strike-throughs mean the
in-frame exons need no work, that is backwards. A boy with a nonsense mutation in
exon 35 has Duchenne and needs an ASO exactly as much as a boy with one in exon
20. He is just *easier* to treat: one ASO, no cocktail, frame preserved
automatically. See §8.

---

## 2. Real prevalence per exon

Source: Leckie, Zia & Yokota 2024, *Genes* 15:1489, an updated exon-skipping
applicability analysis over the **UMD-DMD database, N = 1,717 records**. Table 1
of that paper is reproduced in `data/prevalence/umd_dmd_2024_table1.tsv` (114
rows, every single and double skip they report). **[S]**

Each column is a percentage *within* that mutation class. Across UMD-DMD:
deletions ≈ 60%, small lesions ≈ 27%, duplications ≈ 13.5% of all records. **[S]**
Small lesions = small indels (<1 exon), splice-site mutations and point mutations
— so **the "small lesions" column is the stop-codon column**, and it is the one
that matters for this programme.

Headline rows, all-mutation column:

| rank | exon(s) | all | deletions | small lesions | duplications |
|---|---|---|---|---|---|
| 1 | 51 | 10.6% | 17.2% | 0.7% | 2.2% |
| 2 | 45 | 9.1% | 15.1% | 0.4% | 1.3% |
| 3 | 53 | 8.3% | 13.7% | — | 1.7% |
| 4 | 44 | 6.7% | 10.7% | 0.4% | 3.0% |
| 5 | 52 | 4.2% | 6.5% | — | 3.0% |
| 6 | 50 | 3.8% | 6.2% | — | 1.3% |
| 7 | 46 | 3.7% | 5.7% | — | 1.3% |
| 8 | 43 | 3.3% | 5.5% | — | 0.4% |
| 9 | **8** | **3.3%** | **4.7%** | **—** | **8.2%** |
| 11 | 2 | 1.8% | 2.9% | — | **16.8%** |

The top rows for the **small-lesion** column tell a completely different story:

| exon(s) | % of small lesions | in-frame? | region |
|---|---|---|---|
| 69 & 70 | **6.6%** | yes (249 nt) | ZZ domain / C-terminal |
| 58 & 59 | 3.9% | yes (390 nt) | R20–R24 |
| 19 & 20 | 3.7% | yes (330 nt) | R3–R6 |
| 68 & 69 | 3.7% | yes (279 nt) | cysteine-rich |
| 20 & 21 | 3.5% | yes (423 nt) | R3–R6 |
| 52 & 53 | 3.3% | yes (330 nt) | R20–R24 |
| 21 & 22 | 3.1% | yes (327 nt) | R3–R6 |
| 17 & 18 | 2.8% | yes (300 nt) | hinge 2 / R2–R3 |
| **35** | **2.8%** | **yes (180 nt)** | **R13, mid-rod** |
| 11 & 12 | 2.6% | yes (333 nt) | R1–R2 |
| **23** | **2.4%** | **yes (213 nt)** | **R6–R7** |
| **34** | **2.2%** | **yes (171 nt)** | **R12–R13** |

### An independent validation of the table

Every double-skip entry in Leckie Table 1 that carries a small-lesion value is
in-frame by our own phase arithmetic, and every entry that is out-of-frame
carries no small-lesion value. Our frame model reproduces their small-lesion
column with zero disagreement across 114 rows. **[C]**

Twelve *single*-exon entries look like exceptions (exons 51, 45, 44, 55, 12, 20,
62, 69, 65, 59, 58 and the pair 75&76 carry small-lesion values despite being
out-of-frame). That is not an error in either direction: a small indel changes
the exon's effective length. A 1-nt deletion inside exon 12 (151 nt) makes the
mutant exon 150 nt, and skipping it is then in-frame. **So for small lesions,
amenability is patient-specific, not exon-specific** — the indel size has to be
read off the individual's genotype. Worth building into the pipeline. **[C]**

---

## 3. Do the proposed umbrellas hold up?

### Umbrella A: exons 17–22

Every member is out-of-frame, so every member needs a partner. Minimal in-frame
blocks, computed exhaustively: **[C]**

| nonsense in | minimal in-frame block | ASOs | next option |
|---|---|---|---|
| 17 | **17–18** | 2 | 16–18, 15–18 |
| 18 | **17–18** | 2 | 16–18, 15–18 |
| 19 | **19–20** | 2 | 17–20 |
| 20 | **19–20** or **20–21** | 2 | 17–20 |
| 21 | **21–22** or **20–21** | 2 | 21–23 |
| 22 | **21–22** | 2 | 21–23, 19–22 |

**Verdict: the grouping holds.** Three disjoint pairs — 17&18, 19&20, 21&22 —
cover all six exons with six ASOs total, and every pair is a published
applicability row. Exon 20 and exon 21 each have two valid partners, which is a
design advantage: if one ASO is a poor skipper you have an alternative route.

Domain position: exons 17–22 span aa 665–983, which is hinge 2 (667–718) and
spectrin repeats R2–R6. **[C]** In-frame deletions in R1–R6 are described as mild
in the BMD literature. **[S]** Hinge 2 is better news than it looks: its
polyproline site actively *impairs* the function of truncated dystrophins in
mouse, and removing it or swapping it for hinge 3 improved muscle protection, so
a 17&18 skip that deletes hinge 2 may produce a *better* protein than the
nominally in-frame product suggests. **[S]**

Aggregate size: a disjoint cover (17&18 + 19&20 + 21&22) = 2.8 + 3.7 + 3.1 =
**9.6% of small lesions ≈ 2.6% of all DMD**. **[C from S]**

### Umbrella B: exons 54–59

| nonsense in | minimal in-frame block | ASOs |
|---|---|---|
| 54 | **54–55** | 2 |
| 55 | **54–55** or **55–56** | 2 |
| 56 | **56–57** or **55–56** | 2 |
| 57 | **56–57** | 2 |
| 58 | **58–59** | 2 |
| 59 | **58–59** | 2 |

**Verdict: also holds, with one wrinkle.** 54&55, 56&57, 58&59 is a clean
disjoint cover. But note 57&58 is *not* in-frame (278 nt), so the cover has no
slack in the middle: a patient with a nonsense in exon 57 has only 56&57 as a
2-ASO route, and a patient in exon 58 only 58&59. Less design freedom than
umbrella A.

Domain position: aa 2625–2979, all R20–R24. **[C]** This sits immediately distal
to the 45–55 region whose deletion is the classic mild-Becker genotype, and the
recent BMD structure–phenotype study found exon 52–55 and 56–57 deletions
associated with *better* gait outcomes. **[S]** Biologically this is the safest of
the three blocks.

Aggregate: 2.0 + 1.1 + 3.9 = **7.0% of small lesions ≈ 1.9% of all DMD**.

### What links them

Both blocks are rod-domain, both are runs of ≥6 consecutive out-of-frame exons,
both decompose into three disjoint pairs, and both sit in regions with human
natural-history evidence that the truncated protein is tolerated. That is a
genuinely coherent umbrella design on all three axes. **The grouping logic is
sound.**

---

## 4. The block he didn't propose: 65–70

This is the third 6-exon run of out-of-frame exons, and by the small-lesion
column it is the biggest prize in the whole rare-exon space:

| pair | % small lesions |
|---|---|
| 69 & 70 | **6.6%** — the largest double-skip entry in Leckie Table 1 |
| 68 & 69 | 3.7% |
| 65 & 66 | 1.1% |
| 67 | **no 2-exon solution** — needs 66–68, a triple |

Block total ≈ **4.8–7.7% of small lesions ≈ 1.3–2.1% of all DMD** (the range is
because 68&69 and 69&70 share the exon-69 patients and the table does not let me
split them). **[C from S]**

**Do not start here.** Exons 65–70 span aa 3121–3408 — the cysteine-rich domain
(EF-hands, ZZ domain 3307–3354) and the start of the C-terminal domain. **[C]**
This is the β-dystroglycan binding region. It is the one part of the gene where
the reading-frame rule itself breaks down: an in-frame deletion here produces a
protein that is in-frame and non-functional. The BMD cohort study found exon
68–69 deletions associated with loss of sinus rhythm, and notes that prior work
proposed CRD/ZZ deletions (63–72) as severe, though their own cohort was
underpowered to confirm it (2 cases). **[S]** Preserving exons 64–67 has been
linked to lower risk of reduced LVEF. **[S]**

So the largest rare-exon cluster by prevalence is the one where a skip is least
likely to yield a working protein. That is worth knowing explicitly, because it
is exactly the kind of target a prevalence-driven ranking would put first. Flag
it as a long-term research question (does a CRD-deleted dystrophin do anything?),
not a first programme.

---

## 5. Early vs late for a single stop-codon proof of principle

**Go early or mid-rod. Do not go late.** The reasoning has three parts.

### (a) What a first trial actually de-risks

Separate the locus-independent from the locus-dependent:

| de-risked by any successful skip, anywhere | **not** de-risked |
|---|---|
| chemistry and backbone | skipping efficiency at a new exon |
| delivery and muscle uptake | whether the new truncated protein works |
| dosing, PK, chronic safety | |
| the regulatory path for dystrophin as a surrogate endpoint | |
| manufacturing and the cocktail-approval precedent | |

Skipping efficiency is a local sequence property — exon definition strength, ESE
content, accessibility — which is precisely what the pipeline in this repo
models, and which transfers between loci not at all. Protein functionality is a
property of the deleted region and transfers only within a domain.

So a first target should be chosen where **protein functionality is already
proven by human natural history**, because that is the variable a failed trial
would leave ambiguous. If you run the proof of principle at exon 69 and the trial
fails, you cannot distinguish "the ASO didn't skip" from "the protein was
useless" from "the platform doesn't work". That ambiguity is the thing to avoid.
It argues for a region where living Becker patients carry the exact in-frame
deletion the drug would create.

### (b) Early (2, 7, 8, 11, 12)

- Exons 2–8 encode ABD1; exons 9–10 hinge 1; 11–12 are R1–R2. **[C]**
- Strong supporting natural history: exon 3–9 deletion patients are Becker, one
  largely asymptomatic until diagnosed at 67, with ~15% of normal dystrophin in a
  27-year-old. **[S]** 76% of in-frame deletions in exons 1–35 in UMD-DMD are
  Becker or intermediate, and 5 of 97 asymptomatic. **[S]**
- An IRES in exon 5 drives an N-truncated dystrophin from exon 6 that rescues the
  exon-2-duplication mouse, and this is already in the clinic as AAV9-U7snRNA
  (NCT04240314). **[S]** So "no ABD1" is a survivable protein.
- **Counter-evidence, and it matters:** deletion of in-frame exon 5 alone gives a
  *severe* phenotype. **[S]** The new BMD cohort study links exons 3–9 and 3–4
  deletions to lower LVEF — the strongest cardiac association in the dataset —
  and exon 12 deletions to more wheelchair use, exons 10–12 to ECG abnormalities.
  **[S]** The N-terminus is tolerated on average but not uniformly, and the
  failures are cardiac.
- Practical: 2, 7, 8, 11, 12 are all out-of-frame. Exon 2 needs a 1–2 block, which
  removes the start codon and relies on the exon-5 IRES. Exons 6/7/8 need a 6–8
  triple. Only 11&12 is a clean pair, and exon 12 is the one the BMD data flags.

### (c) Late (62, 64, 69)

- Exon 62 is hinge 4 / WW domain (aa 3055–3075); the minimal block 62–63 deletes
  aa 3055–3096, taking out the WW domain (3055–3088) and with it β-dystroglycan
  binding. **[C]** Expect a non-functional protein.
- Exon 64 is the interesting one: **in-frame, 75 nt, single-ASO, 1.8% of small
  lesions**. It is the only member of the late set that needs just one drug. But
  it sits at aa 3096–3121 in the cysteine-rich domain, and preserving 64–67 is
  what the cardiac data associates with better LVEF. **[S]**
- Exon 69 pairs to 69&70, the single largest small-lesion entry (6.6%), and spans
  the end of the ZZ domain into the C-terminal domain. Same objection as §4.

### (d) Answer

**No, success at a late exon would not "seed and de-risk" the C-terminal half.**
It would do the opposite: it is the region where failure is most likely and least
interpretable. Conversely, success early or mid-rod *does* seed the late exons,
because everything that transfers (chemistry, delivery, dosing, regulatory
precedent for cocktails) transfers regardless of where the first win was, and the
first win is much more likely to happen in the rod.

The ordering I would defend: **mid-rod > proximal rod (17–22, 11–12) > distal rod
(54–59) > N-terminal ABD1 (2, 6–8) > hinge 4 / CRD / C-terminal (61–79)**.

Mid-rod first because R7–R18 (exons 24–47) is described as often *asymptomatic*
when deleted. **[S]**

---

## 6. Sanity check on the prevalence and market arithmetic

### The 450 figure

450 patients at >3% implies a denominator of ~15,000 US DMD patients. That number
is widely quoted but is probably too high. **[E]**

Two independent derivations:

- **Incidence × survival.** ~1 in 5,000 male births, ~1.85M US male births/year →
  ~370 DMD births/year. Median survival now ~28 years, but the prevalent cohort
  reflects historical survival. Steady state ≈ 6,000–9,000. **[E]**
- **Direct surveillance.** MD STARnet: DBMD prevalence 1.38 per 10,000 males aged
  5–24 in 2010. **[S]** ~42M US males in that band → ~5,900 DBMD aged 5–24; DMD is
  roughly 60–70% of DBMD → ~3,500–4,100 in band, plus under-5 and over-24. **[E]**

I would use **8,000–12,000** and prefer the lower half. So >3% is **240–360
patients**, not 450. His figure is roughly 1.3–1.9× high. **[E]**

### The bigger problem: nothing in the rare-exon programme is >3%

This is the correction that matters. The sketch marks rare exons as ">2% of DMD".
The real per-exon figures from UMD-DMD, all-mutation column: **[S]**

- exon 17: 1.1% · 18: 0.7% · 19: 0.6% · 20: 0.8% · 21: 0.9% · 22: 0.9%
- exon 54: 0.9% · 55: 1.8% · 56: 0.7% · 57: — · 58: 0.05% · 59: 0.2%
- exon 62: 0.4% · 64: 0.5% · 69: 0.3%

Only nine single exons clear 3% — 51, 45, 53, 44, 52, 50, 46, 43, 8 — and those
are the deletion hotspots, which are exactly the ones already taken (51/45/53
approved; 44 in late-stage trials; Entrada's stated EEV-PMO programme covers 44,
45, 50, 51, 53).

**So the >2% annotation on the rare exons is off by roughly an order of
magnitude.** The rare exons are 0.05–1.8% individually. They only reach ~2–2.6%
when aggregated into an umbrella block, which is the actual argument for the
umbrella structure: it is not a convenience, it is what makes the economics
possible at all.

Translating: **[E]**

| block | % of all DMD | US patients (8k–12k denominator) | ASOs needed |
|---|---|---|---|
| exons 17–22 | 2.6% | 210–310 | 6 |
| exons 54–59 | 1.9% | 150–230 | 6 |
| exons 65–70 | 1.3–2.1% | 105–250 | 7 (exon 67 needs a triple) |
| exons 11–12 | 0.70% | 55–85 | 2 |
| exon 35 alone | 0.76% | 60–90 | **1** |
| exon 23 alone | 0.65% | 50–80 | **1** |
| exon 34 alone | 0.59% | 50–70 | **1** |
| exon 64 alone | 0.49% | 40–60 | **1** |

### The revenue model

Rather than take list price × assumed uptake, calibrate against what the existing
franchise actually earns. Sarepta's three PMOs cover exons 51, 53 and 45 = 28.0%
of DMD, and the PMO franchise ran at **$248.8M in Q3 2024 and $240.3M in Q3
2026** — roughly **$1.0B/year, stable**. **[S]**

At a 10,000 denominator, 28% = 2,800 US amenable patients → **~$350k of revenue
per amenable patient per year** (this folds penetration, net price, weight-based
dosing and ex-US into one observed number). **[E]**

Applying that: **[E]**

| | patients amenable | implied annual revenue |
|---|---|---|
| a 3% target, his assumption | 300 | ~$105M |
| umbrella 17–22 | 260 | ~$90M |
| umbrella 54–59 | 190 | ~$65M |
| a single in-frame exon ~0.7% | 70 | ~$25M |

His $150–300M for a 3% target needs 1.5–3× the realised per-patient economics of
the PMO franchise. That is not impossible — a drug with convincing efficacy
should command better penetration than the PMOs, whose accelerated approvals are
contested — but it is the optimistic case, not the base case. **I would model
$80–130M/year for a 3% target and treat $300M as the upside.** **[E]**

His uptake assumption (60–70%) is actually about right and is not where the error
is; the CF analogy is reasonable. The error is in the denominator and in the
per-exon prevalence.

**One structural warning.** Every umbrella patient needs two ASOs. The FDA
position is that each component *and* the combination must be shown safe,
which multiplies preclinical and CMC cost per approved indication. **[S]** A
6-ASO umbrella serving 260 patients has materially worse unit economics than a
1-ASO product serving 70. That is a strong argument for proving the platform on a
single-ASO in-frame exon first.

---

## 7. Exon 8 — the bubble case

The verdict is not "marginal". It is **"you have the wrong reason for including
it"**. **[S]**

| exon 8, UMD-DMD | |
|---|---|
| all mutations | 3.3% (rank 9) |
| deletions | 4.7% |
| **small lesions** | **— (no entry)** |
| duplications | **8.2%** |

Exon 8 has **no small-lesion applicability at all** in UMD-DMD. It does not belong
in a stop-codon programme. Its value is deletions and, above all, duplications:
8.2% of duplications, second only to exon 2's 16.8%.

Two further points against exon 8 as a *first* target:

1. **The natural history is already mild.** In a Duchenne Registry analysis, most
   boys eligible for exon-8-targeted therapy (N = 18) were still ambulatory at age
   20, and most carried an exon 3–7 deletion. **[S]** Alternative translation
   initiation in exons 6/8 partly rescues these patients already. A trial in a
   population that is mostly ambulatory at 20 is a trial with a very slow,
   expensive endpoint and a small effect size to detect.
2. **It needs a 6–8 triple** for a nonsense lesion, three ASOs. **[C]**

Where exon 8 *is* attractive: as a **duplication** play, alongside exon 2. The
exon 2 duplication programme (AAV9-U7snRNA, NCT04240314) has already shown
restoration of full-length dystrophin. **[S]** Exon 2 + exon 8 duplications
together are 25% of all duplications ≈ 3.4% of all DMD. That is a real,
underserved, mechanistically distinct programme — and the mechanism is easier
(you remove one copy of a duplicated exon and get *full-length* protein, not a
truncated one, which removes the entire protein-functionality risk).

**Recommendation: move exon 8 out of the stop-codon list and into a duplication
programme with exon 2.** That is a better home for it on every axis.

---

## 7b. The in-frame exons as a class — the biggest finding here

Section 1 treated the in-frame exons as a correction to the sketch. Totalled up,
they are more than that: they are the largest untapped opportunity in the gene,
and they reorder the strategy.

Summing the small-lesion column over every single in-frame exon in Leckie Table
1: **36.3% of small lesions across 34 exons**, which is **9.8% of all DMD ≈
780–1,180 US patients**. **[C from S]** That is the same order as the entire exon
51 franchise (10.6%), and it is reachable **one ASO at a time, with no cocktail**.

This is a lower bound. Six in-frame exons (49, 71, 72, 73, 77, 79) have no row in
Table 1 at all, and the paper's own Table 3 puts single-skip applicability for
small lesions at **47.9%**, against the 43.2% I can reconstruct from Table 1
singles. The missing ~5 points are exons below the 0.05% reporting threshold.
**[S]**

Now filter by domain, using the BMD structure–phenotype evidence from §5: **[C]**

| region | in-frame exons | % small lesions | % of all DMD |
|---|---|---|---|
| **R7–R18 (exons 24–47), often asymptomatic when deleted** | **20** | **19.9%** | **5.37%** |
| R1–R6 (11–23), mild | 5 | 7.4% | 2.00% |
| R19–R24 (48–61), mild | 2 | 1.3% | 0.35% |
| ABD1 / hinge 1 (1–10), cardiac risk | 5 | 5.2% | 1.40% |
| hinge 4 / CRD / C-term (62–79), avoid | 2 | 2.5% | 0.68% |

**The headline: 20 single-ASO targets sitting in the one stretch of dystrophin
that human genetics says is often asymptomatic when deleted, together covering
5.37% of all DMD — roughly 430–640 US patients.** **[E]** They are exons 24–42
and 47, minus the out-of-frame ones: 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34,
35, 36, 37, 38, 39, 40, 41, 42, 47.

### Why this outranks the umbrellas

| | in-frame R7–R18 class | umbrella 17–22 |
|---|---|---|
| % of all DMD | **5.37%** | 2.6% |
| US patients | ~430–640 | ~210–310 |
| ASOs | 20 | 6 |
| ASOs **per patient** | **1** | 2 |
| combination approval needed | **no** | yes, for every pair |
| protein functionality evidence | **best in the gene** | good |

Twice the patients, and each one needs a single-agent product. The FDA burden of
showing each component *and* the combination safe — the thing that makes a
6-ASO umbrella expensive per approved indication **[S]** — does not arise at all.

The catch is that it is 20 products rather than one trial, each serving 40–90
patients. That is not an umbrella trial; it is a **platform**: identical
chemistry, backbone and delivery, differing only in 20–30 nt of sequence. The
right regulatory shape is a master protocol with per-exon sub-studies, where the
platform is established once and each new exon is a sequence change. Precisely
the structure the PMO franchise already walked through three times.

### Is the platform actually designable? Checked, yes

A 20-exon platform is worth nothing if some members have no usable ASO site. Ran
the scan pipeline over all 20 (`scripts/rank_all_exons.py --exons 24,...,47`):
**every one has hundreds of candidates surviving the design filters, minimum 372
(exon 38), maximum 1,092 (exon 42)**. No member is design-limited. **[C]**

This check is legitimate across exons even though the *scores* are not. The
score is a rank sum computed within an exon, so it cannot be compared between
exons — but `passes` is an absolute, sequence-intrinsic filter (GC bounds,
G-quadruplex, homopolymer run, self-structure), so pass **rate** is comparable.
**[C]**

| exon | nt | candidates | passing | pass rate |
|---|---|---|---|---|
| 41 | 183 | 1,102 | 1,057 | 96% |
| 42 | 195 | 1,162 | 1,092 | 94% |
| 37 | 171 | 1,042 | 932 | 89% |
| **34** | 171 | 1,042 | 931 | **89%** |
| **35** | 180 | 1,087 | 959 | **88%** |
| 29–33, 39, 47, 26, 30, 32 | — | — | — | 76–87% |
| **23** | 213 | 1,252 | 903 | **72%** |
| 27, 28, 33, 36, 40, 24 | — | — | — | 60–71% |
| 38 | 123 | 802 | 372 | 46% |

Median pass rate 77%, range 46–96%.

**These counts are scoring-independent, and that has been verified rather than
assumed.** The scoring function changed underneath this analysis — the folding
and splice terms were dropped when scoring was revalidated against the
eSkip-Finder measurements. Re-running all 21 exons under the new scorer returns
**identical pass counts for every one**. **[C]** That is the expected result,
since `passes` reads only the oligo's own sequence and self-structure, and it is
the concrete reason this measure survives changes to the model when a
score-derived measure would not.

**This also bears on the exon 35 / 23 / 34 tie-break.** I had flagged that exon
23 would win a naive best-window comparison simply by being longer (213 nt vs 180
and 171, so ~29% more draws). It does generate the most raw candidates — and then
loses most of the advantage to design flags, ending with *fewer* passing
candidates than exon 35 despite being 33 nt longer. On design slack the order is
**34 ≈ 35 > 23**, which combined with prevalence (35: 2.8%, 23: 2.4%, 34: 2.2% of
small lesions) leaves **exon 35 in front**. Not decisive on its own, but it is a
cross-exon-valid measure and it points the same way as prevalence.

### What this changes

Jesse's framing was "amenable list, then umbrella trials, then rod-domain stop
codons". On these numbers the order should be **in-frame rod exons first (as a
platform), umbrellas second**. The umbrellas remain the right answer for patients
whose exon has no single-ASO route — but that is the harder, smaller half of the
problem, and there is no reason to solve it first.

---

## 7c. The duplication programme, checked

§7 reassigned exon 8 to a duplication programme and flagged that the competitive
position needed checking before committing. Checked below. The conclusion
strengthens: **duplications are the most clinically de-risked opportunity in the
gene, and they are larger than either umbrella.** But one caveat I got wrong
first time has to be carried.

### Size

Duplications are ~13.5% of UMD-DMD records. **[S]** The concentration is extreme:

| target | % of duplications | % of all DMD | US patients |
|---|---|---|---|
| exon 2 | 16.8% | 2.27% | 180–270 |
| exons 6&7 | 10.3% | 1.39% | 110–170 |
| exon 8 | 8.2% | 1.11% | 90–130 |
| **top three** | **35.3%** | **4.77%** | **380–570** |

**[S] for the percentages, [E] for the patient counts.** Three targets reach
4.77% of all DMD — nearly twice umbrella 17–22 and more than either umbrella and
exon 35 combined. The next tier (56, 44, 52, 18, each ~3% of duplications) adds
little individually.

### Why this is the easiest mechanism in the gene

For a deletion or a nonsense mutation, skipping produces a *truncated* protein
and you inherit all the functionality risk of §5. For a single-exon duplication,
skipping one copy of the duplicated exon restores **full-length wild-type
dystrophin**. There is no truncation and no domain to argue about.

### It is already proven in humans — with drugs that are already approved

This is the part I had not checked and it is the strongest evidence in this
document. A 48-week open-label study gave **casimersen and golodirsen — both
already FDA-approved — to 3 patients with exon 45 or exon 53 duplications**.
Dystrophin rose from **0.94% ± 0.59% of normal to 5.1% ± 2.9%** by western blot,
and dystrophin-positive fibres from **14% ± 17% to 50% ± 42%**. Upper limb,
pulmonary and cardiac function appeared stable in the two subjects who could be
evaluated. **[S]** (Nicolau et al. 2024, J Neuromuscul Dis, doi:10.3233/JND-230107.)

Note the magnitude: ~5% dystrophin is *higher* than what these PMOs typically
achieve in deletion patients, and eteplirsen's contested ~1% is the benchmark the
whole class has been criticised over. Restoring full-length protein appears to be
an easier problem than restoring a truncated one, which is what the mechanism
predicts. n = 3, open label, no control — but it is human data with approved
molecules.

### The caveat I had wrong

I wrote in §7 that the functionality risk "vanishes". It does not vanish; it
**moves**, from protein function to splicing stoichiometry. The ASO cannot tell
the two copies apart, so it may skip **both**, which is frame-disrupting.

In patient myotubes: an exon 45 duplication mostly single-skipped and produced
wild-type dystrophin (5–8% of normal, >80% of myotubes positive), but an exon 44
duplication skipped **both** copies in most transcripts, giving an out-of-frame
product that needed exon 43 co-skipped to rescue. A multi-exon 52–62 duplication
failed outright. **[S]** (Aartsma-Rus et al. 2007, BMC Med Genet 8:43.)

So **single-versus-double skipping is exon-specific and must be measured, not
assumed**, and it is plausibly dose-dependent — more efficient skipping makes
double-skipping *more* likely, which inverts the usual "more potency is better"
intuition. That is an unusual and testable prediction, and it is a question our
scoring pipeline cannot answer, because it ranks binding sites rather than
modelling splicing stoichiometry. It needs a cell assay.

### Competitive position

Exon 2 duplication is **taken**: scAAV9.U7.ACCA (Nationwide Children's) is in a
Phase 1/2 that is active, not recruiting, and has reported restoration of
full-length dystrophin. **[S]** It is an AAV/U7 approach, so a PMO would be a
different modality against an established lead, in the largest single
duplication indication.

**Exons 6&7 and exon 8 are, as far as I can find, unclaimed** — 1.39% and 1.11%
of all DMD, 200–300 US patients combined, with the mechanism already shown to
work in humans using approved chemistry. **[E] on "unclaimed": absence of
evidence from a literature and pipeline search, not a cleared freedom-to-operate
opinion.**

That patent search has now been done: [`fto-duplication-exons.md`](fto-duplication-exons.md).
It found no granted claim to skipping exon 6 or exon 7 [S], and the UWA family
that disclosed oligos for them has expired [S]. Exon 8 is crowded — one live UWA
patent to 2031 claims the H8A(+42+66) site for exon 8+9 double skipping, which is
the wrong product for a duplication anyway [S]. Exon 2 is blocked for the AAV/U7
route out to 2034 [S], though every independent claim in that family requires a
recombinant AAV, so a synthetic ASO may sit outside them [E]. Still a landscape
review, not legal advice, and blind to anything filed in the last 18 months.

Caution on exons 6&7: they need both exons skipped together (292 nt, out of frame
as a pair **[C]**), so it is a two-ASO product, and it sits in ABD1 where the
cardiac signal lives — though for a duplication that matters less, since the
product is full-length.

### Where this lands in the ordering

Duplications now look like the **second** programme after the in-frame rod
platform, ahead of both umbrellas: larger than either, mechanistically simpler,
and already demonstrated in humans. Exon 8 belongs here and not in the stop-codon
list, which was the original point — but for a better reason than I gave.

---

## 8. Ranked shortlist of first targets

Ranked on: (1) is the resulting protein known to work in humans, (2) how many
ASOs, (3) prevalence, (4) how interpretable a failure would be.

### Tier 1 — proof of principle (pick one)

**1. Exon 35, single skip.** 2.8% of small lesions (~0.76% of all DMD, ~60–90 US).
In-frame, 180 nt, one ASO, no cocktail. Sits at aa 1616–1675 inside R13, in the
R7–R18 (exons 24–47) stretch described as often asymptomatic when deleted. **[S]**
This is the cleanest possible platform test: single drug, single regulatory path,
frame preserved by construction, and the protein's functionality is the
best-evidenced of any option. The highest-prevalence single in-frame exon
available.

**2. Exon 23, single skip.** 2.4% of small lesions. Same logic, aa 984–1054
(R6–R7). Slightly smaller, slightly more proximal.

**3. Exon 34, single skip.** 2.2% of small lesions, aa 1559–1615 (R12–R13).
Essentially interchangeable with 35.

> **Superseded sub-conclusion, kept because the correction matters.** An earlier
> version of this section said the choice between the three "should be made on
> predicted skipping efficiency, which is what this repo computes". **That is not
> possible, and the reason is now measured rather than suspected.**
>
> A model fitted on 3,587 eSkip-Finder measurements (717 oligomers, 32 exons),
> held out *by exon*, with per-source offsets fitted in training and zeroed at
> prediction, gives **negative R² on held-out exons for every feature set** —
> predicting an unseen exon's absolute Skip[%] is worse than predicting the
> global mean. That is the source confound, not a tuning failure. Within-exon
> ranking does transfer: within-panel Spearman **+0.331** on held-out exons with
> source, exon, concentration, delivery and chemistry held fixed (bare
> accessibility measured +0.003 on the same comparison). **[S, this project's
> eSkip-Finder analysis; see its PR]**
>
> So the model can say which *window within* exon 35 is the best bet, and cannot
> say whether exon 35 is an easier target than exon 34. **Which exon to target is
> therefore a decision for prevalence, domain biology and design slack — never
> for predicted skipping efficiency.** The model's job starts after the exon is
> chosen.

Exon 35 is the pick, on two axes that are cross-exon valid and agree:

1. **Prevalence** — 2.8% vs 2.4% (exon 23) and 2.2% (exon 34) of small lesions.
   **[S]**
2. **Design slack** — pass rate 88% / 959 passing candidates, against 72% / 903
   for exon 23 and 89% / 931 for exon 34. **[C]** See §7b; this measure is
   cross-exon valid precisely because it does not use the score.

Exon 34 is a legitimate co-lead on design slack and only loses on prevalence. If
a programme wanted two shots on goal from the platform, 35 and 34 are the pair.

The handoff to the model is therefore narrower than first stated: it picks the
**lead oligomer within** exon 35, not the exon.

### The leads

That handoff has now been made. Exons 55, 35 and 34 were held out of the model's
training, so these rankings are out-of-sample. Full tables in
`/mnt/project-files/sequences/eskip/exon-leads.md`. **[S, this project's
eSkip-Finder analysis]**

These superseded an earlier set, for a reason given below that matters more than
the sequences do.

| exon | site | nt | ASO 5'→3' |
|---|---|---|---|
| **35** | **`H35A(+93+112)`** | 20 | **`GTTTATCTTCCACCAACGTC`** |
| **34** | **`H34A(+37+56)`** | 20 | **`CGCATCTTACGGGACAATTT`** |

Both derived twice and independently — by the eSkip-Finder analysis and again
here by reverse-complementing the stated coordinates out of `load_genome()` —
agreeing character for character. **[C]**

**Exon 35's two-site structure survives the correction; exon 34's does not.**
Exon 35's sites are `H35A(+81+110)` and `H35A(+19+48)`, 32 nt apart and
non-overlapping. Exon 34's new lead `H34A(+37+56)` *overlaps its own former
second site* `H34A(+43+64)` by 14 nt, so what looked like two independent
opportunities is one region. **[C]**

That widens exon 35's lead. Exon 34 remains a co-lead on pass rate, which is
unchanged, but it is weaker on site independence — and site independence is the
form of design slack that actually buys anything, since a fallback 14 nt away
shares almost every liability with the lead.

### Why the leads moved: the model is most confident where it is least informed

Reconciling a candidate-count discrepancy between two threads — traced to one
counting exonic windows only and the other including junction-spanning ones —
prompted a re-run under the wider scope. That re-run **promoted wholly intronic
windows past the donor site to the top of both exons.**

The measurement database says that is miscalibration rather than discovery: **[S]**

| window type | rows | oligomers | median skipping |
|---|---|---|---|
| ≥6 exonic bases | 94% of training | — | 12.7% |
| wholly intronic | 97 | 30 | **2.9%** |
| **beginning past the donor** | **3** | **2** | **0%, both** |

Intronic targeting is sampled, and it is mostly bad. AT-rich intron flatters the
GC and energy features, which is why the model reaches for it. And
`distance_from_donor` is the model's single most important feature, so **it is
most confident precisely where it has three measurements, both oligomers at
zero**.

A min/max range check would not have caught this, because the gap is *interior*
to the observed range. The fix is a guard requiring at least six exonic bases —
which keeps junction-spanning windows that still overlap the exon, as it must,
since casimersen crosses the intron 44 acceptor junction and is approved. With
the guard, exon 55's rank-2 candidate is `H55A(-1+20)`, an acceptor-spanning
window of exactly the casimersen form: a better validation result than the
exonic-only version gave. **[S]**

Two separated sites per exon is design slack in the operational sense: if the
lead fails on an off-target, immunogenicity or manufacturing axis, there is an
independent site to fall back to rather than a shifted window on the same one.
Note that exon 35's pass rate falls to 77% under the wider scope while its
two-site structure holds — further reason to prefer site independence over pass
rate as the measure. **[C]**

**Caveat, from the analysis that produced them, and it should travel with the
numbers.** The exon 55 validation — removing the exon and all 322 of its
measurements from training, then ranking its 837 windows blind, and recovering
the region containing the best-measured oligomer — is a **consistency check, not
a prospective prediction**. The feature set was built knowing which features
eSkip-Finder's own selection chose, and that selection was informed by the same
literature. It shows the ranking transfers to an unseen exon. It does not show we
would have found the site before the field did. **[S]**

### Reproducing the design-slack numbers

Two settings change the counts, so they are stated rather than left implicit.
The §7b table used the `rank_all_exons.py` defaults: lengths 20/21/22/25/30,
`--region all`, `--intron-reach 30`, i.e. **including windows that cross the
splice junctions**. That is deliberate — casimersen crosses the intron 44
acceptor junction, so junction-spanning windows are not hypothetical.

Exonic-only counts are higher, because junction windows run into AT-rich
intronic sequence and fail the GC filter more often. **The ordering is unchanged
either way, which is the point that matters:** **[C]**

| exon | pass rate, exonic only | pass rate, with junctions |
|---|---|---|
| 34 | 99% | 89% |
| 35 | 94% | 88% |
| 23 | 89% | 72% |

**A trap for anyone calling the library directly:** `candidates.DEFAULT_LENGTHS`
is `(25,)`, a single length. Code that relies on the default silently produces
25-mer-only results. The `rank_all_exons.py` CLI default is the full
20/21/22/25/30 and is unaffected; every number in this document came through the
CLI. **[C]**

Note that all three sit inside the 20-exon in-frame R7–R18 platform of §7b. The
proof of principle and the platform are the same programme: exon 35 is simply the
largest member of it. The other 17 members (24, 25, 26, 27, 28, 29, 30, 31, 32,
33, 36, 37, 38, 39, 40, 41, 42, 47) follow the same path with no new biology.

### Tier 2 — the umbrellas, in order

**4. Umbrella A, exons 17–22** (6 ASOs, ~2.6% of all DMD, ~210–310 US). Best
combination of size, design slack (two of six exons have alternate partners) and
biology; hinge 2 removal may be a positive. Start with **19&20** (3.7% of small
lesions, the largest pair in the block).

**5. Umbrella B, exons 54–59** (6 ASOs, ~1.9%, ~150–230 US). Safest biology of the
three blocks — adjacent to the 45–55 mild-Becker genotype, and 52–55 / 56–57
deletions are associated with better gait. **[S]** Start with **58&59** (3.9%).
Lower design slack than A.

**6. Exons 11&12** (2 ASOs, 0.70%). Only two ASOs, which is attractive, but exon
12 deletion is associated with more wheelchair use and 10–12 with ECG
abnormalities in the BMD cohort. **[S]** Demote on biology.

### Tier 3 — defer

**7. Exons 2 + 8 as a duplication programme** — now checked and **promoted out of
Tier 3; see §7c.** The top three duplication targets (exon 2, exons 6&7, exon 8)
are 4.77% of all DMD, larger than either umbrella, the mechanism restores
full-length protein, and it is already demonstrated in humans with approved
drugs. Exon 2 is taken by an AAV/U7 programme; exons 6&7 and exon 8 appear
unclaimed. Carries one real risk: the ASO may skip both copies of the duplicated
exon. **[S]**

**8. Exons 65–70** (~1.3–2.1%). Largest rare cluster, worst biology. Needs a
research answer on CRD-deleted dystrophin function before it is a programme.

**9. Exon 64 single skip** (1.8% of small lesions, one ASO). Tempting because it
is the only single-ASO target in the late half of the gene, but it deletes into
the cysteine-rich domain, which the cardiac data says to preserve. **[S]**

**10. Exons 62, 69, and anything 61–79.** Defer until §4 is answered.

### On his broader plan

> "maybe you do preclinical more broadly from the start eg all the hotspots you
> mention and all the early hotspots in 2-12 and you pick the most effective or
> furthest or best on other axes goes to trial. And you do more spotty coverage
> preclinically to start of the others, eg do 20 sequences in phase 1 and 40 in
> phase 2 but only bring 5 of the phase 1 to trials to start"

This is the right shape, and it is cheap to do broadly *in silico* before it is
expensive to do broadly in vitro. Concretely: the scoring pipeline can rank
candidate ASOs across all ~40 relevant exons in one run. The screening funnel I
would propose is in silico (all exons, thousands of windows) → in vitro skipping
in patient-derived myotubes for the top ~20 per exon → the clinical pick.

One correction to the framing: **"most effective" should not be the only selection
criterion.** Among near-equivalent targets, prefer the one with the strongest
human natural-history evidence that the truncated protein works, because that is
the risk the preclinical skipping assay cannot measure.

---

## 9. What this changes in the repo

- `data/prevalence/umd_dmd_2024_table1.tsv` — Leckie 2024 Table 1, with our
  computed CDS length and frame status per target.
- Candidate generation should be extended to the Tier 1/Tier 2 exons above.
- **New requirement found in §2:** for small lesions, amenability depends on the
  patient's indel size, not just the exon. The frame checker should accept a
  lesion length delta.

---

## Sources

- Leckie J, Zia A, Yokota T. *An Updated Analysis of Exon-Skipping Applicability
  for Duchenne Muscular Dystrophy Using the UMD-DMD Database.* Genes (Basel).
  2024;15(11):1489. doi:10.3390/genes15111489. —
  https://pmc.ncbi.nlm.nih.gov/articles/PMC11593839/
- Shirai T, Kimura K, Hijikata A, et al. *Exon-based interpretation of molecular
  structure-phenotype relationships in Becker muscular dystrophy.* PLoS One.
  2026;21(12):e0362856. (n = 255 BMD) —
  https://pmc.ncbi.nlm.nih.gov/articles/PMC13827732
- Gibbs EM, Barthélémy F, et al. Neuromuscul Disord. 2019;29(11):863–873.
  doi:10.1016/j.nmd.2019.09.009 (5' in-frame deletions; exon 5 IRES; exon 8
  registry cohort) — https://escholarship.org/content/qt016684ww/
- Aslesh T, Maruyama R, Yokota T. *Skipping Multiple Exons to Treat DMD—Promises
  and Challenges.* Biomedicines. 2018;6(1):1. doi:10.3390/biomedicines6010001 —
  https://pmc.ncbi.nlm.nih.gov/articles/PMC5874658/
- Banks GB, Judge LM, Allen JM, Chamberlain JS. *The Polyproline Site in Hinge 2
  Influences the Functional Capacity of Truncated Dystrophins.* PLoS Genet.
  2010;6(5):e1000958. — https://pmc.ncbi.nlm.nih.gov/articles/PMC2873924/
- Romitti PA, Zhu Y, Puzhankara S, et al. *Prevalence of Duchenne and Becker
  Muscular Dystrophies in the United States.* Pediatrics. 2015;135(3):513–521.
  doi:10.1542/peds.2014-2044 — https://stacks.cdc.gov/view/cdc/31739
- NCT04240314, AAV9 U7snRNA gene therapy for DMD exon 2 duplications —
  https://clinicaltrials.gov/study/NCT04240314
- Nicolau S, Malhotra J, Kaler M, et al. *Increase in Full-Length Dystrophin by
  Exon Skipping in Duchenne Muscular Dystrophy Patients with Single Exon
  Duplications: An Open-label Study.* J Neuromuscul Dis. 2024;11(3).
  doi:10.3233/JND-230107. PMID 38461513 —
  https://pmc.ncbi.nlm.nih.gov/articles/PMC11091625/
- Aartsma-Rus A, Janson AAM, van Ommen GJB, van Deutekom JCT. *Antisense-induced
  exon skipping for duplications in Duchenne muscular dystrophy.* BMC Med Genet.
  2007;8:43. doi:10.1186/1471-2350-8-43 —
  https://pmc.ncbi.nlm.nih.gov/articles/PMC1931584/
- scAAV9.U7.ACCA programme status (Phase 1/2, active not recruiting) —
  https://www.parentprojectmd.org/drug-development-pipeline/scaav9-u7-acca/
- Sarepta Therapeutics Q3 2024 results (PMO franchise $248.8M in quarter) —
  https://investorrelations.sarepta.com/news-releases/news-release-details/sarepta-therapeutics-announces-third-quarter-2024-financial
- Sarepta Therapeutics Q3 2026 earnings call (PMO franchise $240.3M in quarter;
  total FY guidance $1.25–1.3B) —
  https://www.fool.com/earnings/call-transcripts/2026/11/06/sarepta-srpt-q3-2026-earnings-call-transcript/
- Exon phases, lengths, amino-acid ranges and minimal in-frame skip blocks: this
  repository, `data/reference/dmd_exons.tsv` (RefSeq NM_004006, CDS 11,058 nt).
  Domain boundaries from UniProt P11532.
