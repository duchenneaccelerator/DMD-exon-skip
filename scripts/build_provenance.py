#!/usr/bin/env python3
"""Build data/provenance/sources.tsv -- one row per source this project has used.

Every number, sequence and claim in this repository traces back to one of the rows
written here: a database export, a reference sequence, a published table, a tool, or
a paper read for a claim rather than for data. The registry below is curated; the
record counts are computed from the files themselves wherever the file is reachable,
so the table cannot drift away from what is actually on disk.

Counting rules:
  * ``count_file`` present and the file exists -> the declared count is VERIFIED
    against the file, and the script fails if they disagree.
  * ``count_file`` present and the file absent (the eSkip export and the genomic
    FASTA are deliberately not in git) -> the declared count stands unverified.
  * no ``count_file`` -> ``records`` is used as given with its own ``records_tag``.

Verifying rather than overwriting keeps the written table byte-identical whether or
not the gitignored files are present, so CI can run ``--check`` on a bare clone.

Usage:
    python scripts/build_provenance.py [--eskip-dir DIR] [--out PATH] [--check]
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PROJECT_FILES = Path("/mnt/project-files")
DEFAULT_ESKIP_DIR = PROJECT_FILES / "sequences" / "eskip"
DEFAULT_OUT = ROOT / "data" / "provenance" / "sources.tsv"

COLUMNS = [
    "source_id",
    "category",
    "name",
    "producer",
    "citation",
    "locator",
    "access_route",
    "licence_or_limits",
    "held_in",
    "records",
    "records_tag",
    "record_unit",
    "assay",
    "biological_system",
    "delivery",
    "concentration",
    "what_the_number_means",
    "used_for",
    "key_limitation",
]

UNKNOWN = "unknown"

# ---------------------------------------------------------------------------
# The registry. One dict per source. Free text is deliberate: this table is read
# by people deciding whether two numbers may be compared, not only by scripts.
# ---------------------------------------------------------------------------

REGISTRY: list[dict[str, str]] = [
    # -- primary measurement data ------------------------------------------
    {
        "source_id": "eskip-finder-export",
        "category": "measurement database",
        "name": "eSkip-Finder database export (all DMD rows)",
        "producer": "Yokota lab (U. Alberta) with Chiba/Okuno (RIKEN, Kyoto); curated from third-party documents",
        "citation": "Chiba S et al. eSkip-Finder. Nucleic Acids Res 2021;49(W1):W193-W198. doi:10.1093/nar/gkab442",
        "locator": "eskip-finder.org, database export; obtained 2026-12-18",
        "access_route": "exported by the project owner through the site's own export button, as a signed-in human user; NOT scraped",
        "licence_or_limits": "no licence stated on the data; the site asks only that the paper be cited. Standing project rule: raw rows stay in project files, never the public repo; derived statistics may be published",
        "held_in": "/mnt/project-files/sequences/eskip/eskip_measurements.tsv (gitignored)",
        "count_file": str(DEFAULT_ESKIP_DIR / "eskip_measurements.tsv"),
        "records": "9064",
        "records_tag": "computed",
        "record_unit": "reported measurements (one row = one reported value; dose series are several rows); 5,021 pass the usability filter, 1,269 unique oligomers, 77 exons",
        "assay": "not recorded per row. The underlying documents are overwhelmingly nested or semi-quantitative RT-PCR read from gels, with densitometry; some values are read off figures by the curator. ddPCR and RNA-seq are not in evidence. ESTIMATE, not a field in the data",
        "biological_system": "human myogenic cells: RD rhabdomyosarcoma 2,567 rows, healthy primary myoblasts/myotubes ~1,900, DMD patient-derived lines ~200, plus 64 rows of H2K mdx mouse cells mislabelled species=human",
        "delivery": "transfection 2,000; electroporation 1,828; unspecified 1,064; naked 129 (usable rows)",
        "concentration": "0 to 40 uM as recorded; 2,528 of the 4,492 usable rows that carry a value lie between 1 and 10 uM; 529 usable rows carry none at all, and some carry a literal 0 whose meaning is not stated",
        "what_the_number_means": "Skip[%] as the SOURCE DOCUMENT reported it -- the share of DMD transcript showing the intended skip. Not normalised, not re-measured, and not comparable across documents (see docs/data-provenance.md)",
        "used_for": "the fitted within-exon ranking model, the position/GC/length effects, the exon 55 blind test, the intronic-window guard",
        "key_limitation": "source identity moves the reported value more than any sequence feature: golodirsen is reported from 0.1% to 90.5% depending on whose filing reports it",
    },
    {
        "source_id": "eskip-sources-table",
        "category": "derived table",
        "name": "Per-document bibliography and condition summary of the eSkip corpus",
        "producer": "this project (scripts/describe_measurement_provenance.py)",
        "citation": "derived from eskip-finder-export",
        "locator": "data/predictions/measurement_provenance.tsv",
        "access_route": "computed",
        "licence_or_limits": "aggregate statistics and public bibliographic metadata only; no sequence and no individual measurement, so it is publishable under the standing rule",
        "held_in": "repo",
        "count_file": str(ROOT / "data" / "predictions" / "measurement_provenance.tsv"),
        "records": "105",
        "records_tag": "computed",
        "record_unit": "source documents behind the measurement rows (97 patent filings or families, 7 journal articles, 1 unattributed)",
        "assay": "not applicable",
        "biological_system": "not applicable",
        "delivery": "not applicable",
        "concentration": "per-document min and max over usable rows are columns of the table",
        "what_the_number_means": "row, oligomer and exon counts cover every exported row; the condition and skipping columns cover the usable rows alone",
        "used_for": "deciding which measurements may be compared with which",
        "key_limitation": "one row can name a whole patent family, and family members are not resolved, so per-source offsets may be double-counted across continuations of one filing",
    },
    {
        "source_id": "eskip-features",
        "category": "derived table",
        "name": "Sequence and position features joined to eSkip measurements",
        "producer": "this project (scripts/build_eskip_features.py, scripts/export_features_for_measurements.py)",
        "citation": "derived from eskip-finder-export and refseqgene-ng012232",
        "locator": "/mnt/project-files/sequences/eskip/eskip_features.tsv",
        "access_route": "computed",
        "licence_or_limits": "inherits the eSkip restriction because it carries the per-row measurement",
        "held_in": "/mnt/project-files (gitignored)",
        "count_file": str(DEFAULT_ESKIP_DIR / "eskip_features.tsv"),
        "records": "5021",
        "records_tag": "computed",
        "record_unit": "measurements with features attached",
        "assay": "inherited from eskip-finder-export",
        "biological_system": "inherited",
        "delivery": "inherited",
        "concentration": "inherited",
        "what_the_number_means": "the eSkip Skip[%] plus GC, length, distance from acceptor and donor, ESE sum and folding terms for the same oligo",
        "used_for": "model fitting and every feature correlation quoted in docs/SYNTHESIS.md",
        "key_limitation": "an oligo is located by unique reverse-complement match in NG_012232.1, so oligos that do not match uniquely are dropped rather than guessed; 2,400 of the unique sequences locate",
    },
    # -- reference sequence --------------------------------------------------
    {
        "source_id": "refseq-nm004006",
        "category": "reference sequence",
        "name": "DMD canonical muscle transcript NM_004006 (Dp427m)",
        "producer": "NCBI RefSeq",
        "citation": "NCBI Reference Sequence NM_004006",
        "locator": "eutils.ncbi.nlm.nih.gov, fetched by scripts/build_reference.py",
        "access_route": "NCBI E-utilities over the allowed network path",
        "licence_or_limits": "US Government public domain; NCBI asks for rate limiting",
        "held_in": "repo (data/reference/dmd_exons.tsv)",
        "count_file": str(ROOT / "data" / "reference" / "dmd_exons.tsv"),
        "records": "79",
        "records_tag": "computed",
        "record_unit": "exons with CDS-only length and phase",
        "assay": "not applicable (annotation)",
        "biological_system": "not applicable",
        "delivery": "not applicable",
        "concentration": "not applicable",
        "what_the_number_means": "exon lengths in the coding sequence, which is what the reading-frame arithmetic needs",
        "used_for": "frame checking, exon numbering, every coordinate in the project",
        "key_limitation": "RefSeq rather than Ensembl deliberately, because clinical DMD reporting and LOVD are expressed against it; the loader refuses to run unless exon numbering has no gaps and the CDS is 11,058 nt",
    },
    {
        "source_id": "refseqgene-ng012232",
        "category": "reference sequence",
        "name": "DMD RefSeqGene genomic sequence NG_012232.1 (2.2 Mb, 79 exon features)",
        "producer": "NCBI RefSeq",
        "citation": "NCBI RefSeqGene NG_012232.1",
        "locator": "ftp.ncbi.nlm.nih.gov / E-utilities, fetched by scripts/build_sequences.py",
        "access_route": "NCBI over the allowed network path",
        "licence_or_limits": "US Government public domain",
        "held_in": "data/reference/dmd_genomic.fa (committed); refetchable from NCBI",
        "count_file": str(ROOT / "data" / "reference" / "dmd_exon_spans.tsv"),
        "records": "79",
        "records_tag": "computed",
        "record_unit": "exon spans in genomic coordinates",
        "assay": "not applicable (annotation)",
        "biological_system": "not applicable",
        "delivery": "not applicable",
        "concentration": "not applicable",
        "what_the_number_means": "genomic start and end of each exon, which fixes the intronic flanks candidate windows may reach into",
        "used_for": "candidate generation, locating every published oligo, the approved-drug coordinate check",
        "key_limitation": "the FASTA is not in git; tests that need it skip locally and fail CI on main, so a silently untested suite cannot go green",
    },
    # -- approved drugs ------------------------------------------------------
    {
        "source_id": "approved-drugs",
        "category": "clinical reference",
        "name": "The four FDA-approved DMD exon-skipping PMOs",
        "producer": "Sarepta Therapeutics (eteplirsen, golodirsen, casimersen), Nippon Shinyaku/NCNP (viltolarsen)",
        "citation": "FDA accelerated approvals: Exondys 51 (2016), Vyondys 53 (2019), Viltepso (2020), Amondys 45 (2021); sequences from product labels and public literature",
        "locator": "data/validation/dmd_aso_validation_set.tsv rows eteplirsen, golodirsen, viltolarsen, casimersen",
        "access_route": "recalled from public sources, then VERIFIED computationally as exact unique reverse complements in NG_012232.1",
        "licence_or_limits": "public; the sequences are published in regulatory documents",
        "held_in": "repo",
        "records": "4",
        "records_tag": "sourced",
        "record_unit": "approved molecules",
        "assay": "clinical: dystrophin protein by western blot and immunofluorescence on muscle biopsy, skipping by RT-PCR",
        "biological_system": "DMD patients with amenable deletions",
        "delivery": "naked PMO, weekly IV infusion",
        "concentration": "30-50 mg/kg/week",
        "what_the_number_means": "dystrophin as a percentage of normal, around 0.3-1% for all four -- a different quantity from the in-vitro Skip[%] everything else here reports",
        "used_for": "coordinate validation of the whole pipeline; four weak labels, never ground truth for ranking",
        "key_limitation": "n=4, and ESSENCE (Nov 2025) missed its functional primary endpoint for golodirsen and casimersen. Fitting anything to four points would be overfitting in the open",
    },
    {
        "source_id": "aso-validation-set",
        "category": "sequence set",
        "name": "DMD ASO validation sequence set",
        "producer": "this project, from UWA/Wilton patent oligo names plus NG_012232.1",
        "citation": "oligo names hand-read from the UWA 2004 and 2009 patent families; sequences derived, not transcribed",
        "locator": "data/validation/dmd_aso_validation_set.tsv",
        "access_route": "names read from patent text; sequences generated deterministically as reverse complements of the named windows",
        "licence_or_limits": "patent specifications are public record; sequences are derived from a public reference",
        "held_in": "repo",
        "count_file": str(ROOT / "data" / "validation" / "dmd_aso_validation_set.tsv"),
        "records": "66",
        "records_tag": "computed",
        "record_unit": "named oligos across 39 exons",
        "assay": "none -- this set carries NO efficiency data",
        "biological_system": "not applicable",
        "delivery": "not applicable",
        "concentration": "not applicable",
        "what_the_number_means": "nothing numeric; it is a set of sites the field has considered worth naming",
        "used_for": "the OligoWalk accessibility benchmark, and the coordinate-convention checks",
        "key_limitation": "only 20 of the 66 appear in the eSkip export, so it adds sites but not labels; this is why further patent extraction was deprioritised",
    },
    # -- prevalence ----------------------------------------------------------
    {
        "source_id": "umd-dmd-2024",
        "category": "epidemiology",
        "name": "UMD-DMD exon-skipping applicability table",
        "producer": "Leckie, Zia and Yokota, from the UMD-DMD France patient database",
        "citation": "Leckie J, Zia A, Yokota T. Genes (Basel) 2024;15(11):1489. doi:10.3390/genes15111489, Table 1, N=1,717 patients",
        "locator": "data/prevalence/umd_dmd_2024_table1.tsv",
        "access_route": "table transcribed from the open-access paper",
        "licence_or_limits": "CC BY 4.0",
        "held_in": "repo",
        "count_file": str(ROOT / "data" / "prevalence" / "umd_dmd_2024_table1.tsv"),
        "records": "114",
        "records_tag": "computed",
        "record_unit": "skip targets with percentage applicability",
        "assay": "genetic diagnosis (MLPA, array CGH, sequencing) as reported to the registry",
        "biological_system": "DMD patients",
        "delivery": "not applicable",
        "concentration": "not applicable",
        "what_the_number_means": "the percentage of patients in the registry whose mutation would be treatable by skipping that exon, WITHIN each mutation class; blank means the paper reported no value",
        "used_for": "the entire exon prioritisation layer, the umbrella and platform arithmetic",
        "key_limitation": "one registry, largely French; frame status in our copy is computed from our own transcript model rather than taken from the paper, which is what makes the cross-check meaningful",
    },
    # -- feature resources ---------------------------------------------------
    {
        "source_id": "esrseq-hexamers",
        "category": "motif resource",
        "name": "ESRseq exonic splicing regulatory hexamer scores",
        "producer": "Ke S et al., Chasin lab, Columbia",
        "citation": "Ke S et al. Genome Research 2011;21(8):1360-74. doi:10.1101/gr.119628.110, Supplementary Table 1",
        "locator": "data/esr/esrseq_scores.tsv",
        "access_route": "GPL-3.0 mirror in PedroBarbosa/Prepare_SplicingPredictors; the authors' own host (columbia.edu) is unreachable from this environment",
        "licence_or_limits": "GPL-3.0 on the mirror; the underlying table is published supplementary data",
        "held_in": "repo",
        "count_file": str(ROOT / "data" / "esr" / "esrseq_scores.tsv"),
        "count_no_header": True,
        "records": "2272",
        "records_tag": "computed",
        "record_unit": "hexamers with a score",
        "assay": "a splicing reporter minigene screen: random hexamers in a test exon, inclusion measured by RT-PCR",
        "biological_system": "human cell line reporter construct, not DMD and not muscle",
        "delivery": "plasmid transfection",
        "concentration": "not applicable",
        "what_the_number_means": "positive = enhancer (promotes inclusion), negative = silencer; range -1.061 to +1.034. 1,824 of the 4,096 possible hexamers are absent because they never reached significance, and are scored 0",
        "used_for": "the ESE sum feature, one half of the 'content' axis",
        "key_limitation": "measured in a reporter, in a different gene, in a different cell type. Tests assert the 1,182 positive / 1,090 negative split so a corrupted copy fails the suite instead of quietly reskewing scores",
    },
    {
        "source_id": "viennarna",
        "category": "tool",
        "name": "ViennaRNA (RNAfold / RNAplfold)",
        "producer": "Institute for Theoretical Chemistry, University of Vienna",
        "citation": "Lorenz R et al. ViennaRNA Package 2.0. Algorithms Mol Biol 2011;6:26",
        "locator": "installed in the build environment",
        "access_route": "package install",
        "licence_or_limits": "ViennaRNA licence, free for academic use",
        "held_in": "not applicable (software)",
        "records": "n/a",
        "records_tag": "n/a",
        "record_unit": "not applicable",
        "assay": "thermodynamic folding prediction, not an experiment",
        "biological_system": "not applicable",
        "delivery": "not applicable",
        "concentration": "not applicable",
        "what_the_number_means": "predicted free energies and pairing probabilities for RNA under a nearest-neighbour model",
        "used_for": "the accessibility features -- which were MEASURED AT ZERO against real skipping and dropped from scoring",
        "key_limitation": "RNA:RNA parameters only. No PMO and no 2'-OMe nearest-neighbour parameters exist, and all four approved drugs are PMO",
    },
    {
        "source_id": "rnastructure-oligowalk",
        "category": "tool",
        "name": "RNAstructure / OligoWalk",
        "producer": "Mathews lab, University of Rochester",
        "citation": "Reuter JS, Mathews DH. BMC Bioinformatics 2010;11:129",
        "locator": "bioconda rnastructure-6.4 (the Rochester host is network-blocked here)",
        "access_route": "conda tarball, unpacked directly",
        "licence_or_limits": "GPLv2",
        "held_in": "not applicable (software)",
        "records": "n/a",
        "records_tag": "n/a",
        "record_unit": "not applicable",
        "assay": "thermodynamic prediction, not an experiment",
        "biological_system": "not applicable",
        "delivery": "not applicable",
        "concentration": "not applicable",
        "what_the_number_means": "per-window binding energy split into duplex formation, target structure-breaking penalty and oligo self-structure",
        "used_for": "the accessibility benchmark (data/validation/BENCHMARK.md); retained only for self-structure and dimerisation checks on shortlists",
        "key_limitation": "its duplex term correlates with GC content at -0.993, so it is largely GC restated; its structure-opening term scored exactly 0.000 against measured skipping",
    },
    {
        "source_id": "pangolin",
        "category": "tool",
        "name": "Pangolin splice-site model",
        "producer": "Zeng and Li, University of Chicago",
        "citation": "Zeng T, Li YI. Genome Biol 2022;23:103",
        "locator": "src/dmdskip/features/splicesite.py wrapper",
        "access_route": "pip, with PyTorch and a 12-model download",
        "licence_or_limits": "GPL-3.0",
        "held_in": "not applicable (software)",
        "records": "n/a",
        "records_tag": "n/a",
        "record_unit": "not applicable",
        "assay": "deep-learning prediction trained on RNA-seq splice-site usage across tissues",
        "biological_system": "not applicable",
        "delivery": "not applicable",
        "concentration": "not applicable",
        "what_the_number_means": "predicted probability that a position is used as a splice site, and the change in that probability",
        "used_for": "nothing in scoring: use_splice_site defaults to False after it measured Spearman -0.005 against real skipping",
        "key_limitation": "kept only because it independently recovers exon 51's true boundaries and so cross-checks the annotation. A 2026 MFASS benchmark explains the null: splice-site models are strong at junctions and miss exon interiors, where both our leads sit",
    },
    # -- literature used for claims, not for data ----------------------------
    {
        "source_id": "eskip-finder-supplement",
        "category": "literature (method)",
        "name": "eSkip-Finder supplementary material S1-S4",
        "producer": "Chiba, Okuno, Yokota",
        "citation": "Nucleic Acids Res 2021;49(W1):W193-W198 supplement, CC BY 4.0",
        "locator": "/mnt/project-files/research/eskip-finder-supplement-findings.md; worked example in eskip-finder-col7a1-exon73-testcase.txt",
        "access_route": "uploaded by the project owner",
        "licence_or_limits": "CC BY 4.0",
        "held_in": "/mnt/project-files",
        "records": "3",
        "records_tag": "sourced",
        "record_unit": "usable skipping values (the COL7A1 exon 73 worked example: 60%, 48%, 23%)",
        "assay": "as reported in the underlying COL7A1 literature; not stated in the supplement",
        "biological_system": "COL7A1, not DMD",
        "delivery": "not stated",
        "concentration": "not stated",
        "what_the_number_means": "predicted skipping from the published model, used as a free check on any reimplementation",
        "used_for": "checking our reimplementation without touching the website",
        "key_limitation": "the supplement does NOT contain the training data. The published model was fitted on only seven DMD exons (PMO 2,44,45,50,51,53,55; 2OMe 44,45,50,53,55), so anything outside those is extrapolation -- and exon 51 has four PMO values and no 2OMe values at all",
    },
    {
        "source_id": "eskip2-preprint",
        "category": "literature (method)",
        "name": "eSkip2 (HyenaDNA successor to eSkip-Finder)",
        "producer": "RIKEN Yokohama / Yokota lab",
        "citation": "bioRxiv 2026.05.05.722571",
        "locator": "preprint only",
        "access_route": "read; code, weights and curated data are NOT released",
        "licence_or_limits": "no licence; data promised CC BY-NC 4.0 on acceptance",
        "held_in": "not held",
        "records": "0",
        "records_tag": "sourced",
        "record_unit": "no data obtained",
        "assay": "not applicable",
        "biological_system": "not applicable",
        "delivery": "not applicable",
        "concentration": "not applicable",
        "what_the_number_means": "reported median AUROC 0.76 (PMO) and 0.41 (2'-OMe, worse than chance) on held-out loci",
        "used_for": "corroboration that the field's own successor model is ordinal, not calibrated, and that target position is gene-specific rather than a universal rule",
        "key_limitation": "nothing in it is reproducible by us. It trains on 568 eSkip ASOs plus 30,015 MFASS variants; as of 2026-12-23 we DO hold MFASS (see source mfass), so the joint-training idea is prior art from this group and only their filtered 568-ASO subset is still out of reach",
    },
    {
        "source_id": "goossens-2023",
        "category": "literature (dataset we do NOT have)",
        "name": "153 matched PMOs across 24 DMD exons, one lab, one protocol",
        "producer": "Goossens, Aartsma-Rus et al., LUMC",
        "citation": "RNA Biology 2023, PMC10481881",
        "locator": "paper text and figures only; raw data offered by the authors on request",
        "access_route": "read; the per-oligo table has NOT been obtained",
        "licence_or_limits": "paper open access; the raw panel needs an author request",
        "held_in": "not held",
        "records": "0",
        "records_tag": "sourced",
        "record_unit": "no per-oligo rows obtained (153 exist)",
        "assay": "RT-PCR skipping in a single protocol, length/GC/Tm/folding matched by design",
        "biological_system": "human myotube cultures",
        "delivery": "transfection",
        "concentration": "single matched concentration",
        "what_the_number_means": "skipping percentage under one protocol -- which is exactly what the eSkip corpus cannot give, because it has no source confound",
        "used_for": "we tried and FAILED to replicate their intron-kinetics claim from the published summary numbers, in either direction",
        "key_limitation": "This is the single highest-value missing dataset in the project. It is the only cross-exon training set without the patent-source confound, and it would settle which of our three rankers is right",
    },
    {
        "source_id": "gazzoli-2016",
        "category": "literature (claim)",
        "name": "Intron removal order map for DMD",
        "producer": "Gazzoli et al.",
        "citation": "Gazzoli I et al. 2016, non-sequential intron removal in DMD",
        "locator": "paper",
        "access_route": "read",
        "licence_or_limits": "published",
        "held_in": "not held",
        "records": "0",
        "records_tag": "sourced",
        "record_unit": "no rows obtained",
        "assay": "RNA-seq / RT-PCR of nascent transcript intron retention",
        "biological_system": "human muscle",
        "delivery": "not applicable",
        "concentration": "not applicable",
        "what_the_number_means": "which DMD introns are removed out of order; about 40% are",
        "used_for": "the fast/slow intron map behind the Goossens kinetics hypothesis we failed to replicate",
        "key_limitation": "we used intron length as a retention proxy, and it flipped sign between halves of the data, so the proxy is not trustworthy",
    },
    {
        "source_id": "mfass",
        "category": "measurement database",
        "name": "MFASS: single-nucleotide variants with measured exon-inclusion outcomes",
        "producer": "Cheung R, Insigne KD et al., Kosuri lab (UCLA)",
        "citation": "Cheung R et al. Mol Cell 2019;73(1):183-194. PMID 30503770, doi:10.1016/j.molcel.2018.10.037",
        "locator": "GEO GSE120695 holds per-bin read counts only; the processed table used here is processed_data/snv/snv_data_clean.txt in github.com/KosuriLab/MFASS, fetched over raw.githubusercontent.com by scripts/fetch_mfass.py on 2026-12-23",
        "access_route": "direct public download, no account; the authors' README names this file as the one to work with",
        "licence_or_limits": "public data; the authors' repository carries NO licence file, so the paper is what is cited. Slim table gitignored like the eSkip export; derived statistics are published",
        "held_in": "data/mfass/mfass_snv.tsv (gitignored); results in data/mfass/mfass_rule_tests.tsv",
        "count_file": str(ROOT / "data" / "mfass" / "mfass_snv.tsv"),
        "records": "32669",
        "records_tag": "computed",
        "record_unit": "library constructs (2,339 natural controls, 1,358 controls, 28,972 mutants). 19,963 mutants survive the single-base QC filter, across 1,639 exons: 10,143 exonic and 9,820 intronic",
        "assay": "multiplexed functional assay of splicing by Sort-seq: a 170 nt three-exon minigene per construct, FACS on a splicing reporter, bins sequenced",
        "biological_system": "HEK293T reporter library. Exons are 18-99 nt (median 81). Exactly TWO DMD exons are present -- exon 3 and exon 4, verified by exact match against NG_012232.1 -- with 24 rows between them",
        "delivery": "integrated reporter library, no oligo involved",
        "concentration": "not applicable",
        "what_the_number_means": "delta exon inclusion index against that construct's own natural control. A measure of how much splicing information a base carries, NOT of ASO efficacy, and NOT on the same scale as an RT-PCR skipping percentage",
        "used_for": "the independent audit in docs/mfass.md: confirms the ESRseq ESE term (rho +0.200, 11x SDV-rate gradient, survives a GC control) and fails to support rule R3's exon-body half (rho +0.011) or any oligo-scale window feature",
        "key_limitation": "a variant effect is not an ASO effect -- destroying a motif is not covering it. Minigene, HEK293T, no muscle factors, no flanking genomic context, exons far shorter than DMD's, and 7,770 mutant rows (725 exons) dropped because their stored natural control is a different sequence",
    },
    {
        "source_id": "length-rule-literature",
        "category": "literature (claim)",
        "name": "Published oligo-length rules",
        "producer": "Wilton/Aung-Htut lab, UWA",
        "citation": "Harding PL et al. Mol Ther 2007;15:157 (PMID 17164787); Aung-Htut MT et al. IJMS 2019;20:5030",
        "locator": "papers",
        "access_route": "read",
        "licence_or_limits": "published",
        "held_in": "not held",
        "records": "0",
        "records_tag": "sourced",
        "record_unit": "no rows obtained",
        "assay": "RT-PCR skipping panels",
        "biological_system": "human myoblast cultures",
        "delivery": "transfection / electroporation",
        "concentration": "not stated here",
        "what_the_number_means": "2007 found 25-31 nt better than shorter (empirical); 2019 says 'typically 20 to 25 mers' on experience and synthesis cost (convention)",
        "used_for": "context for our own length measurement: +0.77 points per nt for PMO, 0.00 for 2'-OMe, a floor rather than an optimum",
        "key_limitation": "the two papers come from the same lab and contradict each other, and no 2024-2026 paper retests the rule. Our own finding supports neither strongly",
    },
    {
        "source_id": "delivery-literature-2026",
        "category": "literature (claim)",
        "name": "Conjugate-delivery clinical and preclinical results",
        "producer": "Avidity, Dyne, Nippon Shinyaku, BioMarin and others",
        "citation": "EXPLORE44, Lancet Neurol 2026;25:983-996; VICO, Nucleic Acid Ther 2023;33:193-208; brogidirsen, doi:10.1016/j.xcrm.2024.101901",
        "locator": "papers and company releases",
        "access_route": "read",
        "licence_or_limits": "published; some figures are press releases, not peer review",
        "held_in": "not held",
        "records": "0",
        "records_tag": "sourced",
        "record_unit": "no rows obtained",
        "assay": "clinical: RT-PCR skipping and western-blot dystrophin on muscle biopsy",
        "biological_system": "DMD patients (EXPLORE44 n=19)",
        "delivery": "antibody-oligonucleotide conjugate, the variable under test",
        "concentration": "5 and 10 mg/kg",
        "what_the_number_means": "dystrophin as a percentage of normal: ~25% for a conjugated exon 44 PMO against ~1% for naked PMOs",
        "used_for": "the framing correction that delivery outweighs site choice by roughly ten-fold in vivo. Our deliverable is a site under an assumed chemistry, not a molecule",
        "key_limitation": "ESTIMATE on the ten-fold figure: it compares across trials, patients and endpoints, not within one experiment",
    },
    {
        "source_id": "patent-corpus-read",
        "category": "literature (patents)",
        "name": "DMD ASO patent families read for freedom-to-operate context",
        "producer": "UWA, Sarepta/AVI, Nippon Shinyaku, BioMarin/LUMC, Avidity, Dyne",
        "citation": "WO2006000057 and members; US9758783B2 family; US9243245B2; USRE48960E1; US2025/0302979A1; US12,263,225",
        "locator": "docs/fto-duplication-exons.md, docs/literature-and-patent-sweep.md",
        "access_route": "patents.google.com and patents.justia.com via WebFetch; Espacenet and PATENTSCOPE are network-blocked; USPTO PDFs are scanned images, so no sequence listing was machine-read",
        "licence_or_limits": "public record",
        "held_in": "repo (prose memos only)",
        "records": "0",
        "records_tag": "sourced",
        "record_unit": "no structured corpus of claimed sequences exists yet",
        "assay": "not applicable",
        "biological_system": "not applicable",
        "delivery": "not applicable",
        "concentration": "not applicable",
        "what_the_number_means": "claim scope and expiry dates, read by eye",
        "used_for": "the duplication-exon FTO memo and the gene-wide patent read",
        "key_limitation": "desk research, not an FTO opinion, and no sequence search was run. Expiry must be computed PER PATENT from its own term adjustment, never per family -- USRE48960E1 shares a priority we had called expired and runs to 2029-02-16",
    },
    {
        "source_id": "exon34-cryptic-acceptor",
        "category": "literature (claim)",
        "name": "A DMD variant that activates a cryptic acceptor inside exon 34",
        "producer": "Sunami et al.",
        "citation": "IJMS 2026, doi:10.3390/ijms272210110",
        "locator": "paper",
        "access_route": "read",
        "licence_or_limits": "published, open access",
        "held_in": "not held",
        "records": "0",
        "records_tag": "sourced",
        "record_unit": "no rows obtained",
        "assay": "RT-PCR of patient transcript plus ASO rescue in culture",
        "biological_system": "patient-derived cells",
        "delivery": "transfection",
        "concentration": "not recorded here",
        "what_the_number_means": "the variant c.4675-2A>G causes use of a cryptic 3' splice site INSIDE exon 34 rather than skipping of it",
        "used_for": "a known failure mode of our own pipeline: exon 34 is a co-lead and a coordinate-based model cannot see this class of variant",
        "key_limitation": "one report; the rescue needed a three-ASO cocktail, which our single-window generator cannot express",
    },
    # -- our own derived outputs --------------------------------------------
    {
        "source_id": "predictions-exon-summary",
        "category": "derived table",
        "name": "Committed per-exon candidate ranking (rank-sum heuristic)",
        "producer": "this project (src/dmdskip/score.py via scripts/rank_all_exons.py)",
        "citation": "derived from refseqgene-ng012232 and esrseq-hexamers",
        "locator": "data/predictions/exon_summary.tsv, data/predictions/ranked_candidates.tsv",
        "access_route": "computed, ~80 s for all 79 exons on a clean clone",
        "licence_or_limits": "ours",
        "held_in": "repo",
        "count_file": str(ROOT / "data" / "predictions" / "exon_summary.tsv"),
        "records": "79",
        "records_tag": "computed",
        "record_unit": "exons, each with its candidate count, pass count and best-scoring window",
        "assay": "not applicable (prediction)",
        "biological_system": "not applicable",
        "delivery": "not applicable",
        "concentration": "not applicable",
        "what_the_number_means": "an unweighted rank sum WITHIN one exon. It is ordinal inside an exon and carries no meaning across exons",
        "used_for": "the repo's committed ranking",
        "key_limitation": "this heuristic and the model fitted on eSkip measurements produce near-unrelated orderings, and only the fitted one informed the lead sequences. The disagreement is pinned by a test rather than resolved",
    },
    {
        "source_id": "benchmark-oligowalk",
        "category": "derived table",
        "name": "OligoWalk accessibility benchmark against known ASOs",
        "producer": "this project (data/validation/scripts/)",
        "citation": "derived from aso-validation-set, rnastructure-oligowalk and refseqgene-ng012232",
        "locator": "data/validation/benchmark_results.tsv, data/validation/BENCHMARK.md",
        "access_route": "computed over 8,570 windows across the 39 exons carrying a known ASO",
        "licence_or_limits": "ours",
        "held_in": "repo",
        "count_file": str(ROOT / "data" / "validation" / "benchmark_results.tsv"),
        "records": "66",
        "records_tag": "computed",
        "record_unit": "known ASOs with their percentile against the window background",
        "assay": "not applicable (prediction)",
        "biological_system": "not applicable",
        "delivery": "not applicable",
        "concentration": "not applicable",
        "what_the_number_means": "where a known-good sequence ranks among all windows of its own exon, raw and against a position-matched null",
        "used_for": "the negative result on accessibility",
        "key_limitation": "known ASOs are weak positives: they were published because someone tested them, not because they were best",
    },
]


def count_rows(path: Path, header: bool = True) -> int | None:
    """Count data rows in a TSV, ignoring comment lines, or None if absent."""
    if not path.exists():
        return None
    with path.open(encoding="utf-8") as fh:
        n = sum(1 for line in fh if not line.startswith("#"))
    return max(n - 1, 0) if header else n


class CountMismatch(RuntimeError):
    """A declared record count no longer matches the file it was counted from."""


def build(eskip_dir: Path | None = None) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    mismatches: list[str] = []
    for entry in REGISTRY:
        entry = dict(entry)
        count_file = entry.pop("count_file", None)
        headerless = entry.pop("count_no_header", False)
        if count_file:
            path = Path(count_file)
            if eskip_dir and path.parent == DEFAULT_ESKIP_DIR:
                path = eskip_dir / path.name
            n = count_rows(path, header=not headerless)
            # The declared count is verified against the file whenever the file is
            # reachable, and left alone when it is not. Verifying rather than
            # overwriting keeps the output byte-identical on a machine that does not
            # hold the gitignored files, so CI can run --check.
            if n is not None and str(n) != entry["records"]:
                mismatches.append(f"{entry['source_id']}: table says {entry['records']}, {path} has {n}")
        rows.append({col: entry.get(col, UNKNOWN) for col in COLUMNS})
    if mismatches:
        raise CountMismatch("record counts have drifted:\n  " + "\n  ".join(mismatches))
    return rows


def render(rows: list[dict[str, str]]) -> str:
    import io

    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return buf.getvalue()


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--eskip-dir", type=Path, default=None)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args(argv)

    try:
        text = render(build(args.eskip_dir))
    except CountMismatch as exc:
        print(exc, file=sys.stderr)
        return 1
    if args.check:
        if not args.out.exists():
            print(f"{args.out} does not exist", file=sys.stderr)
            return 1
        if text != args.out.read_text(encoding="utf-8"):
            print(f"{args.out} is out of date; re-run without --check", file=sys.stderr)
            return 1
        print(f"{args.out} is up to date ({len(REGISTRY)} sources)")
        return 0

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(text, encoding="utf-8")
    print(f"wrote {args.out} ({len(REGISTRY)} sources)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
