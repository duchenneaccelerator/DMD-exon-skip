# What is actually recorded about how each measurement was made

Computed by `scripts/inventory_assay_conditions.py` over **4058** usable
valued measurements in the corrected corpus (the source audit's exclusions
applied). Tables: `data/provenance/assay_conditions.tsv` and
`data/provenance/assay_condition_levels.tsv`.

Every number here is computed. Nothing is imputed: a field with no column
in the export is reported at 0% rather than filled in from the document type.

What happens when the covered fields are used as model inputs is in
`docs/condition-conditioning.md`. The short version is that it does not beat
blocking on the reporting document, and the reason is visible here: the
conditions that are recorded barely vary within a source.

## Coverage per field

| field | export column | rows with a value | coverage | distinct values |
| --- | --- | ---: | ---: | ---: |
| chemistry | `chemistry` | 4058 | 100.0% | 7 |
| concentration | `concentration_uM` | 3839 | 94.6% | 28 |
| delivery | `delivery` | 4058 | 100.0% | 4 |
| transfection_reagent | `transfection_reagent` | 1284 | 31.6% | 27 |
| cell_type | `cell_type` | 4058 | 100.0% | 74 |
| species | `species` | 4058 | 100.0% | 1 |
| time_point | `(none)` | 0 | 0.0% | 0 |
| assay_readout | `(none)` | 0 | 0.0% | 0 |
| normalisation | `(none)` | 0 | 0.0% | 0 |
| replicates | `(none)` | 0 | 0.0% | 0 |
| differentiation_protocol | `(none)` | 0 | 0.0% | 0 |

## The five fields that do not exist

These are not thinly covered. There is no column for them anywhere in the
export, so no amount of care with the data we hold recovers them.

- **time_point** — Hours or days between delivery and harvest. Never recorded, in any row of any source. Skipping rises then falls, and the peak comes at different times for different chemistries, so two rows at 20% may be the same experiment read on different days.
- **assay_readout** — How skipping was measured. No column exists. The document types imply nested or semi-quantitative RT-PCR read off gels by densitometry; ddPCR and RNA-seq appear nowhere.
- **normalisation** — What the percentage is a percentage of -- skipped/(skipped+unskipped), skipped/total, or normalised to a housekeeping transcript. Never stated. This alone can move a value by tens of points.
- **replicates** — Number of biological or technical replicates, and whether the value is a mean or one well. Never recorded. The same oligo appears twice in one table at 50% and 5%.
- **differentiation_protocol** — Days in differentiation medium, serum, confluence. Never recorded, and myotube maturity changes transfection efficiency.

## Concentration, the one continuous condition

- 3839 of 4058 rows carry a positive concentration (94.6%).
- Range 0.01–40 uM, median 2.5 uM, 28 distinct values.
- A literal `0` is counted as missing above: no experiment is run at 0 uM.

## Canonical levels

`cell_type` is free text and holds dozens of spellings of a handful of
systems, so `src/dmdskip/conditions.py` reduces it to three independent
facts — lineage, differentiation state and genotype. A level is marked
conditionable when it has at least 100 rows from at least
3 source documents; a level carried by one or two filings is
a name for that filing, not a condition.

| field | level | rows | % | exons | sources | conditionable |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| chemistry | PMO | 2397 | 59.1% | 15 | 35 | yes |
| chemistry | 2OMe | 1066 | 26.3% | 71 | 33 | yes |
| chemistry | PMO_modified | 375 | 9.2% | 2 | 2 | no |
| chemistry | PMO_conjugated | 158 | 3.9% | 4 | 5 | yes |
| chemistry | other | 34 | 0.8% | 3 | 2 | no |
| chemistry | unspecified | 24 | 0.6% | 1 | 1 | no |
| chemistry | 2OMe_modified | 4 | 0.1% | 1 | 1 | no |
| delivery | electroporation | 1768 | 43.6% | 7 | 16 | yes |
| delivery | transfection | 1401 | 34.5% | 70 | 40 | yes |
| delivery | unspecified | 760 | 18.7% | 10 | 12 | yes |
| delivery | naked | 129 | 3.2% | 6 | 8 | yes |
| cell_lineage | rd | 2422 | 59.7% | 7 | 22 | yes |
| cell_lineage | muscle | 1441 | 35.5% | 71 | 44 | yes |
| cell_lineage | fibroblast | 138 | 3.4% | 11 | 7 | yes |
| cell_lineage | unknown | 57 | 1.4% | 3 | 3 | no |
| differentiation | unknown | 2835 | 69.9% | 19 | 35 | yes |
| differentiation | myoblast | 656 | 16.2% | 8 | 12 | yes |
| differentiation | myotube | 567 | 14.0% | 70 | 24 | yes |
| genotype | unknown | 2535 | 62.5% | 55 | 27 | yes |
| genotype | healthy | 1120 | 27.6% | 41 | 36 | yes |
| genotype | dmd | 403 | 9.9% | 18 | 22 | yes |
| canonical_cell | RD line | 2422 | 59.7% | 7 | 22 | yes |
| canonical_cell | healthy muscle myoblast | 573 | 14.1% | 7 | 10 | yes |
| canonical_cell | healthy muscle myotube | 410 | 10.1% | 39 | 19 | yes |
| canonical_cell | dmd muscle | 135 | 3.3% | 12 | 4 | yes |
| canonical_cell | dmd fibroblast | 88 | 2.2% | 5 | 5 | no |
| canonical_cell | healthy muscle | 82 | 2.0% | 10 | 5 | no |
| canonical_cell | dmd muscle myoblast | 77 | 1.9% | 5 | 3 | no |
| canonical_cell | dmd muscle myotube | 75 | 1.8% | 10 | 8 | no |
| canonical_cell | ungenotyped muscle myotube | 66 | 1.6% | 54 | 2 | no |
| canonical_cell | unknown | 57 | 1.4% | 3 | 3 | no |
| canonical_cell | healthy fibroblast | 34 | 0.8% | 9 | 3 | no |
| canonical_cell | ungenotyped muscle | 17 | 0.4% | 4 | 3 | no |
| canonical_cell | dmd fibroblast myotube | 16 | 0.4% | 4 | 1 | no |
| canonical_cell | ungenotyped muscle myoblast | 6 | 0.1% | 1 | 1 | no |
| concentration_decade | 0.1 uM | 620 | 15.3% | 14 | 19 | yes |
| concentration_decade | 10 uM | 568 | 14.0% | 11 | 28 | yes |
| concentration_decade | 1 uM | 491 | 12.1% | 7 | 20 | yes |
| concentration_decade | 3 uM | 462 | 11.4% | 6 | 18 | yes |
| concentration_decade | 2.5 uM | 460 | 11.3% | 7 | 15 | yes |
| concentration_decade | 5 uM | 236 | 5.8% | 11 | 17 | yes |
| concentration_decade | missing | 219 | 5.4% | 68 | 11 | yes |
| concentration_decade | 0.03 uM | 185 | 4.6% | 3 | 5 | yes |
| concentration_decade | 0.3 uM | 182 | 4.5% | 6 | 11 | yes |
| concentration_decade | 20 uM | 108 | 2.7% | 6 | 9 | yes |
| concentration_decade | 0.5 uM | 82 | 2.0% | 9 | 9 | no |
| concentration_decade | 1.25 uM | 75 | 1.8% | 5 | 8 | no |
| concentration_decade | 0.2 uM | 67 | 1.7% | 10 | 12 | no |

