# Independent floral internal-contrast reference — 4 December 2026

## Question
The direct multi-species homologous-organ geography estimand remains unresolved. The existing Leptosiphon field analysis is single-species, the Wenzell comparison is two selected line pairs, and the Koski UV panel concerns absorbing area rather than separately measured organs. Do not pool them as equivalent effects.

A tractable complementary question on the existing FCP macroecological data is whether floral units with documented internal spectral contrasts also have larger photographic within-species colour differences or lower classification success. This is a cross-species association test, not validation of an individual image, not a measure of misclassification or causal measurement bias, and not a new test of the geography of specific floral organs.

## External source search and selection
- FReD (Arnold et al. 2010, doi:10.1371/journal.pone.0014287) records flowerpart and sometimes locality, but its published description permits averaging multiple plants within a locality and does not guarantee linkage of homologous parts of the same individual across sites. No usable paired-geographic dataset verified.
- Dalrymple et al. (2020, doi:10.1111/nph.16737) sampled 339 taxa across 17 Australian locations and measured patch traits. Published main analyses operate on species/community colour indices; a paired organ-by-individual-by-location source was not verified.
- Xie et al. (2022, doi:10.1111/nph.18361) scored many Claytonia virginica images but the author-linked repository phylosaurus/phenology-Claytonia main tree contains only scripts and README, no scored observation table. The occurrence download alone does not supply their independent colour labels. Not a multispecies organ dataset.
- LeCroy et al. (2021, doi:10.3389/fpls.2020.602951) sampled 55 species in a local Californian serpentine seep study. Source methods explicitly sampled visibly distinct floral areas or morphological components and checked UV differences. The repository legend documents species, filename, Internal_contrast_estimated, and Internal_contrast_detail. Dryad doi:10.5061/dryad.v41ns1rtq; Clemson-listed Zenodo mirror record 4435244 (https://open.clemson.edu/all_data/544/). This is the selected species-level internal-contrast reference. The floral collection data do not establish repeated same-species organ measurements at multiple locations.

## Comparison
Preserve the exact source-defined contrast flag, accept only explicit documented yes/no encodings, and require a consistent flag across the species' spectral rows. Unflagged species mean "contrast not recorded/estimated", not proven monochromatic flowers. Do not infer visible contrast from a UV-only pattern. Exact species strings only; no post hoc synonym additions. Join to the frozen original FCP 4,475-taxon species ledger (SHA256 23d3daadc9799c2e7b5867d54ccc1ed98369ba79a81b72dc7f831e5197e63c49). Three fixed outcomes: conditional four-state photographic mismatch D; classifiable fraction of original 100; original range-wide minus 50 km mismatch difference. Compare equal-species means among flag groups. With >=5 taxa/group and >=10 genera, 4,999 genus-block bootstrap draws and approximate family-three intervals; otherwise report descriptive support only. Do not relax the original FCP inclusion rules or combine different outcomes.

## Execution
Initial workflow 47274661162 verified the public source's identity, downloaded the CSV and verified the provider checksum before it halted at the data-header assertion. The CSV starts with title/legend rows rather than column headers. No empirical comparison was estimated. Corrective commit cbb8d657808766e8e29e48b4fb7a04e11468b213 detects the exact documented header fields below the metadata prefix, logs the actual header location, and leaves all contrast/outcome rules unchanged. Numeric results require a successful source-backed run. The FCP main manuscript is not changed by this exploratory comparison.

## Completed result

Run 47274808029 (job 144845873709) succeeded; [verified result](../results/fcp_internal_contrast_reference_verified_20261204.json). The CSV contains 512 spectral rows, 59 unique source name strings. Inspection of the source name strings identifies exactly four explicitly labelled FOLIAGE controls, none matching the FCP ledger. Excluding these controls from the source taxon census gives 55 floral taxa (24 recorded internal contrast, 31 not recorded), consistent with the publication. The comparison already used only the exact FCP species matches, so the four foliage strings did not affect any outcome estimate. Source flag values are the literal 'yes' and 'no'; all source strings have consistent flags. Original source outputs remain unchanged; the corrected flower-only census is derived from the verified source receipt, not a new fitted model.

22 floral taxa in 20 genera match the FCP species ledger exactly (11 recorded contrast / 11 not recorded). Equal-species differences, present minus not recorded:

| Outcome | Present mean | Not recorded mean | Difference | Approximate family-three interval |
|---|---:|---:|---:|---:|
| Conditional four-state mismatch D | .245957 | .290359 | -.044402 | [-.243059,.154838] |
| Original classifiable fraction | .525455 | .533636 | -.008182 | [-.193594,.190167] |
| Original range-wide minus 50 km mismatch | -.023633 | -.001941 | -.021692 | [-.143033,.069999] |

All 4,999 genus-cluster bootstrap draws were usable in each outcome. None of the contrasts excludes zero. This independent small cross-species sample provides no support for a general elevation of photographic diversity, reduction of classification success, or increased geographic organization in species with the recorded internal contrast. Wide intervals do not establish equivalence or the absence of effects; not-recorded status is not independently verified absence of patterns, and the flag mixes visible and UV contrast and non-petal display structures. The local source does not identify geographic within-species variation by homologous organ. No image-specific measurement error estimated, no new main manuscript claim or change to the main FCP estimands. Close this comparator rather than tuning eligibility to obtain a positive result.
