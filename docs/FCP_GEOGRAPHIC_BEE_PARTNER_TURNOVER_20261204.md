# Within-host geographical turnover of recorded bee partners — 4 December 2026

## Change of scientific target
Prior PR #289 separated the species-level reproductive pollinator contribution PC from recorded morphological and functional-guild specialization. The joint models had consistent directional estimates, but all 30 multiplicity-adjusted intervals crossed zero. The earlier geographic PC comparison failed its sample-size gate. Do not recode those same species-level variables repeatedly to obtain significance.

Here the spatial unit changes: compare locations within the same host species. Do the geographical differences between documented bee-partner assemblages align with within-species photographic colour differences beyond geographical distance and sampled macroclimate?

This is not a measure of total local bee abundance, pollinator availability, effective pollen transfer, or selection on an individual flower. The FCP photograph and GloBI interaction are not assumed to be from the same time or individual.

## Source selection and identity
The existing island Bombus products describe climate niche and island-level mismatch, not mainland and island host-specific bee-partner assemblages at the FCP photo sites. Its locked July artifact is beyond its documented expiration date, so it is not used as if it were a current accessible global occurrence table. The fd repository's historical source-repertoire analyses provide conceptual context, not verified contemporaneous site-level counts.

Independent interaction source: Noori et al. (2026), *A curated and integrated dataset for exploring global bee-plant interactions*, Scientific Data, DOI 10.1038/s41597-026-06970-5. Exact v3.1 release DOI 10.5281/zenodo.18303036, record 18303036, GloBI_Curated.csv, published MD5 a8e280aad62f2f6d99ff00f84ef30cd1, advertised approximately 612 MB. Publication/repository reports 981,982 interaction records, 5,537 bee species, 11,163 species-level and 1,536 genus-level plant taxa. These are published source counts, not yet counts matched to FCP. Author code v1.0.0 tree 308c6bad9a02499bc3f3c46795ead8e006bdbba9 documents the plant_species, scientificName, interactionTypeName, x and y fields. The actual v3.1 header is checked before reading. Source primarily represents North America; interaction records and taxonomy coverage are heterogeneous. The curated release includes different interaction labels, many of which do not directly document flower visitation. Retain only explicit flower visitation/pollination labels (including inverse labels) and exact FCP host binomials; no inferred host links. Record all label counts, source columns and explicit iNaturalist provenance mentions; shared citizen-science origin remains possible. Do not claim independent image validation or effective pollination. No dates/coordinate-uncertainty harmonization is assumed.

Original FCP photo archive and WorldClim 2.1 10-minute climate normals use the pinned hashes in the workflow and existing original measurement loader. All 4,475 source taxa, 447,500 source photos and 227,107 classifiable photos are retained as original denominators. Geographic analysis uses classified photo records with positional accuracy <=5 km and complete sampled climate normals; missing coordinates and colours are not reconstructed.

## Fixed initial analysis
1. EPSG:6933 100 km equal-area cells. For each exact host species/cell, aggregate original photo four-state frequencies and mean square-root normalized nine-palette fractions. Between-cell photo outcomes are expected cross-cell mismatch and squared Hellinger distance for one randomly drawn classified photo from each cell.
2. Deduplicate bee records into one bee-species x 10 km cell x host incidence (a documentation unit, not an independent visit). Keep cells with >=3 classified photos and >=5 such bee incidences. Missing bee records are unobserved, not zero bees.
3. Rarefy to five bee incidences per cell over 32 fixed random draws without replacement. Bee-genus squared Hellinger distance between cells is the mean rarefied distance. This limits count differences but cannot eliminate sampling, taxonomic and provenance bias.
4. Per host with >=6 matched cells, estimate the two within-host slope coefficients for photo difference versus bee-composition difference, adjusting for log geographic distance, species-standardized temperature and moisture dissimilarities, mean and difference in log bee incidence counts and mean log photo count. The rank/residual df and minimum residual predictor SD gates are fixed. Pair observations are dependent; do not report pair-level standard errors or sample size as independent observations.
5. Equally weight host coefficients, genus-block bootstrap (4,999 draws) with approximate family-of-two intervals only with >=20 host species and >=10 genera. Otherwise descriptive support/failure. Preserve all 4,475 species in a coverage ledger. Do not loosen spatial or sampling gates if sparse.

The target is an exploratory association conditional on source support, not a global causal claim. Temperature/moisture and distance adjustment does not control all spatial confounding, and source coverage and common collection-platform biases can remain. A positive relationship does not demonstrate pollinator-mediated selection. No observer split, new image measurement, primary manuscript upgrade, or automatic PR merge.

## Execution
Draft PR #290. Initial code/workflow head 855e705f3be148ead3bd570e8d5500e515aedc7c; run 47307197041, job 144953106560. The full public interaction CSV must pass its published checksum and row/schema checks before empirical overlap or effects can be asserted. The workflow does not redistribute the full public CSV, only derived coverage and coefficient outputs. Actual run outcome pending verification.

## Source authentication and schema correction

Initial run 47307197041 authenticated the complete original FCP archive, the measured-photo CSV and WorldClim normals. It also retrieved all 611,932,610 bytes of the published GloBI v3.1 file and matched its advertised MD5. Observed SHA256 d4b2ddbf988a02095ebb7ac8da904896c6d8e99e78336215ad56b6a6d60080a0. The actual 26-column release uses bee_species rather than scientificName (the latter occurs in the older linked author R script). The exact-header assertion correctly halted the first run before computing any overlap. See [source verification receipt](../results/fcp_geographic_bee_source_verified_20261204.json). Commit 9fc87f7798139d9f830e9a7b5c9c4d03af3dd5a7 maps the actual bee_species column, pins both source MD5 and SHA256, and logs plant-level counts and explicit database provenance. Re-run 47307473294 is the source-backed analysis to verify; no changes to sampling gates or outcomes. The photographic pair outcomes are between-cell expected differences and may include within-cell heterogeneity; they are not pure between-cell centroid turnover.

## Verified execution and decision

Run 47307823674, job 144955241682, head 0b9003279fe7161b9f3345377ac90885e8f250a3, passed including source identity, coverage QA and artifact upload. The prior source schema and legacy-text decoding errors were corrected without changing the fixed gates. Artifact 15827771251 (zip SHA256 9a6c0018fa44742e67b1543b48cde8f397cd135ad4f59a8c4da99b1efc777835).

| Stage | Count |
|---|---:|
| Original photos / classifiable | 447,500 / 227,107 |
| Photos with eligible coordinates and climate | 227,078 |
| Published interaction rows | 981,982 |
| Explicit floral records matching an exact FCP host and valid bee species/coordinates | 173,449 |
| Exact host species | 2,478 |
| Host-by-100km-cell overlap | 6,991 cells across 1,889 taxa |
| Matched cells with >=3 photos and >=5 bee incidence units | 341 cells across 218 taxa |
| Hosts with >=6 eligible cells and estimable slopes | 3 hosts / 3 genera |

All three categorical slopes are positive (equal-host mean +0.168476); two of three continuous slopes are positive (mean +0.155500). Only 18 eligible cells and 45 dependent pairs contribute to these three coefficients. The fixed >=20 taxa / >=10 genera inference gate fails; no interval or generalization is reported. 94,632 of the 173,449 interaction records explicitly mention iNaturalist in provenance. This source is not independent image validation. The result is **insufficient multitaxon support**, not evidence for or against a general geographic bee-partner effect. Do not relax host/cell or record gates, nor promote the manuscript. A separate target could be regional documented bee composition on OTHER plant hosts, removing focal-host links and explicitly iNaturalist-provenance records; this would measure documented regional context, not focal pollination or abundance. Treat that as an exploratory distinct estimand and apply its own frozen support gates.
