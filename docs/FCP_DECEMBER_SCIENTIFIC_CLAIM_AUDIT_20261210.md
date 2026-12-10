# Scientific claim and submission-policy audit — 10 December 2026

## Result
This is a substantive editorial audit of the verified December manuscript, not a new empirical fit. Original measured photographs, result files, bootstrap intervals and figures remain unchanged. The primary target is **photographic floral appearance**, not inherited morph prevalence. The narrow biological validation remains the major scientific limitation.

### Source-to-claim corrections

| Issue | Exact basis and correction |
|---|---|
| Sample selection | [Frozen five-cohort ledger](https://github.com/zuizui0223/fcp/blob/68103be8f0fcbfca7be03d9318281d23de772677/docs/FCP_FINAL_447500_REAL_FIVE_COHORT_RESULTS_20261018.md) and [opportunity-frame provenance](https://github.com/zuizui0223/fcp/blob/4daa42ebc471054dbd8d98fb691f98eddb638f64/docs/POLYMORPHISM_42111_FRAME_PROVENANCE_20260918.md). 42,111 metadata-discovered taxa; 4,730 historical U100 candidates; 252 lacked 100 eligible records and three entire taxa were excluded for overlapping photo/observation IDs. Final 4,475. Not a probability sample. |
| Measurement | [ROI workflow](https://github.com/zuizui0223/fcp/blob/68103be8f0fcbfca7be03d9318281d23de772677/.github/workflows/fcp-all4730-original-roi-20261017.yml) identifies archived YOLO11n weights, EfficientSAM ViT-T encoder/decoder, and the worker metadata firewall. EfficientSAM publication citation added; source code and checkpoints must be included in the author-approved replication package, rather than inferred from model names. |
| Geography | [Broad source code](https://github.com/zuizui0223/fcp/blob/4daa42ebc471054dbd8d98fb691f98eddb638f64/scripts/analysis/fcp_full4475_hypothesis_census_20261021.py) and [continuous receipt](https://github.com/zuizui0223/fcp/blob/4daa42ebc471054dbd8d98fb691f98eddb638f64/results/fcp_all4475_continuous_9palette_geography_999worlds_20261023.json). Broad 3,600 species require any local pair, strict 1,761 require >=40 classified and >=30 local pairs. 50 km chosen post hoc. Continuous month-only and month+category effects survive within-family Holm correction. Retain the separate [strict 5-km conditional null](https://github.com/zuizui0223/fcp/blob/4daa42ebc471054dbd8d98fb691f98eddb638f64/docs/FCP_LOCAL_POLYMORPHISM_MAINTENANCE_VS_SPECIATION_20261018.md), 194 species, +.003870, P=.300, and 14 species P=.275; non-support, not equivalence. |
| Climate & soil | [WorldClim 2.1](https://worldclim.org/data/worldclim21.html) baseline 1970–2000, not contemporaneous temperature. [Soil manifest](https://github.com/zuizui0223/fcp/blob/4daa42ebc471054dbd8d98fb691f98eddb638f64/manuscripts/climate_colour/soil/raster_manifest.json) contains official 1-km aggregate means at 5–15 cm, not field measurements. Correct wording and cite SoilGrids 2.0. GHCN-CAMS and GIFT references and exact archived GloBI/BeeBDC data identities added. |
| Temporal support | Two years per era is a species-level gate, not a per-cell-month requirement. A cell-month can be represented by one year in an era; the effect is alignment of sampled contrasts, not confirmed persistence of individuals or genes. |
| Organ audit | [Validation gate](https://github.com/zuizui0223/fcp/blob/4daa42ebc471054dbd8d98fb691f98eddb638f64/docs/FCP_OPEN_PETAL_VALIDATION_AND_CLAIM_GATE_20261122.md): 128 draws, 66 readable; 3/32 original contrasting pairs retained different open-organ categories under one AI reader. No human validation completed; no primary effect corrected. |

## Citation-context check

Publisher abstracts, accessible HTML sections, official data pages and bibliographic records were checked for the following purposes. This is not a claim of complete reading of every article's full text. Paywalled or unavailable full text remains a limitation. Do not use these articles as evidence for a mechanism in the FCP atlas.

| Citation | Supported use / boundary | Public source |
|---|---|---|
| Dalrymple et al. 2020 | 339 species/subspecies, reflectance, Australian communities, multiple abiotic and biotic predictors; interspecific/community rather than repeated within-species analysis. | https://doi.org/10.1111/nph.16737 |
| Dellinger et al. 2026 | Comparative flower/fruit colour ecology; different estimand from repeated intraspecific geography. | https://pubmed.ncbi.nlm.nih.gov/40364663/ |
| Dorey et al. 2023 | Occurrence compilation and cleaning, not visit records or effective pollination. | https://pubmed.ncbi.nlm.nih.gov/37919303/ |
| Fick & Hijmans 2017 | Gridded long-term climate; official v2.1 data page establishes baseline. | https://doi.org/10.1002/joc.5086 |
| Gigord et al. 2001 | Specific orchid rare-morph advantage; not a general rule. | https://pubmed.ncbi.nlm.nih.gov/11353863/ |
| Grossenbacher et al. 2026 | 21 field sites, pink morphs more common at warmer/serpentine/high water-deficit sites; no measured universal fitness trade-off. | https://pubmed.ncbi.nlm.nih.gov/40079352/ |
| Hopkins & Rausher 2012 | Phlox reinforcement allele under sympatry; experimental selection differs from our observational data. | https://pubmed.ncbi.nlm.nih.gov/22300852/ |
| Jin & Qian 2022 | V.PhyloMaker2 nomenclature backbones; not inferred genetic structure within species. | https://pubmed.ncbi.nlm.nih.gov/35967255/ |
| Koski & Galloway 2020 | 24 populations; temperature and historical colonization relate to distinct colour traits. | https://doi.org/10.3389/fpls.2020.00991 |
| Lacey 2026 | Review of thermal and interacting abiotic influences; mechanistic gap. | https://pubmed.ncbi.nlm.nih.gov/41058097/ |
| Luong et al. 2023 | Prior photograph-based spatial colour analysis with weak climatic correlations; no first-ever image-analysis claim. | https://scholarworks.sjsu.edu/faculty_rsca/4749/ |
| Narbona et al. 2018 | Polymorphism maintenance and speciation context, not evidence that these images represent genetic morphs. | https://pubmed.ncbi.nlm.nih.gov/28430395/ |
| Noori et al. 2026 | Curated records, underlying dataset v3.1; ecological availability cannot be inferred from occurrence or interaction reporting. | https://doi.org/10.1038/s41597-026-06970-5 |
| Roberts et al. 2017 | Structured cross-validation rationale; not proof that a particular block size is optimal. | https://doi.org/10.1111/ecog.02881 |
| Sapir et al. 2021 | Review of variation maintenance; distinct from observational phenotype distribution. | https://pubmed.ncbi.nlm.nih.gov/33663870/ |
| Schemske & Bierzychudek 2007 | Local selection supported in Linanthus using transplants and neutral markers, not colour maps alone. | https://doi.org/10.1111/j.1558-5646.2007.00219.x |
| Streisfeld et al. 2013 | Specific MYB and incipient speciation example. | https://pubmed.ncbi.nlm.nih.gov/23555295/ |
| Sullivan & Koski 2021 | 1,944 records/12 species, 1895–2019; negative pigmentation-temperature and positive pigmentation-VPD associations; different temporal estimand. | https://pmc.ncbi.nlm.nih.gov/articles/PMC7935138/ |
| Surmacz 2023 | Native versus introduced ranges differ in colour geography; limited climate correspondence. | https://doi.org/10.1111/plb.13537 |
| Turelli et al. 2001 | Model of fluctuating fitness and seed-bank polymorphism maintenance; not tested here. | https://pubmed.ncbi.nlm.nih.gov/11525453/ |
| Warren & Mackenzie 2001 | Five-species watering experiment, morph-by-treatment performance interaction. Not a measurement of FCP-wide pigment costs. | https://doi.org/10.1046/j.1469-8137.2001.00159.x |
| Phipson & Smyth 2010 | Nonzero Monte Carlo P-values for random permutations. | https://pubmed.ncbi.nlm.nih.gov/21044043/ |
| Xie et al. 2025 and Dryad v4 | Paper and dataset have different exact titles and author lists; both confirmed. Archive access failed, no effects estimated. | https://doi.org/10.1016/j.biocon.2025.111322 ; https://doi.org/10.5061/dryad.612jm64gq |
| Xiong et al. 2024 | EfficientSAM segmentation method; not field validation. | https://openaccess.thecvf.com/content/CVPR2024/html/Xiong_EfficientSAM_Leveraged_Masked_Image_Pretraining_for_Efficient_Segment_Anything_CVPR_2024_paper.html |
| Fan & van den Dool 2008; Poggio et al. 2021; Weigelt et al. 2020 | Underlying monthly weather, predicted soil and trait products. Exact archives specified in prior manifests. | https://doi.org/10.1029/2007JD008470 ; https://doi.org/10.5194/soil-7-217-2021 ; https://doi.org/10.1111/jbi.13623 |

## Submission holds (author-controlled, not completed)

- [New Phytologist guidelines](https://onlinelibrary.wiley.com/page/journal/14698137/homepage/forauthors.html) require transparent AI-use disclosure and availability of integral data/materials/code; [Wiley ethics guidance](https://authors.wiley.com/ethics-guidelines/index.html) requires author review and editor judgment. A draft disclosure names ChatGPT support for analysis design, code, interpretation and drafting/editing. No claim of completed author verification. Confirm historical organ-audit tool/model/version, date, prompt/procedure, authors' independent review, and suitability of the pilot with the journal. Preserve the distinction between computer-vision measurement and generative AI annotation. Do not silently remove contrary evidence or claim independent human adjudication.
- [WorldClim licence](https://www.worldclim.org/about.html) restricts redistribution of raw rasters without permission. No new public release of those files. Existing release permissions need review, not a unilateral deletion. Deposit original derived outputs, source identifiers/hashes and retrieval code where allowed; verify image attribution and licence terms, code/checkpoint licences, and third-party dataset obligations. No blanket relicensing or public deposit here.
- Confirm authors/affiliations/ORCIDs, contributions, funding, conflicts, acknowledgements and coauthor approval. Verify raw-image access path for reviewers; original photo bytes were not redistributed in the original measured-data release. Scientific/technical review draft, not a submitted or approved paper.


## Original measurement-contract recovery

The historical execution script restores the ROI and colour contracts and pinned code from commit 9fae6ccdf684a46026f72ba12e98de2c5c54bf2a; the materializer itself is at 7e538e5c51c05a7cc47b2fcf53eea92634c8a863. Detector SHA256: f1aaeec4664fe2c178e5cf2bc1f508977bef3e4aa7b40613026cb8ae3de789d5. EfficientSAM revision d525f622e6f640acf5a0fc37c7ca1f243da5bde0, encoder SHA256 84ed466ffcc5c1f8d08409bc34a23bb364ab2c15e402cb12d4335a42be0e0951 and decoder SHA256 a62f8fa5ea080447c0689418d69e58f1e83e0b7adf9c142e2bd9bcc8045c0b11. The original JRC held-out test receipt records 85/100 ROI admissions, precision 0.7304474 and recall 0.7955626 at box IoU 0.5, and pooled mask-inside-reference-box fraction 0.85967249. These are original qualification outputs, not new computations or botanical colour accuracy. Methods S1 now specifies the mask, flip and coarse-label thresholds. Official dataset citation: https://publications.jrc.ec.europa.eu/repository/handle/JRC131252. The contract specifies the JRC data as CC BY 4.0, Ultralytics as AGPL-3.0 and EfficientSAM as Apache-2.0; author review of distribution obligations for exact checkpoints, code, raw images and other third-party inputs remains necessary.
