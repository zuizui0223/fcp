# Separating reproductive pollinator contribution, morphology and guild breadth — 4 December 2026

## Source and design

Rodger et al. (2021), Science Advances 7:eabd3524, DOI 10.1126/sciadv.abd3524. The original metadata and Methods distinguish experimental reproductive contribution PC, morphological specialization, and the number of known pollinator functional groups. Morphology is a composite of structural/reward traits rather than a direct measure of floral accessibility; the original functional-group comparison uses one versus multiple groups. Guild records are available from GloPL only, not an effort-standardized sample of realized networks.

The frozen parent source archive (artifact 15825660748), FCP landscape (15189521587), and prior comparison (15825885448) were authenticated by the workflow. Reconstructed all 4,475 taxa of the prior joined ledger and the six estimable parent PC point coefficients without modifying the source selection. Exact species joins, population-equal native-source PC summaries, no taxon-level trait imputation. Of 165 matched taxa, 110 have positive known guild count and 55 have missing/variable count; no recorded zero in the matched set. Mean PC is .750579 and .574508, respectively. This difference is descriptive and shows that guild availability selects a nonidentical sample.

Two prespecified joint panels: PC and morphology (all eligible common outcomes); PC, morphology and one vs multiple known functional groups (complete positive-count subset). Preserve parent family PC variation restriction, environmental/range/coverage/cohort and source growth form/life history nuisance variables, family intercepts, original >=20 admitted-colour gate. Require >=50 species, >=20 genera, >=5 families with variation in each target, >=10 species per binary level, >=25 residual degrees of freedom and full residual target rank. Fit three outcomes (categorical D, continuous Hellinger D, white fraction) in both with/without admitted-colour-count regimes on identical support; 30 planned coefficients in one family. Fixed-design genus-cluster HC2 score intervals (9,999 draws). No new spatial analyses: the parent spatial support gate already failed and these subsets cannot increase it.

## Verified execution

Run 47305641986, job 144947815676, head 85af36b39958b77bd060c638c94d03e50adb0a94. All source and parent reproduction checks passed. [Numerical receipt](../results/fcp4475_pollinator_strategy_separation_verified_20261204.json). Output artifact 15826377803, SHA256 a0ca57eeba9be9c1c7959d77603911e2e4fac6f38ccce48eecfe86cfc2398e40.

PC+morphology panel: 123 species, 91 genera, 24 source families (68 generalized, 55 specialized), 12 families varying in morphology. Three-exposure panel: 68 species, 53 genera, 17 families (45 generalized, 23 specialized, 26 single guild, 42 multiple guilds); PC varies in 17 families, morphology in six and guild category in 11. Residual df 30–31 in the three-exposure panel. Neither panel is an independent replication of the parent.

| Panel/outcome (count included) | PC per unit | Specialized vs generalized morphology | One vs multiple known guilds |
|---|---:|---:|---:|
| 123 categorical D | +.113452 | -.052376 | not fitted |
| 123 continuous D | +.060754 | -.028946 | not fitted |
| 123 white fraction | -.045318 | +.001555 | not fitted |
| 68 categorical D | +.237916 | -.218890 | +.101188 |
| 68 continuous D | +.103552 | -.084492 | +.051021 |
| 68 white fraction | -.062407 | +.219650 | -.050975 |

PC and one-guild coefficients for both diversity outcomes are positive and morphology coefficients negative in both count regimes. All 30 family-adjusted intervals include zero. E.g., 68-taxon count-included categorical D: PC [-.032170,.503999], morphology [-.567352,.115449], one-guild [-.089729,.289485]. Continuous D: PC [-.019775,.226252], morphology [-.316540,.140584], one-guild [-.078847,.186814]. White fraction associations unresolved and morphology differs substantially between panels. No inference about the biological cause of the panel difference.

Drop-one partial R² in the three-exposure, count-included models (descriptive in-sample residual fit): categorical D PC .129643, morphology .098717, guild .044003; continuous D PC .068505, morphology .040798, guild .029597. These are not additive shares of total variation, not comparable to the whole-atlas R² and not out-of-sample performance. PC has the largest drop-one partial R² for both diversity outcomes in both adjustment regimes in the common 68-taxon sample. In the 123-species model, PC also has larger partial R² than morphology for both diversity outcomes. For both outcomes the positive PC coefficients remain positive in every estimable leave-one-family-out fit (24/24 in the 123 panel; 14/14 count-included and 16/16 count-omitted in the 68 panel). In the 68 panel guild likewise remains positive in every estimable omission; morphology is negative in every count-included omission but not every continuous count-omitted omission. These are sensitivity summaries, not independent confirmations; some omissions fail the residual df/rank checks.

## Decision

Directly observed reproductive pollinator contribution is the most consistent exploratory positive correlate of photographic diversity among these three descriptors, whereas morphological specialization is not interchangeable with dependence or functional guild breadth. No family-adjusted effect is established. The 68-taxon model is small and conditional on recorded guild information, with many nuisance parameters and few independently varying families; genus clusters and family fixed effects do not substitute for a phylogeny. Observed guild breadth is affected by documentation and sampling. Do not infer local selection, genetic polymorphism, frequency-dependent selection, fitness benefit or causal trade-off from these cross-species associations. Do not upgrade the primary manuscript or search alternative cutoffs to rescue significance. A subsequent ecological test should address realized pollinator community availability across the geographic photo samples (not another recoding of these same descriptors), with source and coverage checks and independent testing family.
