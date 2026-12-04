# Floral symmetry × within-species colour macroecology — 4 December 2026

## Question and data

Following the bounded external organ-specific comparisons, return to the 4,475-species, 447,500-image FCP population. Test whether the species-level floral symmetry trait is associated with the magnitude or geography of within-species photographic colour variation, including association with thermal landscape organization. This does not measure corolla openness, nectar accessibility, floral organ identity, or realized pollinator specialization. The two symmetry states are radial (actinomorphic) and bilateral (zygomorphic) in the source classification.

Use Wang et al. (2023), Science Advances 9:eadg2555, https://doi.org/10.1126/sciadv.adg2555, Dryad https://doi.org/10.5061/dryad.ghx3ffbrh, via the already curated public island repository (commit 6f895c783ee0986aefcfe4535445fbd5a4c4ef4c). The source snapshot is 279,877 rows; the existing island validation checkpoint contains 28,083 candidates in 38 families. The independent audit has 1,636 comparisons and 1,601 agreements; all 35 known conflicts are excluded. The pre-existing family acceptance rule is >=10 independent comparisons and >=95% agreement; it is not a guarantee of accuracy in the FCP population or an independent phylogenetic analysis. Five families (Apiaceae, Asteraceae, Brassicaceae, Cyperaceae, Poaceae) are excluded following the island definition gate. The source is medium quality because upstream record lineage is not mapped per species.

Strict primary: exact FCP species name, unique source species row, supported source state, pre-existing island candidate with family agreement in island, approved family, no known conflict. Broad secondary: unique explicit source row for an exact name, noncontroversial family, no known audit conflict, regardless of island candidate status; not equivalently validated. Source family is used for model grouping; there is no independently harmonized family annotation for the FCP names in this step. No genus/family inference and no global fallback. All 4,475 FCP taxa remain in the join ledger, including unmatched and rejected rows.

## Analysis fixed before accessing new outcome associations

Use authenticated previous life-history landscape artifact 15189521587, ZIP SHA256 19e4daf3c7c1a73bf1ae5f5a98e0eb0c689408ff0cb4a737fc37329a2aa34239. Original photo count, classified count, eligibility and matched spatial scales remain unchanged. Common categorical/continuous supports use the previous >=20 environmental records, >=5 environmental cells, >=20 valid colour records, and repeated-colour/50–250 km matched spatial rules. No new photo labels or observer splits.

Primary contrast bilateral minus radial, only within mixed source families. Family fixed effects, family-specific thermal slopes in geography models, genus-cluster wild-score bootstrap with the existing 9,999-draw HC2 implementation. Retain 6 coefficients (two diversity main effects, two spatial main effects, two symmetry-by-thermal interactions) in two exact-support adjustment regimes: with versus without classifiable-colour count, 12 approximate Bonferroni intervals. Both regimes retain the existing >=20 quality selection; the latter is not an unconditional estimate. Adjust for original distribution extents, environmental support and means/breadths/seasonality, cohort, and spatial coverage, with total colour variation controlled for spatial outcomes. Do not compare category and continuous magnitudes directly or assume that one significant coefficient and another non-significant coefficient differ. Report explicit insufficiency if <5 mixed families, or helper minimum count/genera/rank thresholds fail. Conditional genus inference does not account for all deeper phylogenetic dependence; the broad panel is not independent replication. No significance chasing or arbitrary cutoff relaxation.

## Execution

Draft PR #287, head initiating run 9ae5bfa0f353f1f010ffb0be1c0c0aeed123c965. Run 47276686420 started with pinned cross-repository sources and original FCP artifact. Numeric results require successful execution and inspection. Prior FCP manuscript and original estimates unchanged.

## Completed results and decision

Run 47276686420, job 144852031895, succeeded. All pinned input hashes, source-state correspondence, full taxon ledger and matched-model-support checks passed. [Numerical receipt](../results/fcp4475_floral_symmetry_macroecology_verified_20261204.json). Of 4,475 FCP names, 3,095 have unique noncontroversial source states (1,209 bilateral, 1,886 radial), 753 are from excluded families, 623 do not match, and four overlap known audit conflicts. The existing island checkpoint overlaps 1,194 names; excluding those four conflicts gives 1,190 strict matches (534 bilateral, 656 radial; 430 genera, 34 families).

On common eligible outcome support the strict panel retains 1,148 taxa for diversity and 315 for geography. Restricting to mixed families leaves 655 taxa in 226 genera/nine families for diversity, and 162 in 77 genera/six families for geography. The broader secondary panel retains 2,011 taxa in 671 genera/47 mixed families for diversity and 459 taxa in 210 genera/26 mixed families for geography. These are model sample sizes, not total matched coverage. In the strict geography panel no genus contains both states; the contrast is between genera within families, not within genera.

Strict primary estimates (bilateral minus radial, approximate family-of-12 intervals), excluding the classified-colour count from the adjustment set:

| Outcome | Coefficient | Adjusted interval |
|---|---:|---:|
| Categorical photo diversity | -.009738 | [-.090664,.070854] |
| Continuous Hellinger diversity | .010924 | [-.024594,.045036] |
| Categorical spatial partition, 250 km | -.014825 | [-.045247,.016423] |
| Continuous spatial partition, 250 km | -.007321 | [-.025654,.010844] |
| Symmetry × thermal partition, categorical | -.012713 | [-.040256,.013213] |
| Symmetry × thermal partition, continuous | .002725 | [-.016030,.021282] |

Including classified-colour count on identical support gives -.033082, .000049, -.014643, -.006856, -.012570, .003260, respectively. All 12 strict intervals and all 12 broad secondary intervals contain zero. The broad count-adjusted categorical diversity coefficient has nominal interval excluding zero (-.028059; nominal [-.051176,-.004900]), but family-adjusted interval [-.061553,.005445] and count-omitted coefficient -.002435 preclude a robust biological interpretation. No inference from differing significance or a pooled raw mean. The broad sample is not an independent replication of the strict sample.

The data do not support a general floral-symmetry association with the magnitude, geography or thermal-landscape relationship of photo-colour diversity under these models. This does not establish equivalence or prove that pollinators or flower architecture are unimportant; symmetry is a coarse species-level trait, does not measure access or specialization, and the primary mixed-family sample has limited independent evolutionary replication. Conditional genus-cluster uncertainty is not phylogenetic control. Do not tune the comparison to extract a positive result. Keep the main FCP geographic and environmental claims unchanged. A subsequent structural-complexity investigation should target genuinely measured corolla accessibility/shape or pollinator guild information rather than equating them with symmetry; any new hypothesis needs an explicit source and separate testing family.
