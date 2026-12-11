# Same-anchor climate-analogue test of recurring geographic colour contrasts — 11 December 2026

## Question and design

Exploratory follow-up to [#305](https://github.com/zuizui0223/fcp/pull/305) and [#306](https://github.com/zuizui0223/fcp/pull/306). To avoid relying on common linear climate slopes, compare one near and one far target with similar measured climates relative to the SAME anchor cell, species and calendar month. This is an association on matched support, not a causal distance experiment.

Authenticate #306 ZIP artifact 16465684388 (2068f8908551f22edc5a0d3fb7f426cbbf0f48f74e6d69164b5ef21bcb55244f) and #305 ZIP artifact 16462081424 (82c34776d26f64b2dc36b107cb2de1b637fe89cd1c3397d976d8df1412560590). Replay the 4,979 original pair outcomes and weights exactly. Keep the 250-km centroid distance split, chronology, cell-months and sampled WorldClim normals. Expand each undirected pair to both anchor orientations. Within a species-month-anchor retain every near-far triple whose two targets differ by at most 1 C in the thermal index and .20 in log-moisture. These operational calipers were chosen before inspecting this test's outcomes, not established ecological boundaries. No further caliper search. Weight admitted triples equally within anchor, anchors within month, months within species, and species equally. Require at least one admitted triple per species. For descriptive comparison, unrestricted triples use precisely the retained anchors; no inference for matched-minus-unrestricted difference.

Primary family: two far-minus-near absolute signed cross-products and two opportunity-weighted excesses, on common normalized support requiring (A_near+A_far)/2 >= .01 in both representations. E=[C_far-A_far/(A_near+A_far)(C_near+C_far)]/(A_near+A_far). Gate >=100 species and >=40 genera, 4,999 whole-genus bootstrap draws, seed 20261211, approximate family-four 95% percentile intervals .00625/.99375. Triples reuse edges and anchors; genus intervals do not establish spatial independence. No new raw-photo or raster extraction.

## Executed result

Local analysis script blob 2702e233f10a8b198a96fbab8f7a20b234f42f20; [numerical receipt](../results/fcp_anchor_climate_match_verified_20261211.json). Inputs verified by exact SHA256 and CRC. All 4,979 pair outcomes and weights replay exactly against #305 (max error zero). Independently reaggregated from the archived source and checked all matched orientations, target climate gaps, species means and four bootstrap intervals at 1e-12.

234 species/165 genera, 272 species-months, 762 anchor instances and 1,378 triples involving 1,727 distinct source edges. The normalized panel retains 136 species/106 genera. On common anchor support, target temperature mismatch decreases from 1.38045 to .50356 C and log-moisture mismatch from .22862 to .09521. Mean anchor-target distances 163.15 and 401.05 km.

| Comparison | Representation | Species | Estimate | Family-four interval |
|---|---|---:|---:|---|
| Absolute far-minus-near | Categorical | 234 | .013058 | [-.009106,.035289] |
| Absolute far-minus-near | Continuous | 234 | .009363 | [-.002679,.022227] |
| Opportunity-weighted excess | Categorical | 136 | .012045 | [-.005491,.029069] |
| Opportunity-weighted excess | Continuous | 136 | .005653 | [-.014712,.024351] |

All four means are positive; all intervals include zero. Same-anchor unrestricted absolute means .011606 and .005017, respectively (descriptive; no formal matched-minus-unrestricted test). Matching does not establish disappearance or reversal of the distance contrast; it also does not confirm the earlier common-slope result on climate-analogue support. The populations and weights differ. Measured climate similarity does not equate to identical ecological environments. The result does not establish climate absence, equivalence, causal distance effects, genetic isolation by distance, drift or adaptation. Preserve #305's positive absolute results, #306's conditional categorical result and this unresolved comparison together. Close this matching route without caliper, threshold or representation tuning. Existing manuscript #303 unchanged; any future integration should report all three comparisons, not only positive findings.

## Reproduction

Use the two exact parent artifact ZIPs with:
`python scripts/analysis/fcp_anchor_climate_match_20261211.py --parent /path/to/306.zip --distance /path/to/305.zip --out /path/to/output`

The full local output bundle (script, protocol, result tables, verified receipt) has SHA256 1e7d146fc1d8b635563ddfbc84657fbf0f2e7303faa3af81459161b26e1643f7 (200139 bytes). The parent artifact ZIPs are not re-published. No new independent biological measurement is claimed.
