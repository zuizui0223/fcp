# Independent manual colour validation: outcome and next source — 2 December 2026

## Completed Luong et al. (2023) comparison

Run 46851421299 / job 143356833444 passed; [numeric receipt](../results/fcp_manual_rgb_comparator_verified_20261202.json). The author-deposited Erysimum table has 6,031 rows (6,030 valid unique observations under the specified RGB/ID/click filters). The paper's 4,886 cleaned observations and this intake denominator must not be interchanged. Exact observation ID and binomial match to the complete original FCP register identifies 18 photos/observations of E. capitatum, all with agreeing dates. All 18 manually measured mean-RGB values meet the fixed high-saturation criterion; none is in the pale or intermediate group.

| Identity tier | n | Classified | Original white labels | Mean classified white-palette fraction |
|---|---:|---:|---:|---:|
| Exact observation and species, single archived FCP photo | 18 | 9 | 0 | .050581 |
| Current primary photo matches FCP photo | 15 | 8 | 0 | .034255 |
| Current sole photo matches FCP photo | 9 | 6 | 0 | .034344 |

All successfully classified records have nonwhite coarse labels. This is a limited positive check of saturated-reference observations, not white/pale calibration, a general accuracy estimate, or validation of the thermal slope. Nine records fail source classification, and the reasons need inspection. Current photo ordering/identity cannot verify the historical image used by the manual reader. No new observation labels or photo copies. One taxon; no p-values or cross-taxon generalization.

## Next steps implemented

1. Exact rejection-diagnostic audit: recover the same matched observation/photo ledger and archived original measurement_status, roi_status, failure_reasons and numerical quality fields. Report counts for the 18 matched records and existing identity tiers and descriptive focal-species context. Preserve original diagnostic terminology; flags are not independent evidence of organ identity.
2. Acquire a complementary white/pink reference: Grossenbacher et al. (2026 AJB issue; online 2025), DOI 10.1002/ajb2.70018, author-deposited version 6 at https://doi.org/10.5061/dryad.3n5tb2rrp. The paper reports 21 field sites and 1,071 iNaturalist photo points, with separate corolla lobe and throat colour assessments described in its supplements. FCP contains L. parviflorus (taxon 58965; 100 original photos, 80 classified, 62 white). The public source is biologically relevant, but actual file names, record-level identifiers, scores, overlap and downloadability remain unverified. Use repository-advertised public links and exact source DOI/title/version checks; if download is blocked, record the error rather than inventing values. A verified semantic mapping of lobe/throat/observation fields must precede any empirical join.

No claim that either reference resolves the herbarium discrepancy. Keep all original FCP estimates and the independent human review gate unchanged. No new observer split. The new workflow contains two separate jobs so access failure for the additional reference cannot erase the archived RGB failure diagnostic. Manuscript update only after outcome verification.
