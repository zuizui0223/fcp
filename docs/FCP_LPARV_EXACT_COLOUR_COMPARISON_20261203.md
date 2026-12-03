# Exact-photo external corolla-lobe validation — 3 December 2026

## Source recovered from user upload

The uploaded Dryad archive `doi_10_5061_dryad_3n5tb2rrp__v20250121.zip` was read directly in the local analysis environment. All seven file names and byte lengths agree with the earlier publicly advertised Version 8 manifest (2025-01-21). This does not establish byte-equivalence with the paper's cited Version 6. The original archive SHA-256 is 59986a546c13ea89a48f1d963cbbd188f7fa8b62d42c8dd4cbe98e920f5ef7ea; the photopoints CSV SHA-256 is feaebe6dbd5412230b94fd0322fa3d654335f855d7df2ae89f00846d7a7e2676. The README SHA-256 is 1b11d9a476a57b487022ee7c75c857d24030b63fe087f76e32b20093d9c4a657.

The README defines flower_color_raw as visually scored corolla-lobe colour (white, pink, yellow) and throat as light/dark. The CSV contains 1,071 unique observation IDs and 1,071 unique scored-photo URLs, dates 2005-04-03 to 2023-07-22. Lobe counts: white 808, pink 240, yellow 23. Joint lobe/throat counts are white 769 light/19 dark/20 unknown; pink 140 light/87 dark/13 unknown; yellow 20 light/0 dark/3 unknown. The field table independently contains 526 focal individuals from 21 sites, 521 with paired lobe/throat scores. The uploaded archive does not contain the three R scripts listed in the README; they are unnecessary for this exact-ID comparison. Original external files were read locally, not redistributed in the repository.

## Exact join and source authentication

Source-backed run [47000666106](https://github.com/zuizui0223/fcp/actions/runs/47000666106) recovered all 100 original photos for taxon 58965, Leptosiphon parviflorus, from the frozen 447,500-photo archive (80 classified, 62 white). The locally inspected reference data were joined to the 100 authenticated observation/photo ID pairs. The minimal 100-row derived join retains unmatched observations explicitly and only the corresponding public reference ID, date, lobe, and throat fields; no original image files, geographic coordinates or whole external ZIP were copied. All 100 identifiers were checked against the workflow log and the exact extracted CSV SHA-256 was checked in the second workflow. See [projection receipt](../results/fcp_lparv_reference_projection_verified_20261203.json) and [join extract](../data/frozen/fcp_lparv_reference_join_20261203.csv).

Of 29 observation-ID matches, 24 are exact photo-ID matches and five are different photos of the same observation. The 24 exact matches are the primary comparison; all 24 dates agree. The same-observation different-photo records are descriptive only. All exact matched throats are light. Reference lobes comprise 22 white, two pink, no yellow. Thus the dark-throat effect is not estimable on these matches. An exact photo ID does not prove the historical bytes are identical; this is a comparison of archived independent scores and archived assay outputs, not a new image measurement.

## Completed comparison

[Run 47001165123](https://github.com/zuizui0223/fcp/actions/runs/47001165123), job 143893874106, passed all source integrity and count checks. [Numerical receipt](../results/fcp_lparv_exact_colour_comparison_verified_20261203.json).

| Human-scored lobe | FCP white | FCP red/pink | FCP yellow/orange | FCP blue/purple | Unclassified | Total |
|---|---:|---:|---:|---:|---:|---:|
| White | 17 | 0 | 1 | 0 | 4 | 22 |
| Pink | 1 | 1 | 0 | 0 | 0 | 2 |
| Yellow | 0 | 0 | 0 | 0 | 0 | 0 |
| Total | 18 | 1 | 1 | 0 | 4 | 24 |

20/24 were admitted; 18/20 classified photos have coarse-category compatibility under the fixed white/white, pink/red-pink, yellow/yellow-orange correspondence. The end-to-end compatible fraction is 18/24, counting all failures in the denominator. One reference-white photo was classified yellow/orange and one reference-pink photo was classified white. This does not establish either direction of systematic white bias. Mean white palette fraction is .782685 in the 18 admitted white-lobe references and .399114 in the two admitted pink-lobe references; mean yellow/orange palette fractions are .215827 and .120732, respectively. The latter white-lobe palette contains substantial nonwhite signal on average, but an anatomical cause cannot be established without direct mask-level comparison. Four rejected white-lobe references have two colour-flip instability flags alone, one combined mask/colour-flip flag, and one ambiguous palette flag. The five different-photo observation matches were excluded from primary agreement (four admitted, all four white; one rejected).

This is a positive but extremely narrow same-photo compatibility check in one predominantly white reference sample; it also identifies discordance and exclusion. Do not use 18/20 as an atlas-wide accuracy estimate, infer a universal colour-dependent missingness rate, correct the thermal slope, or claim a throat-mediated mechanism. Both pale and pigmented lobe examples are present, but the pigmented group has only two observations. Unlike the earlier Erysimum RGB comparator, the original scored photo IDs are explicitly recorded.

## Reproducibility and claim gate

The complete upload was parsed locally. GitHub Actions used only the byte-authenticated focal projection and minimal derived join. The comparator supports an optional `--reference-zip` argument to reconstruct the join from the complete original uploaded archive and verify its exact SHA-256. Earlier herbarium discrepancy, Luong RGB comparison, rejection census, and independent human review gate remain unchanged. The source-to-source comparison alone does not validate genetic morphs or pigment chemistry. No observer split, new gate relaxation, or remeasurement. No dark-throat contrast is claimed. Existing upstream manuscript revisions are preserved; the current branch records this bounded external comparison.
