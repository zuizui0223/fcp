# Manual RGB rejection diagnostic and complementary white/pink intake — 2 December 2026

## Verified result from the exact 18 human-RGB matches

Run 46893905440 / job 143505041741 passed. [Numeric receipt](../results/fcp_manual_rgb_failure_diagnostic_verified_20261202.json). All nine rejected Erysimum capitatum records have archived status not_evaluable_roi_or_flip_gate. Four have horizontal_flip_colour_instability alone, two horizontal_flip_mask_instability alone, three both, none other recorded flags. The nine accepted and nine rejected rows have median mask IoU .933544 versus .477035, median flip colour delta E 2.540497 versus 7.146460, and median flower effective pixels 19,874 versus 37,941. All 40 rejected records among the original 100 E. capitatum photos have at least one flip instability flag (38 only flip flags, two additional no-instance and insufficient-pixel flags).

These are archived reasons for exclusion, not independent evidence about the correct floral organ or an empirically calibrated false rejection rate. All reference matches are high saturation of mean human-selected RGB; historical photo identity is not verified. The quality gate may be appropriate even when the human reader can measure a colour. This result motivates checking whether the same mechanism limits the full source and whether pre-gate numerical fields remain available, not indiscriminately restoring rejected photos.

## Complementary source access issue

Run 46893905440 / job 143505042199 completed operationally but its [intake receipt](../results/fcp_leptosiphon_reference_initial_intake_20261202.json) explicitly reports zero downloaded files. The first script incorrectly assumed that the latest visible Dryad version number must match the article's citation to Version 6 (Grossenbacher et al. 2025 dataset; article 2026 issue; DOI 10.1002/ajb2.70018). It stopped on the mismatch. Zenodo exact-title and DOI search found no eligible mirror. No white/pink result.

Correction: use the documented Dryad /datasets/{doi}/versions endpoint (https://github.com/datadryad/dryad-app/blob/main/documentation/apis/README.md) to enumerate visible versions, record their IDs and statuses, and select the article-cited v6 when available. If only a different public version exists, explicitly label that candidate and do not call it the article's version. Only follow advertised public download links; no circumvention of authorization, guessed data values, or substitution of a different dataset. Inspect schema before any empirical join. If the actual files remain unavailable, retain the version and access diagnostics rather than repeatedly retrying the same blocked route.

## New whole-source diagnostic

The frozen 447,500-photo / 4,475-species input is read unchanged, preserving the 227,107 accepted and 220,393 rejected records. Inventory mutually exclusive recorded rejection patterns (mask-only, colour-only, both flip flags only, other flags present, no recorded flag), overlapping per-flag counts, taxon-level support, and retained raw palette and stored-fraction availability. Cross-check raw count normalization against the stored accepted fractions without constructing any rejected photo colour labels or changing a gate. This is a census of the archive and a diagnostic of recoverability, not a proof of the missing-not-at-random mechanism, a corrected climate coefficient or a new inferential result. No observer split. Existing manuscript unchanged.

The revised workflow was committed at c1887042d7024448911b1a51318b302773dbc842. Actual full-source counts and version availability require the completed source-backed run.
