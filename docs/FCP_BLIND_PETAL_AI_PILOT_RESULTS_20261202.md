# Source-label-blind single-AI petal pilot — 2 December 2026

## Completed work

The previously frozen 24 November human review design (192 pairs, 128 singletons, 501 distinct photos) was not replaced. No human scores have been received. This separate AI feasibility pilot selected the first 32 slots in the already randomized reviewer A singleton queue before acquiring any images. Intake run 46836949765 / job 143307640701 authenticated the original review queue and source register. Original photo IDs were matched to current iNaturalist observation-photo metadata. Only current CC0 or CC BY photos with attribution were copied, preserving original source bytes, hashes and credit manifest in artifact 15582576614. No replacement of excluded slots and no original classifier key access in the image acquisition/scoring stage. Current image versions are not guaranteed byte-identical to the historical measurement inputs.

Six photos were acquired, 26 did not pass the restrictive copying-license gate. ChatGPT inspected actual contact-sheet pixels of all six acquired images, recording three readable open-petal/perianth colour assessments (two white, one yellow/orange) and three unresolved-organ assessments. All 32 slots, including the unreviewed ones, were frozen before unblinding in results/fcp_blind_petal_AI_scores_frozen_20261202.json at commit eedbbd84993f8ba8ac9db6470b4705992df3122e. These are a single AI reader's visual assessments, not botanical ground truth.

Comparison run 46837317412 / job 143308890284 authenticated the image archive, the underlying source image and contact-sheet hashes, the frozen scores, and the original separated investigator key. It joined by blind and original photo ID. The result receipt is results/fcp_blind_petal_AI_comparison_verified_20261202.json.

| Original classifier status | Selected slots | Image acquired | Open-petal readable | Original colour agreement | Original colour disagreement |
|---|---:|---:|---:|---:|---:|
| Classified | 19 | 4 | 2 | 1 | 1 |
| Unclassified | 13 | 2 | 1 | Not applicable | Not applicable |

Among the two readable originally classified images, one original yellow/orange label remained yellow/orange and one was visually white. The readable originally unclassified image was visually white. Three acquired images were organ-unresolved. Per-image original source labels are deliberately omitted from the aggregate receipt. Do not show the AI score file or investigator key to independent human reviewers before their scoring.

## Interpretation and next gate

This is direct evidence of one observed disagreement and one readable classification failure in the small, license-selected pilot; it is not a population-wide accuracy estimate. It does not establish systematic overestimation of white, the opposite direction, or correction of the temperature slope. Its sample and measurement target are different from the 8-taxon herbarium comparator. No independent human score or new biological open-petal geographic result is available, and the source-label-blind heldout design remains the appropriate framework for further validation. The original human review forms can be completed using links to the original photo pages without redistribution (artifact 14911677807); keep the key separate. For any larger AI feasibility review, retain all remaining fixed slots and license exclusions without replacement; do not tune eligibility on the observed disagreement. The manuscript claim gate and the existing manuscript are unchanged.

Public photo API and licensing guidance: https://github.com/inaturalist/iNaturalistAPI/blob/main/lib/views/swagger_v1.yml.ejs ; https://help.inaturalist.org/en/support/solutions/articles/151000169918-can-i-use-the-photos-and-sounds-that-are-posted-on-inaturalist- . The copying gate deliberately used a conservative CC0/CC BY subset rather than asserting other licences prohibit viewing or research.
