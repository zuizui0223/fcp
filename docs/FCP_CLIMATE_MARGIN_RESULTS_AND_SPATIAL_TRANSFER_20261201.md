# Climatic marginality and out-of-region colour prediction (1 December 2026)

## Completed climatic marginality analysis

Run 46594553004 / job 142460323006 succeeded with authenticated photo archive and WorldClim raster. Result receipt: results/fcp4475_climate_margin_colour_verified_20261201.json. 3565 species / 1323 genera, 197406 matched classifiable photos and 356457 reference photo locations. Full-source denominator remains 4475 species / 447500 original photos / 227107 classifiable photos / 447446 climate-complete reference locations.

Species-equal slopes per reference-margin SD (four-comparison approximate family95 intervals):
- Categorical thermal margin .000629 [-.002130,.003221].
- Categorical moisture margin .001394 [-.001351,.004266].
- Continuous thermal margin -.000118 [-.001606,.001469].
- Continuous moisture margin .000009 [-.001532,.001619].

None excludes zero; all four effects also unresolved in the descriptive repeated5 subset (1831 taxa). This does not support concentration of unusual photographic colour appearances at sampled climatic margins, conditional on signed climate, geographical centrality and season. Sampled photo centroid is not an independently estimated niche optimum. Do not infer absence of local adaptation or a true range-edge effect. No further cutoff search for this question.

## New ecological test: predictive transfer between geographic regions

Previous positive temperature–colour associations and spatial co-organization concern fitted sampled relationships. Ask whether climate adds predictive information for unseen regions of the SAME species, at climates already represented elsewhere. This is distinct from species-disjoint cohort transport and observer-split validation. Fixed 5-degree geographic holdout blocks with a 250 km great-circle buffer excluding nearby training photographs. At least 40 matched classified photos, 25 training and 5 test photos per fold, at least two folds each with at least five climate-analog test photos. Climate analog: minimum RMS distance to a training record in the four fixed full-source standardized climate domains (shared thermal, shared log-precipitation, temperature seasonality, precipitation seasonality) <= .5. Fixed thresholds are operational, not biological boundaries.

Three fixed models with train-only feature scaling and colour estimates: seasonal sine/cosine, season plus geographic XYZ, season plus XYZ and climate domains. Ridge penalty .10 relative to mean squared loss, predictions projected onto probability simplex. Primary four paired species-equal loss-reduction contrasts: combined climate/geography/season against geography/season and season-only, for both four-category one-hot and continuous nine-palette half squared Euclidean loss. Same held-out photographs and species across models, genus bootstrap 3999, approximate family4 intervals. All test photos on same eligible taxa descriptive. No test-colour tuning, no selection on colour variation, no observer split. Global climate scale is fixed from earlier full-source locations, not learned from held-out colour.

Positive transfer would support predictable within-species environmental associations at sampled analog climates, not causal adaptation, inherited morphs, transfer to novel climates, or independent-platform replication. No claim that the chosen model exhausts all ecological predictive information if the result is unresolved. Existing manuscript unchanged. Real-data run pending.
