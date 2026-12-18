# Temporal recurrence of broad gradients and local colour contrasts

## Source and scope

This exploratory analysis reuses the #299 chronological graph. The locked measured-photo release yields 227,107 distinct eligible observations. Split complete years separately within each species with at least two years on either side, balancing record counts. Average within cell, calendar month and year, then equally over available years per era. Match 100 km EPSG:6933 cells and calendar months across eras. The [extraction run](https://github.com/zuizui0223/fcp/actions/runs/50268983657) produced 7,731 matched cell-month rows, artifact 17212654473. Both categorical and continuous cross-products reproduced all 10,647 parent pairs (1,332 species, maximum discrepancy 2.78e-16).

Require five or more shared cells, at least three near pairs (WGS84 centroid distance <=250 km) and at least one farther pair per species-month. Exclude two geometrically degenerate designs (condition number >=1e10, Daviesia umbellulata in September and Erythranthe dentata in June). This leaves 274 species-months, 262 species, 181 genera. Median maximum separation was 601 km. Neither membership nor the spatial basis uses colour. This restricted set is distinct from #305's near/far cohort.

## Estimands

For early and late cell-by-colour matrices A and B, use four class proportions or nine mean square-root palette fractions. Project cell centroids onto east and north at their spherical centroid. Let Q contain the two orthonormal centered coordinate columns after QR. H = QQ' and M = I - 11'/n - H. Fit the same spatial basis independently in each era. A positive cross-product indicates that directions of colour change align on average. It is neither a correlation nor a proportion of variance explained.

- Gradient = tr(A'HB)/2. Global residual = tr(A'MB)/(n-3). Scaling by spatial degrees of freedom gives comparable per-direction units.
- For near pair i,j, take w = M(e_i-e_j) divided by its length. Score the dot product of w'A and w'B. This normalization removes the mechanical attenuation of differences with high leverage. Local = mean over near pairs. As a check, scores are recovered independently from the parent pair matrix C via -w'Cw and -tr(HC)/2.
- Top = score at the largest squared early residual contrast, averaging ties within 1e-12. Excess compares that score with other near pairs. Late excess compares squared late contrasts at those same locations with other near pairs, irrespective of direction. All-tied groups have zero excess. In 141 of 274 categorical groups no early residual distinction was available. Removing them leaves 133 species, still inconclusive. Every continuous group had a distinguishable early candidate.
- Top pairs indicate possible transition zones at regional resolution. They can represent outliers or curvature as well as spatial boundaries. This design cannot locate a narrow contact zone, measure boundary movement, identify a causal driver or exclude persistent camera and observer effects.

Average equally across eligible months within species and then across species. Resample 181 whole genera with replacement 4,999 times (seed 20261218), retaining species weights. Approximate familywise 95% percentile intervals use .025/16 and 1-.025/16 for eight scores including two paired differences in each of two representations. Extreme percentile tails are imprecise. The direct comparisons and sensitivity checks were added during exploration. Sensitivity panels use the same interval rule within each panel and are not independent confirmations.

## Results

Continuous gradient 0.01908 [0.00448, 0.03604], positive in 140/262 species. Omitting one genus at a time gives means 0.01635 to 0.02031. Continuous local mean 0.00255 [-0.00531, 0.01169], top 0.00701 [-0.00997, 0.02507], excess 0.00510 [-0.00862, 0.01914]. Late strength excess 0.00291 [-0.01742, 0.02593]. Gradient minus local 0.01653 [-0.00065, 0.03492]. No categorical interval excludes zero, including gradient 0.01757 [-0.00442, 0.04104]. Differences between colour representations were not tested.

For spans >500 km (164 species), continuous gradient 0.01731 [0.00056, 0.03566]. Requiring six cells (110 species) gives 0.01479 [-0.00216, 0.03320]. Restricting geometry to condition number <=5, minimum projected pair norm >=0.5 and span <=3,000 km (150 species) gives 0.02374 [0.00477, 0.04384]. The paired gradient-minus-local interval excludes zero only in this geometry sensitivity among these three restrictions.

Suggested manuscript wording: Across 262 species with sufficient spatial coverage, broad spatial gradients in continuous photographic colour recurred across periods. Directional recurrence at the strongest early local contrasts remained uncertain, as did the paired difference between broad and local recurrence.

## Replay

Run the gradient-local workflow. Its artifact includes cells, species, species-month and candidate-pair tables. For local scoring use Python with NumPy, pandas and pyproj and run:

    python scripts/analysis/fcp_gradient_scores_20261218.py cells.csv parent_pairs.csv out

Use the parent_pairs.csv from artifact 16174735231. The workflow checks both source digests, every parent cross-product and the 80 rows in results/fcp_gradient_local_20261218.csv.

[Verified run 50269317462](https://github.com/zuizui0223/fcp/actions/runs/50269317462) passed. Downloaded artifact 17214253315 matched the local summary, both species tables, 548 month-by-representation rows and 1,316 candidate rows including ties (absolute tolerance 1e-9, relative tolerance 1e-8).
