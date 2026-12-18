# Sensitivity of between-site disk colour prediction

Reanalysis of [run 49054186649](https://github.com/zuizui0223/fcp/actions/runs/49054186649), artifact 16651027407 from #309. Run with Python 3 and NumPy in this directory.

    python sensitivity.py /path/to/artifact.zip > results.csv 2> diagnostics.txt

The script checks the SHA-256 of the original ZIP and reproduces all 13 archived fold errors to 1e-12. It starts from derived tables. Raw genotype processing was not repeated.

## Encelia farinosa

We predict absolute differences in field proportions of dark disk florets across 13 groups (78 pairs). Genomic distance is the archived RAD dosage dissimilarity. Each fit uses unweighted least squares with intercept and predictions clipped to [0,1]. For holdout 1, exclude every edge touching one site, score its incident edges and average equally over sites. For holdout 2, exclude every edge touching either endpoint and score only their mutual edge. Wins count lower held-out MSE with the genomic predictor. Positive gain is 100 times one minus the ratio of mean losses. Folds share observations. No independent-fold significance test is justified.

Geographic baselines are log(1+km), that log and its square, that log and the mean latitude of the two sites, or raw km. These post hoc comparisons assess sensitivity. Choosing the lowest observed MSE as a validated winner would be optimistic.

Adding genomic distance reduced one-site loss 8.02% under log distance and 4.76% with midpoint latitude included. It increased loss 2.65% under quadratic log distance and 2.81% under raw km. Raw km alone beat the original log-plus-genome model. Holding out both endpoints preserved these signs. In the log model, deleting each site before repeating cross-validation gave gains from 0.73% (omit 8) to 16.87% (omit 22). Removing the three northernmost sites leaves nearly constant responses.

Requiring at least two genotypes per site left eight sites and increased loss 12.0% with the genomic predictor. Among all 1,287 eight-site subsets, one had constant colour and zero baseline loss, and 622 of 1,286 evaluable subsets showed increased loss. These overlapping subsets describe sample sensitivity. Filtering changes both sample size and coverage, so the reversal cannot be attributed to genotype quality alone.

## Independent evidence

[Wang et al. 2016, Table 3](https://doi.org/10.1093/aob/mcw036) reports matrix correlations for neutral FST, log distance and weighted mean reflectance differences in Iris lutescens. We calculate the implied residual correlation assuming the reported three coefficients within each column use a common correlation scale and pairs. We use the 37 populations with trait data, not the separate 41-population linearized FST analysis. Diagnostics include the eight corners of a +/-0.005 rounding perturbation, not confidence intervals. The Spain subset contains only five populations. No permutation test or out-of-sample score can be recovered from the three correlations. The French subset overlaps the pooled analysis.

[Lysimachia monelli, chapter 2](https://idus.us.es/server/api/core/bitstreams/d9c16e61-839d-432c-96c4-b175fed64131/content) refers to supplementary distance plots. We did not recover a numeric matrix keyed to sites for either species. No distances were inferred from colour lineage labels.

The Encelia gain depends on the geographic baseline. Neither a general genomic increment for the photographic atlas nor a causal effect of neutral divergence follows from these comparisons.
