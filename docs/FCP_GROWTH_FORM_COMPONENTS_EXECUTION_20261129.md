# Component decomposition execution record

First source run 46272561437 (job 141376502008; head 706c676dd6323477bcdecd02ad0aea47cc0e6885) failed only at JSON export: jsonlite does not serialize the S3 class 'by'. The original input archive hash checks and R assertions (4475 source species, 2876 parent perennials, 2079 exact-tip perennials, 682 woody and 1397 nonwoody, exact component additivity and reproduction of the preceding full-model total PGLS coefficients within 1e-5) were reached without failure before export. No new numerical component results were archived by this run. No statistical conclusion is drawn from its missing output.

Repair a384adcdca3cf9e853ca9ccbf578a12f193e4639 replaces as.list(by(...)) with lapply(split(...), function(ii) as.list(colMeans(...))) so that group means are ordinary lists. This does not alter species, source tables, predictor scaling, covariance, model estimates, multiplicity family or inference. Corrected run 46274968061. Final status and numerical receipt must be verified before reporting component results.

The fixed-lambda decomposition is conditional on the preceding total-outcome fitted covariance; it is an additive descriptive contrast and not an independently fitted model for each molecular pigment pathway. Nested covariate specifications do not establish mediation. The original manuscript and frozen source analyses are unchanged.
