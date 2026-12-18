# Geographic transfer and coordinate sensitivity in Encelia

Using Python 3, SciPy and NumPy, run alongside nested.py from #311. Supply artifact 16651027407 from #309 and save the [source CSV](https://github.com/singhal/farinosa/blob/8e62f29101f8836527dd8317637012500af54f8a/data/black_yellow.cleaned11Sept23.csv) as raw.csv without changing line endings. Both inputs are hash checked.

    python field.py artifact.zip > field_scores.txt
    python audit.py artifact.zip raw.csv > audit.txt

The scripts regenerate field_predictions.csv and coordinates.csv. The latter maps repeated records to the original groups after independent reconstruction of all 37 groups by single linkage at 5 km and verification of coordinates and counts.

## Geographic transfer

Predict dark disk-floret fraction at each site with the training mean, the nearest training site's fraction or a logistic curve of latitude fitted by unweighted least squares (bounded intercept and slope, centered at 31 degrees). The response differs from the absolute pair difference in #311. The split follows genomic coverage, not random allocation. All groups come from one field source. These are retrospective assessments, not an independent campaign.

| Train to test | Mean MSE | Nearest MSE | Latitude MSE |
|---|---:|---:|---:|
| 13 with genotypes to 24 without | .22357 | .04995 | .05416 |
| 24 without to 13 with | .11537 | .12360 | .12407 |
| 10 to 19 after coordinate screen | .21772 | .03221 | .01494 |
| 19 to 10 after coordinate screen | .07358 | .06068 | .06079 |

17 of 24 forward test groups lie outside the training latitude range. Among the seven inside, the training mean beats latitude (.02547 vs .04504). The aggregate gain therefore reflects the broad geographic extremes. The reverse fit approaches a step and its midpoint is poorly constrained. The analysis cannot establish a fixed biological boundary. Additional diagnostics include count weighting, dropping training sites in ascending ID order, and excluding all neighbors within 0, 50, 100 or 200 km of each focal group before fitting. Pair diagnostics use clipped linear regressions of absolute differences on km or log(1+km), compared with differences of site predictions.

## Coordinate uncertainty

Group 5 accounts for 75.7% of forward latitude squared error. Source observations 5–7 each have 20 dark and zero yellow records, but share coordinates despite distinct MX5 kilometer markers (86, 111 and 148). The counts are consistent. The spatial precision is questionable. Across 111 rows, 35 occupy eight repeated coordinate pairs. We did not relocate records or assume all repeats are erroneous. Excluding group 5 alone is outcome-informed. A conservative sensitivity screen removes every group containing any exact coordinate repeat, including potentially genuine revisits. This changes geographic coverage, sample size and phenotype composition.

The screen removes groups 7, 15 and 23 from the genomic sample, including its only entirely yellow group. Repeating #311's matched nested models on ten groups yields 8.86% lower MSE for a single unseen site and 0.48% lower MSE for two unseen sites (45 overlapping pairs, .056917 to .056644). The latter was a 4.22% increase before screening. Neither direction supports a stable genomic transfer advantage. These results concern field disk colour only. No causal mechanism, atlas-wide effect or time trend is inferred.
