# Does genetic distance transfer to two unseen sites?

Reanalyse the same 13 Encelia farinosa groups and 78 disk-colour contrasts as #310. This is exploratory reuse of #309, not independent replication. Run with Python 3 and NumPy from this directory.

    python nested.py /path/to/artifact.zip > scores.txt

The SHA-256 check requires artifact 16651027407. See README.md for field and marker definitions, model forms and limitations. Each outer fold removes every training edge touching a held site. Inner folds repeat the same task within the remaining sites to select the smallest mean validation MSE among four geographic models. Ties use the first listed model. Fits are unweighted OLS with intercept and predictions clipped to [0,1]. Prediction requires genomic distances to be measured even at new sites.

The primary comparison adds genomic dissimilarity to the selected geographic model (matched). Retuned selects the geographic form separately with genomic dissimilarity included. Fold losses have equal weights. Positive gain means lower loss. The first eight lines of scores.txt give task, strategy, folds, wins, geographic MSE, augmented MSE and percent reduction. Remaining lines report one-site matched gains following deletion and the paired check.

| Outer target | Geographic MSE | Matched MSE | Gain | Folds improved |
|---|---:|---:|---:|---:|
| One unseen site against known sites | .05448 | .05253 | 3.58% | 10/13 |
| Both sites unseen | .06819 | .07107 | -4.22% | 33/78 |
| Held latitude band against other bands | .12071 | .11676 | 3.27% | 3/4 |
| Within held latitude band | .09761 | .09662 | 1.01% | 2/4 |

Bands split sites sorted north to south into groups of 4, 3, 3 and 3 before scoring. Within-band prediction only covers 15 pairs and the northern band dominates loss. The four folds do not establish transfer. Removing site 9 or 26 before repeating one-site validation reversed the matched gain. Separate retuning gave 11.55% for one-site prediction, but the entire difference from 3.58% came from changing the geographic form for site 9. It cannot be credited to genomic information alone.

## Same geographic form for the same pair

For each pair, use the geographic form selected without either endpoint in the two-site analysis. Compare training without either endpoint to restoring each endpoint in turn and averaging the two squared errors. The target edge stays excluded. Restoring one endpoint also increases training size from 55 to 66 edges, so this check cannot identify a pure endpoint effect. The genomic gain was -4.22% without either endpoint and -0.08% after restoration. The geographic model chosen for two-site prediction may be suboptimal for the one-site task.

The apparent one-site improvement is sensitive to model selection. These data do not support a reliable incremental prediction claim for new pairs. They do not exclude a genetic contribution to colour. Shared sites and overlapping fits preclude treating these folds as independent replicates. Neither the photo atlas nor its manuscript was modified.
