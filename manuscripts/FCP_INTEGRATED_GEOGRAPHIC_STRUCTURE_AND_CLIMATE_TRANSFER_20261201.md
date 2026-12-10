# Spatiotemporal recurrence of within-species photographic flower colour and the limits of climatic prediction

**Working manuscript — 10 December 2026 (Full paper draft).** Author list, affiliations, corresponding author, ORCID identifiers and author declarations require confirmation. This revision is based on the frozen 8 December draft and source-verified analyses; no earlier estimates were altered.

**Author information:** [Author-confirmed names, affiliations, correspondence and ORCIDs to be inserted.]

**Main-text display items:** five figures (colour), one table; combined Supporting Information.

**Draft section word counts** (whitespace-delimited, headings excluded): Introduction 586; Materials and Methods 1649; Results 1408; Discussion 1065; total 4708. Summary 178 words.

## Summary

- Geographic differentiation in flower colour may reflect persistent spatial processes or transient environmental variation. We distinguish recurrence of within-species geographic contrasts from their environmental explanation and predictive transfer.
- We examined 447,500 photographs of 4,475 angiosperm species; 227,107 yielded classifiable floral colour measurements. We compared spatial colour dissimilarity, matched geographic contrasts across disjoint years and evaluated climatic prediction in held-out regions.
- In 1,070 species, categorical mismatch was 2.82 percentage points lower within 50 km than range-wide, and white fraction increased by 1.22 points per standardized thermal-index unit. Across 1,332 species, early–late geographic contrast alignment was positive (four-category 0.0110, adjusted interval 0.0037–0.0183; nine-palette 0.0090, 0.0055–0.0127). Both means remained positive after every single-block deletion at 2,000- and 500-km scales. Residual climate components were unresolved in 115 species. In 1,853 species, species-specific climatic models worsened regional prediction; shared coefficients improved geographic models only marginally and did not outperform season-only prediction.
- Photographic flower colour exhibits weak but recurrent geographic structure across years. Its climatic associations have limited predictive transfer. These patterns motivate population-level investigation, but do not establish inherited polymorphism or adaptive differentiation.

**Key words:** angiosperms, citizen science, flower colour, geographic differentiation, intraspecific variation, predictive transfer, temporal recurrence, temperature

## Introduction

Flower colour can influence interactions with pollinators and responses to abiotic conditions. Where alternative colour forms experience different relative reproductive success, their frequencies may vary geographically, persist together or contribute to reproductive divergence (Narbona et al., 2018). Particular systems demonstrate how variation at pigmentation loci and selection on floral colour can contribute to reproductive isolation (Streisfeld et al., 2013; Hopkins & Rausher, 2012). These examples motivate a broader comparative question: how is colour variation within species organized across the environments in which flowers are observed?

Comparative studies have linked flower colour to both biotic and abiotic environments. Dalrymple et al. (2020) analysed spectral measurements of 339 angiosperm species or subspecies across Australian habitats, explicitly noting that their design did not accommodate colour variation within species across geographic ranges. More recently, Dellinger et al. (2026) compared flower and fruit colour distributions in 2,815 species across environmental gradients. These studies provide a broad-scale context for floral colour evolution, but variation among species and environmental differentiation of colour within species are distinct levels of biological organization.

Within-species research has already established that colour can vary with climate, geography and population history. Across 24 populations of *Campanula americana*, Koski & Galloway (2020) found that temperature and historical colonization were associated with different aspects of petal reflectance. Sullivan & Koski (2021) used more than 1,900 herbarium descriptions spanning 124 years for 12 species with known anthocyanin polymorphisms, finding that changes in temperature and atmospheric aridity corresponded to changes in pigmentation. Citizen-science photographs also reveal spatial colour organization in North American *Erysimum* (Luong et al., 2023) and differing patterns between the native and introduced ranges of *Convolvulus arvensis* (Surmacz, 2023). Field and photographic records in *Leptosiphon parviflorus* link pink coloration to soil and climatic conditions, with warmer field sites having a greater proportion of pink flowers (Grossenbacher et al., 2026). The recent synthesis by Lacey (2026) emphasizes both the evidence for thermal effects and the diversity of their directions and mechanisms. Thus, the presence of climate–colour associations is not the unresolved question in itself. Rather, it remains useful to quantify how recurrent these associations are across a broad taxonomic sample, how much they correspond to spatial colour differentiation, and whether they predict colour at geographically separated sites.

Four questions must be distinguished: whether colour is spatially organized, whether the same regional differences recur across years, whether the placement or direction of those differences corresponds to climate, and whether climatic associations transfer to new regions. Estimating an association in observed data is distinct from prediction under geographic blocking (Roberts et al., 2017). Even recurrent geographic contrasts cannot establish inheritance or colour-dependent fitness without additional evidence (Sapir et al., 2021).

An association between warmer sites and higher white fraction could arise from changes in local phenotype frequencies, developmental or environmental plasticity, correlated environmental factors or differences in the organs and developmental stages photographed. Moreover, the axis along which colour changes and the strength of geographic sorting are different quantities. White-versus-chromatic differences may dominate the mean direction of a thermal association without being disproportionately sorted once their available baseline variation is considered. Similarly, a recurrent association can be statistically detectable at the comparative level while providing little information about a particular held-out region.

Using a fixed species register selected before colour assessment, we quantify spatial organization, test temporal recurrence of geographic differences, assess the direction and spatial correspondence of climatic associations, and compare climatic predictions on held-out regions. We distinguish the original analyses from exploratory extensions and retain unresolved and negative results alongside positive ones.

## Materials and Methods

### Source records and measurement scope

The source is the original measured-photo release `fcp-all4730-original-method-actual-colour-results-20261017`. The metadata-defined opportunity frame contained 42,111 taxa, of which 4,730 had historical capacity for at least 100 observer-capped photographs. Of these candidates, 252 lacked 100 eligible original photograph records in the authenticated acquisition, and three additional taxa were removed because original photo or observation IDs overlapped earlier cohorts. The final register comprised 4,475 named taxa, five species-disjoint acquisition cohorts (500, 500, 499, 498 and 2,478 taxa) and 100 original photograph records per taxon. The [source lineage](https://github.com/zuizui0223/fcp/blob/68103be8f0fcbfca7be03d9318281d23de772677/docs/FCP_FINAL_447500_REAL_FIVE_COHORT_RESULTS_20261018.md) documents these exclusions and the colour-blind sampling stages. Original records come from iNaturalist; they are a convenience sample, not a probability sample of species, individuals or geographic ranges. A native-only or wild-only occurrence filter was not established.

The original ROI-v4 image-processing workflow used a flower-region detector (YOLO11n, archived weights) and EfficientSAM-Ti segmentation (Xiong et al., 2024). The measurement worker received images under opaque identifiers without locality, species or observer fields. The [frozen measurement workflow](https://github.com/zuizui0223/fcp/blob/68103be8f0fcbfca7be03d9318281d23de772677/.github/workflows/fcp-all4730-original-roi-20261017.yml) specifies the detector-weight path, SHA256-verified EfficientSAM encoder and decoder, and original measurement execution. Mask and horizontal-reflection colour-stability gates can exclude photographs; the original settings were retained. On 100 source-point-disjoint held-out grassland images, the original detector/ROI workflow admitted 85 images; box precision and recall were 0.7304 and 0.7956 at IoU 0.5. This is localization performance, not validation of petal colour (Methods S1). This pipeline yielded normalized nine-colour vectors (white, yellow, orange, red, pink, magenta, purple, blue and bronze) and four coarse categories (white, yellow/orange, red/pink, blue/purple). Exactly 227,107 photographs (50.75%) were classifiable. Unclassified photographs were not assigned a colour. For specified environmental-reference analyses, their locations were retained: 447,446 original photographs had complete eligible WorldClim data. All 4,475 species remained in each source ledger even where particular estimands were undefined.

We refer to **photographic floral colour** or **photographic appearance**, not verified petal reflectance, genotype, morph frequency or polymorphism prevalence. Measurement may include floral organs other than homologous petals, developmental stages and camera/illumination variation. The archived image examples and exploratory organ review in the preceding manuscript are retained as measurement limitations, not a fitted correction.

### Geographic organization and signed thermal response

Following the original manuscript, a repeated range-wide category contrast requires at least five classifiable photographs in each of at least two coarse colour categories. Geographic organization is assessed by the range-wide probability that a conspecific pair differs in category minus its probability within 50 km, a post hoc distance chosen in the original analyses. The broad panel requires at least one valid local pair, whereas the stricter original panel requires at least 40 classifiable photographs and 30 local pairs. The 199 species-conditional permutations preserve photographed category frequencies and locations. A separate continuous nine-palette analysis uses base-2 Jensen–Shannon divergence and 999 permutations preserving calendar month, with a month-and-category-preserving sensitivity and family adjustment over 15 radius/null comparisons. Species, rather than pairs, are the comparative units. We retain an earlier, stricter local test of year-month-conditioned similarity at 5 km as a distinct supporting comparison (Results S13).

Historical climate normals for 1970–2000 from WorldClim 2.1 (Fick & Hijmans, 2017) at 10-arcminute resolution include BIO1, BIO5, BIO4, BIO12, BIO14, BIO15 and mean monthly solar radiation. The original five-domain model combines within-species standardized BIO1/BIO5 and BIO12/BIO14 into thermal-level and precipitation-amount domains, retaining seasonality and radiation separately. The domain coefficients are conditional slope-like associations after adjustment for broad XYZ geography, observation month and other domains, with the original month-conditional null expectation removed. The white fraction is the white coordinate of the normalized photographed palette. The alignment of the mean nine-palette coefficient vector with the fixed white-versus-rest axis measures a property of the mean vector, not the fraction of species sharing a particular response.

The original geography and thermal estimators have distinct support requirements. We report their natural panels and the previously frozen intersection of 1,070 species meeting both estimator requirements and the repeated-category threshold. Existing observer-set and classification checks are retained in the supporting evidence. No additional observer-split testing was undertaken for the December extensions.

### Temporal recurrence and geographic leverage

We aggregated classified observations in 100-km equal-area cells (EPSG:6933), requiring positional accuracy of 0–5 km and valid observation identity and date. Conflicting observation identities were excluded; observations rather than photographs were weighted within each cell, month and year. For each species, one whole-year cutoff balanced eligible observation counts without using colour, with at least two observed years on either side. In each cell and calendar month, four-category one-hot and square-root nine-palette vectors were averaged within years and then across years equally within each era. Only cell-month combinations observed in both eras contributed. The two-year-per-era requirement applies at species level; a particular cell-month estimate may represent only one observed year in an era. For each same-month pair of distinct cells, we calculated half the dot product of their early and late colour-vector displacements. Positive values indicate alignment across eras rather than equal magnitudes. We averaged pairs within months, months within species and species equally; negative and zero estimates were retained. The support gate required at least three distinct matched cells and three within-month pairs. Pairs are not independent replicates. Approximate family-of-two percentile intervals use 4,999 whole-genus resamples.

To assess geographic leverage, we removed each occupied 2,000-km block in turn, with a fixed 500-km sensitivity grid. Pairs incident on the omitted block were deleted; we compared a fixed-weight contribution deletion with re-estimation on surviving months, pairs and species meeting the original support criteria, retaining the chronological cutoffs. Deletion ranges describe leverage, not confidence intervals or independent regional tests (Methods S8).

For a restricted panel, we separated the parent cross-product into orthogonal contributions of linear equal-area geography, joint thermal and moisture climate normals after residualizing against geography, and a remainder. The thermal domain was the mean of BIO1 and BIO5; moisture was the mean of log(1 + BIO12) and log(1 + BIO14), averaged across sampled locations, years and eras. A projection in month-centred cell space reproduces the exact parent statistic with weights proportional to 1/(number of matched cells − 1) within each month. We required six matched cells, complete climate data, residual climate rank and contrast degrees of freedom; full gates and projection details are in Methods S9. Only the two joint-climate cross-products were primary, with family-of-two genus-bootstrap intervals. These signed components are neither explained variance nor causal fractions.

### Climate organization and paired dissimilarity

We distinguished climatic breadth from spatial partition: one minus the ratio of mean near-pair to range-wide squared climate dissimilarity. Thermal and moisture domains used BIO1/BIO5 and log1p-transformed BIO12/BIO14. Colour partition was the observed range-wide minus near-pair colour dissimilarity. We compared both environmental partitions at 50 and 250 km on the same 1,258 taxa, conditional on range, opportunity, climatic means and breadth, seasonality, colour diversity and acquisition cohort. Exact-name phylogenetic generalized least squares (PGLS) used the GBOTB.extended.LCVP backbone of V.PhyloMaker2 (Jin & Qian, 2022) and estimated Pagel's lambda, retaining the parent predictor scales. The eight outcome-by-radius-by-climate coefficients form one exploratory family.

Separately, within-species models related categorical mismatch and squared Hellinger dissimilarity to standardized thermal and moisture pair distances, controlling geographic log-distance bins, within-bin distance and calendar-month separation. We used the fitted coefficients and differences in near versus range-wide climate distance to partition the observed 250-km colour contrast into signed thermal, moisture and remaining components. The algebraic remainder includes all other processes; it is not genetic or neutral divergence. The white/rest and chromatic components were also compared relative to their own available range-wide variation. Full model and comparison definitions are in Methods S10.

### Climatic prediction in held-out regions

For the prediction analysis, the test region is a fixed 5° geographic block and training records within 250 km of any test record are excluded. Each species needs at least 40 matched classifiable photographs; eligible folds require at least 25 training and five test records. The primary evaluation is restricted to test climates already represented in the training sample (minimum RMS distance of 0.5 or less in the four fixed standardized climate domains: thermal level, moisture amount, and temperature and precipitation seasonality). At least two folds each with five or more such analog test records are required. The resulting test sets are identical across models.

We compare fixed ridge models with calendar season, season plus XYZ geography, and season plus geography and climate. Predictors are centered and scaled using training records; the ridge penalty is 0.10 on the mean squared-loss scale, with probability-simplex projection of predicted colour vectors. We calculate half squared Euclidean loss for four-category one-hot and continuous nine-palette responses. Species receive equal weight in the mean loss. Four paired loss-reduction contrasts compare the combined model against each simpler model for the two outcomes. Positive loss reduction means improvement.

A second, explicitly post hoc prediction model estimates common climate coefficients from other genera, excluding every species in the focal genus (Methods S11). Climate/colour sufficient statistics are residualized on species-specific intercept, calendar season and XYZ geography and weighted equally by species total observation weight, with a fixed 0.10 ridge in global climate units. Residual exposure variation affects information about the shared coefficient. For each focal training fold, the shared climate term is centered at the training climate mean, subtracted before fitting the same geographical/seasonal baseline and restored at held-out coordinates. Zero shared coefficients reproduce the geographical baseline exactly. We reuse the identical test folds and analog masks without tuning against focal test outcomes. Other genera may occur in the focal test region: this is genus-external coefficient transfer, not an entire-flora geographical holdout.

### Supporting analyses and uncertainty

The external description-based herbarium, manual RGB and exact-photo corolla-lobe comparisons evaluate comparability, not an assay-wide error rate. Supporting analyses tested life history, temperature anomalies, thermal context, observation-date separation, climatic margins and pollinator proxies; full populations, estimates and limitations are retained in Results S12–S15 and the linked evidence register.

Species-equal comparisons use whole-genus bootstrap intervals unless otherwise specified; PGLS uses model-based Wald intervals. Later analyses use approximate Bonferroni intervals within their declared families, not an overarching correction across the research sequence. Repeated pairs, shared geographic locations and overlapping panels preclude treating these analyses as independent replications. We report estimator-specific denominators, including zero and unresolved outcomes, and distinguish interval estimates from descriptive sensitivity ranges.

## Results

### Geographic organization and a signed thermal tendency

Repeated colour categories were recorded across the sampled ranges of 2,400 of 4,475 species (Fig. 1a); this is a photographic recurrence count, not an estimate of inherited polymorphism prevalence. Among 3,600 species with at least one valid local pair, categorical mismatch was 1.61 percentage points lower within 50 km than across the photographed range (permutation P = 0.005); the stricter 1,761-species panel gave 1.76 points (P = 0.005). In those 1,761 species, continuous colour also showed excess geographic similarity relative to month-preserving permutations (Jensen–Shannon difference 0.0114, P = 0.001; Holm-adjusted P = 0.015). Conditioning additionally on coarse category retained a smaller excess (0.00511; Holm-adjusted P = 0.015). Nearby records thus tend to be more similar in colour, without implying every species has geographically segregated alternatives.

Among 2,837 species with estimable shared thermal coefficients, the species-equal mean white-fraction coefficient was +0.00821 per within-species thermal-index unit, and 54.2% of estimates were positive. The squared alignment of the mean nine-palette vector with the fixed white axis was 85.4%. This is a mean-direction statistic, not a prevalence of white-related variation. In the common set of 1,070 repeated-category species (Fig. 1b), the geographic contrast was +2.82 percentage points (genus 95% interval +1.84 to +3.75) and the thermal–white slope +1.22 points (+0.59 to +1.87). In the original paired soil sensitivity, the thermal association remained positive after adding gridded SoilGrids estimates of pH, clay and total nitrogen. Individual species estimates varied widely, and agreement between independent observer sets was poor in the original measurement study.

### Geographic contrasts recur across separate observed years

Of the 4,475 taxa, 4,473 supported a chronological division and 1,332 (680 genera) met the matched cell-month criteria (10,647 dependent cell-pair instances). Species-equal mean early–late alignment was +0.01101 for four categories (family-of-two interval +0.00375 to +0.01833) and +0.00900 for nine palettes (+0.00550 to +0.01265; Fig. 2a). Pooled normalized alignments were small (0.0655 and 0.0745). Categorical contrasts were positive, negative and zero in 250, 220 and 862 species, respectively; continuous contrasts were positive in 731 and negative in 601 species (Fig. 2b). Thus recurrence is an average tendency, not a universal species-level property. The white-axis contributions were +0.00905 and +0.00374, respectively, and other axes contributed +0.00195 and +0.00526. These descriptive projections depend on representation and do not demonstrate preferential pigment loss.

Both means remained positive after all 48 occupied 2,000-km block deletions and 192 occupied 500-km deletions, under both weighting schemes. The 2,000-km re-estimated ranges were +0.00905 to +0.01208 for categories and +0.00834 to +0.00964 for continuous colour; 500-km ranges were +0.00845 to +0.01194 and +0.00834 to +0.00972 (Fig. 2c). The largest 2,000-km deletion removed 38.49% of weighted pair mass; at least 820 species remained. The sign is not determined by any single block in the fixed grids. This is not evidence of positive effects within all regions.

After reproducing all 1,332 parent estimates, the joint-climate projection was estimable in 115 species (92 genera). The categorical and continuous climate components were +0.00192 (family-of-two interval −0.00456 to +0.00819) and +0.00266 (−0.00033 to +0.00564; Fig. 2d). Neither interval excluded zero. The corresponding parent totals were +0.00848 and +0.00757; the full signed decomposition and support attrition are retained in Results S12. The restricted sample cannot be substituted for the full recurrence panel.

### Climate organization corresponds to a small statistical component of spatial contrast

Temperature and moisture breadth and climate seasonality did not resolve the amount of categorical colour diversity in 4,333 taxa. In contrast, the spatial partition of thermal environments was positively associated with categorical colour partition in the matched 1,258-taxon regression panel. The two climate partitions jointly added about 0.5–1.3 percentage points of in-sample explained variation across the matched radius comparisons.

For 780 exact-name species (455 genera; Fig. 3a), PGLS gave a 250-km categorical thermal-partition coefficient of +0.01249 per parent predictor SD (eight-comparison interval +0.00398 to +0.02100); omitting classifiable-photo count gave +0.01260 (+0.00404 to +0.02117). The estimated lambda for that model was at its numerical lower bound, so this result does not demonstrate absence of phylogenetic effects in other traits or analyses. Thermal coefficients for other scale/colour-measure combinations were positive but family intervals included zero; the moisture coefficients were unresolved after correction.

In the direct within-species comparison of 2,039 species and 902 genera (Fig. 3b), the categorical thermal-distance coefficient averaged +0.00417 per species-specific paired-distance SD (six-comparison interval +0.00133 to +0.00701). The corresponding moisture coefficient was +0.000014 (−0.00302 to +0.00299). The continuous thermal coefficient was positive but narrowly unresolved after correction (+0.00158, −0.00002 to +0.00324). The direct thermal-minus-moisture contrasts were also unresolved. The categorical thermal median was +0.00053, and only 50.3% of individual estimates were positive. The small positive mean does not describe a universal species response.

On the supported 250-km pair graph of 1,640 species (Fig. 3c,d), the mean observed categorical contrast was +0.01710, of which +0.00242 corresponded to the fitted thermal component (eight-comparison interval +0.00014 to +0.00470), −0.00017 to moisture (−0.00243 to +0.00212) and +0.01484 to the remaining contrast (+0.00922 to +0.02031). The thermal point estimate is about 14.2% of the mean observed contrast, a ratio of signed means rather than a causal proportion or explained variance. For the continuous response the thermal component was unresolved; it was also unresolved in the overlapping matched landscape-parent subset. Relative white-versus-chromatic thermal contributions were not distinguishable after correction on common eligible taxa (1,027 categorical and 1,636 continuous species). We therefore distinguish a recurrent signed thermal–white tendency from preferential environmental sorting along that axis.

### Climatic associations transfer poorly to held-out regions

The primary evaluation includes 59,023 climate-analog photographs from 1,853 species and 848 genera, held out from focal-species training by geographic blocks and the 250-km buffer. Species-equal mean losses were (Fig. 4a,b; Table 1):

**Table 1.** Species-equal mean half-squared Euclidean prediction losses on the identical climate-analog test photographs (lower is better).

| Model | Four-category loss | Nine-palette loss |
|---|---:|---:|
| Season only | 0.115435 | 0.067252 |
| Season + geography | 0.122999 | 0.072618 |
| Species-specific climate + season + geography | 0.128421 | 0.077322 |
| Other-genus shared climate + season + geography | 0.122959 | 0.072588 |

Species-specific climate coefficients worsened prediction relative to geography and season together (Fig. 4c,d): paired mean gain −0.005423 (family-four interval −0.007151 to −0.003604) for four categories and −0.004704 (−0.005591 to −0.003828) for nine palettes. Gains against season alone were also negative. This is evidence about the fixed model, not proof that climate lacks all predictive information.

The other-genus shared coefficients recovered a very small positive mean gain against the same geographical/seasonal baseline (Fig. 4e,f): +0.00003985 (family-four interval +0.00001278 to +0.00006827) for four categories and +0.00002984 (+0.00000681 to +0.00005632) for nine palettes. These are reductions of approximately 0.032% and 0.041% of the corresponding baseline mean loss. The shared model did not beat season alone: gains were −0.007523 (−0.009900 to −0.005374) and −0.005336 (−0.006633 to −0.004160). The improvement over the geography model is small and does not imply a strong regional predictive law. Results from these two approaches share exactly the focal evaluation photographs; they are not independent confirmations.

### Supporting ecological and measurement comparisons

The supporting ecological hypotheses did not resolve a robust life-history association, an interannual or local seasonal colour response, a thermal-context difference, or sampled climatic marginality (Results S13). A separate 5-km test restricted to different observers, distinct observations in the same year and month, and positional accuracy at most 1 km did not resolve additional local similarity after year-month-conditioned permutation (194 species with at least five eligible pairs, excess mismatch depletion +0.00387, P = 0.300). Its small support and different null prevent interpreting this as a contradiction of the broader spatial result or evidence of no local colour variation. The specimen-based BeeBDC regional bee-composition comparison (Dorey et al., 2023) was unresolved in 532 species, and its associated prediction diagnostic in 144 hosts found 7.31% greater held-out log loss when the fixed regional-pool adjustment was applied. Direct interaction analyses using the curated GloBI release (Noori et al., 2026) lacked prespecified geographic support; they did not estimate a population-level effect (Results S14). These limitations do not demonstrate that actual pollinator-mediated selection is absent.

The description-based herbarium comparison indicated that photographic white labels and recorded pigmentation are not interchangeable; the exact-photo corolla-lobe reference provided a limited check of category compatibility. Only 26 near-era matched herbarium/photo pairs were available across seven taxa. In *Leptosiphon parviflorus*, 18 of 24 exact photograph-ID matches had compatible labels when assay rejections were retained; only two references were pink. In the manual RGB comparison, nine of 18 same-observation records passed the photographic assay, with historical image identity unverified. Full comparisons and denominators are in Results S15. Figure 5 illustrates both compatible colour contrasts and rejection or region-colour discrepancies; it is not a random validation sample.

## Discussion

### Recurrent geography does not imply a strong transferable climatic predictor

The analyses distinguish four properties of within-species variation: geographic organization, recurrence of the same geographic contrasts across separate observed years, the direction of average environmental associations, and the degree to which these associations predict other regions. Geographic similarity was detectable in the original category and continuous colour measures. Temperature covaried with colour dissimilarity and with the spatial arrangement of categorical colour, and a small signed shift toward white recurred across species on average. Yet species-specific climate coefficients estimated on geographically separate training records did not improve prediction of analogous test environments. A shared climate coefficient from other genera recovered a very small improvement relative to the geographic/seasonal model, while the simpler seasonal model remained more accurate.

Our results extend the scale of the photographic approach exemplified by Luong et al. (2023) and Surmacz (2023), rather than introducing image-based geographic colour analysis. The ecological contribution is the joint assessment of spatial organization, recurrence across separate years, conditional environmental association and geographic prediction across many taxa. In particular, the mean thermal tendency agrees in broad direction with the temporal pigmentation pattern reported by Sullivan & Koski (2021), but the two studies use different observations and climate estimands; our own preceding-month anomaly analysis was unresolved. The warmer-site pink morph pattern in *Leptosiphon parviflorus* (Grossenbacher et al., 2026) illustrates why a comparative mean must not be construed as a common sign for every species. These comparisons complement the interspecific environmental analyses of Dalrymple et al. (2020) and Dellinger et al. (2026), not a direct replication of their reflectance or species-level colour traits.

The distinction matters because the comparative mean and the regional prediction answer different questions. A small cross-species association can be estimated with thousands of species while the estimated response in a particular species remains uncertain. Geographic heterogeneity, unmeasured ecological variables, historical processes, measurement error and limited training information are plausible reasons for poor transfer. The current comparisons do not isolate their individual contributions. The common-coefficient model reduces the need to estimate species-specific climate slopes from sparse training records; its gain is consistent with a weak shared statistical relationship, not a test that identifies a universal physiological response. Nor does season-only outperforming the fitted geographic model establish that season is the dominant biological cause: we did not compare season to an intercept-only model in this evaluation.

### Colour axes and the mechanisms of spatial recurrence

White-axis alignment of the average thermal response is a compositional pattern, not a common direction in every species. White versus nonwhite images can differ in pigment amount or identity, floral organs, developmental stages and measurement. For two colour states the probability of mismatch is 2p(1 − p), so a shift in white fraction may increase or decrease diversity depending on starting frequencies. Relative component comparisons did not establish white-specific thermal sorting. Colour appearance alone cannot establish pigment cost, its physiological benefit or a restoring mechanism that maintains alternatives (Warren & Mackenzie, 2001; Lacey, 2026). Such a mechanism requires comparable measurements of pigment investment and fitness, rather than a mean colour-vector direction.

Geographic replacement and local coexistence are distinct routes to within-species variation. Population history, migration, selection, seed banks and plasticity can yield similar geographic patterns (Schemske & Bierzychudek, 2007; Turelli et al., 2001; Sapir et al., 2021). In *Campanula americana*, mean reflectance and pollinator-perceived hue had different environmental and historical correlates (Koski & Galloway, 2020). Frequency-dependent visitation can maintain heritable alternatives in particular systems (Gigord et al., 2001), but photographic co-occurrence does not establish relative invasion fitness.

The cross-era results strengthen the evidence that sampled regional differences recur rather than arise only from one pooled observation period. However, the weak alignment, many zero categorical contrasts and heterogeneous species-level signs constrain interpretation. Omission of any single large geographic block preserves the mean sign, but the overlapping deletions are not spatial confidence intervals or independent field replications. Calendar-month matching does not remove recurring observer, site or organ-related measurement bias. The climate component of recurrence was unresolved in the 115-species subset. Neither that decomposition nor the anomaly and seasonal analyses distinguishes stable inherited differences from plastic responses to recurring environments or from changes in sampled individuals. The geographic remainder is not evidence of drift. These results prioritize species and places for common-garden, reciprocal-transplant and genetic tests rather than establish a mechanism of evolutionary differentiation.

### Measurement and generality

All primary estimates derive from one image platform and one fixed flower-region assay. Roughly half of the photographs were unclassified. Of 220,393 rejected records, 141,490 (64.2%) carried only reflection-instability flags and lacked a complete positive retained nine-palette vector. Their true colours cannot be recovered from these archived measurements. The original observer comparison showed poor species-specific agreement. A single AI-reader exploratory organ review (128 source-stratified pair draws; 66 readable) retained coarse colour contrast in only three of 32 readable originally contrasting pairs. This source-enriched, non-human pilot cannot calibrate overall error, validate homologous organs or substitute for independent botanical scoring. Its annotations did not enter the primary photographic colour estimates. The examples in Fig. 5 document potential contributions from flower structures other than homologous petals and assay exclusion.

The independent herbarium descriptions, manual RGB and exact-ID *Leptosiphon* comparisons offer limited checks on measurement comparability (Results S15). Herbarium scores differ in observation unit and definition from photographic colour. Exact-ID agreement in one white-dominated species neither resolves historical pixel identity nor calibrates the assay across species and colours. We therefore retain the term photographic floral colour and do not infer inherited morph prevalence, pigment quantity or a true local breeding population. Equal original photo budgets and species-equal summaries do not remove nonrandom sampling or colour-dependent missingness.

The climatic variables describe historical grid-cell normals at sampled locations, not individual floral microclimates or year-specific environments. Exact-name phylogenetic analyses and geographic prediction apply only to their supported subsets. All later analyses were developed following related results in the same atlas; family-specific multiplicity correction is not whole-project confirmation. Independent measurements of homologous organs and geographic field samples, rather than further tuning on the fixed source, are required to test generality and mechanism.

### Conclusions

Within-species photographic flower colour is geographically structured; the direction of geographic contrasts recurs weakly across disjoint observed years on average. Small mean thermal associations do not imply strong predictive transfer or preferential colour sorting. The joint climatic component of cross-era recurrence remains unresolved, and available bee proxies do not establish a mechanism. The distinction between organization, recurrence, environmental association and prediction offers a comparative framework for population-level tests of colour evolution without equating photographs with inherited polymorphism.

## Acknowledgements

[Funding and acknowledgements to be confirmed by the authors.]

**AI-use disclosure (draft; author confirmation required).** ChatGPT (OpenAI) assisted exploratory analysis design, analytical code development, examination of numerical outputs, manuscript organization and drafting/editing. The manuscript reports results from executed scripts and archived source tables, not generated replacement photographs or invented observations. The historical single-AI-reader organ audit is separately identified in Results S15 and Table S11; the tool/version and prompt record for that pilot require confirmation. Authors must independently review the analytical code, conclusions, citations and the scope of AI involvement, and confirm the disclosure and journal policy compliance before submission.

## Competing interests

[Author declaration required.]

## Author contributions

[Author roles to be confirmed; no contribution statement inferred.]

## Data availability

The [frozen original measured-photo release](https://github.com/zuizui0223/fcp/releases/tag/fcp-all4730-original-method-actual-colour-results-20261017), [combined Supporting Information](climate_colour_20261208/Supporting_Information_Combined.md) and [integrated evidence register](../docs/FCP_INTEGRATED_EVIDENCE_REGISTER_20261201.md) retain the source, methods, estimator-specific supports and numerical receipts. The temporal recurrence, climate projection and block-deletion receipts are copied byte-for-byte from the verified analysis branches. Figure 2 is generated by `node manuscripts/climate_colour_20261208/render_temporal_recurrence.cjs`; Figures 3–4 are generated by the existing `node manuscripts/climate_colour_20261201/render_integrated_figures.cjs` (original filenames retained). Each renderer accepts `--check` for exact reproduction. Original Figures 1 and 5 retain their source data and image attributions. The [review evidence manifest](climate_colour_20261208/reviewer_evidence_manifest.json) identifies nine original result archives, their SHA256 digests and source runs. The [independent output-aggregation audit](../docs/FCP_DECEMBER_EVIDENCE_ARCHIVE_20261210.md) records the verification scope and immutable analysis references. Exact copies of the archives have been collected for reviewer verification; a permanent public deposit of the complete supporting data and code still requires author confirmation. Third-party raw data and photographs remain subject to their original licences. WorldClim restricts redistribution of its rasters without prior permission; the final deposit should identify the official source and exact file digests rather than republish restricted rasters unless permission has been secured. The archived source links are not a blanket licence to redistribute all inputs.

## References

Dalrymple RL, Kemp DJ, Flores-Moreno H, Laffan SW, White TE, Hemmings FA, Moles AT. 2020. Macroecological patterns in flower colour are shaped by both biotic and abiotic factors. *New Phytologist* **228**: 1972–1985. https://doi.org/10.1111/nph.16737

Dellinger AS, Meier L, Smith S, Sinnott-Armstrong M. 2026. Does the abiotic environment influence the distribution of flower and fruit colors? *American Journal of Botany* **113**: e70044. https://doi.org/10.1002/ajb2.70044

Dorey JB, Fischer EE, Chesshire PR, Nava-Bolaños A, O'Reilly RL, Bossert S, Collins SM, Lichtenberg EM, Tucker EM, Smith-Pardo A et al. 2023. A globally synthesised and flagged bee occurrence dataset and cleaning workflow. *Scientific Data* **10**: 747. https://doi.org/10.1038/s41597-023-02626-w

Fick SE, Hijmans RJ. 2017. WorldClim 2: new 1-km spatial resolution climate surfaces for global land areas. *International Journal of Climatology* **37**: 4302–4315. https://doi.org/10.1002/joc.5086

Gigord LDB, Macnair MR, Smithson A. 2001. Negative frequency-dependent selection maintains a dramatic flower color polymorphism in the rewardless orchid *Dactylorhiza sambucina* (L.) Soò. *Proceedings of the National Academy of Sciences USA* **98**: 6253–6255. https://doi.org/10.1073/pnas.111162598

Grossenbacher DL, Lo MS, Waddington ME, O'Dell R, Kay KM. 2026. Soil and climate contribute to maintenance of a flower color polymorphism. *American Journal of Botany* **113**: e70018. https://doi.org/10.1002/ajb2.70018

Hopkins R, Rausher MD. 2012. Pollinator-mediated selection on flower color allele drives reinforcement. *Science* **335**: 1090–1092. https://doi.org/10.1126/science.1215198

Jin Y, Qian H. 2022. V.PhyloMaker2: an updated and enlarged R package that can generate very large phylogenies for vascular plants. *Plant Diversity* **44**: 335–339. https://doi.org/10.1016/j.pld.2022.05.005

Koski MH, Galloway LF. 2020. Geographic variation in floral color and reflectance correlates with temperature and colonization history. *Frontiers in Plant Science* **11**: 991. https://doi.org/10.3389/fpls.2020.00991

Lacey EP. 2026. Temperature and the evolution of flower color: a review. *American Journal of Botany* **113**: e70106. https://doi.org/10.1002/ajb2.70106

Luong Y, Gasca-Herrera A, Misiewicz TM, Carter BE. 2023. A pipeline for the rapid collection of color data from photographs. *Applications in Plant Sciences* **11**: e11546. https://doi.org/10.1002/aps3.11546

Narbona E, Wang H, Ortiz PL, Arista M, Imbert E. 2018. Flower colour polymorphism in the Mediterranean Basin: occurrence, maintenance and implications for speciation. *Plant Biology* **20** (Suppl. 1): 8–20. https://doi.org/10.1111/plb.12575

Noori S, Hughes AC, Vasconcelos TNC, Ascher JS, Miller JT, Gaugel SM, Ostwald MM, Dorey JB, Gonzalez VH, Martins AC et al. 2026. A curated and integrated dataset for exploring global bee-plant interactions. *Scientific Data* **13**: 390. https://doi.org/10.1038/s41597-026-06970-5

Roberts DR, Bahn V, Ciuti S, Boyce MS, Elith J, Guillera-Arroita G, Hauenstein S, Lahoz-Monfort JJ, Schröder B, Thuiller W et al. 2017. Cross-validation strategies for data with temporal, spatial, hierarchical, or phylogenetic structure. *Ecography* **40**: 913–929. https://doi.org/10.1111/ecog.02881

Sapir Y, Gallagher MK, Senden E. 2021. What maintains flower colour variation within populations? *Trends in Ecology & Evolution* **36**: 507–519. https://doi.org/10.1016/j.tree.2021.01.011

Schemske DW, Bierzychudek P. 2007. Spatial differentiation for flower color in the desert annual *Linanthus parryae*: was Wright right? *Evolution* **61**: 2528–2543. https://doi.org/10.1111/j.1558-5646.2007.00219.x

Streisfeld MA, Young WN, Sobel JM. 2013. Divergent selection drives genetic differentiation in an R2R3-MYB transcription factor that contributes to incipient speciation in *Mimulus aurantiacus*. *PLoS Genetics* **9**: e1003385. https://doi.org/10.1371/journal.pgen.1003385

Sullivan CN, Koski MH. 2021. The effects of climate change on floral anthocyanin polymorphisms. *Proceedings of the Royal Society B* **288**: 20202693. https://doi.org/10.1098/rspb.2020.2693

Surmacz B. 2023. Spatial patterns of flower colour variation in native and introduced ranges of Convolvulus arvensis (Convolvulaceae) revealed by citizen-science data and machine learning. *Plant Biology* **25**: 681–686. https://doi.org/10.1111/plb.13537

Turelli M, Schemske DW, Bierzychudek P. 2001. Stable two-allele polymorphisms maintained by fluctuating fitnesses and seed banks: protecting the blues in *Linanthus parryae*. *Evolution* **55**: 1283–1298. https://doi.org/10.1111/j.0014-3820.2001.tb00651.x

Warren J, Mackenzie S. 2001. Why are all colour combinations not equally represented as flower-colour polymorphisms? *New Phytologist* **151**: 237–241. https://doi.org/10.1046/j.1469-8137.2001.00159.x

Xiong Y, Varadarajan B, Wu L, Xiang X, Xiao F, Zhu C, Dai X, Wang D, Sun F, Iandola F et al. 2024. EfficientSAM: leveraged masked image pretraining for efficient segment anything. *Proceedings of the IEEE/CVF Conference on Computer Vision and Pattern Recognition*: 16111–16121. https://openaccess.thecvf.com/content/CVPR2024/html/Xiong_EfficientSAM_Leveraged_Masked_Image_Pretraining_for_Efficient_Segment_Anything_CVPR_2024_paper.html

## Supporting Information

[Combined Supporting Information](climate_colour_20261208/Supporting_Information_Combined.md) contains the original analyses and December extensions, with full legends and methods. The original [SI source](climate_colour/Supporting_Information.md) and [December source](climate_colour_20261208/Supporting_Information_December.md) are retained for reproducibility.

**Fig. S1.** White-axis direction across the original acquisition cohorts.

**Fig. S2.** Geographic depletion of categorical colour mismatch.

**Fig. S3.** Climate-associated colour shifts and cohort sensitivities.

**Fig. S4.** Species-level thermal coefficients and observer agreement.

**Fig. S5.** Observed white-category frequencies in repeated-colour species.

**Table S1.** Source photograph identities, measurements and attributions.

**Table S2.** Full species registry and original climate coefficients.

**Table S3.** Paired climate-axis alignment contrasts.

**Table S4.** Distance-matched environmental contrasts.

**Table S5.** Soil contrasts after climate adjustment.

**Table S6.** White-category frequency and observer-thinning summaries.

**Table S7.** Temperature association with classification success.

**Table S8.** Repeated local photographic colour observations.

**Table S9.** Paired thermal estimates with and without soil adjustment.

**Table S10.** Common species support for geographic and thermal estimates.

**Table S11.** Exploratory blinded organ-comparability audit.

**Table S12.** Geographic block-deletion sensitivity of temporal recurrence.

**Methods S1–S2, S5, S7–S11.** Source measurement, climate estimation, distance-matched contrasts, temporal recurrence, geographic leverage, climate projection and predictive methods.

**Results S3, S6, S12–S15 and accompanying notes.** Original and December supporting outcomes, including ecological and measurement-comparability analyses.

## Figures

![Range-wide and local colour observations and paired species estimates](climate_colour/Figure_1_range_local.png)

**Figure 1. Geographic organization and the thermal colour tendency.** (a) Range-wide recurrence and local sampling opportunity are separate, overlapping screens of the original 4,475-species register. The former requires five or more photographs in each of two or more coarse categories (2,400 species); the latter requires a pair from different observers within 5 km in the same month and year (840 species). Of the 840, 325 had at least one pair with different labels; among the 415 overlapping locally eligible species with repeated categories, 228 had a contrasting pair. These are photographic appearances, not verified morphs or breeding populations. (b) Both estimates use the same 1,070 repeated-category species: the difference between range-wide and within-50-km mismatch, and the conditional white-palette association per within-species standardized thermal-index unit. Points are species-equal means; bars are 95% whole-genus bootstrap intervals (5,000 draws; original Table S10). The two estimands have different units.

![Cross-era geographic colour alignment, species-level signs, block deletion ranges and residual climate components](climate_colour_20261208/Figure_2_temporal_recurrence.svg)

**Figure 2. Geographic colour contrasts recur across separate observed years.** (a) Species-equal half-dot products of early and late colour displacements between matched 100-km cells in the same calendar month (1,332 species, 680 genera); points are means and bars are approximate family-of-two genus-bootstrap intervals (4,999 draws). (b) Numbers of species with negative, zero or positive cross-products for the same two colour representations. (c) Minimum and maximum re-estimated means after omission of one occupied 2,000-km block (48 deletions) or one 500-km block (192 deletions); 4 = four-category, 9 = nine-palette. These ranges are not confidence intervals. (d) Joint thermal and moisture cross-product component after linear-geography adjustment in the restricted 115-species, 92-genus panel; points and bars are means and family-of-two intervals. Values in a, c and d are multiplied by 100. The outcomes share the original photo source, and panel d is not a direct comparison on the full parent sample.

![Climate partition, conditional pair-distance associations, and spatial contrast components](climate_colour_20261201/Figure_2_climate_organization.svg)

**Figure 3. Thermal and moisture associations with spatial colour organization.** (a) Exact-name PGLS on 780 species/455 genera matched across radii, with both climate partitions included, and coefficients per original parent predictor SD. (b) Mean within-species dissimilarity coefficients in 2,039 species/902 genera, conditional on geographic distance and seasonal separation, per within-species paired-climate-distance SD. T − M is the paired coefficient contrast, not a difference in statistical significance. (c,d) Observed range-wide minus within-250-km colour contrast, temperature-associated and moisture-associated signed fitted components, and the remaining contrast for the same 1,640 species. All estimates are displayed multiplied by 100; four-category differences are percentage points, nine-palette outcomes are scaled squared Hellinger dissimilarities. Bars show approximate family-adjusted 95% intervals (eight coefficients in a, six in b, eight means jointly in c–d). PGLS intervals are model-based Wald intervals; b–d use whole-genus bootstrap intervals. The additive decomposition is descriptive, not a causal fraction or variance decomposition. The panels use overlapping but not identical species sets.

![Out-of-region prediction error and paired gains from climate predictors](climate_colour_20261201/Figure_3_regional_prediction.svg)

**Figure 4. Limited climatic transfer in geographically held-out regions.** All models use the same 1,853 species/848 genera and 59,023 climate-analog evaluation photographs. Focal-species training photographs are excluded within 250 km of test photographs. (a,b) Species-equal mean half-squared Euclidean losses for the season-only model, season plus XYZ geography, the species-specific climate model (including season and geography), and the model with shared climate coefficients estimated outside the focal genus (including season and geography). Smaller values indicate better prediction; these are descriptive means. (c,d) Paired loss reductions against geography/season or season-only baselines (reference loss minus climate-model loss), multiplied by 1,000. Positive values indicate improvement. (e,f) Magnified shared-model increment against season plus geography, multiplied by 1,000,000. Intervals in c–f are approximate 95% Bonferroni intervals from 3,999 genus resamples within each model analysis's four-contrast family. The shared-model intervals are conditional on fitted priors; other genera may include focal test regions. Neither climate model outperformed season-only prediction. The magnified panels are not independent tests.

![Original photographic examples and archived colour measurements](climate_colour/Figure_3_measurement.png)

**Figure 5. Measurement scope of the flower-region colour assay.** Bars give archived palette fractions within the retained region. (a,b) Photographs of *Viola lutea* show differing amounts of purple and yellow. (c) *Argemone albiflora* has visibly pale petals surrounding a yellow centre, but its region was classified as yellow/orange. (d) The *Cistus ladanifer* record failed the horizontal-flip colour-stability check and contributed no colour vector. Fitted masks are unavailable. The panels are examples, not an estimate of assay-wide error or organ-specific pigment measurements. Images reproduced at reduced display size, all CC BY: (a) [ade sills](https://www.inaturalist.org/photos/357540213), (b) [Martin Wood-Weatherill](https://www.inaturalist.org/photos/670131413), (c) [Linda Jo Conn](https://www.inaturalist.org/photos/664177506), (d) [Andre Hosper](https://www.inaturalist.org/photos/23342465). Original photo identifiers, credits and measurements are retained in Table S1.
