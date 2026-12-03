# Independent Wenzell et al. four-position colour and pigment comparison — results

Author source: Wenzell et al. (2025), *Nature Communications* 16:2721 (10.1038/s41467-025-57639-3). Public versioned spectral data (10.6084/m9.figshare.28287470.v1) and publisher source workbook authenticated in run 47206521480. The four lines are McY (13770), McR (CE10), MvY (MVYL) and MvR (MVBL). Five measured plants per line. See the source receipt and exact analysis result in results/fcp_wenzell_organ_mechanism_source_verified_20261204.json and results/fcp_wenzell_part_colour_mechanism_verified_20261204.json.

## Figshare-primary result
Run 47206990679 halted on an overstrict assumption that the publisher Figure S2 table exactly matches the Figshare keys. Corrective run 47207201361 succeeded after reporting the common and source-specific keys. All 75 common plant/part rows agree across sources (max absolute wavelength-value difference 4.45e-9); five McR throat rows occur only in the publisher table. Figshare-primary data were not changed.

| Species | Centre lobe | Lower side lobe | Upper side lobe | Throat | Mean lobe RMS |
|---|---:|---:|---:|---:|---:|
| M. cardinalis | 20.2622 | 20.1017 | 20.1044 | not estimable | 20.1561 |
| M. verbenaceus | 17.9666 | 18.1389 | 17.5215 | 14.4667 | 17.8757 |

RMS across the 31 visible wavelengths of the yellow-minus-red mean reflectance spectra, in original reflectance units. For M. verbenaceus, throat minus mean lobe RMS = -3.40897, joint plant bootstrap percentile interval [-4.72950,-1.96202]; throat difference magnitude is 19.1% smaller. Five plants per line; interval conditional on these selected lines and plants, not independent evolutionary transitions. No FCP calibration or geographical comparison.

## Published compound data: quantitative descriptive comparison
Five individual samples per line in each of the publisher Figure 2A and 3A tables. Same-analyte yellow/red ratios for the two species respectively: violaxanthin 2.527/4.494, neoxanthin 1.915/1.917, mimulaxanthin 3.700/3.194. M. cardinalis cyanidin-glucoside-rhamnoside ratio 0.422 and pelargonidin-glucoside-rhamnoside 0.064. M. verbenaceus has different detected anthocyanin identities between the sampled lines; retain zero readings without arbitrary pseudocounts. These summaries quantify the authors' already reported pigment shifts. No new mechanism discovered merely by recalculating them. Whole-corolla pigment samples cannot establish tissue-specific concentration, pigment investment cost or fitness.

## Source-completion sensitivity
The publisher workbook contains 80 plant/part keys, including five McR throat keys absent from the Figshare table. The attempt to add those rows (run 47207590748, job 144615949592) halted on literal NA values. Therefore the presence of these keys is NOT evidence of additional measured spectra. The earlier description of the five rows as observed spectra was incorrect. Corrective diagnostic run 47207803845 audits each wavelength of those five rows, accepts only complete real spectra, never imputes missing values, and retains the unestimable Mc contrast if no complete measured throat rows remain. The same diagnostic also inventories the original whole-corolla regulator gene count panel. Do not represent counts as normalized expression or DE analysis. Figshare primary results remain unchanged.

This two-species mechanistic line comparison remains distinct from the one-species geographical lobe/throat result. The field geography generalization is not yet tested in another species. The primary FCP manuscript is unchanged.
