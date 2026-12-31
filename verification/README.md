# Group-size curve synthesis

Version 0.1.0 recomputes the study-level meta-analysis from fitted curve estimates. It requires Node.js 20 or later and uses only built-in modules.

## Input

Use `03_supplementary_data/results/analysis/curve_estimates.csv` in the study's supplementary data. The table contains 56 curve records, of which 55 are eligible for the primary analysis across ten sources. This derived input is supplied separately for peer review.

The exact CSV used for verification has SHA-256 digest
`84fc01e3d6e76b7570ac59941c7a7bcf142f67bdc6438f9f22d99c76fbcb5d84`.

The verifier reads the estimates and variances directly. The R curve fitters in this repository apply a different log-bias correction for mean absolute error than the fitters that generated this table. Refitting these outcomes can change the last digits of the aggregate estimates.

## Run

From the repository root, substitute the path to the input file in the following command.

```sh
node verification/synthesis.cjs path/to/curve_estimates.csv > estimates.json
```

The first record in `all` gives the primary slope (approximately −0.417907) and 95% confidence interval (−0.604398 to −0.231416). The code profiles the restricted likelihood first within sources and then across sources. The primary interval uses the Knapp–Hartung adjustment with nine degrees of freedom. The prediction interval also includes between-source variance.

The other records vary the anchor, size range, correlation boundary and source grouping. They include a leave-one-source-out analysis. The separate `nested` record is an intercept-only approximation using a block covariance target. Its standard error can differ from the package-specific CR2 result in the accompanying R analysis.

## Data sources and availability

The study uses [Zheng et al.'s benchmark](https://zhydhkcws.github.io/crowd_truth_inference/datasets.zip), published observations from [Wolf et al.](https://doi.org/10.1371/journal.pone.0134269), [Santos et al.](https://doi.org/10.1371/journal.pone.0147497) and [Szopek et al.](https://doi.org/10.1371/journal.pone.0076250), and figure values from preprints by [Navajas et al.](https://arxiv.org/abs/1703.00045v3), [Atasoy Bingöl et al.](https://arxiv.org/abs/2512.23431v1) and [Siemensma and Haghighat](https://arxiv.org/abs/2412.14646v1). These third-party data and figures are not redistributed in this repository.

Only the derived CSV is needed here. Source extraction, curve fitting and generation of the study figures are outside the scope of this module.

## License

[MIT](LICENSE)
