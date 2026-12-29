# Collective Information Scaling

Curve estimators and theoretical benchmarks for group-size effects in collective decisions. The R scripts fit scaling slopes and effective correlations. The Python script generates synthetic group-size curves, parameter sweeps, and worked examples.

## Theory calculations

Use Python 3.13 and run from the repository root.

```sh
python -m pip install -r requirements.txt
python src/python/theory_v2.py outputs/theory
```

The output directory contains example curves, parameter sweeps and summaries, identifiability examples, and calculations for averaging over different group-size ranges. The script needs no empirical inputs.

## Curve fitting in R

In R 4.5, run this example from the repository root. `N` is the group size, `n` is the number of binary decisions at each size, `k` is the number correct, and `m` is the number of response options. These counts are synthetic.

```r
source("src/R/cs_effectsizes.R")
source("src/R/cs_effectsizes_v2.R")

curve <- data.frame(
  N = c(1, 3, 5, 7, 9),
  n = rep(500L, 5),
  k = c(315L, 341L, 355L, 361L, 365L),
  m = 2L
)
fit <- fit_curve_cat2(curve, a_fixed = 0.63)
print(c(slope = fit$est, variance = fit$v_hat))
```

Supply `a_fixed` when member accuracy is measured independently. Use `form = "kish"` for the effective-correlation fit. For continuous outcomes, call `fit_curve_cont2()` with columns `N`, `n`, `err`, and `err_metric` (`mse`, `rmse`, or `mae`). The curve fitters use base R. The optional meta-analysis and calibration helpers use `metafor` and `clubSandwich`.

## License and AI disclosure

The software uses the MIT license. See [LICENSE](LICENSE).

The authors report using Anthropic Claude to assist with code writing and verification. OpenAI Codex assisted the documentation and preparation of this release.
