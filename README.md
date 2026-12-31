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

## Synthesis of fitted curves

The [verification module](verification/README.md) pools estimates from a 56-row study table. It uses Node.js 20 or later and reports the primary 55-curve estimate and sensitivity analyses. The R example above is independent of this calculation.

## Data sources and availability

The theory examples generate their own inputs. The synthesis requires the derived table supplied separately with the study materials. Its [input specification](verification/README.md#input) identifies the exact version and the underlying public sources. Third-party labels and images are not redistributed in this repository. Large derived tables and simulation outputs are distributed separately from this software.

## Licence

The software is released under the MIT Licence. See [LICENSE](LICENSE). The verification module has its own [MIT notice](verification/LICENSE).
