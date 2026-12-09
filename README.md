
<!-- README.md is generated from README.Rmd. Please edit that file -->

# accmeta <img src="man/figures/logo.png" align="right" height="139" alt="accmeta hex logo" />

<!-- badges: start -->

[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)[![R-CMD-check](https://github.com/giuseppealfonzetti/accmeta/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/giuseppealfonzetti/accmeta/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

Penalised estimation of meta-analysis models for diagnostic accuracy, in
terms of sensitivity and specificity (bivariate model) or sensitivity,
specificity and prevalence (trivariate model), combining cohort and
case-control studies. Three estimators are available: a linear mixed
model (LMM) using a within-study normal approximation, the generalized
linear mixed model (GLMM), and an iterative bootstrap (IB) that corrects
the bias of the LMM by simulating from the GLMM. All are fitted through
`fit_meta_model()`, with the estimator’s options set by `set_control()`.
IB fits come with a covariance matrix and Wald or basic confidence
intervals, built from a simulated Jacobian of the TGLMM score.

## Installation

You can install the package via `{pak}`or `{remotes}`

``` r
pak::pak("giuseppealfonzetti/accmeta")
remotes::install_github("giuseppealfonzetti/accmeta")
```

## Example

Setup true parameter value

``` r
library(accmeta)

th <- c(2.94, -2.2, -0.4, 0.0953, 0.4, -0.5108, 0.3, 0.2, -0.6931)
theta2list(th)
#> $MU
#>   eta    xi gamma 
#>  2.94 -2.20 -0.40 
#> 
#> $SIGMA
#>             eta        xi     gamma
#> eta   1.2099754 0.4399955 0.3299966
#> xi    0.4399955 0.5200184 0.2400031
#> gamma 0.3299966 0.2400031 0.3800236
min(eigen(theta2list(th)$SIGMA)$values)
#> [1] 0.2000188
```

Simulate data from true model

``` r
set.seed(1)
x <- sim_data(15, th, sample(40:200, 15, TRUE))
head(x)
#>      n11 n10 n01 n00
#> [1,]  18   9   4  76
#> [2,]  39   6   2 121
#> [3,]  20   7   0  55
#> [4,]  30   1   3  19
#> [5,]  44   4   1  41
#> [6,]  33   7   7  77
```

Counts go in through `set_meta_data()`, which checks them and computes
the summaries the models need.

``` r
d <- set_meta_data(x)
#> empty cell in studies 3, 7, 10, 13: 'est' and 'wvar' are infinite. Rebuild with CC > 0 if needed.
d
#> <accmeta_data> 15 studies, continuity correction 0 
#>               SE        SP      PREV   n
#> min    0.7272727 0.7500000 0.0738255  46
#> median 0.9516129 0.9111111 0.4166667 112
#> max    1.0000000 0.9722222 0.6814159 168
```

A continuity correction is needed by the approximate model whenever a
cell is empty. You can use the CC argument:

``` r
d_cc <- set_meta_data(x, CC = 0.5)
d_cc
#> <accmeta_data> 15 studies, continuity correction 0.5 
#>               SE        SP      PREV   n
#> min    0.7083333 0.7456140 0.0794702  46
#> median 0.9444444 0.9021739 0.4193548 112
#> max    0.9893617 0.9594595 0.6782609 168
```

Now we can fit the models. Note that the TGLMM can be directly fitted on
the original data.

``` r
tlmm <- fit_meta_model(d_cc, MODEL = "trivariate", ESTIMATOR = "lmm")
tglmm <- fit_meta_model(d, MODEL = "trivariate", ESTIMATOR = "glmm")
ib <- fit_meta_model(d_cc, MODEL = "trivariate", ESTIMATOR = "ib")
ib
#> <accmeta_ib> 13 iterations, stopped on converged 
#>    SE    SP  PREV 
#> 0.941 0.904 0.380
```

`coef()` extract estimated parameters:

``` r
coef(tlmm)
#> $MU
#>        eta         xi      gamma 
#>  2.4407248 -2.0611864 -0.4659761 
#> 
#> $SIGMA
#>             eta        xi     gamma
#> eta   0.5203300 0.2428441 0.4872421
#> xi    0.2428441 0.2941664 0.2370193
#> gamma 0.4872421 0.2370193 0.5966924
coef(tglmm)
#> $MU
#>        eta         xi      gamma 
#>  2.8735389 -2.2437703 -0.4812437 
#> 
#> $SIGMA
#>             eta        xi     gamma
#> eta   0.8528528 0.3144389 0.5883872
#> xi    0.3144389 0.3713802 0.1849338
#> gamma 0.5883872 0.1849338 0.6532612
coef(ib)
#> $MU
#>       eta        xi     gamma 
#>  2.767491 -2.238352 -0.489474 
#> 
#> $SIGMA
#>             eta        xi     gamma
#> eta   0.7216418 0.3422498 0.6110238
#> xi    0.3422498 0.4498147 0.2468259
#> gamma 0.6110238 0.2468259 0.7043490
```

All models are estimated, by default, with the recommended Wishart
prior, whose `DEGREES = NULL` means $p + 2$ for $p$ random effects. You
can change it via

``` r
tglmm_mle <- fit_meta_model(
  d,
  MODEL = "trivariate",
  ESTIMATOR = "glmm",
  PRIOR = set_prior(DEGREES = 4, SCALE = Inf)
)
coef(tglmm_mle)
#> $MU
#>        eta         xi      gamma 
#>  2.8031210 -2.2304939 -0.4804977 
#> 
#> $SIGMA
#>             eta        xi     gamma
#> eta   0.6191482 0.2841822 0.5459757
#> xi    0.2841822 0.3081583 0.1815984
#> gamma 0.5459757 0.1815984 0.5999210
min(eigen(coef(tglmm_mle)$SIGMA)$values)
#> [1] 0.03578619
min(eigen(coef(tglmm)$SIGMA)$values)
#> [1] 0.1285455
```

## Inference for the IB estimate

A `summary()` call on a fitted object warns about interval inference not
being available because of the Jacobian has not been computed yet.

``` r
summary(ib)
#> Estimates on the reporting scale
#>               Estimate 2.5 % 97.5 %
#> sensitivity      0.941    NA     NA
#> specificity      0.904    NA     NA
#> prevalence       0.380    NA     NA
#> sd_eta           0.849    NA     NA
#> sd_xi            0.671    NA     NA
#> sd_gamma         0.839    NA     NA
#> rho_eta_xi       0.601    NA     NA
#> rho_eta_gamma    0.857    NA     NA
#> rho_xi_gamma     0.439    NA     NA
#> Intervals unavailable: No Jacobian in the fit: use fit_ib(VCOV = TRUE) or update(fit, VCOV = TRUE).
```

With `VCOV = TRUE` in `fit_meta_model()`, the IB also computes the
Jacobian at the estimate. `NCORES` spreads both the simulated fits of
each iteration and the Jacobian draws for parallel computations

``` r
ib <- fit_meta_model(
  d_cc,
  MODEL = "trivariate",
  ESTIMATOR = "ib",
  CONTROL = set_control("ib", NCORES = 4),
  VCOV = TRUE
)
```

`update(ib, VCOV = TRUE)` adds the Jacobian to an existing fit, using
the fit’s `CONTROL`. `vcov()` is computed on the working coordinates of
the IB. However, `confint()` can map intervals on the natural and
reporting scales

``` r
sqrt(diag(vcov(ib)))
#>       mu_eta        mu_xi     mu_gamma   log_sd_eta    log_sd_xi log_sd_gamma 
#>    0.2994012    0.2132412    0.2230208    0.3766134    0.3377043    0.2262472 
#>      z_rho12      z_rho13    z_rho23_1 
#>    0.6588853    0.8761187    1.3124542
confint(ib)
#>                   2.5 %      97.5 %
#> mu_eta        2.1730228  3.34665373
#> mu_xi        -2.6459458 -1.81005582
#> mu_gamma     -0.9212576 -0.04703203
#> log_sd_eta   -0.9307114  0.54558600
#> log_sd_xi    -1.1080275  0.21574899
#> log_sd_gamma -0.6282998  0.25857287
#> z_rho12      -0.5142852  2.06849763
#> z_rho13      -0.4062657  3.02805648
#> z_rho23_1    -2.8952539  2.24947219
confint(ib, METHOD = "basic")
#>                    2.5 %      97.5 %
#> mu_eta        2.13725205  3.33763536
#> mu_xi        -2.63693755 -1.80229542
#> mu_gamma     -0.90446121 -0.06464601
#> log_sd_eta   -0.88209132  0.59439153
#> log_sd_xi    -1.04223906  0.29682027
#> log_sd_gamma -0.57384036  0.31165395
#> z_rho12      -0.36359406  2.16328989
#> z_rho13      -0.09497695  3.11619209
#> z_rho23_1    -3.26635299  1.60501379
```

Intervals mapped onto the natural scale via

``` r
confint(ib, SCALE = "natural")
#>                    2.5 %      97.5 %
#> mu_eta         2.1730228  3.34665373
#> mu_xi         -2.6459458 -1.81005582
#> mu_gamma      -0.9212576 -0.04703203
#> sd_eta         0.3942731  1.72561930
#> sd_xi          0.3302097  1.24079089
#> sd_gamma       0.5334981  1.29508053
#> rho_eta_xi    -0.4732773  0.96856058
#> rho_eta_gamma -0.3852974  0.99532397
#> rho_xi_gamma  -0.3247663  0.85932161
```

Intervals mapped onto the reporting scale via

``` r
confint(ib, SCALE = "reporting")
#>                    2.5 %    97.5 %
#> sensitivity    0.8978007 0.9659951
#> specificity    0.8593686 0.9337607
#> prevalence     0.2847017 0.4882442
#> sd_eta         0.3942731 1.7256193
#> sd_xi          0.3302097 1.2407909
#> sd_gamma       0.5334981 1.2950805
#> rho_eta_xi    -0.4732773 0.9685606
#> rho_eta_gamma -0.3852974 0.9953240
#> rho_xi_gamma  -0.3247663 0.8593216
```

## Visual diagnostics

``` r
plot(ib, WHICH="path")
```

<img src="man/figures/README-unnamed-chunk-6-1.png" alt="" width="100%" />

``` r
plot(ib, WHICH="convergence")
```

<img src="man/figures/README-unnamed-chunk-6-2.png" alt="" width="100%" />

## Summary ROC curve

`sroc()` returns the conditional SROC curve with 95% regions for the
mean (confidence), for a new study (prediction) and for the fitted
random effects.

``` r
s <- sroc(ib)
s$MEAN
#>        fpr         se 
#> 0.09726404 0.94046658
head(s$REGIONS)
#>       region       fpr        se
#> 1 confidence 0.1121856 0.9704792
#> 2 confidence 0.1137499 0.9704688
#> 3 confidence 0.1153154 0.9704374
#> 4 confidence 0.1168800 0.9703850
#> 5 confidence 0.1184415 0.9703116
#> 6 confidence 0.1199979 0.9702170
```

The `plot()` method is also available

``` r
plot(ib, WHICH = "sroc")
```

<img src="man/figures/README-sroc-plot-1.png" alt="" width="100%" />
