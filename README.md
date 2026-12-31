# qrMixed

**Likelihood-based quantile regression for linear and nonlinear mixed-effects models**

`qrMixed` fits parametric quantile regression models to longitudinal and clustered data. The errors follow the zero-quantile generalized hyperbolic (Z-GH) family, which contains the asymmetric Laplace distribution (ALD) and adds smooth, heavier-tailed alternatives that can be compared by likelihood.

<!-- fig: hero 9 3.6 -->
<picture>
  <source media="(prefers-color-scheme: dark)" srcset="readme/figures/hero-dark.png">
  <img alt="Soybean plots: observed growth and fitted conditional quantile curves" src="readme/figures/hero.png">
</picture>

*Soybean growth: observed weights and fitted quantile curves (p = 0.10, 0.50, 0.90) for three plots.*

**What you can do**

- Fit linear (`qr_lmm()`) and nonlinear (`qr_nlmm()`) models at one or several quantile levels in a single call.
- Choose among six error families and four random-effects covariance structures, and compare them by log-likelihood, AIC, and BIC.
- Use the extractors you know from `nlme`, `lme4`, and `lqmm`: `fixef()`, `ranef()`, `VarCorr()`, `intervals()`, `predint()`, `ACF()`, `simulate()`, and more.
- Check the fit with simulated envelopes, influence diagnostics, subject-level curves, and complete convergence traces.

Estimation uses a stochastic approximation EM (SAEM) algorithm written in C99. Only packages shipped with R are required.

## Contents

1. [Installation](#installation)
2. [Quick start](#quick-start)
3. [The Z-GH error family](#the-z-gh-error-family)
4. [Linear models: Cholesterol data](#linear-models-cholesterol-data)
5. [Nonlinear models: Soybean data](#nonlinear-models-soybean-data)
6. [Comparing families and covariance structures](#comparing-families-and-covariance-structures)
7. [Diagnostics](#diagnostics)
8. [Function reference](#function-reference)
9. [Practical notes](#practical-notes)
10. [Citation](#citation)

## Installation

<!-- skip -->
```r
# install.packages("remotes")
remotes::install_github("chedgala/qrMixed")
```

The package contains C code, so installing from source needs a compiler (Rtools on Windows, Xcode command line tools on macOS). `ggplot2` is optional: plots use it when it is installed and base graphics otherwise. The examples below also need the data sets in `qrLMM` and `qrNLMM`:

<!-- skip -->
```r
install.packages(c("ggplot2", "nlme", "qrLMM", "qrNLMM"))
```

## Quick start

```r
library(qrMixed)

data("Cholesterol", package = "qrLMM")
chol <- transform(Cholesterol, y = cholst / 100, time = (year - 5) / 10)

set.seed(1)
fit <- qr_lmm(y ~ sex + age, random = ~ 1 + time | newid, data = chol,
              p = 0.50, family = "zvg", covariance = "pdSymm")
summary(fit)
```

<!-- output -->
```text
---------------------------------------------------
Z-GH Quantile LMM | family = ZVG | cov = pdSymm
---------------------------------------------------
Quantile p = 0.500 | Subjects = 200 | Observations = 1044

Fixed effects:
             Estimate Std. Error   CI 2.5%  CI 97.5% z value Pr(>|z|)
(Intercept)  1.498226   0.163162  1.178434  1.818018   9.182  < 2e-16 ***
sex         -0.061633   0.054509 -0.168469  0.045203  -1.131    0.258
age          0.018659   0.003405  0.011985  0.025333   5.480 4.26e-08 ***
---
Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

Scale: sigma = 0.2061 (SE = 0.0074)
Shape: nu    = 1.4329 (SE = 0.3819)

Random-effects covariance Psi:
            (Intercept)   time
(Intercept)      0.1518 0.0537
time             0.0537 0.1268

Random effects (first 6 subjects):
  (Intercept)    time
1      0.0286  0.2635
2      1.2314  0.6752
3      0.3491  0.0784
4     -0.1612 -0.0844
5     -0.7887  0.0178
6     -0.0223 -0.1867
... (194 more subjects; use ranef() for all)

logLik = -195.88 | AIC = 407.76 | BIC = 447.37 | npar = 8
Iterations = 876 / 2000 | Accept = 1.000 | Time = 17.96s
Convergence: TRUE (max rel. change = 2.30e-05 < tol = 1.0e-04)
```

SAEM is a stochastic algorithm: set a seed to reproduce a fit exactly. The last lines of the summary say whether the tolerance was met before `max.iter`; see the [practical notes](#practical-notes).

## The Z-GH error family

Each family is built so that the *p*-th quantile of the error is zero, that is, P(error ≤ 0) = *p*. The fitted curve is therefore the conditional *p*-th quantile of the response given the random effects.

| `family` | Distribution | Tails |
| :--- | :--- | :--- |
| `"ald"` | Asymmetric Laplace (no shape parameter) | Exponential |
| `"zvg"` | Variance-gamma (contains the ALD at `nu = 1`) | Semi-heavy |
| `"zghst"` | Generalized hyperbolic skew-*t* | Heavy (power law) |
| `"znig"` | Normal inverse Gaussian | Semi-heavy |
| `"zhd"` | Hyperbolic-dual | Semi-heavy |
| `"zgh_half"` | Generalized hyperbolic with index 1/2 | Semi-heavy |

The usual density, probability, quantile, and random generation functions are available:

```r
dzgh(c(-1, 0, 1), p = 0.25, family = "znig", nu = 1.5)
pzgh(0, p = 0.25, family = "znig", nu = 1.5)
qzgh(c(0.05, 0.25, 0.95), p = 0.25, family = "znig", nu = 1.5)

set.seed(1)
x <- rzgh(1e5, p = 0.25, family = "znig", nu = 1.5)
mean(x <= 0)
```

<!-- output -->
```text
[1] 0.074412 0.396473 0.330753
[1] 0.25
[1] -0.7944  0.0000  2.8766
[1] 0.25178
```

`plot_zgh()` draws the densities, the implicit robustness weights, or the influence functions:

<!-- fig: zgh_density 9 3.4 -->
```r
plot_zgh(p = c(0.10, 0.50, 0.90),
         families = c("normal", "ald", "zvg", "zghst", "znig"),
         type = "density")
```

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="readme/figures/zgh_density-dark.png">
  <img alt="Z-GH densities at three quantile levels" src="readme/figures/zgh_density.png">
</picture>

<!-- fig: zgh_weights 9 3.4 -->
```r
plot_zgh(p = c(0.10, 0.50, 0.90),
         families = c("normal", "ald", "zvg", "zghst", "znig"),
         type = "weights")
```

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="readme/figures/zgh_weights-dark.png">
  <img alt="Implicit weights at three quantile levels" src="readme/figures/zgh_weights.png">
</picture>

Observations with small weights have less influence on the fit. `vartheta_p()`, `zgh_weights()`, and `rgig()` give access to the underlying quantities.

## Linear models: Cholesterol data

The data contain repeated cholesterol measurements for 200 subjects. Start by looking at them:

<!-- fig: chol_profiles 9 4 -->
```r
plot_profiles(transform(chol, Sex = paste("sex =", sex)),
              y ~ year | newid, facet = "Sex", probs = c(0.10, 0.50, 0.90))
```

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="readme/figures/chol_profiles-dark.png">
  <img alt="Observed cholesterol profiles by sex" src="readme/figures/chol_profiles.png">
</picture>

### Extract results

The fit from the quick start behaves like other mixed-model objects in R:

```r
fixef(fit)
VarCorr(fit)
intervals(fit)
```

<!-- output -->
```text
(Intercept)         sex         age
   1.498226   -0.061633    0.018659
Random effects covariance (pdSymm):
            Variance Std.Dev.   Corr
(Intercept)   0.1518   0.3896
time          0.1268   0.3561 0.3870
Scale parameter (sigma): 0.2061
Approximate 95% confidence intervals (LMM, ZVG, pdSymm, p = 0.500)

Fixed effects:
              lower    est.  upper
(Intercept)  1.1784  1.4982 1.8180
sex         -0.1685 -0.0616 0.0452
age          0.0120  0.0187 0.0253

Random-effects covariance (pdSymm):
          lower   est.  upper
Psi[1,1] 0.1217 0.1518 0.1894
Psi[2,1] 0.0244 0.0537 0.0830
Psi[2,2] 0.0911 0.1268 0.1766

Scale and shape parameters (log-scale intervals):
       lower   est.  upper
sigma 0.1921 0.2061 0.2210
nu    0.8498 1.4329 2.4158
```

Other extractors:

<!-- hide -->
```r
confint(fit)                      # Wald intervals for the fixed effects
vcov(fit)                         # covariance matrix of the estimates
sigma(fit)                        # scale parameter
logLik(fit); AIC(fit); BIC(fit)
nobs(fit); ngrps(fit)             # observations and subjects
isSingular(fit)                   # is the random-effects covariance singular?
formula(fit); terms(fit)
getVarCov(fit, individuals = "1", type = "marginal")
head(coef(fit, level = 1))        # subject-specific coefficients
```

The methods also work through the generics of `nlme` and `lme4`, so the order in which packages are loaded does not matter:

```r
identical(nlme::ranef(fit), ranef(fit))
```

<!-- output -->
```text
[1] TRUE
```

### Random effects

`predint()` gives conditional prediction intervals for the random effects, and `plot_ranef()` displays them as a caterpillar plot. Subjects whose interval excludes zero are highlighted.

```r
head(ranef(fit), 3)
print(predint(fit, level = 0.95), n = 4)
```

<!-- output -->
```text
  (Intercept)     time
1    0.028645 0.263461
2    1.231441 0.675218
3    0.349097 0.078402
Analytical Random-Effects Prediction Intervals (level = 95%)
 id      effect estimate     se   lower  upper
  1 (Intercept)   0.0286 0.0677 -0.1040 0.1612
  2 (Intercept)   1.2314 0.0739  1.0865 1.3764
  3 (Intercept)   0.3491 0.0638  0.2241 0.4740
  4 (Intercept)  -0.1612 0.1133 -0.3834 0.0609
... (396 more rows)
```

<!-- fig: chol_caterpillar 9 5 -->
```r
plot_ranef(fit)
```

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="readme/figures/chol_caterpillar-dark.png">
  <img alt="Caterpillar plot of the predicted random effects" src="readme/figures/chol_caterpillar.png">
</picture>

`ranef(fit, condVar = TRUE)` stores the conditional covariance matrices in the attribute `"postVar"`, and `ranef(fit, augFrame = TRUE)` appends the subject-level covariates.

### Fitted values, prediction, and simulation

As in `nlme`, `level = 0` refers to the population curve and `level = 1` to the subject-specific curve:

```r
new <- data.frame(sex = c(0, 1), age = 40, time = 0.5, newid = "1")
predict(fit, newdata = new, level = 0)
predict(fit, newdata = new, level = 1)
```

<!-- output -->
```text
[1] 2.2446 2.1830
[1] 2.4050 2.3433
```

<!-- hide -->
```r
fitted(fit, level = 0)
residuals(fit, type = "pearson")        # also "raw" and "quantile"
simulate(fit, nsim = 2, seed = 7)       # new responses from the fitted model
update(fit, p = 0.75)                   # refit with a different setting
```

### Several quantiles at once

Pass a vector to `p`:

```r
set.seed(1)
fits <- qr_lmm(y ~ sex + age, random = ~ 1 + time | newid, data = chol,
               p = c(0.10, 0.25, 0.50, 0.75, 0.90), family = "zvg",
               covariance = "pdSymm", verbose = FALSE)
round(coef(fits), 3)
```

<!-- output -->
```text
       (Intercept)    sex   age
p=0.10       1.258 -0.061 0.018
p=0.25       1.388 -0.058 0.018
p=0.50       1.501 -0.061 0.019
p=0.75       1.619 -0.067 0.019
p=0.90       1.740 -0.068 0.019
```

<!-- fig: chol_quantiles 9 3.6 -->
```r
plot(fits, type = "profiles")
```

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="readme/figures/chol_quantiles-dark.png">
  <img alt="Fixed effects across quantile levels with 95% Wald bands" src="readme/figures/chol_quantiles.png">
</picture>

Quantile levels are fitted separately, so the fitted curves can cross. Check it, and look at the quantiles of the response once the random effects are integrated out:

```r
check_crossing(fits)$has_crossing
set.seed(1)
head(marginal_quantiles(fit, probs = c(0.10, 0.50, 0.90), B = 1000), 3)
```

<!-- output -->
```text
[1] FALSE
  conditional  q0.10  q0.50  q0.90
1      2.0337 1.5069 2.0581 2.5795
2      2.0337 1.4846 2.0511 2.5843
3      2.0337 1.4691 2.0373 2.5990
```

### Bootstrap

`boot_qrMixed()` offers a parametric bootstrap and a cluster bootstrap that resamples whole subjects. It reports how many refits were completed and how many converged. Use many more replicates in practice (for example, `B = 500`). By default each refit may use as many iterations as the original fit; `max.iter` shortens them:

```r
bt <- boot_qrMixed(fit, B = 20, type = "cluster", max.iter = 500,
                   seed = 1, verbose = FALSE)
summary(bt)
```

<!-- output -->
```text
Bootstrap Summary (cluster, LMM, ZVG, p = 0.500, 95% CI)
Replicates: 20 of 20 completed, 5 converged
  (all completed replicates are used; the others reached max.iter)

              Estimate       Bias    Boot SE     CI low CI high Pr(>|z|)
(Intercept)  1.4982258  0.0306350  0.1696593  1.2357077   1.769  < 2e-16 ***
sex         -0.0616328  0.0072937  0.0521865 -0.1462150   0.033   0.2376
age          0.0186592 -0.0009104  0.0043570  0.0109975   0.025 1.85e-05 ***
sigma        0.2060537 -0.0018099  0.0058648  0.1962974   0.216  < 2e-16 ***
nu           1.4328504  0.1664791  0.7344906  1.0000000   3.333   0.0511 .
---
Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

## Nonlinear models: Soybean data

The data contain the average leaf weight per plant of two soybean genotypes, measured over time in 48 plots. We use a logistic growth curve with three random effects per plot and a genotype effect on the asymptote:

```r
data("Soybean", package = "qrNLMM")
genotype <- matrix(as.numeric(Soybean$Variety == "P"), ncol = 1)

growth <- nlmm_logistic(covar = TRUE, q = 3)
growth
```

<!-- output -->
```text
expression((fixed[1] + fixed[4] * covar[1] + random[1])/(1 +
    exp(-(x - (fixed[2] + random[2]))/(fixed[3] + random[3]))))
```

`x` is the predictor, `fixed[j]` and `random[r]` are the parameters, and `covar[l]` are covariates. Any R expression written this way can be used; its derivatives are obtained automatically. `nlmm_biexp()` and `nlmm_asymp()` give two more templates.

The shape parameter `nu` is estimated on a grid. For these data the default grid is too short, so we extend it toward zero:

```r
nu_grid <- exp(seq(log(0.001), log(40), length.out = 25))

set.seed(1)
soy <- qr_nlmm(y = Soybean$weight, x = Soybean$Time, groups = Soybean$Plot,
               initial = c(17, 55, 8.5, 3), exprNL = growth, covar = genotype,
               p = c(0.10, 0.50, 0.90), family = "znig", nu.grid = nu_grid,
               verbose = FALSE)
soy_med <- soy[["p=0.50"]]
summary(soy_med)
```

<!-- output -->
```text
---------------------------------------------------
Z-GH Quantile NLMM | family = ZNIG | cov = pdSymm
---------------------------------------------------
Quantile p = 0.500 | Subjects = 48 | Observations = 412

Fixed effects:
      Estimate Std. Error CI 2.5% CI 97.5% z value Pr(>|z|)
beta1  17.2670     0.8968 15.5092  19.0247  19.254  < 2e-16 ***
beta2  55.2677     0.7328 53.8314  56.7041  75.415  < 2e-16 ***
beta3   8.4401     0.2013  8.0455   8.8347  41.927  < 2e-16 ***
beta4   4.0540     1.3312  1.4450   6.6630   3.045  0.00232 **
---
Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

Scale: sigma = 1.8132 (SE = 1.8114)
Shape: nu    = 0.0062 (SE = 0.0128)

Random-effects covariance Psi:
        b1      b2     b3
b1 20.8869 12.5649 3.0038
b2 12.5649 17.0991 3.6343
b3  3.0038  3.6343 1.0026

Random effects (first 6 subjects):
            b1     b2     b3
1988F1  2.2150 0.5255 0.4413
1988F2  3.1707 2.2697 0.3235
1988F3  7.5577 2.9847 0.5012
1988F4 -0.0935 1.1418 0.0192
1988F5  8.6076 5.0941 1.1572
1988F6  5.4845 3.9072 0.7292
... (42 more subjects; use ranef() for all)

logLik = -532.56 | AIC = 1089.13 | BIC = 1137.38 | npar = 12
Iterations = 833 / 2000 | Accept = 0.907 | Time = 20.44s
Convergence: TRUE (max rel. change = 1.61e-04 < tol = 2.0e-04)
```

Here `beta1` is the asymptote for genotype F, `beta2` the time at which half of it is reached, `beta3` the growth scale, and `beta4` the difference in asymptote for genotype P.

<!-- fig: soy_subjects 9 5.6 -->
```r
plot(soy, type = "subjects", n.subjects = 6)
```

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="readme/figures/soy_subjects-dark.png">
  <img alt="Fitted quantile curves for six soybean plots" src="readme/figures/soy_subjects.png">
</picture>

There is also a formula interface. This example uses two random effects:

<!-- hide -->
```r
set.seed(1)
soy_q2 <- qr_nlmm(
  weight ~ (fixed[1] + random[1]) / (1 + exp(-(x - fixed[2] - random[2]) / fixed[3])),
  data = Soybean, groups = "Plot", x_var = "Time",
  initial = c(18, 55, 8.5), p = 0.50, family = "znig", nu.grid = nu_grid
)
predict(soy_q2, newdata = data.frame(Time = c(30, 60), Plot = "1988F1"), level = 1)
```

## Comparing families and covariance structures

`compare_families()` fits several error families to the same data:

```r
set.seed(1)
cmp <- compare_families(y ~ sex + age, random = ~ 1 + time | newid,
                        data = chol, p = 0.50,
                        families = c("ald", "zvg", "zghst", "znig"))
cmp
```

<!-- output -->
```text
Z-GH Quantile LMM - Error Family Comparison (p = 0.50)
--------------------------------------------------------------
 Family df  logLik    AIC    BIC    nu LRT_vs_ALD p_value delta_AIC
    ZVG  8 -195.77 407.54 447.15 1.460      2.248   0.134     0.000
    ALD  7 -196.89 407.79 442.44 1.000         NA      NA     0.248
   ZNIG  8 -196.56 409.11 448.72 1.082         NA      NA     1.573
  ZGHST  8 -197.20 410.41 450.01 5.209         NA      NA     2.866
```

Differences of one or two units in AIC are not decisive: the log-likelihood is itself computed by simulation. Plotting the object shows the residual envelopes side by side:

<!-- fig: chol_families 9 6 -->
```r
set.seed(1)
plot(cmp, B = 100)
```

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="readme/figures/chol_families-dark.png">
  <img alt="Residual envelopes for four error families" src="readme/figures/chol_families.png">
</picture>

Four structures are available for the covariance matrix of the *q* random effects:

| `covariance` | Structure | Parameters |
| :--- | :--- | :--- |
| `"pdSymm"` | Unstructured | *q*(*q* + 1)/2 |
| `"pdDiag"` | Diagonal | *q* |
| `"pdCompSymm"` | Compound symmetry | 2 |
| `"pdIdent"` | Multiple of the identity | 1 |

```r
set.seed(1)
cov_cmp <- compare_covariances(fit)
cov_cmp
anova(cov_cmp$fits$pdDiag, cov_cmp$fits$pdSymm)
```

<!-- output -->
```text
Z-GH Quantile LMM - Covariance Structure Comparison (p = 0.50)
--------------------------------------------------------------
  Structure df  logLik    AIC    BIC    nu delta_BIC
 pdCompSymm  7 -196.30 406.60 441.25 1.420     0.000
    pdIdent  6 -201.37 414.75 444.45 1.420     3.197
     pdSymm  8 -195.88 407.76 447.37 1.433     6.112
     pdDiag  7 -200.98 415.95 450.61 1.368     9.354
       Model df  logLik    AIC    BIC    LRT df_diff   p_value
1 ZVG/pdDiag  7 -200.98 415.95 450.61     NA      NA        NA
2 ZVG/pdSymm  8 -195.88 407.76 447.37 10.193       1 0.0014099
```

## Diagnostics

### Residuals and envelopes

Quantile residuals are approximately standard normal when the model is adequate. The simulated envelope shows the variation expected for a standard normal sample:

<!-- fig: chol_envelope 6.5 4.4 -->
```r
set.seed(1)
plot(fit, type = "envelope")
```

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="readme/figures/chol_envelope-dark.png">
  <img alt="Simulated envelope of the quantile residuals" src="readme/figures/chol_envelope.png">
</picture>

The band does not account for the estimation of the random effects, so read it as a guide rather than as a formal test. Here the points leave it in the shoulders, and the four families behave alike.

`plot(fit, type = "residuals")` plots the residuals against the fitted values, and `plot(fit, type = "qq_ranef")` draws normal Q-Q plots of the random effects.

### Within-subject autocorrelation

`ACF()` helps to detect serial correlation that the random effects do not explain:

<!-- fig: soy_acf 6.5 4 -->
```r
plot(ACF(soy_med, maxLag = 6))
```

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="readme/figures/soy_acf-dark.png">
  <img alt="Autocorrelation of the within-plot residuals" src="readme/figures/soy_acf.png">
</picture>

The negative value at lag 1 lies outside the limits, which suggests dependence between consecutive measurements that this model does not describe.

### Influential subjects

`influence_subjects()` combines two measures: the average weight of the subject's observations (small values suggest outlying measurements) and the Mahalanobis distance of its random effects (large values suggest an unusual subject).

```r
infl <- influence_subjects(soy_med)
head(infl, 4)
```

<!-- output -->
```text
           id avg_weight mahalanobis       flag ranef_b1 ranef_b2 ranef_b3
1990P4 1990P4     113.91     2.77165 Low weight   1.7402  0.37435  0.87584
1988P4 1988P4     115.25     0.74493 Low weight   3.1593  2.91268  0.83590
1990P3 1990P3     118.75     2.60312 Low weight  -1.6989 -4.84038 -0.52104
1988P8 1988P8     122.03     2.35483    Regular   2.9167  3.28192  1.32498
```

<!-- fig: soy_influence 6.5 4.6 -->
```r
plot(soy_med, type = "weights", label.id = TRUE)
```

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="readme/figures/soy_influence-dark.png">
  <img alt="Average weight against Mahalanobis distance by plot" src="readme/figures/soy_influence.png">
</picture>

### Convergence traces

`plot_convergence()` shows the full path of every parameter. The dashed line marks the start of the second phase, in which the algorithm averages over iterations.

<!-- fig: soy_convergence 9 6.4 -->
```r
plot_convergence(soy_med)
```

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="readme/figures/soy_convergence-dark.png">
  <img alt="SAEM traces of all parameters" src="readme/figures/soy_convergence.png">
</picture>

## Function reference

**Fitting and comparison**

| Function | Purpose |
| :--- | :--- |
| `qr_lmm()`, `qr_nlmm()` | Fit linear and nonlinear models (formula or matrix interface) |
| `nlmm_logistic()`, `nlmm_biexp()`, `nlmm_asymp()` | Nonlinear model templates |
| `compare_families()`, `compare_covariances()` | Compare error families and covariance structures |
| `boot_qrMixed()` | Parametric and cluster bootstrap |

**Methods, and where you may know them from**

| Task | `qrMixed` | Similar to |
| :--- | :--- | :--- |
| Fixed effects | `fixef()`, `coef()` | `nlme`, `lme4` |
| Random effects | `ranef()`, `plot_ranef()` | `nlme`, `lme4` |
| Prediction intervals for random effects | `predint()` | `lqmm` |
| Variance components | `VarCorr()`, `getVarCov()` | `nlme`, `lme4` |
| Confidence intervals | `intervals()`, `confint()` | `nlme`, `stats` |
| Residual autocorrelation | `ACF()` | `nlme` |
| Subject-level curves | `subject_curves()` | `nlme::augPred()` |
| Groups and singular fits | `ngrps()`, `isSingular()` | `lme4` |
| Model information | `summary()`, `formula()`, `terms()`, `logLik()`, `AIC()`, `BIC()`, `extractAIC()`, `nobs()`, `anova()`, `sigma()`, `vcov()` | `stats` |
| Prediction and simulation | `predict()`, `fitted()`, `residuals()`, `simulate()`, `update()` | `stats` |

**Diagnostics and plots**

| Function | Purpose |
| :--- | :--- |
| `envelope()` | Simulated envelope of the quantile residuals |
| `influence_subjects()` | Subject weights and Mahalanobis distances |
| `check_crossing()` | Crossing of fitted quantiles |
| `marginal_quantiles()` | Quantiles after integrating out the random effects |
| `plot_convergence()` | Traces of all parameters |
| `plot_profiles()` | Observed profiles with empirical quantiles |
| `plot()` for one fit | `type` = `"convergence"`, `"weights"`, `"envelope"`, `"residuals"`, `"qq_ranef"`, `"ranef"`, `"curves"` |
| `plot()` for several quantiles | `type` = `"profiles"`, `"curves"`, `"subjects"`, `"aic"` |

**Distributions**

| Function | Purpose |
| :--- | :--- |
| `dzgh()`, `pzgh()`, `qzgh()`, `rzgh()` | Density, probability, quantile, and random generation |
| `vartheta_p()`, `zgh_weights()`, `plot_zgh()` | Quantile shift, implicit weights, and plots |
| `rgig()` | Generalized inverse Gaussian random numbers |

All plotting functions accept `engine = "ggplot2"` or `engine = "base"`.

## Practical notes

- **Convergence.** By default a fit stops as soon as the tolerance is met, and after 2000 iterations at most (`max.iter = 2000`); the first 20% of `max.iter` (`c = 0.2`) are the warm-up phase. `converged = FALSE` means that the relative change was still above `tol` at `max.iter`. Because the algorithm is stochastic, this can happen with stable estimates, especially when a parameter is close to zero. Look at `plot_convergence()`, increase `max.iter`, and compare the results from two or three seeds.
- **Shape parameter.** The estimate of `nu` is restricted to the range of `nu.grid`. When it lies at an end of the grid, `summary()` prints a note and its standard error is not valid: refit with a wider grid. For `"zghst"`, avoid values below 0.5. For `"zvg"`, `pzgh()` and `qzgh()` lose accuracy when `nu` is below 0.4 (the default grid starts at 1).
- **Missing values.** The formula interfaces drop incomplete rows consistently across the response, covariates, and groups.
- **Speed.** For models with ALD errors only, `qrLMM` and `qrNLMM` are faster.

## Citation

```r
citation("qrMixed")
```

The ALD mixed models that this package extends are described in:

- Galarza, C. E., Lachos, V. H., and Bandyopadhyay, D. (2017). Quantile regression in linear mixed models: a stochastic approximation EM approach. *Statistics and Its Interface*, 10(3), 471-482.
- Galarza, C. E., Castro, L. M., Louzada, F., and Lachos, V. H. (2020). Quantile regression for nonlinear mixed effects models: a likelihood based perspective. *Statistical Papers*, 61(3), 1281-1307.

Please report problems at [github.com/chedgala/qrMixed/issues](https://github.com/chedgala/qrMixed/issues).

## License

GPL (>= 2)
