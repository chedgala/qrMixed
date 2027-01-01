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
fit <- qr_lmm(y ~ sex + age + time, random = ~ 1 + time | newid, data = chol,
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
(Intercept)  1.571213   0.161176  1.255314  1.887112   9.748  < 2e-16 ***
sex         -0.061324   0.055155 -0.169426  0.046778  -1.112    0.266
age          0.018963   0.003462  0.012178  0.025748   5.478 4.31e-08 ***
time         0.289031   0.025098  0.239839  0.338223  11.516  < 2e-16 ***
---
Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

Scale: sigma = 0.2065 (SE = 0.0073)
Shape: nu    = 1.3938 (SE = 0.3540)

Random-effects covariance Psi:
            (Intercept)   time
(Intercept)      0.1452 0.0332
time             0.0332 0.0434

Random effects (first 6 subjects):
  (Intercept)    time
1     -0.0574  0.0283
2      1.1467  0.3671
3      0.2559 -0.0836
4     -0.1984 -0.0941
5     -0.8694 -0.1708
6     -0.0828 -0.2351
... (194 more subjects; use ranef() for all)

logLik = -142.00 | AIC = 302.01 | BIC = 346.56 | npar = 9
Iterations = 770 / 2000 | Accept = 1.000 | Time = 12.94s
Convergence: TRUE (max rel. change = 5.29e-05 < tol = 1.0e-04)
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
(Intercept)         sex         age        time
   1.571213   -0.061324    0.018963    0.289031
Random effects covariance (pdSymm):
            Variance Std.Dev.   Corr
(Intercept)   0.1452   0.3810
time          0.0434   0.2084 0.4181
Scale parameter (sigma): 0.2065
Approximate 95% confidence intervals (LMM, ZVG, pdSymm, p = 0.500)

Fixed effects:
              lower    est.  upper
(Intercept)  1.2553  1.5712 1.8871
sex         -0.1694 -0.0613 0.0468
age          0.0122  0.0190 0.0257
time         0.2398  0.2890 0.3382

Random-effects covariance (pdSymm):
          lower   est.  upper
Psi[1,1] 0.1176 0.1452 0.1792
Psi[2,1] 0.0144 0.0332 0.0520
Psi[2,2] 0.0263 0.0434 0.0715

Scale and shape parameters (log-scale intervals):
       lower   est.  upper
sigma 0.1927 0.2065 0.2214
nu    0.8473 1.3938 2.2927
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
  (Intercept)      time
1   -0.057361  0.028284
2    1.146726  0.367127
3    0.255873 -0.083609
Analytical Random-Effects Prediction Intervals (level = 95%)
 id      effect estimate     se   lower  upper
  1 (Intercept)  -0.0574 0.0650 -0.1847 0.0700
  2 (Intercept)   1.1467 0.0713  1.0069 1.2865
  3 (Intercept)   0.2559 0.0648  0.1289 0.3828
  4 (Intercept)  -0.1984 0.1069 -0.4079 0.0111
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
[1] 2.4742 2.4129
[1] 2.4310 2.3697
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
fits <- qr_lmm(y ~ sex + age + time, random = ~ 1 + time | newid, data = chol,
               p = c(0.10, 0.25, 0.50, 0.75, 0.90), family = "zvg",
               covariance = "pdSymm", verbose = FALSE)
round(coef(fits), 3)
```

<!-- output -->
```text
       (Intercept)    sex   age  time
p=0.10       1.361 -0.058 0.018 0.286
p=0.25       1.475 -0.058 0.018 0.288
p=0.50       1.570 -0.062 0.019 0.289
p=0.75       1.705 -0.065 0.019 0.282
p=0.90       1.843 -0.064 0.019 0.280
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
1      1.9722 1.4486 1.9872 2.5109
2      2.0300 1.5025 2.0413 2.5860
3      2.0878 1.5311 2.0969 2.6606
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
Replicates: 20 of 20 completed, 4 converged
  (all completed replicates are used; the others reached max.iter)

              Estimate       Bias    Boot SE     CI low CI high Pr(>|z|)
(Intercept)  1.571e+00 -2.547e-02  1.412e-01  1.353e+00   1.829  < 2e-16 ***
sex         -6.132e-02 -2.401e-03  5.970e-02 -1.799e-01   0.041  0.30433
age          1.896e-02  5.952e-04  3.515e-03  1.238e-02   0.024 6.85e-08 ***
time         2.890e-01  1.518e-05  1.926e-02  2.528e-01   0.318  < 2e-16 ***
sigma        2.065e-01  1.117e-03  9.613e-03  1.908e-01   0.224  < 2e-16 ***
nu           1.394e+00 -4.544e-02  3.864e-01  1.000e+00   2.299  0.00031 ***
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
beta1  17.2569     0.9207 15.4523  19.0615  18.743  < 2e-16 ***
beta2  55.1897     0.7200 53.7785  56.6009  76.651  < 2e-16 ***
beta3   8.4179     0.1929  8.0397   8.7960  43.628  < 2e-16 ***
beta4   3.9450     1.3140  1.3696   6.5204   3.002  0.00268 **
---
Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

Scale: sigma = 1.5467 (SE = 1.4305)
Shape: nu    = 0.0090 (SE = 0.0173)

Random-effects covariance Psi:
        b1      b2     b3
b1 20.4247 12.4904 3.0473
b2 12.4904 17.4320 3.7566
b3  3.0473  3.7566 1.0419

Random effects (first 6 subjects):
            b1     b2     b3
1988F1  2.2178 0.6145 0.4627
1988F2  3.0919 2.2333 0.3101
1988F3  7.3676 2.6265 0.4099
1988F4 -0.0948 1.1911 0.0410
1988F5  8.4825 5.0657 1.1811
1988F6  5.4976 3.9853 0.7594
... (42 more subjects; use ranef() for all)

logLik = -533.27 | AIC = 1090.53 | BIC = 1138.78 | npar = 12
Iterations = 858 / 2000 | Accept = 0.904 | Time = 15.81s
Convergence: TRUE (max rel. change = 1.59e-04 < tol = 2.0e-04)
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
cmp <- compare_families(y ~ sex + age + time, random = ~ 1 + time | newid,
                        data = chol, p = 0.50,
                        families = c("ald", "zvg", "zghst", "znig"))
cmp
```

<!-- output -->
```text
Z-GH Quantile LMM - Error Family Comparison (p = 0.50)
--------------------------------------------------------------
 Family df  logLik    AIC    BIC    nu LRT_vs_ALD p_value delta_AIC
    ALD  8 -143.13 302.25 341.86 1.000         NA      NA     0.000
    ZVG  9 -142.25 302.51 347.06 1.420      1.745   0.187     0.255
   ZNIG  9 -142.54 303.08 347.63 1.064         NA      NA     0.826
  ZGHST  9 -143.70 305.41 349.96 5.162         NA      NA     3.156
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
     pdSymm  9 -142.00 302.00 346.56 1.394     0.000
     pdDiag  8 -148.15 312.30 351.91 1.500     5.344
 pdCompSymm  8 -156.26 328.52 368.12 1.356    21.560
    pdIdent  7 -160.66 335.31 369.97 1.407    23.404
       Model df  logLik    AIC    BIC    LRT df_diff    p_value
1 ZVG/pdDiag  8 -148.15 312.30 351.91     NA      NA         NA
2 ZVG/pdSymm  9 -142.00 302.01 346.56 12.295       1 0.00045415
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
1990P4 1990P4     79.313     2.75988 Low weight   1.8939  0.55478  0.91674
1988P4 1988P4     80.249     0.60001 Low weight   2.7702  2.47246  0.75337
1990P6 1990P6     84.082     1.11252 Low weight  -3.1250 -2.88053 -0.30843
1990P3 1990P3     84.269     2.76149    Regular  -1.8459 -5.26928 -0.64350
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
