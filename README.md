# qrMixed

**Likelihood-Based Quantile Regression for Linear and Nonlinear Mixed-Effects Models via Zero-Quantile Generalized Hyperbolic Mixtures**

`qrMixed` provides a unified, likelihood-based framework for fitting parametric quantile regression linear (LMM) and nonlinear (NLMM) mixed-effects models under the zero-quantile generalized hyperbolic (Z-GH) family of error distributions. It nests the classical asymmetric Laplace distribution (`ald`) together with flexible heavy-tailed and skewness-adaptive subfamilies:

| Code | Distribution | Shape parameter | Tail behavior |
| :--- | :--- | :--- | :--- |
| `"ald"` | Asymmetric Laplace | Fixed (`nu = 1`) | Exponential |
| `"zvg"` | Zero-quantile Variance-Gamma | `nu > 0` | Semi-heavy (exponential-polynomial) |
| `"zghst"` | Zero-quantile GH Skew-*t* | `nu > 0` | Power-law (heavy) |
| `"znig"` | Zero-quantile Normal Inverse Gaussian | `nu > 0` | Semi-heavy |
| `"zhd"` | Zero-quantile Hyperbolic-Dual | `nu > 0` | Exponential-like |
| `"zgh_half"` | Zero-quantile GH(`lambda = 1/2`) | `nu > 0` | Semi-heavy |

All estimation routines run in a **zero-dependency pure-C99 computational core** called via `.Call`:

- Exact block Gibbs SAEM for LMMs and Gauss-Newton preconditioned SAEM with an RPN bytecode virtual machine for user-supplied NLMM expressions (zero R callbacks during estimation).
- Exact conditional PX-EM hierarchical re-centering during Phase 1 for both fully and partially paired random effects.
- Closed-form M-step updates for four positive-definite random-effects covariance structures: `"pdSymm"` (unstructured), `"pdDiag"` (diagonal), `"pdIdent"` (identity-scaled), and `"pdCompSymm"` (compound symmetry).
- Heavy-tailed multivariate Student-*t*<sub>5</sub> importance sampling (`M.IS = 2000`) for marginal log-likelihoods, AIC, and BIC.
- Empirical Louis information standard errors and randomized quantile residual diagnostics.

---

## Table of Contents

1. [Installation](#installation)
2. [Exploring the Z-GH Distribution Family](#exploring-the-z-gh-distribution-family)
3. [Linear Mixed-Effects Quantile Regression](#linear-mixed-effects-quantile-regression)
4. [Nonlinear Mixed-Effects Quantile Regression](#nonlinear-mixed-effects-quantile-regression)
5. [Covariance Structures and Model Comparison](#covariance-structures-and-model-comparison)
6. [Model Diagnostics and Visualizations](#model-diagnostics-and-visualizations)
   - [Simulated Envelopes and Residual Checks](#simulated-envelopes-and-residual-checks)
   - [Subject-Level Influence Diagnostics](#subject-level-influence-diagnostics)
   - [Subject-Specific Quantile Trajectories (`subject_curves`)](#subject-specific-quantile-trajectories-subject_curves)
   - [Full SAEM Convergence Traces (`plot_convergence`)](#full-saem-convergence-traces-plot_convergence)
   - [Multi-Quantile Profiles, Crossing, and Marginal Quantiles](#multi-quantile-profiles-crossing-and-marginal-quantiles)
7. [Exported Functions and S3 Methods Reference](#exported-functions-and-s3-methods-reference)
8. [Citation](#citation)

---

## Installation

Install the development version from GitHub:

```r
# install.packages("remotes")
remotes::install_github("chedgala/qrMixed")
```

`qrMixed` has **zero mandatory compiled dependencies** (importing only base `graphics`, `stats`, and `utils`). Install `ggplot2` optionally for publication-styled graphics (`engine = "auto"` automatically selects `ggplot2` when available and falls back to base R graphics otherwise). The worked tutorials below use the `Cholesterol` dataset from `qrLMM` and the `Soybean` dataset from `qrNLMM`.

```r
library(qrMixed)
```

---

## Exploring the Z-GH Distribution Family

Every Z-GH distribution satisfies $P(Y \le \mu \mid p) = p$ through a deterministic shift coefficient $\vartheta_p(\nu)$ computed by `vartheta_p()`. The package exposes standard density, CDF, random-generation, latent-weight, and GIG sampling utilities alongside `plot_zgh()`:

```r
# Density, CDF, and random draws
x_vals <- seq(-3, 3, by = 1)
dzgh(x_vals, mu = 0, sigma = 1, p = 0.25, family = "zvg", nu = 2.5)
pzgh(x_vals, mu = 0, sigma = 1, p = 0.25, family = "znig", nu = 1.5)

set.seed(1)
eps <- rzgh(200, mu = 0, sigma = 0.5, p = 0.10, family = "zghst", nu = 4.0)

# Deterministic quantile-centering shift and implicit robustness weights
vartheta_p(p = c(0.10, 0.50, 0.90), family = "znig", nu = 1.5)
zgh_weights(z = c(-4, -1, 0, 1, 4), p = 0.50, family = "znig", nu = 1.5)

# Generalized Inverse Gaussian sampler
g_draws <- rgig(10, lambda = -0.5, chi = 1.0, psi = 1.5)

# Standalone visual comparison across quantile levels
plot_zgh(p = c(0.10, 0.50, 0.90),
         families = c("normal", "ald", "zvg", "zghst", "znig"),
         type = "density")
plot_zgh(p = c(0.10, 0.50, 0.90),
         families = c("normal", "ald", "zvg", "zghst", "znig"),
         type = "weights")
plot_zgh(p = c(0.10, 0.50, 0.90),
         families = c("normal", "ald", "zvg", "zghst", "znig"),
         type = "influence")
```

All plotting helpers accept `engine = "auto"`, `"base"`, or `"ggplot2"`.

---

## Linear Mixed-Effects Quantile Regression

`qr_lmm()` provides both a formula interface (`y ~ fixed, random = ~ terms | group, data`) and a matrix interface (`qr_lmm(y, x, z, groups, ...)`). Passing a scalar `p` returns a `"qrMixed"` object; passing a vector of quantiles returns a `"qrMixed_list"` object whose length equals `length(p)`.

```r
data("Cholesterol", package = "qrLMM")
chol_df <- Cholesterol
chol_df$y <- chol_df$cholst / 100
chol_df$t_s <- (chol_df$year - 5) / 10

# Single-quantile fit (median regression with Z-VG errors)
set.seed(123)
fit_lmm <- qr_lmm(y ~ sex + age, random = ~ 1 + t_s | newid,
                  data = chol_df, p = 0.50,
                  family = "zvg", covariance = "pdSymm",
                  max.iter = 350, m = 15, c = 0.5, M.IS = 2000)
print(fit_lmm)
summary(fit_lmm)

# Standard extractors
coef(fit_lmm)
confint(fit_lmm, level = 0.95)
vcov(fit_lmm)
sigma(fit_lmm)
VarCorr(fit_lmm)
head(ranef(fit_lmm))
logLik(fit_lmm)
AIC(fit_lmm)
BIC(fit_lmm)
nobs(fit_lmm)

# Multi-quantile fit across the conditional distribution
p_grid <- c(0.10, 0.25, 0.50, 0.75, 0.90)
fits_lmm <- qr_lmm(y ~ sex + age, random = ~ 1 + t_s | newid,
                   data = chol_df, p = p_grid,
                   family = "zvg", covariance = "pdCompSymm",
                   verbose = TRUE)
summary(fits_lmm)
coef(fits_lmm)
```

Prediction supports both subject-conditional (`level = "subject"`) and population (`level = "population"`) curves, including new observations via `newdata`:

```r
new_obs <- data.frame(sex = c(0, 1), age = c(40, 40),
                      t_s = c(0, 0), newid = c("1", "1"))
predict(fit_lmm, newdata = new_obs, level = "population")
predict(fit_lmm, newdata = new_obs, level = "subject")
```

---

## Nonlinear Mixed-Effects Quantile Regression

`qr_nlmm()` compiles arbitrary nonlinear mean functions and their symbolic partial derivatives into RPN bytecode evaluated directly inside C99. Built-in templates simplify common growth and pharmacokinetic models:

- `nlmm_logistic(covar = FALSE, q = 2L)`: three-parameter logistic growth with either `q = 2` random effects (asymptote and inflection) or `q = 3` random effects (adding a random scale parameter), and an optional additive covariate shift `fixed[4] * covar[1]` on the asymptote.
- `nlmm_biexp()`: bi-exponential decay model.
- `nlmm_asymp()`: asymptotic regression model.

Below is the classic `Soybean` growth example matching Galarza et al. (2020) with `q = 3` random effects and variety indicator `Variety == "P"` (`PI #416937` vs. `Forrest`):

```r
data("Soybean", package = "qrNLMM")
cov_mat <- matrix(as.double(Soybean$Variety == "P"), ncol = 1L)
expr_q3 <- nlmm_logistic(covar = TRUE, q = 3L)

# Single-quantile Z-NIG NLMM with q = 3 random effects
set.seed(2026)
fit_nlmm <- qr_nlmm(y = Soybean$weight, x = Soybean$Time,
                    groups = Soybean$Plot,
                    initial = c(17, 55, 8.5, 3.5),
                    exprNL = expr_q3, q = 3L, covar = cov_mat,
                    p = 0.50, family = "znig", covariance = "pdSymm",
                    max.iter = 350, m = 15, c = 0.5, M.IS = 2000)
summary(fit_nlmm)

# Two-random-effect logistic model using the formula interface and x_var
soy_df <- transform(Soybean, is_P = as.double(Variety == "P"))
fit_nlmm_q2 <- qr_nlmm(
  weight ~ (fixed[1] + fixed[4] * covar[1] + random[1]) /
           (1 + exp(-(x - (fixed[2] + random[2])) / fixed[3])),
  data = soy_df, groups = "Plot", x_var = "Time",
  initial = c(17, 55, 8.5, 3.5),
  covar = matrix(soy_df$is_P, ncol = 1L),
  p = 0.50, family = "zghst", max.iter = 250, m = 12
)

# Multi-quantile NLMM fit
fits_nlmm <- qr_nlmm(y = Soybean$weight, x = Soybean$Time,
                     groups = Soybean$Plot,
                     initial = c(17, 55, 8.5, 3.5),
                     exprNL = expr_q3, q = 3L, covar = cov_mat,
                     p = c(0.10, 0.50, 0.90),
                     family = "znig", covariance = "pdSymm",
                     max.iter = 350, m = 15)
plot(fits_nlmm, type = "curves")
```

To use a custom nonlinear function, pass any R `expression` (or character string) written in terms of `x`, `fixed[j]`, `random[r]`, and optionally `covar[l]`:

```r
# Custom pharmacokinetic bi-exponential model
expr_pk <- nlmm_biexp()
# Or equivalently:
expr_custom <- expression((fixed[1] + random[1]) * exp(-exp(fixed[2] + random[2]) * x))
```

---

## Covariance Structures and Model Comparison

`qrMixed` supports four closed-form positive-definite structures for the random-effects covariance matrix $\Psi$:

| Structure | Description | Free parameters |
| :--- | :--- | :--- |
| `"pdSymm"` | Unstructured symmetric positive-definite | $q(q+1)/2$ |
| `"pdDiag"` | Diagonal (uncorrelated random effects) | $q$ |
| `"pdIdent"` | Identity-scaled ($\psi I_q$) | $1$ |
| `"pdCompSymm"` | Compound symmetry (equal variance & correlation) | $2$ (for $q \ge 2$) |

Use `compare_families()` to compare competing Z-GH error families (including the nested likelihood ratio test of `Z-VG` vs. `ALD`), `compare_covariances()` to compare covariance structures, and `anova()` for direct model-list comparison:

```r
# Compare error families at p = 0.50 (prints logLik, AIC, BIC, nu, and LRT vs ALD)
cmp_fam <- compare_families(y ~ sex + age, random = ~ 1 + t_s | newid,
                            data = chol_df, p = 0.50,
                            families = c("ald", "zvg", "zghst", "znig"))
print(cmp_fam)
plot(cmp_fam, B = 100)  # Side-by-side simulated envelopes

# Compare all four random-effects covariance structures
cmp_cov <- compare_covariances(fit_lmm,
                               structures = c("pdSymm", "pdDiag", "pdIdent", "pdCompSymm"))
print(cmp_cov)

# Likelihood ratio / information-criteria table via anova()
anova(cmp_cov$fits$pdCompSymm, cmp_cov$fits$pdSymm)
```

---

## Model Diagnostics and Visualizations

### Simulated Envelopes and Residual Checks

`residuals(..., type = "quantile")` computes randomized quantile residuals $r_i = \Phi^{-1}(F_{\text{Z-GH}}(y_i; \hat{\mu}_i, \hat{\sigma}, p, \hat{\nu}))$, which follow $N(0, 1)$ under correct specification. `envelope()` generates pointwise Monte Carlo normal Q-Q envelopes for single or multi-quantile fits:

```r
# Simulated envelope plot
env_tbl <- envelope(fit_lmm, B = 100, level = 0.95)
plot(fit_lmm, type = "envelope")

# Randomized quantile residuals vs. fitted values
plot(fit_lmm, type = "residuals")

# Normal Q-Q plots of predicted random effects
plot(fit_lmm, type = "qq_ranef")
```

### Subject-Level Influence Diagnostics

`influence_subjects()` pairs each subject's average implicit robustness weight $\bar{\omega}_i$ against the squared Mahalanobis distance $\hat{b}_i^\top \hat{\Psi}^{-1} \hat{b}_i$, flagging vertical outliers (low weight), leverage subjects (high Mahalanobis distance), or both:

```r
inf_df <- influence_subjects(fit_nlmm, weight.prob = 0.05, mahal.prob = 0.95)
head(inf_df)
plot(fit_nlmm, type = "weights", label.id = TRUE)
```

### Subject-Specific Quantile Trajectories (`subject_curves`)

Inspired by `nlme::augPred()`, `subject_curves()` overlays observed trajectories and subject-conditional quantile curves ($\hat{\mu}_i + \text{random}_i$) across one or more quantile levels, with a subtle ribbon between the lowest and highest quantiles. You can display explicit subjects via `ids`, select a stratified subset via `n.subjects`, or inspect all subjects with `n.subjects = Inf`:

```r
# Explicit contrasting subjects (LMM)
sc_lmm <- subject_curves(fits_lmm, ids = c("162", "12", "160"), x_var = "t_s")
plot(sc_lmm)

# Stratified subset directly through plot() (NLMM)
plot(fits_nlmm, type = "subjects", ids = c("1989F6", "1988F5", "1988P6"))

# All subjects using base graphics
plot(subject_curves(fits_nlmm, n.subjects = Inf), ncol = 6, engine = "base")
```

### Full SAEM Convergence Traces (`plot_convergence`)

`plot_convergence()` (and `plot(fit, type = "convergence")`) visualizes the complete iteration-by-iteration SAEM trajectory for every fixed effect $\beta_j$, scale $\sigma$, shape $\nu$ (when estimated), and all unique elements $\psi_r$ of $\Psi$. A vertical dashed line marks the transition cut-point $K_1 = \lfloor c K \rfloor$ separating memoryless Phase-1 stochastic approximation ($\gamma_k = 1$) from Phase-2 decaying-step averaging ($\gamma_k = (k - K_1)^{-1}$):

```r
# Single fitted object
plot_convergence(fit_lmm)
plot_convergence(fit_nlmm)

# Multi-quantile qrMixed_list (defaults to the middle quantile when p = NULL)
plot_convergence(fits_lmm)
plot_convergence(fits_nlmm, p = 0.90)

# Equivalent S3 call with base graphics
plot(fit_nlmm, type = "convergence", engine = "base")
```

### Multi-Quantile Profiles, Crossing, and Marginal Quantiles

```r
# Fixed-effect quantile profiles with 95% Louis-information Wald bands
plot(fits_lmm, type = "profiles")

# AIC and BIC across quantile levels
plot(fits_lmm, type = "aic")

# Detect quantile crossing on observed or new covariate grids
check_crossing(fits_lmm)

# Monte Carlo marginal quantiles integrating out b_i ~ N(0, Psi_hat)
mq <- marginal_quantiles(fit_lmm, probs = c(0.10, 0.50, 0.90), B = 1000)
head(mq)
```

---

## Exported Functions and S3 Methods Reference

### Modeling and Comparison

| Function | Purpose |
| :--- | :--- |
| `qr_lmm()` | Fit Z-GH quantile linear mixed-effects model (`default`, `formula`) |
| `qr_nlmm()` | Fit Z-GH quantile nonlinear mixed-effects model (`default`, `formula`) |
| `compare_families()` | Side-by-side Z-GH subfamily comparison + LRT (`Z-VG` vs. `ALD`) |
| `compare_covariances()` | Side-by-side comparison of `pdSymm`, `pdDiag`, `pdIdent`, `pdCompSymm` |
| `nlmm_logistic()`, `nlmm_biexp()`, `nlmm_asymp()` | Built-in mechanistic NLMM expression templates |

### Diagnostics and Visualization

| Function | Purpose |
| :--- | :--- |
| `plot_convergence()` | Full SAEM traces ($\beta$, $\sigma$, $\nu$, $\Psi$) with $K_1$ cut-point |
| `subject_curves()` | Pinheiro & Bates `augPred`-style subject-level quantile trajectories |
| `influence_subjects()` | Subject-level implicit weights and Mahalanobis leverage flags |
| `envelope()` | Simulated Monte Carlo Q-Q envelope for randomized quantile residuals |
| `check_crossing()` | Quantile crossing detection across `qrMixed_list` objects |
| `marginal_quantiles()` | Monte Carlo marginal predictive quantiles integrating random effects |
| `plot_zgh()` | Standalone density, implicit weight, and influence curves |

### Distribution Utilities

| Function | Purpose |
| :--- | :--- |
| `dzgh()`, `pzgh()`, `rzgh()` | Density, CDF, and random generation for Z-GH subfamilies |
| `vartheta_p()` | Deterministic quantile-centering shift coefficient $\vartheta_p(\nu)$ |
| `zgh_weights()` | Implicit latent robustness weights $\omega(z)$ |
| `rgig()` | Exact Generalized Inverse Gaussian sampler |

### S3 Methods

| Class | Available Methods |
| :--- | :--- |
| `qrMixed` | `print`, `summary`, `coef`, `confint`, `vcov`, `sigma`, `VarCorr`, `ranef`, `fitted`, `residuals`, `predict`, `logLik`, `AIC`, `BIC`, `extractAIC`, `nobs`, `anova`, `envelope`, `plot` (`convergence`, `weights`, `envelope`, `residuals`, `qq_ranef`, `curves`) |
| `qrMixed_list` | `print`, `summary`, `coef`, `confint`, `logLik`, `AIC`, `BIC`, `envelope`, `plot` (`profiles`, `curves`, `subjects`, `aic`) |
| `qrMixed_compare` | `print`, `plot` |
| `qrMixed_subjects` | `print`, `plot` |

---

## Citation

If you use `qrMixed` in your research, please cite:

> Galarza, C. E., and Lachos, V. H. (2026). *Likelihood-Based Quantile Regression for Mixed-Effects Models via Generalized Hyperbolic Mixtures*. Manuscript in preparation.

For the foundational asymmetric Laplace mixed-effects formulations, see:

> Galarza, C. E., Lachos, V. H., and Bandyopadhyay, D. (2017). Quantile regression in linear mixed models: A stochastic approximation EM approach. *Statistics and Its Interface*, 10(3), 471--482.
>
> Galarza, C. E., Castro, L. M., Louzada, F., and Lachos, V. H. (2020). Quantile regression for nonlinear mixed effects models: a likelihood based perspective. *Statistical Papers*, 61(3), 1281--1307.

## License

GPL (>= 2)
