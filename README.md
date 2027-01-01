# BayesShape

`BayesShape` is an R package for Bayesian regression on two-dimensional landmark data when the position, orientation, reflection or size of the objects carries no information.

Each object is a configuration of `k` landmarks in the plane, observed after an unknown translation, rotation, reflection and scaling. These transformations are estimated together with the model parameters by MCMC, so you do not align the data (for example with Procrustes) before fitting the model. You choose which transformations to remove.

The package contains:

- an MCMC sampler for three models: Gaussian, skew-normal and autoregressive in time;
- regression on continuous covariates and factors, through an R formula;
- support for missing landmarks;
- functions that identify the posterior samples, so that they can be summarised and compared across chains;
- functions that simulate data, to test the models.

The package is research code under development: functions and arguments may change.

## Installation

You need a C++ compiler (Rtools on Windows, the Xcode command line tools on macOS).

```r
# install.packages("remotes")
remotes::install_github("GianlucaMastrantonio/BayesShape")
```

The MCMC versions 2 and 3 are kept only for reference. Version 2 also needs the package `truncnorm`, which is not installed automatically.

## The model

The observed `k x 2` matrix of object `i` is

$$Y_i = \lambda_i U_i E_i R_i^\top + 1_k \eta_i^\top ,$$

where $\eta_i$ is a translation, $R_i$ a rotation by the angle $\theta_i$, $E_i = \mathrm{diag}(1, e_i)$ with $e_i \in \{-1, 1\}$ a reflection, and $\lambda_i > 0$ a size. The latent configuration $U_i$ follows

$$\mathrm{vec}(U_i) = X_i \alpha + \mathrm{diag}(\delta)\, \psi_i + \varepsilon_i , \qquad \varepsilon_i \sim N(0, \Sigma) ,$$

where $\mathrm{vec}$ stacks the columns: first all the x coordinates, then all the y coordinates. The argument `model` sets the latent variables $\psi_i$:

| `model` | Distribution of $\psi_i$ | Result |
|---|---|---|
| `"Norm"` | $\psi_i = 0$ | Gaussian |
| `"Skew"` | independent positive half-normal | skew-normal |
| `"Temp"` | independent stationary AR(1) processes over `i`, with variance 1 | dependence over time |

With `"Temp"` the objects must be in time order.

The priors are Gaussian for $\alpha$ and $\delta$, and inverse Wishart for $\Sigma$.

### Transformations that can be removed

| `remove_position` | `remove_rotation` | `remove_reflection` | `remove_size` |
|---|---|---|---|
| `FALSE` | `FALSE` | `FALSE` | `FALSE` |
| `TRUE` | `FALSE` | `FALSE` | `FALSE` |
| `TRUE` | `TRUE` | `FALSE` | `FALSE` |
| `TRUE` | `TRUE` | `TRUE` | `FALSE` |
| `TRUE` | `TRUE` | `FALSE` | `TRUE` |
| `TRUE` | `TRUE` | `TRUE` | `TRUE` |

Any other combination gives an error.

## Example

### 1. Simulate the data

```r
library(BayesShape)

# Five landmarks in two dimensions, n = 40 objects, one continuous covariate
coords <- cbind(x = c(0, 100, 80, 50, 20), y = c(0, 0, 60, 90, 60))
k <- nrow(coords); p <- ncol(coords); n <- 40
set.seed(1)
covariates <- data.frame(x = as.numeric(scale(rnorm(n))))

sim <- create_datasets(
  coords = coords,
  sigma_variances_normal    = matrix(16, k, p),
  sigma_variances_skew      = matrix(16, k, p),
  sigma_variances_temporal  = matrix(16, k, p),
  sigma_correlations_normal   = diag(k * p),
  sigma_correlations_skew     = diag(k * p),
  sigma_correlations_temporal = diag(k * p),
  delta_skew = matrix(5, k, p),
  delta_temp = matrix(5, k, p),
  arpar      = matrix(0.8, k, p),
  n = n,
  reg = ~ 0 + x,                           # no intercept: coords is the intercept
  reg_coef = array(c(0, 2, -3, 4, 1, 3, 0, 2, -2, 5), dim = c(k, p, 1)),
  covariates = covariates,
  seed_sim = 1, replications = 1, sets = 10, min_k = 3, n_miss = 1
)
truth <- sim$models$norm_cov

# Move, rotate and rescale each object (difficulty from 1 to sets)
obs <- apply_transformation_to_data(
  dataset = truth, dataset_all = sim,
  position = TRUE, rotation = TRUE, reflection = FALSE, size = TRUE,
  difficulty_position = 3, difficulty_rotation = 3,
  difficulty_reflection = 3, difficulty_size = 3, index_rep = 1
)
Y <- obs$Y_miss                            # k x 2 x n; missing landmarks are NA
```

With your own data, `Y` is a `k x 2 x n` array: rows are landmarks, columns are coordinates, slices are objects.

### 2. Run the MCMC

```r
m <- ncol(model.matrix(truth$reg, truth$covariates))

init_alpha <- array(0, dim = c(k, p, m))
init_alpha[, , 1] <- apply(Y, c(1, 2), mean, na.rm = TRUE)

fit <- mcmc_samp(
  ydata = Y, model = "Norm",
  covariates = truth$covariates, reg = truth$reg,
  init_alpha  = init_alpha,
  init_sigma  = diag(100, k * p),
  init_psi    = array(1, dim = c(k, p, n)),
  init_delta  = matrix(1, k, p),
  init_ar     = matrix(0.5, k, p),
  init_eta    = matrix(0, 2, n),
  init_theta  = matrix(0, 1, n),
  init_ei     = matrix(1, 1, n),
  init_lambda = matrix(1, 1, n),
  remove_position = TRUE, remove_rotation = TRUE,
  remove_reflection = FALSE, remove_size = TRUE,
  iterations = 5000, burnin = 3000, thin = 2,
  prior_alpha = list(mean = rep(0, k * p * m), var = diag(250^2, k * p * m)),
  prior_delta = list(mean = rep(0, k * p), var = diag(25^2, k * p)),
  prior_sigma = list(df = k * p + 1, Sigma = diag(1, k * p)),
  type_mcmc = 7
)
```

This takes about one minute. The run is short, to show how the functions work: for a real analysis use more iterations and several chains with different starting points, and check convergence on the identified parameters.

### 3. Identify the posterior samples

The raw samples in `fit$parameters` are not identified, because moving, rotating or rescaling the whole model gives the same likelihood. Summarise the samples only after this step.

```r
ident <- obj_for_identification(
  fit, type = "Ith_Mean",
  k_loc = 1, k_rot = 2, p_rot = 2, k_ref = 3,
  remove_loc = TRUE, remove_rot = TRUE, remove_ref = FALSE, remove_size = TRUE
)
post <- identification_mcmc(ident, fit, model = "Norm", observ = 1, cov_par = FALSE)

# The true values, identified in the same way
ident_true <- obj_for_identification_real_par(ident, truth)
true <- identification_real(ident_true, truth, fit, model = "Norm",
                            observ = 1, cov_par = FALSE)

# Procrustes: posterior mean of the mean shape of object 1, next to the truth
cbind(apply(post$ret_id_alt$xalpha_id[, , 1, ], c(1, 2), mean),
      true$ret_id_alt$xalpha_id[, , 1, 1])
```

The last command prints the two estimated coordinates and the two true ones:

```
       [,1]   [,2]   [,3]   [,4]
[1,] -0.426 -0.360 -0.431 -0.364
[2,]  0.415 -0.359  0.416 -0.358
[3,]  0.288  0.139  0.287  0.147
[4,] -0.019  0.449 -0.015  0.438
[5,] -0.257  0.131 -0.257  0.136
```

The values can change slightly with the version of R and of the packages.

## Identification

For every object and every posterior sample, the identification computes one transformation from a mean configuration and applies it to all the parameters of the linear model. Two identifications are returned:

| Element | Identification | Constraints |
|---|---|---|
| `ret_id` | Bookstein | landmark `k_loc` is at the origin, landmark `k_rot` is on the positive x axis, landmark `k_ref` has y ≥ 0, and the distance between `k_loc` and `k_rot` is 1 |
| `ret_id_alt` | Procrustes | the configuration is centred, has centroid size 1 and is rotated onto a reference, the *pole* (the centred posterior mean of the Bookstein configurations) |

Only the constraints of the transformations you remove are applied. In the Bookstein identification some coordinates are constant by construction: exclude them from convergence diagnostics such as R-hat.

The argument `type` of `obj_for_identification()` sets the mean configuration:

| `type` | Mean configuration |
|---|---|
| `"Ith_Mean"` | mean of object `i`; for `"Skew"` it includes the mean of the skewness term |
| `"Xalpha"` | regression part only, $X_i \alpha$ |
| `"Group_level"` | intercept and factor effects only, without the continuous covariates |
| `"XalphaDeltaPsi"` | regression part plus $\mathrm{diag}(\delta)\, \psi_i$ |

`identification_mcmc()` returns means and coefficients with `cov_par = FALSE`, and covariance matrices with `cov_par = TRUE`. The argument `observ` selects the objects.

`obj_for_identification()` computes the pole from the chain it receives, so Procrustes results from chains identified separately refer to slightly different poles. The Bookstein identification has no pole, so it can be compared directly across chains.

The functions ending in `_legacy` are the previous identification, kept to reproduce old results.

## Practical notes

- **Always set `type_mcmc = 7`.** It is the current sampler, but the default is still `1`. Versions 1 to 6 and `"7legacy"` are earlier versions.
- **Intercept.** With version 7 the formula `reg` must include an intercept. In `create_datasets()` it must not, because `coords` is the intercept.
- **Missing landmarks.** Set both coordinates to `NA`. Every object needs at least two observed landmarks. The imputed values are in `fit$missing_out`, and their landmark and object indices in `fit$missing_indices`.
- **Starting values.** All the `init_*` arguments are required for every model. The values of `init_ar` must be between 0 and 1, also when the model is not `"Temp"`.
- **Output that does not apply.** `mcmc_samp()` returns the same elements for all the models. With `"Norm"`, ignore `delta`, `psi` and the quantities that depend on them (such as `mean_skew` and `var_skew`); `ar` has a meaning only with `"Temp"`.
- **Memory.** Most quantities are stored for every object and every saved iteration. Use `thin` when `n` is large.

## Output of `mcmc_samp()`

| Element | Content |
|---|---|
| `model` | data, formula, covariates and design matrices |
| `parameters` | samples of `alpha`, `delta`, `sigma`, `ar`, `psi` |
| `transformed_parameters` | means and covariance matrices derived from the parameters |
| `nuisance_parameters` | samples of the transformations: `eta`, `theta`, `ei`, `lambda` |
| `missing_indices`, `missing_out` | position and imputed values of the missing landmarks |

The last dimension of each array of samples is the saved iteration.

## Main functions

| Function | Use |
|---|---|
| `mcmc_samp()` | run the MCMC |
| `obj_for_identification()` | compute the identifying transformations |
| `identification_mcmc()` | apply them to the posterior samples |
| `obj_for_identification_real_par()`, `identification_real()` | apply the same identification to the true values of simulated data |
| `create_datasets()` | simulate data from the three models |
| `apply_transformation_to_data()` | move, rotate, reflect and rescale simulated data |

The help page of each function, such as `?mcmc_samp`, describes all its arguments.

## Limitations

- Only two-dimensional landmarks (`p = 2`).
- The autoregressive parameters are between 0 and 1.
- There is no automatic test suite.

## Authors and license

Gianluca Mastrantonio, Politecnico di Torino. Released under the MIT license (see `LICENSE.md`).
