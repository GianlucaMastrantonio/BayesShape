ar1_precision_unitvar <- function(n, rho) {
  if (abs(rho) >= 1) {
    stop("rho must be between -1 and 1")
  }

  Q <- matrix(0, nrow = n, ncol = n)

  diag(Q) <- 1 + rho^2
  Q[1, 1] <- 1
  Q[n, n] <- 1

  idx <- seq_len(n - 1)
  Q[cbind(idx, idx + 1)] <- -rho
  Q[cbind(idx + 1, idx)] <- -rho

  Q / (1 - rho^2)
}

#' Sample a random correlation matrix from a Wishart distribution
#'
#' Draws one covariance matrix from a Wishart distribution and rescales it to a
#' correlation matrix.
#'
#' @param p Integer. Dimension of the correlation matrix.
#' @param df Integer. Degrees of freedom of the Wishart distribution. Defaults
#'   to `p + 1`.
#' @param Sigma Positive definite scale matrix of dimension `p x p`.
#'
#' @return A `p x p` correlation matrix.
#'
#' @export
sample_wishart_corr <- function(p, df = p + 1, Sigma = diag(p)) {
  S <- rWishart(n = 1, df = df, Sigma = Sigma)[, , 1]
  cov2cor(S)
}
#' Check matrix dimensions
#'
#' Checks that an object is a matrix and has the expected number of rows and
#' columns.
#'
#' @param x Object to check.
#' @param nrow_expected Expected number of rows.
#' @param ncol_expected Expected number of columns.
#' @param name Character string used in error messages.
#'
#' @return Invisibly returns `NULL`. Throws an error if the check fails.
check_matrix_dim <- function(x, nrow_expected, ncol_expected, name) {
  if (!is.matrix(x)) {
    stop(name, " must be a matrix.", call. = FALSE)
  }

  if (!identical(dim(x), c(nrow_expected, ncol_expected))) {
    stop(
      name, " has wrong dimensions. Expected ",
      nrow_expected, " x ", ncol_expected,
      ", got ", paste(dim(x), collapse = " x "),
      ".",
      call. = FALSE
    )
  }
}
#' Check array dimensions
#'
#' Checks that an object is an array and has the expected dimensions.
#'
#' @param x Object to check.
#' @param dim_expected Integer vector of expected dimensions.
#' @param name Character string used in error messages.
#'
#' @return Invisibly returns `NULL`. Throws an error if the check fails.
check_array_dim <- function(x, dim_expected, name) {
  if (!is.array(x)) {
    stop(name, " must be an array.", call. = FALSE)
  }

  if (!identical(dim(x), dim_expected)) {
    stop(
      name, " has wrong dimensions. Expected ",
      paste(dim_expected, collapse = " x "),
      ", got ", paste(dim(x), collapse = " x "),
      ".",
      call. = FALSE
    )
  }
}
#' Create an extended covariate design matrix
#'
#' Builds the observation-specific extended design matrix used to map vectorized
#' coefficient arrays to vectorized landmark means.
#'
#' For observation `iobs`, the returned matrix is
#'
#' \deqn{
#' x_i \otimes I_{kp},
#' }
#'
#' where `x_i` is the corresponding row of `cov_mat`.
#'
#' @param cov_mat Numeric covariate design matrix with one row per observation.
#' @param k Integer. Number of landmarks.
#' @param p Integer. Number of coordinates.
#' @param iobs Integer. Observation index.
#'
#' @return A matrix of dimension `(k * p) x (k * p * m)`, where `m` is
#'   `ncol(cov_mat)`.
#'
#' @export
create_cov_mat_ext <- function(cov_mat, k, p, iobs) {
  kronecker(cov_mat[iobs, , drop = F], diag(k * p))
}


#' Extract nonzero values for an extended rotation matrix
#'
#' Returns the nonzero values used to update the sparse extended rotation matrix
#' associated with a two-dimensional rotation angle.
#'
#' @param theta Numeric scalar. Rotation angle in radians.
#' @param k Integer. Number of landmarks.
#'
#' @return Numeric vector containing the nonzero values of the extended rotation
#'   matrix.
#'
#' @export
x_for_rmat_ext <- function(theta, k) {
  return(c(rep(c(cos(theta), sin(theta)), times = k), rep(c(-sin(theta), cos(theta)), times = k)))
}
#' Sample from a Gaussian full conditional using a precision matrix
#'
#' Samples from a multivariate normal full conditional parameterized by an
#' unnormalized mean vector and a precision matrix.
#'
#' The distribution is
#'
#' \deqn{
#' N(Q^{-1}h, Q^{-1}),
#' }
#'
#' where `mean_post_unnorm` is \eqn{h} and `prec_post` is \eqn{Q}.
#'
#' @param mean_post_unnorm Numeric vector or one-column matrix containing the
#'   unnormalized posterior mean \eqn{h}.
#' @param prec_post Positive definite posterior precision matrix \eqn{Q}.
#'
#' @return Numeric vector sampled from the full conditional distribution.
#'
#' @export
sample_from_param_fullcond_norm <- function(mean_post_unnorm, prec_post) {
  prec_post <- (prec_post + t(prec_post)) / 2
  chol_Q <- chol(prec_post)
  post_mean <- backsolve(
    chol_Q,
    forwardsolve(t(chol_Q), mean_post_unnorm)
  )
  z <- rnorm(length(mean_post_unnorm))
  sample_param <- post_mean + backsolve(chol_Q, z)
  return(sample_param)
}

#' Sample from a positive univariate truncated normal distribution
#'
#' Draws one value from a normal distribution truncated to `(0, Inf)`.
#'
#' @param mean Mean of the untruncated normal distribution.
#' @param sd Standard deviation of the untruncated normal distribution.
#'
#' @return A numeric scalar sampled from `N(mean, sd^2)` truncated to positive
#'   values.
#'
#' @export
rtnorm_pos <- function(mean, sd) {
  # Draw from N(mean, sd^2) truncated to (0, Inf)
  lower_prob <- pnorm(0, mean = mean, sd = sd)
  # Numerical guard
  lower_prob <- min(max(lower_prob, 0), 1 - 1e-12)

  u <- runif(1, min = lower_prob, max = 1)

  qnorm(u, mean = mean, sd = sd)
}
#' Sample from a positive truncated Gaussian full conditional
#'
#' Uses a Gibbs sampler to sample approximately from a multivariate normal full
#' conditional truncated to the positive orthant. The Gaussian distribution is
#' parameterized by an unnormalized mean vector and a precision matrix.
#'
#' @param mean_post_unnorm Numeric vector or one-column matrix containing the
#'   unnormalized posterior mean \eqn{h}.
#' @param prec_post Positive definite posterior precision matrix \eqn{Q}.
#' @param init Numeric vector, matrix or array used as the initial value of the
#'   Gibbs sampler.
#' @param n_gibbs Integer. Number of Gibbs sweeps.
#'
#' @return Numeric vector sampled approximately from
#'   `N(Q^{-1} h, Q^{-1})` truncated to `(0, Inf)^d`.
#'
#' @export
sample_from_param_fullcond_tnorm_fast <- function(
  mean_post_unnorm,
  prec_post,
  init,
  n_gibbs = 3
) {
  # h is the unnormalized mean vector, Q is the precision matrix
  h <- as.numeric(mean_post_unnorm)
  Q <- as.matrix(prec_post)

  # Enforce numerical symmetry once
  Q <- (Q + t(Q)) / 2

  d <- length(h)
  x <- pmax(as.numeric(init), 1e-10)

  Q_diag <- diag(Q)
  Qx <- as.numeric(Q %*% x)

  for (iter in seq_len(n_gibbs)) {
    for (j in seq_len(d)) {
      # Conditional precision is Q[j, j]
      cond_var <- 1 / Q_diag[j]
      cond_sd <- sqrt(cond_var)

      # Conditional mean:
      # (h_j - sum_{l != j} Q[j,l] x_l) / Q[j,j]
      cond_mean <- (h[j] - (Qx[j] - Q_diag[j] * x[j])) / Q_diag[j]

      old_xj <- x[j]
      new_xj <- rtnorm_pos(cond_mean, cond_sd)

      if (new_xj != old_xj) {
        x[j] <- new_xj

        # Update Q %*% x cheaply instead of recomputing it
        Qx <- Qx + Q[, j] * (new_xj - old_xj)
      }
    }
  }

  x
}
#' Density of a normal plus scaled absolute normal variable
#'
#' Evaluates the density of
#'
#' \deqn{
#' X = \mu + \delta |\Psi| + \epsilon,
#' }
#'
#' where \eqn{\Psi \sim N(0, 1)} and
#' \eqn{\epsilon \sim N(0, \sigma^2)}.
#'
#' @param x Numeric vector of quantiles.
#' @param mu Location parameter.
#' @param delta Scale/skewness parameter multiplying the absolute normal term.
#' @param sigma Positive standard deviation of the Gaussian noise.
#' @param log Logical. If `TRUE`, returns the log density.
#'
#' @return Numeric vector of density or log-density values.
#'
#' @export
d_skew_absnorm <- function(x, mu = 0, delta = 1, sigma = 1, log = FALSE) {
  omega <- sqrt(sigma^2 + delta^2)
  z <- (x - mu) / omega
  alpha <- delta / sigma

  log_density <- log(2) - log(omega) + dnorm(z, log = TRUE) +
    pnorm(alpha * z, log.p = TRUE)

  if (log) {
    return(log_density)
  }

  exp(log_density)
}

#' Simulate a strongly correlated correlation matrix
#'
#' Simulates a positive definite correlation matrix using a one-factor covariance
#' construction. Smaller `noise` and larger `strength` produce stronger
#' marginal correlations.
#'
#' @param d Integer. Dimension of the correlation matrix.
#' @param strength Numeric lower bound for the absolute factor loadings.
#' @param noise Positive diagonal uniqueness/noise term.
#' @param seed Optional integer seed for reproducibility.
#'
#' @return A `d x d` positive definite correlation matrix.
#'
#' @export
simulate_corr_strong <- function(d, strength = 0.8, noise = 0.2, seed = NULL) {
  if (!is.null(seed)) {
    set.seed(seed)
  }

  # Common latent factor loadings
  loadings <- runif(d, min = strength, max = 0.98)

  # Random signs allow positive and negative strong correlations
  signs <- sample(c(-1, 1), d, replace = TRUE)
  loadings <- loadings * signs

  # One-factor covariance: lambda lambda' + diagonal uniqueness
  Sigma <- tcrossprod(loadings)
  diag(Sigma) <- diag(Sigma) + noise

  # Convert covariance to correlation
  Corr <- cov2cor(Sigma)

  Corr
}




#' Find intercept and factor columns in a model matrix
#'
#' Identifies the columns of a model matrix corresponding to the intercept and
#' to factor variables in a regression formula.
#'
#' @param reg Formula used to construct the model matrix.
#' @param covariates Data frame containing the variables used in `reg`.
#'
#' @return Integer vector with the column indices of the intercept and factor
#'   terms in `model.matrix(reg, data = covariates)`.
#'
#' @examples
#' covariates <- data.frame(
#'   time = c(10, 20, 30, 40),
#'   class = factor(c("A", "B", "A", "A")),
#'   age = c(10, 20, 30, 40),
#'   aaaaclass = factor(c("A", "B", "A", "C"))
#' )
#'
#' reg <- ~ time + class + age + aaaaclass
#'
#' idx <- find_index_factor_reg(reg, covariates)
#' colnames(model.matrix(reg, data = covariates))[idx]
#'
#' @export
find_index_factor_reg <- function(reg, covariates) {
  aa <- model.matrix(reg, data = covariates)
  factor_names <- names(attr(aa, "contrasts"))
  assign <- attr(aa, "assign")
  term_labels <- attr(terms(reg), "term.labels")
  factor_terms <- which(term_labels %in% factor_names)
  idx <- which(assign == 0 | assign %in% factor_terms)
  return(idx)
}
