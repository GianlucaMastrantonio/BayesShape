#' Run MCMC for matrix-valued landmark data under equivalence transformations
#'
#' Samples model parameters for matrix-valued observations whose nuisance
#' position, rotation, reflection and scale transformations may be removed or
#' estimated. Each observation is a `k x 2` landmark matrix stored as a slice of
#' a `k x p x n` array.
#'
#' The observed matrix \eqn{Y_i} is transformed back to the latent coordinate
#' system as
#'
#' \deqn{
#' U_i =
#' \frac{(Y_i - \eta_i) R_i E_i}{\lambda_i}.
#' }
#'
#' With column-wise vectorization, this is represented as
#'
#' \deqn{
#' \operatorname{vec}(U_i)
#' =
#' \frac{
#' (E_i^\top \otimes I_k)
#' (R_i^\top \otimes I_k)
#' \{\operatorname{vec}(Y_i) - \operatorname{vec}(\eta_i)\}
#' }{\lambda_i}.
#' }
#'
#' The rotation matrix is parameterized by the angle \eqn{\theta_i} as
#'
#' \deqn{
#' R_i =
#' \begin{pmatrix}
#' \cos(\theta_i) & -\sin(\theta_i) \\
#' \sin(\theta_i) & \cos(\theta_i)
#' \end{pmatrix}.
#' }
#'
#' The reflection matrix is
#'
#' \deqn{
#' E_i =
#' \begin{pmatrix}
#' 1 & 0 \\
#' 0 & e_i
#' \end{pmatrix},
#' \qquad e_i \in \{-1, 1\}.
#' }
#'
#' The latent model is
#'
#' \deqn{
#' \operatorname{vec}(U_i)
#' =
#' X_i \alpha + \Psi_i \delta + \epsilon_i,
#' \qquad
#' \epsilon_i \sim N(0, \Sigma),
#' }
#'
#' where \eqn{X_i} is the extended covariate design matrix and \eqn{\Psi_i}
#' is a diagonal matrix built from the latent skewness/random-effect variables
#' \eqn{\psi_i}. For `model = "Norm"`, \eqn{\psi_i} is fixed to zero.
#'
#' @param ydata Numeric array of observed landmark data with dimension
#'   `k x p x n`, where `ydata[, , i]` is the `k x p` matrix for observation
#'   `i`. Currently `p` must be 2.
#' @param model Character string specifying the model. Currently supported
#'   values are `"Norm"`, `"Temp"` and `"Skew"`.
#' @param covariates Data frame or object coercible to a data frame containing
#'   the covariates used by `reg`.
#' @param reg Formula used to construct the covariate model matrix via
#'   [stats::model.matrix()].
#' @param init_alpha Numeric array of initial regression coefficients with
#'   dimension `k x p x m`, where `m` is the number of columns in the covariate
#'   design matrix.
#' @param init_sigma Initial covariance matrix of dimension `(k * p) x (k * p)`.
#' @param init_psi Numeric array of initial latent `psi` values with dimension
#'   `k x p x n`.
#' @param init_delta Numeric matrix of initial skewness/loading parameters with
#'   dimension `k x p`.
#' @param init_ar Numeric matrix of initial temporal autoregressive parameters
#'   with dimension `k x p`. Used only when `model = "Temp"`.
#' @param init_eta Numeric matrix of initial translations with dimension
#'   `2 x n`; column `i` contains the translation for observation `i`.
#' @param init_theta Numeric matrix of initial rotation angles with dimension
#'   `1 x n`.
#' @param init_ei Numeric matrix of initial reflection indicators with dimension
#'   `1 x n`. Values are usually `-1` or `1`.
#' @param init_lambda Numeric matrix of initial scale parameters with dimension
#'   `1 x n`; values should be positive.
#' @param remove_position Logical. If `FALSE`, translations are fixed to zero.
#' @param remove_rotation Logical. If `FALSE`, rotations are fixed to zero.
#' @param remove_reflection Logical. If `FALSE`, reflections are fixed to one.
#' @param remove_size Logical. If `FALSE`, scale parameters are fixed to one.
#' @param iterations Integer. Total number of MCMC iterations.
#' @param burnin Integer. Number of initial iterations discarded as burn-in.
#' @param thin Integer. Thinning interval after burn-in.
#' @param prior_alpha List defining the Gaussian prior for \eqn{\alpha}. Must
#'   contain `mean`, a vector of length `k * p * m`, and `var`, a covariance
#'   matrix of dimension `(k * p * m) x (k * p * m)`.
#' @param prior_delta List defining the Gaussian prior for \eqn{\delta}. Must
#'   contain `mean`, a vector of length `k * p`, and `var`, a covariance matrix
#'   of dimension `(k * p) x (k * p)`.
#' @param prior_sigma List defining the inverse-Wishart prior for \eqn{\Sigma}.
#'   Must contain `df`, the degrees of freedom, and `Sigma`, a positive definite
#'   scale matrix of dimension `(k * p) x (k * p)`.
#'
#' @return A list with:
#' \describe{
#'   \item{model}{A list containing `ydata`, `model`, `covariates`, `reg`,
#'   `xcov` and `xcov_ext`. `xcov_ext` is an array of extended design matrices
#'   with dimension `(k * p) x (k * p * m) x n`.}
#'   \item{parameters}{A list of posterior samples:
#'   \describe{
#'     \item{alpha}{Array with dimension `k x p x m x S`.}
#'     \item{delta}{Array with dimension `k x p x S`.}
#'     \item{sigma}{Array with dimension `(k * p) x (k * p) x S`.}
#'     \item{psi}{Array with dimension `k x p x n x S`.}
#'   }}
#'   \item{transformed_parameters}{A list containing derived posterior samples:
#'   `xalpha`, `psidelta`, `xalpha_psidelta`, `cond_mean_temp`, `mean_norm`,
#'   `mean_skew`, `var_norm`, `var_ar` and `var_skew`.}
#' }
#' where `S = floor((iterations - burnin) / thin)`.
#'
#' @details
#' The function assumes two-dimensional landmark data, so `dim(ydata)[2]` must
#' be 2. Matrix vectorization follows R's column-wise convention.
#'
#' The Gaussian full conditional for \eqn{(\alpha, \delta)} is parameterized by
#' a posterior precision matrix and an unnormalized posterior mean vector. The
#' covariance matrix \eqn{\Sigma} is sampled from its inverse-Wishart full
#' conditional.
#'
#' The current implementation stores extended covariate and `psi` design
#' matrices as dense arrays.
#'
#' @export
mcmc_samp <- function(
  ydata,
  model =  c("Norm", "Temp", "Skew"),
  covariates,
  reg,
  init_alpha,
  init_sigma,
  init_psi,
  init_delta,
  init_ar,
  init_eta,
  init_theta,
  init_ei,
  init_lambda,
  remove_position,
  remove_rotation,
  remove_reflection,
  remove_size,
  iterations,
  burnin,
  thin,
  prior_alpha,
  prior_delta,
  prior_sigma,
  sd_ar = 0.1,
  sd_theta = 0.1,
  sd_lambda = 0.1,
  a_adapt = 1000,
  b_adapt = 1200,
  n_batch = 50,
  sd_delta = 0.1,
  acc_target = 0.234,
  type_mcmc = 1

) {

  if (type_mcmc == 1) {
    return(
      mcmc_samp_type1(ydata,
        model = model,
        covariates = covariates,
        reg = reg,
        init_alpha = init_alpha,
        init_sigma = init_sigma,
        init_psi = init_psi,
        init_delta = init_delta,
        init_ar = init_ar,
        init_eta = init_eta,
        init_theta = init_theta,
        init_ei = init_ei,
        init_lambda = init_lambda,
        remove_position = remove_position,
        remove_rotation = remove_rotation,
        remove_reflection = remove_reflection,
        remove_size = remove_size,
        iterations = iterations,
        burnin = burnin,
        thin = thin,
        prior_alpha = prior_alpha,
        prior_delta = prior_delta,
        prior_sigma = prior_sigma,
        sd_ar = sd_ar,
        sd_theta = sd_theta,
        sd_lambda = sd_lambda,
        sd_delta = sd_delta,
        a_adapt = a_adapt,
        b_adapt = b_adapt,
        n_batch = n_batch,
        acc_target = acc_target
      )
    )
  }
  if (type_mcmc == 2) {
    return(
      mcmc_samp_type2(ydata,
        model = model,
        covariates = covariates,
        reg = reg,
        init_alpha = init_alpha,
        init_sigma = init_sigma,
        init_psi = init_psi,
        init_delta = init_delta,
        init_ar = init_ar,
        init_eta = init_eta,
        init_theta = init_theta,
        init_ei = init_ei,
        init_lambda = init_lambda,
        remove_position = remove_position,
        remove_rotation = remove_rotation,
        remove_reflection = remove_reflection,
        remove_size = remove_size,
        iterations = iterations,
        burnin = burnin,
        thin = thin,
        prior_alpha = prior_alpha,
        prior_delta = prior_delta,
        prior_sigma = prior_sigma,
        sd_ar = sd_ar,
        sd_theta = sd_theta,
        sd_lambda = sd_lambda,
        sd_delta = sd_delta,
        a_adapt = a_adapt,
        b_adapt = b_adapt,
        n_batch = n_batch,
        acc_target = acc_target
      )
    )
  }
  if (type_mcmc == 3) {
    return(
      mcmc_samp_type3(ydata,
        model = model,
        covariates = covariates,
        reg = reg,
        init_alpha = init_alpha,
        init_sigma = init_sigma,
        init_psi = init_psi,
        init_delta = init_delta,
        init_ar = init_ar,
        init_eta = init_eta,
        init_theta = init_theta,
        init_ei = init_ei,
        init_lambda = init_lambda,
        remove_position = remove_position,
        remove_rotation = remove_rotation,
        remove_reflection = remove_reflection,
        remove_size = remove_size,
        iterations = iterations,
        burnin = burnin,
        thin = thin,
        prior_alpha = prior_alpha,
        prior_delta = prior_delta,
        prior_sigma = prior_sigma,
        sd_ar = sd_ar,
        sd_theta = sd_theta,
        sd_lambda = sd_lambda,
        sd_delta = sd_delta,
        a_adapt = a_adapt,
        b_adapt = b_adapt,
        n_batch = n_batch,
        acc_target = acc_target
      )
    )
  }
  if (type_mcmc == 4) {
    return(
      mcmc_samp_type4(ydata,
        model = model,
        covariates = covariates,
        reg = reg,
        init_alpha = init_alpha,
        init_sigma = init_sigma,
        init_psi = init_psi,
        init_delta = init_delta,
        init_ar = init_ar,
        init_eta = init_eta,
        init_theta = init_theta,
        init_ei = init_ei,
        init_lambda = init_lambda,
        remove_position = remove_position,
        remove_rotation = remove_rotation,
        remove_reflection = remove_reflection,
        remove_size = remove_size,
        iterations = iterations,
        burnin = burnin,
        thin = thin,
        prior_alpha = prior_alpha,
        prior_delta = prior_delta,
        prior_sigma = prior_sigma,
        sd_ar = sd_ar,
        sd_theta = sd_theta,
        sd_lambda = sd_lambda,
        sd_delta = sd_delta,
        a_adapt = a_adapt,
        b_adapt = b_adapt,
        n_batch = n_batch,
        acc_target = acc_target
      )
    )
  }
  if (type_mcmc == 5) {
    return(
      mcmc_samp_type5(ydata,
        model = model,
        covariates = covariates,
        reg = reg,
        init_alpha = init_alpha,
        init_sigma = init_sigma,
        init_psi = init_psi,
        init_delta = init_delta,
        init_ar = init_ar,
        init_eta = init_eta,
        init_theta = init_theta,
        init_ei = init_ei,
        init_lambda = init_lambda,
        remove_position = remove_position,
        remove_rotation = remove_rotation,
        remove_reflection = remove_reflection,
        remove_size = remove_size,
        iterations = iterations,
        burnin = burnin,
        thin = thin,
        prior_alpha = prior_alpha,
        prior_delta = prior_delta,
        prior_sigma = prior_sigma,
        sd_ar = sd_ar,
        sd_theta = sd_theta,
        sd_lambda = sd_lambda,
        sd_delta = sd_delta,
        a_adapt = a_adapt,
        b_adapt = b_adapt,
        n_batch = n_batch,
        acc_target = acc_target
      )
    )
  }
  if (type_mcmc == 6) {
    return(
      mcmc_samp_type6(ydata,
        model = model,
        covariates = covariates,
        reg = reg,
        init_alpha = init_alpha,
        init_sigma = init_sigma,
        init_psi = init_psi,
        init_delta = init_delta,
        init_ar = init_ar,
        init_eta = init_eta,
        init_theta = init_theta,
        init_ei = init_ei,
        init_lambda = init_lambda,
        remove_position = remove_position,
        remove_rotation = remove_rotation,
        remove_reflection = remove_reflection,
        remove_size = remove_size,
        iterations = iterations,
        burnin = burnin,
        thin = thin,
        prior_alpha = prior_alpha,
        prior_delta = prior_delta,
        prior_sigma = prior_sigma,
        sd_ar = sd_ar,
        sd_theta = sd_theta,
        sd_lambda = sd_lambda,
        sd_delta = sd_delta,
        a_adapt = a_adapt,
        b_adapt = b_adapt,
        n_batch = n_batch,
        acc_target = acc_target
      )
    )
  }
  if (type_mcmc == 7) {
    return(
      mcmc_samp_type7(ydata,
        model = model,
        covariates = covariates,
        reg = reg,
        init_alpha = init_alpha,
        init_sigma = init_sigma,
        init_psi = init_psi,
        init_delta = init_delta,
        init_ar = init_ar,
        init_eta = init_eta,
        init_theta = init_theta,
        init_ei = init_ei,
        init_lambda = init_lambda,
        remove_position = remove_position,
        remove_rotation = remove_rotation,
        remove_reflection = remove_reflection,
        remove_size = remove_size,
        iterations = iterations,
        burnin = burnin,
        thin = thin,
        prior_alpha = prior_alpha,
        prior_delta = prior_delta,
        prior_sigma = prior_sigma,
        sd_ar = sd_ar,
        sd_theta = sd_theta,
        sd_lambda = sd_lambda,
        sd_delta = sd_delta,
        a_adapt = a_adapt,
        b_adapt = b_adapt,
        n_batch = n_batch,
        acc_target = acc_target
      )
    )
  }
  if (type_mcmc == "7legacy") {
    return(
      mcmc_samp_type7_legacy(ydata,
        model = model,
        covariates = covariates,
        reg = reg,
        init_alpha = init_alpha,
        init_sigma = init_sigma,
        init_psi = init_psi,
        init_delta = init_delta,
        init_ar = init_ar,
        init_eta = init_eta,
        init_theta = init_theta,
        init_ei = init_ei,
        init_lambda = init_lambda,
        remove_position = remove_position,
        remove_rotation = remove_rotation,
        remove_reflection = remove_reflection,
        remove_size = remove_size,
        iterations = iterations,
        burnin = burnin,
        thin = thin,
        prior_alpha = prior_alpha,
        prior_delta = prior_delta,
        prior_sigma = prior_sigma,
        sd_ar = sd_ar,
        sd_theta = sd_theta,
        sd_lambda = sd_lambda,
        sd_delta = sd_delta,
        a_adapt = a_adapt,
        b_adapt = b_adapt,
        n_batch = n_batch,
        acc_target = acc_target
      )
    )
  }
  stop("type_mcmc must be one of 1, 2, 3, 4, 5, 6, 7 or \"7legacy\"") # 2026-12-16: unknown types returned NULL
}
