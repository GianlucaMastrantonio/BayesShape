#' Simulate Matrix-Valued Landmark Data
#'
#' Simulates matrix-valued landmark observations under normal, skew and temporal
#' models, with and without covariate effects. The function first simulates
#' latent aligned configurations and then creates transformation parameters for
#' position, rotation, reflection and scale.
#'
#' Each observation is a numeric matrix with `k` landmarks and `p` coordinates.
#' Observation-level quantities such as `U`, `psi` and `mu` are returned as
#' arrays of dimension `k x p x n`, where `U[, , i]` is the `k x p` matrix for
#' observation `i`.
#'
#' Vectorization follows the standard R column-wise convention: first all
#' entries of the first coordinate, then all entries of the second coordinate,
#' and so on.
#'
#' The simulated aligned models are:
#' \describe{
#'   \item{Normal}{`U_i = mu_i + epsilon_i`.}
#'   \item{Skew}{`U_i = mu_i + Delta_skew psi_i + epsilon_i`, where
#'   `psi_i` has independent positive half-normal entries.}
#'   \item{Temporal}{`U_i = mu_i + Delta_temp psi_i + epsilon_i`, where each
#'   component of `psi_i` follows a stationary AR(1) process with unit marginal
#'   variance.}
#' }
#'
#' For covariate models, the input formula `reg` must not contain an intercept.
#' The function adds the reference coordinates `coords` as the intercept term
#' internally.
#'
#' @param coords Numeric `k x p` matrix of reference landmark coordinates.
#' @param sigma_variances_normal Numeric `k x p` matrix of marginal Gaussian
#'   error variances for the normal model.
#' @param sigma_variances_skew Numeric `k x p` matrix of marginal Gaussian
#'   error variances for the skew model.
#' @param sigma_variances_temporal Numeric `k x p` matrix of marginal Gaussian
#'   error variances for the temporal model.
#' @param sigma_correlations_normal Numeric correlation matrix of dimension
#'   `(k * p) x (k * p)` for the normal model Gaussian errors.
#' @param sigma_correlations_skew Numeric correlation matrix of dimension
#'   `(k * p) x (k * p)` for the skew model Gaussian errors.
#' @param sigma_correlations_temporal Numeric correlation matrix of dimension
#'   `(k * p) x (k * p)` for the temporal model Gaussian errors.
#' @param delta_skew Numeric `k x p` matrix of skew loading parameters.
#' @param delta_temp Numeric non-negative `k x p` matrix of temporal loading
#'   parameters.
#' @param arpar Numeric `k x p` matrix of AR(1) parameters for the temporal
#'   latent process. Each entry should lie in `(-1, 1)`.
#' @param n Integer. Number of observations to simulate.
#' @param reg Formula used to build the covariate design matrix via
#'   [stats::model.matrix()]. The formula must not contain an intercept.
#' @param reg_coef Numeric array of dimension `k x p x m`, where `m` is the
#'   number of columns of the design matrix generated from `reg`.
#' @param covariates Data frame containing the covariates used in `reg`. It must
#'   have `n` rows.
#' @param seed_sim Optional integer seed used for reproducibility.
#' @param replications Integer. Number of transformation replicates generated
#'   for each difficulty level.
#' @param sets Integer. Number of non-identity transformation difficulty levels.
#'
#' @return A list with elements:
#' \describe{
#'   \item{k}{Number of landmarks.}
#'   \item{p}{Number of coordinates.}
#'   \item{n}{Number of observations.}
#'   \item{coords}{Reference coordinate matrix.}
#'   \item{models}{A list containing six simulated model objects:
#'   `norm_no_cov`, `norm_cov`, `temp_no_cov`, `temp_cov`, `skew_no_cov` and
#'   `skew_cov`.}
#'   \item{transformations}{A list containing arrays of nuisance transformation
#'   parameters: `theta`, `eta`, `lambda` and `ei`. Their dimensions are,
#'   respectively, `1 x (sets + 1) x replications x n`,
#'   `2 x (sets + 1) x replications x n`,
#'   `1 x (sets + 1) x replications x n` and
#'   `1 x (sets + 1) x replications x n`. The first difficulty level is the
#'   identity/no-effect transformation.}
#' }
#'
#' Each object in `models` contains:
#' \describe{
#'   \item{U}{Numeric array of simulated aligned observations with dimension
#'   `k x p x n`.}
#'   \item{psi}{Numeric array of latent variables with dimension `k x p x n`.
#'   For the normal model this is zero; for the skew model it is positive
#'   half-normal; for the temporal model it is AR(1) with unit marginal
#'   variance.}
#'   \item{sigma}{Gaussian error covariance matrix of dimension
#'   `(k * p) x (k * p)`.}
#'   \item{delta}{Numeric `k x p` matrix of loading parameters used in the
#'   corresponding model.}
#'   \item{alpha}{Coefficient array. For no-covariate models this has dimension
#'   `k x p x 1`; for covariate models this has dimension `k x p x (m + 1)`,
#'   with the first slice equal to `coords`.}
#'   \item{mu}{Numeric array of mean matrices with dimension `k x p x n`.}
#'   \item{reg_coef}{Same coefficient array stored in `alpha`.}
#'   \item{cov_mat_ext}{Array of extended covariate design matrices, with one
#'   slice per observation.}
#'   \item{reg}{Regression formula associated with the model.}
#'   \item{covariates}{Covariate data frame associated with the model.}
#' }
#'
#' Temporal model objects additionally contain:
#' \describe{
#'   \item{ar}{Numeric `k x p` matrix of AR(1) parameters.}
#'   \item{ar_component}{Numeric array equal to `Delta_temp psi_i`, with
#'   dimension `k x p x n`.}
#'   \item{coord_plus_ar}{Numeric array equal to `coords + ar_component`, with
#'   dimension `k x p x n`. This does not include covariate effects.}
#' }
#'
#' @export
create_datasets <- function(
  coords,
  # varianze e correlazioni sono si sigma
  sigma_variances_normal,
  sigma_variances_skew,
  sigma_variances_temporal,
  sigma_correlations_normal,
  sigma_correlations_skew,
  sigma_correlations_temporal,
  delta_skew,
  delta_temp,
  arpar,
  n,
  reg,
  reg_coef,
  covariates,
  seed_sim,
  replications, 
  sets ,
  min_k,
  n_miss 
) {
  set.seed(seed_sim)
  #print("Ricordarsi che per costruzioni le cooordinate devono essere identificate, con un valore a 0,0, uno a x,0")
  k <- nrow(coords)
  p <- ncol(coords)

  check_matrix_dim(coords, k, p, "coords")
  check_matrix_dim(sigma_variances_normal, k, p, "variances")
  check_matrix_dim(sigma_variances_skew, k, p, "variances")
  check_matrix_dim(sigma_variances_temporal, k, p, "variances")
  check_matrix_dim(delta_skew, k, p, "delta")
  check_matrix_dim(delta_temp, k, p, "delta")
  check_matrix_dim(arpar, k, p, "arpar")
  check_matrix_dim(sigma_correlations_normal, k * p, k * p, "correlations")
  check_matrix_dim(sigma_correlations_skew, k * p, k * p, "correlations")
  check_matrix_dim(sigma_correlations_temporal, k * p, k * p, "correlations")
  if(any(delta_temp<0))
  {
    stop("delta_temp must be non-negative")
  }
  if(nrow(covariates) != n)
  {
    stop("Number of rows in covariates must be equal to n")
  }
  # check_array_dim(reg_coef, c(k, p, 10), "reg_coef")z

  # varinza della normale
  sigma_norm <- diag(c(sigma_variances_normal)^0.5) %*% sigma_correlations_normal %*% diag(c(sigma_variances_normal)^0.5)
  sigma_skew <- diag(c(sigma_variances_skew)^0.5) %*% sigma_correlations_skew %*% diag(c(sigma_variances_skew)^0.5)
  sigma_temp <- diag(c(sigma_variances_temporal)^0.5) %*% sigma_correlations_temporal %*% diag(c(sigma_variances_temporal)^0.5)
  
  
  
  #base_var <- diag(c(variances)^0.5) %*% correlations %*% diag(c(variances)^0.5)

  delta_mat_norm <- diag(0, k * p)
  delta_mat_skew <- diag(c(delta_skew))
  delta_mat_temp <- diag(c(delta_temp))
  ## cosa da aggiungere alla varianza per ottenere la varianza finale della normal
  #c_mat_norm <- diag(c(delta)) * sqrt(1 - 2 / pi)

  ##
  #add_to_var_skew <- delta_mat_skew %*% t(delta_mat_skew)
  #add_to_var_temp <- delta_mat_temp %*% t(delta_mat_temp)
  #add_to_var_norm <- c_mat_norm %*% t(c_mat_norm)

  ## matrice sigma
  #sigma_skew <- base_var
  #sigma_temp <- base_var
  #sigma_norm <- base_var + add_to_var_norm
  # sigma_clust <-
  # for (i in 1:k)
  # {
  #  sigma_clust[(i - 1) * p + 1:p, (i - 1) * p + 1:p] <- sigma_norm[(i - 1) * p + 1:p, (i - 1) * p + 1:p]
  # }

  ## psi
  psi_norm <- vector("list", n)
  psi_skew <- vector("list", n)
  psi_temp <- vector("list", n)

  for (iobs in 1:n) {
    psi_norm[[iobs]] <- matrix(0, nrow = k, ncol = p)

    psi_skew[[iobs]] <- matrix(
      abs(rnorm(k * p, 0, 1)),
      nrow = k,
      ncol = p
    )

    psi_temp[[iobs]] <- matrix(0, nrow = k, ncol = p)
  }

  psi_temp[[1]] <- matrix(
    rnorm(k * p, 0, 1),
    nrow = k,
    ncol = p
  )

  for (iobs in 2:n) {
    psi_temp[[iobs]] <-
      arpar * psi_temp[[iobs - 1]] +
      matrix(
        rnorm(k * p, 0, sqrt(1 - arpar^2)),
        nrow = k,
        ncol = p
      )
  }
  # mean
  cov_mat <- model.matrix(reg, data = covariates)
  if (colnames(cov_mat)[1] == "(Intercept)") {
    stop("Intercept not allowed in the model matrix")
  }
  m_cov <- ncol(cov_mat)
  check_array_dim(reg_coef, c(k, p, m_cov), "reg_coef")

  cov_mat_ext <- vector("list", n)
  mean_vec <- vector("list", n)
  for (iobs in 1:n) {
    cov_mat_ext[[iobs]] <- create_cov_mat_ext(cov_mat, k, p, iobs)
    mean_vec[[iobs]] <- matrix(cov_mat_ext[[iobs]] %*% c(reg_coef), ncol = p)
  }
 
  # ! simulazioni e creazioni oggetti da esportare
  epsilon <- array(rnorm(k * p * n), dim = c(k, p, n))
  Unorm_no_cov <- vector("list", n)
  Utemp_no_cov <- vector("list", n)
  Uskew_no_cov <- vector("list", n)
  chol_sigma_norm <- t(chol(sigma_norm))
  chol_sigma_temp <- t(chol(sigma_temp))
  chol_sigma_skew <- t(chol(sigma_skew))
  ar_component <- vector("list", n)
  coord_plus_ar <- vector("list", n)
  for (iobs in 1:n)
  {
    Unorm_no_cov[[iobs]] <- matrix(c(coords) + delta_mat_norm %*% c(psi_norm[[iobs]]) + chol_sigma_norm %*% c(epsilon[, , iobs]), ncol = p)
    ar_component[[iobs]] <- matrix(delta_mat_temp %*% c(psi_temp[[iobs]]), ncol = p)
    coord_plus_ar[[iobs]] <- coords + ar_component[[iobs]]
    Utemp_no_cov[[iobs]] <- matrix(c(coords) + delta_mat_temp %*% c(psi_temp[[iobs]]) + chol_sigma_temp %*% c(epsilon[, , iobs]), ncol = p)
    Uskew_no_cov[[iobs]] <- matrix(c(coords) + delta_mat_skew %*% c(psi_skew[[iobs]]) + chol_sigma_skew %*% c(epsilon[, , iobs]), ncol = p)
  }

  Unorm_cov <- vector("list", n)
  Utemp_cov <- vector("list", n)
  Uskew_cov <- vector("list", n)
  for (iobs in 1:n)
  {
    Unorm_cov[[iobs]] <- Unorm_no_cov[[iobs]] + mean_vec[[iobs]]
    Utemp_cov[[iobs]] <- Utemp_no_cov[[iobs]] + mean_vec[[iobs]]
    Uskew_cov[[iobs]] <- Uskew_no_cov[[iobs]] + mean_vec[[iobs]]
  }

  ## regressors
  reg_coef_no_cov <- array(c(coords), dim = c(k, p, 1))
  cov_mat_ext_no_cov <- vector("list", n)
  mean_vec_no_cov <- vector("list", n)
  for (iobs in 1:n) {
    cov_mat_ext_no_cov[[iobs]] <- create_cov_mat_ext(matrix(1, nrow = n), k, p, iobs)
    mean_vec_no_cov[[iobs]] <- matrix(cov_mat_ext_no_cov[[iobs]] %*% c(reg_coef_no_cov), ncol = p)
  }


  # SIM 2026-12-16: the true coefficients are written in the parametrisation of the saved formula
  # update(reg, ~ . + 1), the one used by the MCMC. With factors, cbind(1, model.matrix(reg)) has one column
  # more than model.matrix(update(reg, ~ . + 1)) (it keeps every level), and the stored alpha did not match
  # the model. The two design matrices span the same space, so the coefficients are mapped exactly; the
  # simulated data do not change.
  cov_mat_gen <- cbind(1, cov_mat)
  cov_mat_fit <- model.matrix(update(reg, ~ . + 1), data = covariates)
  map_coef <- qr.solve(cov_mat_fit, cov_mat_gen)
  if (max(abs(cov_mat_fit %*% map_coef - cov_mat_gen)) > 1e-8) {
    stop("the design of update(reg, ~ . + 1) does not span the design of reg plus an intercept")
  }
  reg_coef_cov <- array(matrix(c(c(coords), reg_coef), nrow = k * p) %*% t(map_coef), dim = c(k, p, ncol(cov_mat_fit)))
  cov_mat_ext_cov <- vector("list", n)
  mean_vec_cov <- vector("list", n)
  for (iobs in 1:n) {
    cov_mat_ext_cov[[iobs]] <- create_cov_mat_ext(cov_mat_fit, k, p, iobs)
    mean_vec_cov[[iobs]] <- matrix(cov_mat_ext_cov[[iobs]] %*% c(reg_coef_cov), ncol = p)
  }

  # mixture
  # SECTION: normal


  ret_norm_no_cov <- list(
    U = simplify2array(Unorm_no_cov),
    psi = simplify2array(psi_norm),
    sigma = sigma_norm,
    delta = matrix(diag(delta_mat_norm), ncol = p),
    delta_mat = delta_mat_norm,
    alpha = reg_coef_no_cov,
    mu = simplify2array(mean_vec_no_cov),
    reg_coef = reg_coef_no_cov,
    cov_mat_ext = simplify2array(cov_mat_ext_no_cov),
    reg = ~1,
    covariates = data.frame(rep(1, n))
  )

  ret_norm_cov <- list(
    U = simplify2array(Unorm_cov),
    psi = simplify2array(psi_norm),
    sigma = sigma_norm,
    delta = matrix(diag(delta_mat_norm), ncol = p),
    delta_mat = delta_mat_norm,
    alpha = reg_coef_cov,
    mu = simplify2array(mean_vec_cov),
    reg_coef = reg_coef_cov,
    cov_mat_ext = simplify2array(cov_mat_ext_cov),
    reg = update(reg, ~ . + 1),
    covariates = covariates
  )
  # SECTION: temporal
  ret_temp_no_cov <- list(
    U = simplify2array(Utemp_no_cov),
    psi = simplify2array(psi_temp),
    sigma = sigma_temp,
    delta = matrix(diag(delta_mat_temp), ncol = p),
    delta_mat = delta_mat_temp,
    alpha = reg_coef_no_cov,
    mu = simplify2array(mean_vec_no_cov),
    reg_coef = reg_coef_no_cov,
    cov_mat_ext = simplify2array(cov_mat_ext_no_cov),
    reg = ~1,
    covariates = data.frame(rep(1, n)),
    ar = arpar,
    ar_mat = diag(c(arpar)),
    ar_component = simplify2array(ar_component),
    var_marg_time = sigma_temp + delta_mat_temp %*% t(delta_mat_temp),
    var_cond_ar = sigma_temp + (delta_mat_temp %*% t(delta_mat_temp))* diag((1 - c(arpar)^2)),
    coord_plus_ar = simplify2array(coord_plus_ar)
  )

  ret_temp_cov <- list(
    U = simplify2array(Utemp_cov),
    psi = simplify2array(psi_temp),
    sigma = sigma_temp,
    delta = matrix(diag(delta_mat_temp), ncol = p),
    delta_mat = delta_mat_temp,
    alpha = reg_coef_cov,
    mu = simplify2array(mean_vec_cov),
    reg_coef = reg_coef_cov,
    cov_mat_ext = simplify2array(cov_mat_ext_cov),
    reg = update(reg, ~ . + 1),
    covariates = covariates,
    ar = arpar,
    ar_mat = diag(c(arpar)),
    var_marg_time = sigma_temp + delta_mat_temp %*% t(delta_mat_temp),
    var_cond_ar = sigma_temp + (delta_mat_temp %*% t(delta_mat_temp) )* diag((1 - c(arpar)^2)),
    ar_component = simplify2array(ar_component),
    coord_plus_ar = simplify2array(coord_plus_ar)
  )
  # SECTION: skew
  ret_skew_no_cov <- list(
    U = simplify2array(Uskew_no_cov),
    psi = simplify2array(psi_skew),
    sigma = sigma_skew,
    delta = matrix(diag(delta_mat_skew), ncol = p),
    delta_mat = delta_mat_skew,
    alpha = reg_coef_no_cov,
    mu = simplify2array(mean_vec_no_cov),
    reg_coef = reg_coef_no_cov,
    cov_mat_ext = simplify2array(cov_mat_ext_no_cov),
    reg = ~1,
    covariates = data.frame(rep(1, n))
  )

  ret_skew_cov <- list(
    U = simplify2array(Uskew_cov),
    psi = simplify2array(psi_skew),
    sigma = sigma_skew,
    delta = matrix(diag(delta_mat_skew), ncol = p),
    delta_mat = delta_mat_skew,
    alpha = reg_coef_cov,
    mu = simplify2array(mean_vec_cov),
    reg_coef = reg_coef_cov,
    cov_mat_ext = simplify2array(cov_mat_ext_cov),
    reg = update(reg, ~ . + 1),
    covariates = covariates
  )

  # ! transformation
  # replications <- 5
  # sets <- 100
  theta <- array(NA, dim = c(1, sets + 1, replications, n))
  eta <- array(NA, dim = c(2, sets + 1, replications, n))
  lambda <- array(NA, dim = c(1, sets + 1, replications, n))
  ei <- array(NA, dim = c(1, sets + 1, replications, n))

  rx <- diff(range(coords[, 1]))
  ry <- diff(range(coords[, 2]))
  #print("A")
  for (id in 1:(sets + 1))
  {
    molt <- (id - 1) / (sets)
    theta[1, id, , ] <- runif(replications * n, -pi * molt, pi * molt)
    eta[1, id, , ] <- runif(replications * n, -rx / 2 * molt, rx / 2 * molt) # SIM 2026-12-16: the minimum was rx / 2 * molt (x translation not random)
    eta[2, id, , ] <- runif(replications * n, -ry / 2 * molt, ry / 2 * molt)
    #print("B")
    if (id == 1) {
      lambda[1, id, , ] <- 1
    } else {
      lambda[1, id, , ] <- 2^(runif(replications * n, 0, molt * 2))
    }
    # lambda[1, id, , ] <- runif(replications * n, 1, (5 + molt))
    # print("C")
    if (id == 1) {
      ei[1, id, , ] <- 1
    } else {
      seq_p <- seq(0, 0.5, length.out = sets + 1)
      ei[1, id, , ] <- sample(c(-1, 1), replications * n, replace = T, prob = c(seq_p[id], 1 - seq_p[id]))
    }
  }

  ## MIXUTRE
  #Y_list <- list()
  clust <- list()
  k_clust <- c()
  index_miss <- list()
  
  for (iobs in 1:n)
  {
    index_miss[[iobs]] <- sample(1:k, sample(0:n_miss,1), replace = F)
    k_clust[iobs] <- sample(min_k:k, 1)
    clust[[iobs]] <- sample(1:k, k_clust[iobs], replace = F)
   # Y_list[[iobs]] <- mcmc_data$Y[clust[[iobs]], , iobs]
  }
  
  ret <- list(
    k = k,
    p = p,
    n = n,
    coords = coords,
    clust = clust,
    k_clust = k_clust,
    index_miss = index_miss,
    models = list(
      norm_no_cov = ret_norm_no_cov,
      norm_cov = ret_norm_cov,
      temp_no_cov = ret_temp_no_cov,
      temp_cov = ret_temp_cov,
      skew_no_cov = ret_skew_no_cov,
      skew_cov = ret_skew_cov
    ),
    transformations = list(
      theta = theta,
      eta = eta,
      lambda = lambda,
      ei = ei
    )
  )
  return(ret)
}

#' Apply geometric transformations to matrix-valued data
#'
#' Applies position, rotation, reflection and size transformations to each
#' observation in a matrix-valued dataset.
#'
#' Each observation is stored in `dataset$U`, a numeric array of dimension
#' `k x p x n`, where `dataset$U[, , i]` is the `k x p` matrix for observation
#' `i`. Rows are landmarks and columns are coordinates. The transformation
#' parameters are read from `dataset_all$transformations`.
#'
#' If a transformation flag is `FALSE`, the corresponding difficulty index is
#' set to `1`, which represents the identity/no-effect transformation. If a
#' transformation flag is `TRUE`, the corresponding difficulty index is
#' increased by one before indexing the transformation arrays.
#'
#' The transformation applied to observation `i` is:
#'
#' \deqn{
#' Y_i = \lambda_i U_i E_i R_i^\top + \eta_i
#' }
#'
#' where `E_i` is the reflection matrix, `R_i` is the rotation matrix,
#' `eta_i` is the translation matrix and `lambda_i` is the size parameter.
#'
#' @param dataset A list containing at least the element `U`, a numeric array
#'   of dimension `k x p x n`.
#' @param dataset_all A list containing the element `transformations`, with
#'   arrays `theta`, `eta`, `ei` and `lambda`.
#' @param position Logical. If `FALSE`, the position difficulty is set to `1`;
#'   otherwise `difficulty_position + 1` is used.
#' @param rotation Logical. If `FALSE`, the rotation difficulty is set to `1`;
#'   otherwise `difficulty_rotation + 1` is used.
#' @param reflection Logical. If `FALSE`, the reflection difficulty is set to
#'   `1`; otherwise `difficulty_reflection + 1` is used.
#' @param size Logical. If `FALSE`, the size difficulty is set to `1`;
#'   otherwise `difficulty_size + 1` is used.
#' @param difficulty_position Integer difficulty level for the position
#'   transformation, before the internal `+1` shift when `position = TRUE`.
#' @param difficulty_rotation Integer difficulty level for the rotation
#'   transformation, before the internal `+1` shift when `rotation = TRUE`.
#' @param difficulty_reflection Integer difficulty level for the reflection
#'   transformation, before the internal `+1` shift when `reflection = TRUE`.
#' @param difficulty_size Integer difficulty level for the size transformation,
#'   before the internal `+1` shift when `size = TRUE`.
#' @param index_rep Integer index selecting the transformation replicate.
#'
#' @details
#' The returned true transformation parameters are stored observation by
#' observation. `true_theta`, `ei_true` and `lambda_true` have dimension
#' `1 x n`, while `eta_true` has dimension `2 x n`.
#'
#' The function currently supports two-dimensional data only, so `p` must be
#' equal to 2.
#'
#' @return A list with:
#' \describe{
#'   \item{Y}{Numeric array of transformed observations with dimension
#'   `k x p x n`.}
#'   \item{true_theta}{`1 x n` matrix of true rotation angles.}
#'   \item{eta_true}{`2 x n` matrix of true translations.}
#'   \item{ei_true}{`1 x n` matrix of true reflection indicators.}
#'   \item{lambda_true}{`1 x n` matrix of true size parameters.}
#' }
#'
#' @export
apply_transformation_to_data <- function(
  dataset,
  dataset_all,
  position,
  rotation,
  reflection,
  size,
  difficulty_position,
  difficulty_rotation,
  difficulty_reflection,
  difficulty_size,
  index_rep
) {
  if (position == F) {
    difficulty_position <- 1
  } else {
    difficulty_position <- difficulty_position + 1
  }
  if (rotation == F) {
    difficulty_rotation <- 1
  } else {
    difficulty_rotation <- difficulty_rotation + 1
  }
  if (reflection == F) {
    difficulty_reflection <- 1
  } else {
    difficulty_reflection <- difficulty_reflection + 1
  }
  if (size == F) {
    difficulty_size <- 1
  } else {
    difficulty_size <- difficulty_size + 1
  }
  n <- dim(dataset$U)[3]
  k <- dim(dataset$U)[1]
  p <- dim(dataset$U)[2]

  if (p != 2) {
    stop("Geometric transformations require p = 2")
  }
  true_theta <- matrix(0, nrow = 1, ncol = n)
  eta_true <- matrix(0, nrow = 2, ncol = n)
  ei_true <- matrix(0, nrow = 1, ncol = n)
  lambda_true <- matrix(0, nrow = 1, ncol = n)

  rmat_trans <- matrix(0, nrow = p, ncol = p)
  eta_mat <- matrix(0, nrow = k, ncol = p)
  e_mat <- diag(1, p)

  Y <- dataset$U
  Y_miss <- dataset$U
  for (iobs in 1:n)
  {
    eta_true[, iobs] <- dataset_all$transformations$eta[1:2, difficulty_position, index_rep, iobs]
    true_theta[1, iobs] <- dataset_all$transformations$theta[1, difficulty_rotation, index_rep, iobs]
    ei_true[, iobs] <- dataset_all$transformations$ei[1, difficulty_reflection, index_rep, iobs]
    lambda_true[, iobs] <- dataset_all$transformations$lambda[1, difficulty_size, index_rep, iobs]


    rmat_trans[] <- t(matrix(c(cos(true_theta[1, iobs]), sin(true_theta[1, iobs]), -sin(true_theta[1, iobs]), cos(true_theta[1, iobs])), nrow = 2, ncol = 2))
    eta_mat[, 1] <- eta_true[1, iobs]
    eta_mat[, 2] <- eta_true[2, iobs]
    e_mat[2, 2] <- ei_true[1, iobs]

    Y[, , iobs] <- lambda_true[1, iobs] * dataset$U[, , iobs] %*% e_mat %*% rmat_trans + eta_mat
    Y_miss[,,iobs] <- Y[, , iobs]
    Y_miss[dataset_all$index_miss[[iobs]], , iobs] <- NA
  }


  ret <- list(Y = Y, Y_miss = Y_miss,true_theta = true_theta, eta_true = eta_true, ei_true = ei_true, lambda_true = lambda_true)
  return(ret)
}
