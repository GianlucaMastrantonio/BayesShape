# MCMC version 7 (2026-12-16): previous version 7 (now mcmc_type7_legacy.R) where a regression without intercept is not allowed (marked # MCMC7 (2026-12-16):).
mcmc_samp_type7 <- function(
  ydata,
  model = c("Norm", "Temp", "Skew"),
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
  sd_delta = 0.1,
  sd_ar = 0.1,
  sd_theta = 0.1,
  sd_lambda = 0.1,
  a_adapt = 1000,
  b_adapt = 1200,
  n_batch = 50,
  acc_target = 0.234
) {
  # ! fine parametri mcmc
  # )
  # {
  # MCMC5: copy of mcmc_samp_type4 where every update except Sigma is done
  # with the missing landmarks integrated out. For each observation i we use
  # prec_obs[, , i]: Sigma^{-1} if observation i is complete, otherwise the
  # kp x kp matrix with (Sigma_oo)^{-1} in the observed block and zeros in the
  # rows/columns of the missing coordinates. With this matrix every Gaussian
  # quadratic form r' Sigma^{-1} r of version 4 becomes the marginal one
  # r_o' (Sigma_oo)^{-1} r_o, and the values stored in the missing entries of
  # ydata (set to 0) never enter the computations.
  # Sigma is not conjugate under the marginal likelihood: the missing latent
  # coordinates are imputed immediately before the Sigma update and then
  # discarded (partially collapsed Gibbs, van Dyk and Park 2008). No other
  # update may be placed between the imputation and the Sigma update.
  model <- match.arg(model)

  iset <- 1
  allowed_remove_info <- data.frame(remove_position = F, remove_rotation = F, remove_reflection = F, remove_size = F)
  iset <- iset + 1
  allowed_remove_info[iset, ] <- c(T, F, F, F)
  iset <- iset + 1
  allowed_remove_info[iset, ] <- c(T, T, F, F)
  iset <- iset + 1
  allowed_remove_info[iset, ] <- c(T, T, T, F)
  iset <- iset + 1
  allowed_remove_info[iset, ] <- c(T, T, F, T)
  iset <- iset + 1
  allowed_remove_info[iset, ] <- c(T, T, T, T)


  set_info <- c(remove_position, remove_rotation, remove_reflection, remove_size)
  is_allowed <- any(apply(allowed_remove_info, 1, function(x) all(x == set_info)))
  if (!is_allowed) {
    stop("This combination of remove_position, remove_rotation, remove_reflection and remove_size is not allowed")
  }

  # ! dimensions
  n <- dim(ydata)[3]
  k <- dim(ydata)[1]
  p <- dim(ydata)[2]


  if (p != 2) {
    stop("p != 2 not implemented yet")
  }
  if (model == "Temp" && n < 3) {
    stop("MCMC7: the Temp model needs n >= 3")
  }

  # missing
  missing_indices <- which(is.na(ydata[, 1, ]), arr.ind = TRUE)
  n_miss <- nrow(missing_indices)

  if (n_miss > 0) {
    for (imiss in 1:nrow(missing_indices))
    {
      ydata[missing_indices[imiss, 1], , missing_indices[imiss, 2]] <- 0
    }
  }

  # MCMC5: observed/missing coordinates of vec(U_i) for each observation.
  # A missing landmark ik removes the coordinates ik and k + ik.
  obs_landmark <- matrix(TRUE, nrow = k, ncol = n)
  if (n_miss > 0) {
    obs_landmark[missing_indices] <- FALSE
  }
  k_obs <- colSums(obs_landmark)
  if (any(k_obs < 2)) {
    stop("every observation must have at least two observed landmarks")
  }
  obs_with_miss <- which(k_obs < k)
  idx_obs_list <- vector("list", n)
  idx_miss_list <- vector("list", n)
  for (iobs in 1:n) {
    idx_obs_list[[iobs]] <- which(rep(obs_landmark[, iobs], times = p))
    idx_miss_list[[iobs]] <- which(!rep(obs_landmark[, iobs], times = p))
  }

  # SECTION MCMC OBJ

  # ! sigma
  if (any(dim(init_sigma) != c(k * p, k * p))) stop("init_sigma deve essere di dimensione kp x kp")
  sigma_mcmc <- init_sigma
  chol_mcmc <- chol(sigma_mcmc)
  sigma_inv_mcmc <- chol2inv(chol_mcmc)

  # MCMC5: observation-specific (marginal) precision, refreshed after every
  # Sigma update.
  prec_obs <- array(sigma_inv_mcmc, dim = c(k * p, k * p, n))
  update_prec_obs <- function(prec_obs, sigma_mcmc, sigma_inv_mcmc) {
    for (iobs in 1:n) {
      if (k_obs[iobs] == k) {
        prec_obs[, , iobs] <- sigma_inv_mcmc
      } else {
        io <- idx_obs_list[[iobs]]
        prec_obs[, , iobs] <- 0
        prec_obs[io, io, iobs] <- chol2inv(chol(sigma_mcmc[io, io, drop = FALSE]))
      }
    }
    prec_obs
  }
  prec_obs <- update_prec_obs(prec_obs, sigma_mcmc, sigma_inv_mcmc)
  # MCMC6: settings of the extra moves
  n_scale_steps <- 20
  sd_scale <- 0.5 / (k * p)

  # MCMC7: helpers for the collapsed coordinate updates
  # Cholesky of a symmetric positive definite tridiagonal matrix with diagonal
  # d and off-diagonal e: A = L L', L lower bidiagonal (diagonal l, sub-diagonal m).
  tri_chol <- function(d, e) {
    nn <- length(d)
    l <- numeric(nn)
    mm <- numeric(nn - 1)
    l[1] <- sqrt(d[1])
    for (ii in 2:nn) {
      mm[ii - 1] <- e[ii - 1] / l[ii - 1]
      l[ii] <- sqrt(d[ii] - mm[ii - 1]^2)
    }
    list(l = l, m = mm)
  }
  tri_fwd <- function(ch, b) { # solves L v = b
    nn <- length(b)
    v <- numeric(nn)
    v[1] <- b[1] / ch$l[1]
    for (ii in 2:nn) v[ii] <- (b[ii] - ch$m[ii - 1] * v[ii - 1]) / ch$l[ii]
    v
  }
  tri_bwd <- function(ch, v) { # solves L' x = v
    nn <- length(v)
    x <- numeric(nn)
    x[nn] <- v[nn] / ch$l[nn]
    for (ii in (nn - 1):1) x[ii] <- (v[ii] - ch$m[ii] * x[ii + 1]) / ch$l[ii]
    x
  }
  # N(mean, sd^2) truncated to (0, Inf), vectorised; inversion on the upper
  # tail, stable also when mean / sd is very negative.
  rtn_pos <- function(mean, sd) {
    p_up <- pnorm(0, mean, sd, lower.tail = FALSE)
    x <- qnorm(runif(length(mean)) * p_up, mean, sd, lower.tail = FALSE)
    bad <- !is.finite(x) | x < 0
    # far tail: exact exponential rejection sampler (Robert 1995)
    for (ib in which(bad)) {
      a_t <- -mean[ib] / sd[ib]
      lam_t <- (a_t + sqrt(a_t^2 + 4)) / 2
      repeat {
        z_t <- a_t + rexp(1, lam_t)
        if (runif(1) <= exp(-0.5 * (z_t - lam_t)^2)) break
      }
      x[ib] <- mean[ib] + sd[ib] * z_t
    }
    x
  }
  # log prior of delta (Gaussian, possibly non-diagonal)
  Vd_inv_all <- solve(prior_delta$var)
  log_prior_delta <- function(dvec) {
    dl <- dvec - prior_delta$mean
    -0.5 * sum(dl * (Vd_inv_all %*% dl))
  }
  # ! alpha e cov
  xcov <- model.matrix(reg, data = data.frame(covariates))
  m <- ncol(xcov)
  # MCMC6: intercept column (needed by the translation move of the Temp model)
  int_col_xcov <- which(apply(xcov, 2, function(z) all(z == 1)))[1]
  # MCMC7 (2026-12-16): the intercept is compulsory (the translation, ridge and sign-flip moves shift its coefficient)
  if (is.na(int_col_xcov)) {
    stop("MCMC7: the regression must include an intercept (a column of ones in model.matrix(reg))")
  }
  xcov_ext <- array(NA, dim = c(k * p, k * p * m, n))
  # mu_ext <- vector("list", n)
  for (iobs in 1:n) {
    xcov_ext[, , iobs] <- create_cov_mat_ext(xcov, k, p, iobs)
    # xcov_ext[[iobs]] <- Matrix::Matrix(xcov_ext[[iobs]], sparse = T)
  }

  # alpha deve essere un vettore di dimensione k*p*m, i primi sono la prima covariate, poi la seconda etx
  if (any(dim(init_alpha) != c(k, p, m))) stop("init_alpha deve essere di dimensione k*p*m")
  alpha_mcmc <- init_alpha
  xalpha_mcmc <- array(0, dim = c(k, p, n))
  for (iobs in 1:n) {
    xalpha_mcmc[, , iobs] <- matrix(xcov_ext[, , iobs] %*% alpha_mcmc[], ncol = p)
  }

  # ! delta e psi
  if (any(dim(init_delta) != c(k, p))) stop("init_delta deve essere di dimensione k*p")
  delta_mcmc <- init_delta
  delta_diag_mcmc <- diag(c(delta_mcmc))

  # for (iobs in 1:n) {
  #  delta_diag_mcmc[[iobs]] <- Matrix::Matrix(diag(runif(k * p)), sparse = T)
  #  d
  # }
  if (any(dim(init_psi) != c(k, p, n))) stop("init_psi deve essere una  di dimensione k*p*n")
  if (model == "Skew" && any(init_psi < 0)) {
    init_psi <- abs(init_psi)
  }
  psi_mcmc <- init_psi
  if (model == "Norm") {
    for (iobs in 1:n) {
      psi_mcmc[, , iobs] <- 0
    }
  }
  # psi_diag_mcmc <- array(0, dim = c(k * p, k * p, n))
  # for (iobs in 1:n) {
  #  diag(psi_diag_mcmc[, , iobs]) <- c(psi_mcmc[, , iobs])
  # }
  psi_delta_mcmc <- array(0, dim = c(k, p, n))
  for (iobs in 1:n) {
    psi_delta_mcmc[, , iobs] <- psi_mcmc[, , iobs] * delta_mcmc
  }
  # questa è una riformulazione, definendo sign(delta) w = delta psi

  w_mcmc <- psi_delta_mcmc
  sign_delta_mcmc <- sign(delta_mcmc)
  for (iobs in 1:n) {
    w_mcmc[, , iobs] <- abs(delta_mcmc) * psi_mcmc[, , iobs]
  }

  # ! ar
  if (model == "Temp") {
    if (any(dim(init_ar) != c(k, p))) stop("init_ar deve essere di dimensione k*p")
  }

  ar_mcmc <- init_ar
  if (any(ar_mcmc <= 0 | ar_mcmc >= 1)) {
    stop("init_ar deve essere compreso tra 0 e 1")
  }

  # ! eta
  if (any(dim(init_eta) != c(2, n))) stop("init_eta deve essere di dimensione 2 x n")
  eta_mcmc <- init_eta
  if (remove_position == F) {
    for (iobs in 1:n) {
      eta_mcmc[, iobs] <- 0
    }
  }
  eta_mat_mcmc <- array(NA, dim = c(k, p, n))
  for (iobs in 1:n) {
    eta_mat_mcmc[, 1, iobs] <- eta_mcmc[1, iobs]
    eta_mat_mcmc[, 2, iobs] <- eta_mcmc[2, iobs]
  }

  # ! theta
  if (any(dim(init_theta) != c(1, n))) stop("init_theta deve essere di dimensione 1 x n")
  theta_mcmc <- init_theta
  if (remove_rotation == F) {
    for (iobs in 1:n) {
      theta_mcmc[1, iobs] <- 0
    }
  }
  rmat_mcmc <- array(NA, dim = c(p, p, n))
  # rmat_ext_mcmc <- array(NA, dim = c(k * p, k * p, n))
  for (iobs in 1:n) {
    rmat_mcmc[1, 1, iobs] <- cos(theta_mcmc[1, iobs])
    rmat_mcmc[1, 2, iobs] <- -sin(theta_mcmc[1, iobs])
    rmat_mcmc[2, 1, iobs] <- sin(theta_mcmc[1, iobs])
    rmat_mcmc[2, 2, iobs] <- cos(theta_mcmc[1, iobs])
    #  rmat_ext_mcmc[, , iobs] <- kronecker(rmat_mcmc[, , iobs], diag(k))
  }


  # ! ei
  if (any(dim(init_ei) != c(1, n))) stop("init_ei deve essere di dimensione 1 x n")
  ei_mcmc <- init_ei
  if (remove_reflection == F) {
    for (iobs in 1:n) {
      ei_mcmc[1, iobs] <- 1
    }
  }
  eimat_mcmc <- array(0, dim = c(p, p, n))
  eimat_ext_mcmc <- array(0, dim = c(k * p, k * p, n))
  for (iobs in 1:n) {
    eimat_mcmc[, , iobs] <- diag(1, p)
    eimat_mcmc[2, 2, iobs] <- ei_mcmc[1, iobs]
    eimat_ext_mcmc[, , iobs] <- kronecker(eimat_mcmc[, , iobs], diag(k))
  }
  # ! lambda
  if (any(dim(init_lambda) != c(1, n))) stop("init_lambda deve essere di dimensione 1 x n")

  lambda_mcmc <- init_lambda
  if (remove_size == F) {
    for (iobs in 1:n) {
      lambda_mcmc[1, iobs] <- 1
    }
  }

  # ! out mcmc

  samples_to_save <- floor((iterations - burnin) / thin)

  thin_or_burnin <- burnin
  alpha_out <- array(NA, dim = c(k, p, m, samples_to_save))
  delta_out <- array(NA, dim = c(k, p, samples_to_save))
  delta_mat_out <- array(NA, dim = c(k* p,k* p, samples_to_save)) 
  sigma_out <- array(NA, dim = c(k * p, k * p, samples_to_save))
  psi_out <- array(NA, dim = c(k, p, n, samples_to_save))
  ar_out <- array(NA, dim = c(k, p, samples_to_save))
  xalpha_psidelta <- array(NA, dim = c(k, p, n, samples_to_save))
  xalpha_out <- array(NA, dim = c(k, p, n, samples_to_save))
  psidelta_out <- array(NA, dim = c(k, p, n, samples_to_save))

  # cond_mean_temp_out <- array(NA, dim = c(k, p, n, samples_to_save))
  # mean_norm_out <- array(NA, dim = c(k, p, n, samples_to_save))
  mean_skew_out <- array(NA, dim = c(k, p, n, samples_to_save))
  # var_norm_out <- array(NA, dim = c(k * p, k * p, samples_to_save))
  # var_ar_out <- array(NA, dim = c(k, p, n, n, samples_to_save))
  var_skew_out <- array(NA, dim = c(k * p, k * p, samples_to_save))
  var_marg_time_out <- array(NA, dim = c(k * p, k * p, samples_to_save))
  var_cond_ar_out <- array(NA, dim = c(k * p, k * p, samples_to_save))

  eta_out <- array(NA, dim = c(2, n, samples_to_save))
  theta_out <- array(NA, dim = c(n, samples_to_save))
  ei_out <- array(NA, dim = c(n, samples_to_save))
  lambda_out <- array(NA, dim = c(n, samples_to_save))

  # !obj for mcmc
  # general
  ytrans_mcmc <- array(0, dim = c(k, p, n))
  ytrans_mcmc_no_mean <- array(0, dim = c(k, p, n))
  ## for alpha e delta
  mean_post_alpha_delta <- matrix(0, nrow = k * p * m + k * p, ncol = 1)
  var_post_alpha_delta <- matrix(0, nrow = k * p * m + k * p, ncol = k * p * m + k * p)

  mean_post_alpha <- matrix(0, nrow = k * p * m , ncol = 1)
  var_post_alpha <- matrix(0, nrow = k * p * m  , ncol = k * p * m )
  # mean_post_alpha_delta_Matrix <- Matrix::Matrix(0, nrow = k * p * m + k * p, ncol = 1, sparse = F)
  # var_post_alpha_delta_Matrix <- Matrix::Matrix(0, nrow = k * p * m + k * p, ncol = k * p * m + k * p, sparse = F)

  xmat_psi <- array(0, dim = c(k * p, k * p * (m + 1), n))
  xmat_psi[, 1:(k * p * m), ] <- xcov_ext

  # ! creo una matrice sparsea con la struttura di psi, devo far attenzione agli zeri

  # xcov_ext_app_sparse <- matrix(0,nrow=k * p, ncol=  k * p * m, n)
  # xcov_sparse_app <- matrix(1:ncol(xcov), nrow = nrow(xcov), ncol = ncol(xcov), byrow = T)
  #  xcov_ext_app_sparse <- create_cov_mat_ext(xcov, k, p, 1)
  # delta_diag_sparse_app <- diag(1:(k * p) + 10)

  # xmat_psi_sparse <- Matrix::Matrix(cbind(xcov_ext_app_sparse, delta_diag_sparse_app), sparse = T)


  ## var_post_alpha_delta <- Matrix::forceSymmetric(var_post_alpha_delta)

  mean_alpha_delta <- c(prior_alpha[[1]], prior_delta[[1]])
  var_alpha_delta <- as.matrix(Matrix::bdiag(solve(prior_alpha[[2]]), solve(prior_delta[[2]])))
  # sigma_inv_times_cov <- matrix(0, k * p * (m + 1), k * p)
  ## for sigma
  s_post <- matrix(0, nrow = k * p, ncol = k * p)
  # Ikp <- Matrix::Matrix(diag(k * p), sparse = T)
  ## for psi
  lower_psi <- rep(0, k * p)
  upper_psi <- rep(Inf, k * p)
  mean_post_psi <- matrix(0, nrow = k * p, ncol = 1)
  var_post_psi <- matrix(0, nrow = k * p, ncol = k * p)
  prec_post_psi <- matrix(0, nrow = k * p, ncol = k * p)
  y_skew <- matrix(0, nrow = k * p, ncol = 1)
  iter_sum <- 0

  ar_prec <- ar1_precision_unitvar(n = n, rho = 0.5)
  ar_prec_sparse <- Matrix::forceSymmetric(Matrix::Matrix(ar_prec, sparse = T))
  n_el_sparse_ar <- length(ar_prec_sparse@x)
  seq_var_ar <- seq(1, n_el_sparse_ar, by = 2)
  ytrans_mcmc_no_mean_mat <- matrix(0, nrow = k * p, ncol = n)
  mean_ar_post <- matrix(0, nrow = n, ncol = 1)
  var_ar_post <- ar_prec_sparse


  # adapt
  sd_mat_ar <- matrix(sd_ar, nrow = k, ncol = p)
  sd_mat_theta <- matrix(sd_theta, nrow = 1, ncol = n)
  sd_mat_lambda <- matrix(sd_lambda, nrow = 1, ncol = n)
  sd_mat_delta <- matrix(sd_delta, nrow = k, ncol = p)
  # MCMC7: proposal sd and acceptance counter of the (delta_j, Sigma_jj) move
  sd_mat_ridge <- matrix(sd_delta, nrow = k, ncol = p)
  alpha_ridge <- matrix(0, nrow = k, ncol = p)

  alpha_ar <- matrix(0, nrow = k, ncol = p)
  alpha_theta <- matrix(0, nrow = 1, ncol = n)
  alpha_lambda <- matrix(0, nrow = 1, ncol = n)
  alpha_delta <- matrix(0, nrow = k, ncol = p)


  # infromations
  s11 <- matrix(0, nrow = k, ncol = k)
  s12 <- matrix(0, nrow = k, ncol = k)
  s22 <- matrix(0, nrow = k, ncol = k)
  s21 <- matrix(0, nrow = k, ncol = k)

  # ers11 <- matrix(0, nrow = k, ncol = k)
  # ers12 <- matrix(0, nrow = k, ncol = k)
  # ers22 <- matrix(0, nrow = k, ncol = k)
  # ers21 <- matrix(0, nrow = k, ncol = k)


  # ersre11 <- matrix(0, nrow = k, ncol = k)
  # ersre12 <- matrix(0, nrow = k, ncol = k)
  # ersre22 <- matrix(0, nrow = k, ncol = k)
  # ersre21 <- matrix(0, nrow = k, ncol = k)

  var_post_eta <- matrix(0, nrow = 2, ncol = 2)
  mean_post_eta <- matrix(0, nrow = 2, ncol = 1)

  d_eta <- kronecker(diag(p), matrix(1, nrow = k, ncol = 1))
  ders_mat <- matrix(0, nrow = 2, ncol = k * p)

  d_re <- matrix(0, nrow = p, ncol = k * p)

  rmat_prop <- matrix(NA, nrow = p, ncol = p)
  eimat_prop <- matrix(0, nrow = p, ncol = p)
  ytrans_mcmc_no_mean_mat_prop <- matrix(NA, nrow = k * p, ncol = 1)
  eta_mat_prop <- matrix(NA, nrow = k, ncol = p)


  # MISS: before the MCMC, initialize missing landmarks
  missing_out <- array(NA, dim = c(n_miss, p, samples_to_save))
  # MCMC5: copy of the data with the last imputed missing landmarks (output)
  ydata_out <- ydata
  

  ## remove informatioon before MCMC
  # MCMC5: no imputation of the missing landmarks here; the warm-up updates of
  # the nuisance parameters use the marginal precision prec_obs.
  for(i_inf in 1:100)
  {
      # SECTION remove information
      # per i calcoli del tipo R otime S^{-1} è util partizionare la matrice di precision
      s11[] <- sigma_inv_mcmc[1:k, 1:k]
      s12[] <- sigma_inv_mcmc[1:k, (k + 1):(k * p)]
      s21[] <- sigma_inv_mcmc[(k + 1):(k * p), 1:k]
      s22[] <- sigma_inv_mcmc[(k + 1):(k * p), (k + 1):(k * p)]
      for (iobs in 1:n)
      {
        if (remove_position == T) {
          # y senza tutto, tranne eta che campiono
          ytrans_mcmc_no_mean_mat[, iobs] <- ydata[, , iobs] %*% rmat_mcmc[, , iobs] %*% eimat_mcmc[, , iobs] / lambda_mcmc[1, iobs] - xalpha_mcmc[, , iobs] - psi_delta_mcmc[, , iobs]

          # ! questa è lenta ma so che funziona e si capisce
          d_re[1, 1:k] <- rmat_mcmc[1, 1, iobs] * eimat_mcmc[1, 1, iobs]
          d_re[1, (k + 1):(k * p)] <- rmat_mcmc[1, 2, iobs] * eimat_mcmc[2, 2, iobs]
          d_re[2, 1:k] <- rmat_mcmc[2, 1, iobs] * eimat_mcmc[1, 1, iobs]
          d_re[2, (k + 1):(k * p)] <- rmat_mcmc[2, 2, iobs] * eimat_mcmc[2, 2, iobs]

          var_post_eta[] <- d_re %*% prec_obs[, , iobs] %*% t(d_re) / lambda_mcmc[1, iobs]^2
          var_post_eta[] <- (var_post_eta + t(var_post_eta)) / 2
          var_post_eta[] <- chol2inv(chol(var_post_eta))

          mean_post_eta[] <- var_post_eta %*% d_re %*% prec_obs[, , iobs] %*% ytrans_mcmc_no_mean_mat[, iobs, drop = FALSE] / lambda_mcmc[1, iobs]


          if (TRUE == FALSE) {
            vv <- solve(t(d_eta) %*% t(kronecker(eimat_mcmc[, , iobs], diag(k)) %*% kronecker(t(rmat_mcmc[, , iobs]), diag(k))) %*% sigma_inv_mcmc %*% (kronecker(t(eimat_mcmc[, , iobs]), diag(k)) %*% kronecker(t(rmat_mcmc[, , iobs]), diag(k))) %*% d_eta / lambda_mcmc[1, iobs]^2)
            var_post_eta <- (var_post_eta + t(var_post_eta)) / 2

            mm <- vv %*% t(d_eta) %*% t(kronecker(eimat_mcmc[, , iobs], diag(k)) %*% kronecker(t(rmat_mcmc[, , iobs]), diag(k))) %*% prec_obs[, , iobs] %*% ytrans_mcmc_no_mean_mat[, iobs, drop = FALSE] / lambda_mcmc[1, iobs]
            if (!isTRUE(all.equal(var_post_eta, vv, tolerance = 1e-8))) {
              stop("var_post_eta and vv are not equal")
            }
            if (!isTRUE(all.equal(mean_post_eta, mm, tolerance = 1e-8))) {
              stop("mean_post_eta and mm are not equal")
            }
          }

          # MCMC7: log density of the draw computed from z (same result as dmvnorm, much faster)
          z_eta <- rnorm(2)
          R_eta <- chol(var_post_eta)
          eta_mcmc[, iobs] <- as.numeric(mean_post_eta + t(R_eta) %*% z_eta)
          dens_fc_eta_mcmc <- -log(2 * pi) - sum(log(diag(R_eta))) - 0.5 * sum(z_eta^2)
          eta_mat_mcmc[, 1, iobs] <- eta_mcmc[1, iobs]
          eta_mat_mcmc[, 2, iobs] <- eta_mcmc[2, iobs]


          if (remove_rotation == T) {
            # ! proposta congiunta eta, theta, e, se c'è
            theta_prop <- runif(1, 0, 2 * pi)

            rmat_prop[1, 1] <- cos(theta_prop)
            rmat_prop[1, 2] <- -sin(theta_prop)
            rmat_prop[2, 1] <- sin(theta_prop)
            rmat_prop[2, 2] <- cos(theta_prop)

            eimat_prop <- diag(1, 2)
            ei_prop <- 1
            if (remove_reflection == T) {
              ei_prop <- sample(c(-1, 1), size = 1)
              eimat_prop[2, 2] <- ei_prop
            }

            # calcolo la full conditiona con la nuova proposta
            ytrans_mcmc_no_mean_mat[, iobs] <- ydata[, , iobs] %*% rmat_prop %*% eimat_prop / lambda_mcmc[1, iobs] - xalpha_mcmc[, , iobs] - psi_delta_mcmc[, , iobs]

            # ! questa è lenta ma so che funziona e si capisce
            d_re[1, 1:k] <- rmat_prop[1, 1] * eimat_prop[1, 1]
            d_re[1, (k + 1):(k * p)] <- rmat_prop[1, 2] * eimat_prop[2, 2]
            d_re[2, 1:k] <- rmat_prop[2, 1] * eimat_prop[1, 1]
            d_re[2, (k + 1):(k * p)] <- rmat_prop[2, 2] * eimat_prop[2, 2]

            var_post_eta[] <- d_re %*% prec_obs[, , iobs] %*% t(d_re) / lambda_mcmc[1, iobs]^2
            var_post_eta[] <- (var_post_eta + t(var_post_eta)) / 2
            var_post_eta[] <- chol2inv(chol(var_post_eta))

            mean_post_eta[] <- var_post_eta %*% d_re %*% prec_obs[, , iobs] %*% ytrans_mcmc_no_mean_mat[, iobs, drop = FALSE] / lambda_mcmc[1, iobs]
            # MCMC7: log density of the draw computed from z (same result as dmvnorm, much faster)
            z_eta <- rnorm(2)
            R_eta <- chol(var_post_eta)
            eta_mcmc_prop <- as.numeric(mean_post_eta + t(R_eta) %*% z_eta)
            dens_fc_eta_prop <- -log(2 * pi) - sum(log(diag(R_eta))) - 0.5 * sum(z_eta^2)

            eta_mat_prop[, 1] <- eta_mcmc_prop[1]
            eta_mat_prop[, 2] <- eta_mcmc_prop[2]


            # adesso calcolo la verosimiglianza
            ytrans_mcmc_no_mean_mat[, iobs] <- (ydata[, , iobs] - eta_mat_mcmc[, , iobs]) %*% rmat_mcmc[, , iobs] %*% eimat_mcmc[, , iobs] / lambda_mcmc[1, iobs] - xalpha_mcmc[, , iobs] - psi_delta_mcmc[, , iobs]
            like_mcmc <- -0.5 * crossprod(ytrans_mcmc_no_mean_mat[, iobs, drop = F], prec_obs[, , iobs] %*% ytrans_mcmc_no_mean_mat[, iobs, drop = F])


            ytrans_mcmc_no_mean_mat_prop[, 1] <- (ydata[, , iobs] - eta_mat_prop) %*% rmat_prop %*% eimat_prop / lambda_mcmc[1, iobs] - xalpha_mcmc[, , iobs] - psi_delta_mcmc[, , iobs]
            like_mcmc_prop <- -0.5 * crossprod(ytrans_mcmc_no_mean_mat_prop, prec_obs[, , iobs] %*% ytrans_mcmc_no_mean_mat_prop)


            mh_ratio <- as.numeric((like_mcmc_prop + dens_fc_eta_mcmc) - (like_mcmc + dens_fc_eta_prop))

            if (log(runif(1)) < mh_ratio) {
              eta_mcmc[, iobs] <- eta_mcmc_prop
              eta_mat_mcmc[, 1, iobs] <- eta_mcmc[1, iobs]
              eta_mat_mcmc[, 2, iobs] <- eta_mcmc[2, iobs]
              theta_mcmc[1, iobs] <- theta_prop
              rmat_mcmc[, , iobs] <- rmat_prop
              eimat_mcmc[, , iobs] <- eimat_prop
              ei_mcmc[1, iobs] <- ei_prop
            }
            # eta_mat_mcmc[, 1, iobs] <- eta_mcmc[1, iobs]
            # eta_mat_mcmc[, 2, iobs] <- eta_mcmc[2, iobs]
          }
        } else {
          eta_mcmc[, iobs] <- 0
          eta_mat_mcmc[, 1, iobs] <- eta_mcmc[1, iobs]
          eta_mat_mcmc[, 2, iobs] <- eta_mcmc[2, iobs]
        }

        if (remove_rotation == T) {
          #
          theta_prop <- rnorm(1, mean = theta_mcmc[1, iobs], sd = sd_mat_theta[1, iobs]) %% (2 * pi)

          rmat_prop[1, 1] <- cos(theta_prop)
          rmat_prop[1, 2] <- -sin(theta_prop)
          rmat_prop[2, 1] <- sin(theta_prop)
          rmat_prop[2, 2] <- cos(theta_prop)

          ytrans_mcmc_no_mean_mat_prop[, 1] <- (ydata[, , iobs] - eta_mat_mcmc[, , iobs]) %*% rmat_prop %*% eimat_mcmc[, , iobs] / lambda_mcmc[1, iobs] - xalpha_mcmc[, , iobs] - psi_delta_mcmc[, , iobs]
          ytrans_mcmc_no_mean_mat[, iobs] <- (ydata[, , iobs] - eta_mat_mcmc[, , iobs]) %*% rmat_mcmc[, , iobs] %*% eimat_mcmc[, , iobs] / lambda_mcmc[1, iobs] - xalpha_mcmc[, , iobs] - psi_delta_mcmc[, , iobs]

          mh_ratio <- 0.0
          mh_ratio <- mh_ratio - 0.5 * crossprod(ytrans_mcmc_no_mean_mat_prop, prec_obs[, , iobs] %*% ytrans_mcmc_no_mean_mat_prop)
          mh_ratio <- mh_ratio + 0.5 * crossprod(ytrans_mcmc_no_mean_mat[, iobs, drop = F], prec_obs[, , iobs] %*% ytrans_mcmc_no_mean_mat[, iobs, drop = F])
          mh_ratio <- as.numeric(mh_ratio)
          alpha_theta[1, iobs] <- alpha_theta[1, iobs] + min(1, exp(mh_ratio))

          if (log(runif(1)) < mh_ratio) {
            theta_mcmc[1, iobs] <- theta_prop
            rmat_mcmc[, , iobs] <- rmat_prop
          }
          #if (iter_sum < burnin) {
          #  if ((iter_sum %% n_batch) == 0) {
          #    ## alpha
          #    molt <- a_adapt / (iter_sum + b_adapt)
          #    alpha_theta[1, iobs] <- alpha_theta[1, iobs] / n_batch

          #    sd_mat_theta[1, iobs] <- exp(log(sd_mat_theta[1, iobs]) + molt * (alpha_theta[1, iobs] - acc_target))

          #    alpha_theta[1, iobs] <- 0
          #  }
          #}
        } else {
          theta_mcmc[1, iobs] <- 0
          rmat_mcmc[, , iobs] <- diag(1, p)
        }
        if (remove_reflection == T) {
          # ! questo lo faccio solo nell'update di theta eta e e, che da oslo ha poco senso
        } else {
          ei_mcmc[1, iobs] <- 1
          eimat_mcmc[, , iobs] <- diag(1, p)
        }
        if (remove_size == T) {
          lambda_prop <- exp(rnorm(1, mean = log(lambda_mcmc[1, iobs]), sd = sd_mat_lambda[1, iobs]))


          if (lambda_prop > 0) {
            ytrans_mcmc_no_mean_mat_prop[, 1] <- (ydata[, , iobs] - eta_mat_mcmc[, , iobs]) %*% rmat_mcmc[, , iobs] %*% eimat_mcmc[, , iobs] / lambda_prop - xalpha_mcmc[, , iobs] - psi_delta_mcmc[, , iobs]
            ytrans_mcmc_no_mean_mat[, iobs] <- (ydata[, , iobs] - eta_mat_mcmc[, , iobs]) %*% rmat_mcmc[, , iobs] %*% eimat_mcmc[, , iobs] / lambda_mcmc[1, iobs] - xalpha_mcmc[, , iobs] - psi_delta_mcmc[, , iobs]

            mh_ratio <- 0.0
            mh_ratio <- mh_ratio - 0.5 * crossprod(ytrans_mcmc_no_mean_mat_prop, prec_obs[, , iobs] %*% ytrans_mcmc_no_mean_mat_prop)
            mh_ratio <- mh_ratio + 0.5 * crossprod(ytrans_mcmc_no_mean_mat[, iobs, drop = F], prec_obs[, , iobs] %*% ytrans_mcmc_no_mean_mat[, iobs, drop = F])
            mh_ratio <- mh_ratio + (-k_obs[iobs] * p) * log(lambda_prop) - (-k_obs[iobs] * p) * log(lambda_mcmc[1, iobs])
            # mh_ratio <- mh_ratio + (-k_obs[iobs] * p) * log(lambda_prop) - (-k_obs[iobs] * p) * log(lambda_mcmc[1, iobs])
            mh_ratio <- as.numeric(mh_ratio)
          } else {
            mh_ratio <- -Inf
          }
          # if(iobs == 1)
          # {
          #  print(round(c(lambda_prop, lambda_mcmc[1, iobs], min(1, exp(mh_ratio)), alpha_lambda[1, iobs], sd_mat_lambda[1, iobs]),5))
          # }


          alpha_lambda[1, iobs] <- alpha_lambda[1, iobs] + min(1, exp(mh_ratio))

          if (log(runif(1)) < mh_ratio) {
            lambda_mcmc[1, iobs] <- lambda_prop
          }
          #if (iter_sum < burnin) {
          #  if ((iter_sum %% n_batch) == 0) {
          #    ## alpha
          #    molt <- a_adapt / (iter_sum + b_adapt)
          #    alpha_lambda[1, iobs] <- alpha_lambda[1, iobs] / n_batch

          #    sd_mat_lambda[1, iobs] <- exp(log(sd_mat_lambda[1, iobs]) + molt * (alpha_lambda[1, iobs] - acc_target))

          #    alpha_lambda[1, iobs] <- 0
          #  }
          #}
        } else {
          lambda_mcmc[1, iobs] <- 1
        }
      }
  }
  alpha_lambda[,] <- 0
  alpha_theta[,] <- 0
  alpha_delta[,] <- 0
  alpha_ar[,] <- 0

  # MCMC5: latent values of the missing coordinates (last imputation)
  u_miss_mcmc <- vector("list", n)
  for (iobs in obs_with_miss) {
    u_miss_mcmc[[iobs]] <- rep(0, length(idx_miss_list[[iobs]]))
  }
  lower_w  <- rep(0, k*p) 
  upper_w <- rep(Inf, k * p)
  cat("Starting MCMC sampling...\n")
  for (imcmc in 1:samples_to_save)
  {
    for (jmcmc in 1:thin_or_burnin)
    {
      iter_sum <- iter_sum + 1
      if (iter_sum %% 50 == 0) {
        cat("Iteration", iter_sum, "of", iterations, "\n")
      }
      # MCMC5: the missing landmarks are no longer imputed in the data space at
      # the start of the iteration (this is what kept the chain in local
      # modes); they are imputed in the latent space only for Sigma, below.

      for (iobs in 1:n)
      {
        ytrans_mcmc[, , iobs] <- (ydata[, , iobs] - eta_mat_mcmc[, , iobs]) %*% rmat_mcmc[, , iobs] %*% eimat_mcmc[, , iobs] / lambda_mcmc[1, iobs]
      }
      # ! alpha e delta -  se normale, delta viene simulato dalla prior

      # xmat_psi[, (k * p * m + 1):(k * p * (m + 1)), ] <- psi_diag_mcmc

      # ! versione R
      # var_post_alpha_delta[] <- var_alpha_delta
      # mean_post_alpha_delta[] <- var_alpha_delta %*% mean_alpha_delta
      # for (iobs in 1:n)
      # {
      #  # versione full
      #  # sigma_inv_times_cov[] <- t(xmat_psi[, , iobs]) %*% sigma_inv_mcmc
      #  # mean_post_alpha_delta[] <- mean_post_alpha_delta + sigma_inv_times_cov %*% matrix(ytrans_mcmc[, , iobs], ncol = 1)
      #  # var_post_alpha_delta[] <- var_post_alpha_delta + sigma_inv_times_cov %*% xmat_psi[, , iobs] #
      #  ## versione sparsa V1
      #  # xmat_psi_sparse@x <- c(rep(xcov[iobs, ], each = k * p), c(psi_mcmc[, , iobs]))
      #  # sigma_inv_times_cov[] <- t(as.matrix(sigma_inv_mcmc %*% xmat_psi_sparse))
      #  # mean_post_alpha_delta[] <- mean_post_alpha_delta + sigma_inv_times_cov %*% matrix(ytrans_mcmc[, , iobs], ncol = 1)
      #  # var_post_alpha_delta[] <- var_post_alpha_delta + as.matrix(sigma_inv_times_cov %*% xmat_psi_sparse) #
      #  # versione sparsa V2
      #  xmat_psi_sparse@x <- c(rep(xcov[iobs, ], each = k * p), c(psi_mcmc[, , iobs]))
      #  S_Z_i <- sigma_inv_mcmc %*% xmat_psi_sparse
      #  mean_post_alpha_delta[] <- mean_post_alpha_delta + as.matrix(crossprod(xmat_psi_sparse, sigma_inv_mcmc %*% matrix(ytrans_mcmc[, , iobs], ncol = 1)))
      #  var_post_alpha_delta[] <- var_post_alpha_delta + as.matrix(crossprod(xmat_psi_sparse, S_Z_i))
      # }
      # vv <- var_post_alpha_delta
      # mm <- mean_post_alpha_delta

      # ! versione C++
      if(model == "Norm" || model == "Temp")
      {
        var_post_alpha_delta[] <- var_alpha_delta
        mean_post_alpha_delta[] <- var_alpha_delta %*% mean_alpha_delta


        # MCMC5: observation-specific marginal precision
        upd <- update_alpha_delta_structured_miss_cpp(
          xcov = xcov,
          psi = psi_mcmc,
          ytrans = ytrans_mcmc,
          prec_obs = prec_obs,
          h_post = mean_post_alpha_delta,
          Q_post = var_post_alpha_delta
        )

        mean_post_alpha_delta[] <- upd$mean
        var_post_alpha_delta[] <- upd$precision
        # FIne

        if (model == "Norm") {
          psi_mcmc[] <- 0
        }
        sample_alpha_delta <- sample_from_param_fullcond_norm(mean_post_alpha_delta, var_post_alpha_delta)
        alpha_mcmc[] <- sample_alpha_delta[1:(k * p * m)]
        delta_mcmc[] <- sample_alpha_delta[((k * p * m) + 1):((k * p * m) + (k * p))]
        for (iobs in 1:n) {
          psi_delta_mcmc[, , iobs] <- psi_mcmc[, , iobs] * delta_mcmc
        }
        delta_diag_mcmc[] <- diag(c(delta_mcmc))
        for (iobs in 1:n) {
          xalpha_mcmc[, , iobs] <- xcov_ext[, , iobs] %*% c(alpha_mcmc)
        }
      }
      if(model == "Skew")
      {
        for (iobs in 1:n) {
          w_mcmc[, , iobs] <- abs(delta_mcmc) * psi_mcmc[, , iobs]
        }
        sign_delta_mcmc[] <- sign(delta_mcmc)


        # MCMC6: joint draw of (alpha, delta) given psi (psi >= 0 fixed), the
        # same Gaussian full conditional used for Norm/Temp. It replaces the
        # draw of alpha alone, which moved along the alpha-delta ridge
        # (alpha + delta * sqrt(2/pi) fixed) only very slowly. The MH update of
        # delta with w fixed (below) is kept: the two parametrisations are
        # alternated (interweaving).
        var_post_alpha_delta[] <- var_alpha_delta
        mean_post_alpha_delta[] <- var_alpha_delta %*% mean_alpha_delta
        upd <- update_alpha_delta_structured_miss_cpp(
          xcov = xcov,
          psi = psi_mcmc,
          ytrans = ytrans_mcmc,
          prec_obs = prec_obs,
          h_post = mean_post_alpha_delta,
          Q_post = var_post_alpha_delta
        )
        sample_alpha_delta <- sample_from_param_fullcond_norm(upd$mean, upd$precision)
        alpha_mcmc[] <- sample_alpha_delta[1:(k * p * m)]
        delta_mcmc[] <- sample_alpha_delta[((k * p * m) + 1):((k * p * m) + (k * p))]
        sign_delta_mcmc[] <- sign(delta_mcmc)
        for (iobs in 1:n) {
          w_mcmc[, , iobs] <- abs(delta_mcmc) * psi_mcmc[, , iobs]
        }
        for (iobs in 1:n) {
          psi_delta_mcmc[, , iobs] <- psi_mcmc[, , iobs] * delta_mcmc
        }
        delta_diag_mcmc[] <- diag(c(delta_mcmc))
        for (iobs in 1:n) {
          xalpha_mcmc[, , iobs] <- xcov_ext[, , iobs] %*% c(alpha_mcmc)
        }
      }
      

      # sigma
      nu_post <- prior_sigma$df
      s_post[] <- prior_sigma$Sigma
      for (iobs in 1:n)
      {
        ytrans_mcmc_no_mean[, , iobs] <- ytrans_mcmc[, , iobs] - xalpha_mcmc[, , iobs] - psi_delta_mcmc[, , iobs]
        # MCMC5: impute the missing latent residuals from their conditional
        # given the observed ones (current Sigma), jointly for all missing
        # landmarks of iobs. They are used only for this Sigma update. This
        # must stay immediately before the Sigma draw.
        if (k_obs[iobs] < k) {
          im <- idx_miss_list[[iobs]]
          io <- idx_obs_list[[iobs]]
          z_vec <- c(ytrans_mcmc_no_mean[, , iobs])
          Q_mm <- sigma_inv_mcmc[im, im, drop = FALSE]
          chol_Q_mm <- chol(Q_mm)
          cond_mean <- -backsolve(chol_Q_mm, forwardsolve(t(chol_Q_mm), sigma_inv_mcmc[im, io, drop = FALSE] %*% z_vec[io]))
          z_vec[im] <- as.numeric(cond_mean + backsolve(chol_Q_mm, rnorm(length(im))))
          ytrans_mcmc_no_mean[, , iobs] <- z_vec
          # latent value of the missing coordinates, kept only for the output
          u_miss_mcmc[[iobs]] <- z_vec[im] + c(xalpha_mcmc[, , iobs] + psi_delta_mcmc[, , iobs])[im]
        }

        nu_post <- nu_post + 1
        s_post[] <- s_post + matrix(ytrans_mcmc_no_mean[, , iobs], ncol = 1) %*% matrix(ytrans_mcmc_no_mean[, , iobs], nrow = 1)
      }
      s_post[] <- (s_post + t(s_post)) / 2

      sigma_mcmc <- LaplacesDemon::rinvwishart(nu_post, s_post)
      chol_mcmc <- chol(sigma_mcmc)
      sigma_inv_mcmc <- chol2inv(chol_mcmc)
      # MCMC5: refresh the marginal precisions
      prec_obs <- update_prec_obs(prec_obs, sigma_mcmc, sigma_inv_mcmc)

      # MCMC6: global scale move (generalised Gibbs, Liu and Sabatti 2000).
      # For g > 0: lambda_i -> g lambda_i, alpha -> alpha / g, delta -> delta / g,
      # Sigma -> Sigma / g^2 (psi, eta, rotations unchanged). The likelihood is
      # exactly invariant (also with the missing landmarks integrated out), so
      # the global scale is driven only by the priors and the single-site
      # updates of lambda_i cannot move it (ESS of mean log lambda ~ 4). The
      # identified Sigma inherits this slow mixing through the IW prior.
      # Target of tau = log g w.r.t. d tau (Haar measure dg/g):
      #   log prior(T_g x) + log |Jacobian|, Jacobian = g^(n - kpm - kp[delta] - kp(kp+1)),
      # the factor g^n cancels with the prior of the lambda_i. MH on tau.
      # It must stay after the Sigma draw (not between the imputation and Sigma).
      if (remove_size == T) {
        dd <- k * p
        use_delta <- (model != "Norm")
        a_vec <- c(alpha_mcmc)
        Va_inv <- var_alpha_delta[1:(k * p * m), 1:(k * p * m), drop = FALSE]
        d_vec <- c(delta_mcmc)
        Vd_inv <- var_alpha_delta[(k * p * m + 1):(k * p * m + dd), (k * p * m + 1):(k * p * m + dd), drop = FALSE]
        tr_S_Sinv <- sum(prior_sigma$Sigma * sigma_inv_mcmc)
        lin_coef <- -(k * p * m) - use_delta * dd - dd * (dd + 1) + (prior_sigma$df + dd + 1) * dd
        log_target_g <- function(tau) {
          g <- exp(tau)
          a <- a_vec / g - prior_alpha$mean
          out <- lin_coef * tau - 0.5 * sum(a * (Va_inv %*% a)) - 0.5 * g^2 * tr_S_Sinv
          if (use_delta) {
            dl <- d_vec / g - prior_delta$mean
            out <- out - 0.5 * sum(dl * (Vd_inv %*% dl))
          }
          out
        }
        tau <- 0
        lt <- log_target_g(0)
        for (it_g in 1:n_scale_steps) {
          tau_p <- tau + rnorm(1, 0, sd_scale)
          lt_p <- log_target_g(tau_p)
          if (log(runif(1)) < lt_p - lt) {
            tau <- tau_p
            lt <- lt_p
          }
        }
        if (tau != 0) {
          g <- exp(tau)
          lambda_mcmc[1, ] <- lambda_mcmc[1, ] * g
          alpha_mcmc[] <- alpha_mcmc / g
          if (use_delta) {
            delta_mcmc[] <- delta_mcmc / g
            delta_diag_mcmc[] <- diag(c(delta_mcmc))
          }
          sigma_mcmc <- sigma_mcmc / g^2
          sigma_inv_mcmc <- sigma_inv_mcmc * g^2
          chol_mcmc <- chol_mcmc / g
          prec_obs <- prec_obs * g^2
          ytrans_mcmc <- ytrans_mcmc / g
          xalpha_mcmc <- xalpha_mcmc / g
          psi_delta_mcmc <- psi_delta_mcmc / g
          w_mcmc <- w_mcmc / g
        }
      }

      
      if (model == "Skew") {
        # ! psi
        for (iobs in 1:n) {
          w_mcmc[, , iobs] <- abs(delta_mcmc) * psi_mcmc[, , iobs]
        }
        sign_delta_mcmc[] <- sign(delta_mcmc)
        for (iobs in 1:n)
        {
          
          # updata w
          y_skew[] <- ytrans_mcmc[, , iobs] - xalpha_mcmc[, , iobs]
          # MCMC5: marginal precision; for missing coordinates only the
          # half-normal prior of w remains.
          var_post_psi[] <- prec_obs[, , iobs] * tcrossprod(c(sign_delta_mcmc))
          diag(var_post_psi) <- diag(var_post_psi) + c(1 / delta_mcmc)^2
          # diag(var_post_psi) <- diag(var_post_psi) + 1

          prec_post_psi[] <- var_post_psi
          var_post_psi <- chol2inv(chol(var_post_psi))

          mean_post_psi[] <- var_post_psi %*% (c(sign_delta_mcmc) * (prec_obs[, , iobs] %*% y_skew))
          #w_mcmc[, , iobs] <- sample_psi_gibbs_cpp(
          #  psi_i = w_mcmc[, , iobs],
          #  mean_post_psi = as.numeric(mean_post_psi),
          #  prec_post_psi = prec_post_psi,
          #  n_gibbs = 5
          #)

          #w_old <- c(w_mcmc[, , iobs])
          #w_new <- tmvtnorm::rtmvnorm(1, mean = c(mean_post_psi), 
          #  #sigma = var_post_psi,
          #lower=lower_w, 
          #upper=upper_w,
          ##D = diag(length(mean)),
          #H = prec_post_psi, 
          #algorithm=c("rejection", "gibbs", "gibbsR")[2],
          #burn.in.samples = 4,
          #thinning = 1,
          #start.value = c(w_old)
          #)
          w_old <- w_mcmc[, , iobs]
          # MCMC7: exact truncated-normal sampler (no reject-and-keep fallback)
          w_new <- sample_psi_gibbs_v7_cpp(
            psi_i = w_old,
            mean_post_psi = as.numeric(mean_post_psi),
            prec_post_psi = prec_post_psi,
            n_gibbs = 5
          )

          w_mcmc[, , iobs] <- w_new
          #if (!is.null(w_new) && all(is.finite(w_new))) {
          #  w_mcmc[, , iobs] <- w_new
          #} else {
          #  w_mcmc[, , iobs] <- w_old
          #}
        #  w_mcmc[, , iobs] <- sign_delta_mcmc * (w_plus_alpha_mcmc[, , iobs] - xalpha_mcmc[, , iobs])

          
          psi_mcmc[, , iobs] <- w_mcmc[, , iobs] / abs(delta_mcmc)
          psi_delta_mcmc[, , iobs] <- psi_mcmc[, , iobs] * delta_mcmc
        }
        
        # MCMC7: collapsed update of (delta_j, psi_.j) for each coordinate j,
        # replacing the MH on delta with w fixed. Given everything else, the
        # likelihood of coordinate j of observation i is that of
        #   z_ij = delta_j psi_ij + e_ij,  e_ij ~ N(0, s_ij^2),
        # with z_ij, s_ij from the conditional of u_ij given the other observed
        # coordinates (s_ij^2 = 1 / prec_obs[j, j, i]; skipped if missing).
        # Integrating psi_ij ~ HN(0, 1) gives a univariate skew-normal
        # (d_skew_absnorm), so delta_j is updated by MH with psi_.j integrated
        # out, and psi_.j is then drawn from its full conditional (independent
        # truncated normals). This moves delta_j and psi_.j together.
        # Then translation move: alpha_j -> alpha_j + c, psi_ij -> psi_ij - c / delta_j
        # (mean unchanged), c from its exact truncated-normal conditional.
        res_mat <- matrix(0, nrow = k * p, ncol = n)
        for (iobs in 1:n) {
          res_mat[, iobs] <- c(ytrans_mcmc[, , iobs] - xalpha_mcmc[, , iobs] - psi_mcmc[, , iobs] * delta_mcmc)
        }
        pto <- res_mat
        for (iobs in 1:n) {
          pto[, iobs] <- prec_obs[, , iobs] %*% res_mat[, iobs]
        }
        Va_inv <- var_alpha_delta[1:(k * p * m), 1:(k * p * m), drop = FALSE]
        for (ip in 1:p)
        {
          for (ik in 1:k)
          {
            ikp <- (ip - 1) * k + ik
            pjj <- prec_obs[ikp, ikp, ]
            ok <- pjj > 0
            cross <- pto[ikp, ] - pjj * res_mat[ikp, ]
            z_j <- rep(0, n)
            z_j[ok] <- (ytrans_mcmc[ik, ip, ok] - xalpha_mcmc[ik, ip, ok]) + cross[ok] / pjj[ok]
            s_j <- rep(1, n)
            s_j[ok] <- 1 / sqrt(pjj[ok])
            d_cur <- c(delta_mcmc)
            log_target_d <- function(dj) {
              d_new <- d_cur
              d_new[ikp] <- dj
              log_prior_delta(d_new) + sum(d_skew_absnorm(z_j[ok], mu = 0, delta = dj, sigma = s_j[ok], log = TRUE))
            }
            if (runif(1) < 0.95) {
              delta_prop <- rnorm(1, delta_mcmc[ik, ip], sd_mat_delta[ik, ip])
            } else {
              delta_prop <- rnorm(1, -delta_mcmc[ik, ip], sd_mat_delta[ik, ip])
            }
            mh_ratio <- log_target_d(delta_prop) - log_target_d(delta_mcmc[ik, ip])
            alpha_delta[ik, ip] <- alpha_delta[ik, ip] + min(1, exp(mh_ratio))
            if (log(runif(1)) < mh_ratio) {
              delta_mcmc[ik, ip] <- delta_prop
            }
            dj <- delta_mcmc[ik, ip]
            # psi_.j | delta_j: independent N(dj pjj z / (1 + dj^2 pjj), 1 / (1 + dj^2 pjj)) on (0, Inf)
            prec_i <- 1 + dj^2 * pjj
            mean_i <- dj * pjj * z_j / prec_i
            psi_mcmc[ik, ip, ] <- rtn_pos(mean_i, 1 / sqrt(prec_i))
            # update the residual of coordinate j and Sigma^{-1} residuals
            # (the translation below leaves the mean, hence the residual, unchanged)
            new_res <- ytrans_mcmc[ik, ip, ] - xalpha_mcmc[ik, ip, ] - dj * psi_mcmc[ik, ip, ]
            diff_res <- new_res - res_mat[ikp, ]
            res_mat[ikp, ] <- new_res
            pto <- pto + sweep(prec_obs[, ikp, ], 2, diff_res, "*")
            # translation (alpha_j, psi_.j)
            if (!is.na(int_col_xcov)) {
              ja <- (int_col_xcov - 1) * (k * p) + ikp
              v_a <- c(alpha_mcmc) - prior_alpha$mean
              psi_j <- psi_mcmc[ik, ip, ]
              prec_c <- n / dj^2 + Va_inv[ja, ja]
              h_c <- sum(psi_j) / dj - sum(Va_inv[ja, ] * v_a)
              mean_c <- h_c / prec_c
              sd_c <- 1 / sqrt(prec_c)
              bound <- dj * min(psi_j) # psi_ij - c / dj >= 0
              if (dj > 0) {
                cc <- bound - rtn_pos(bound - mean_c, sd_c)
              } else {
                cc <- bound + rtn_pos(mean_c - bound, sd_c)
              }
              alpha_mcmc[ik, ip, int_col_xcov] <- alpha_mcmc[ik, ip, int_col_xcov] + cc
              psi_mcmc[ik, ip, ] <- pmax(psi_j - cc / dj, 0)
            }
          }
        }
        sign_delta_mcmc[] <- sign(delta_mcmc)
        delta_diag_mcmc[] <- diag(c(delta_mcmc))
        for (iobs in 1:n) {
          w_mcmc[, , iobs] <- abs(delta_mcmc) * psi_mcmc[, , iobs]
          psi_delta_mcmc[, , iobs] <- psi_mcmc[, , iobs] * delta_mcmc
          xalpha_mcmc[, , iobs] <- xcov_ext[, , iobs] %*% c(alpha_mcmc)
        }
        if (iter_sum < burnin) {
          if ((iter_sum %% n_batch) == 0) {
            ## alpha
            molt <- a_adapt / (iter_sum + b_adapt)
            alpha_delta <- alpha_delta / n_batch

            sd_mat_delta <- exp(log(sd_mat_delta) + molt * (alpha_delta - acc_target))

            alpha_delta[] <- 0
          }
        }

      }

      if (model == "Temp") {
        for (iobs in 1:n) {
          # Residual without the current skew/temporal contribution.
          ytrans_mcmc_no_mean_mat[, iobs] <- ytrans_mcmc[, , iobs] - xalpha_mcmc[, , iobs] - psi_delta_mcmc[, , iobs]
        }
        # For each observation, this is Sigma^{-1} times the full residual vector.
        # It is updated cheaply after each component-wise AR trajectory is sampled.
        # MCMC5: observation-specific marginal precision.
        prec_times_obs <- ytrans_mcmc_no_mean_mat
        for (iobs in 1:n) {
          prec_times_obs[, iobs] <- prec_obs[, , iobs] %*% ytrans_mcmc_no_mean_mat[, iobs]
        }


        # MCMC7: collapsed update of (delta_j, rho_j, psi_.j) for each coordinate j,
        # replacing the draw of psi_.j given delta_j and the MH on rho_j given
        # psi_.j. With z_ij, s_ij as in the version-6 code (conditional of u_ij
        # given the other observed coordinates),
        #   z_.j = delta_j psi_.j + e,  e ~ N(0, D),  psi_.j ~ AR(1) unit variance,
        # so psi_.j can be integrated out: the posterior precision of psi_.j is
        # A = Q_rho + delta_j^2 D^{-1} (tridiagonal) and
        #   log p(z | delta_j, rho_j) = 0.5 b'A^{-1}b - 0.5 log|A| + 0.5 log|Q_rho| + const,
        # b = delta_j D^{-1} z (missing coordinates: D^{-1} = 0). delta_j and rho_j
        # are updated by MH on this collapsed likelihood, then psi_.j ~ N(A^{-1}b, A^{-1}).
        log_lik_temp <- function(dj, rho, dinv, zdinv) {
          den <- 1 - rho^2
          a_diag <- c(1, rep(1 + rho^2, n - 2), 1) / den + dj^2 * dinv
          a_off <- rep(-rho / den, n - 1)
          ch <- tri_chol(a_diag, a_off)
          v <- tri_fwd(ch, dj * zdinv)
          list(ll = 0.5 * sum(v^2) - sum(log(ch$l)) - 0.5 * (n - 1) * log(den), ch = ch, v = v)
        }
        for (ip in 1:p) {
          for (ik in 1:k) {
            ikp <- (ip - 1) * k + ik
            pjj <- prec_obs[ikp, ikp, ]
            cross <- prec_times_obs[ikp, ] - pjj * ytrans_mcmc_no_mean_mat[ikp, ]
            # D^{-1} z: P_jj (u - xalpha) + cross (0 when the coordinate is missing)
            zdinv <- pjj * (ytrans_mcmc[ik, ip, ] - xalpha_mcmc[ik, ip, ]) + cross
            rho <- ar_mcmc[ik, ip]
            d_cur <- c(delta_mcmc)
            lp_d <- function(dj) {
              d_new <- d_cur
              d_new[ikp] <- dj
              log_prior_delta(d_new)
            }
            # delta_j (psi_.j integrated out)
            cur <- log_lik_temp(delta_mcmc[ik, ip], rho, pjj, zdinv)
            delta_prop <- rnorm(1, delta_mcmc[ik, ip], sd_mat_delta[ik, ip])
            prp <- log_lik_temp(delta_prop, rho, pjj, zdinv)
            mh_ratio <- prp$ll + lp_d(delta_prop) - cur$ll - lp_d(delta_mcmc[ik, ip])
            alpha_delta[ik, ip] <- alpha_delta[ik, ip] + min(1, exp(mh_ratio))
            if (log(runif(1)) < mh_ratio) {
              delta_mcmc[ik, ip] <- delta_prop
              cur <- prp
            }
            # rho_j (psi_.j integrated out), logit random walk, U(0, 1) prior
            ar_prop <- plogis(qlogis(rho) + rnorm(1, mean = 0, sd = sd_mat_ar[ik, ip]))
            prp <- log_lik_temp(delta_mcmc[ik, ip], ar_prop, pjj, zdinv)
            log_jac <- log(ar_prop) + log1p(-ar_prop) - log(rho) - log1p(-rho)
            mh_ratio <- prp$ll - cur$ll + log_jac
            alpha_ar[ik, ip] <- alpha_ar[ik, ip] + min(1, exp(mh_ratio))
            if (log(runif(1)) < mh_ratio) {
              ar_mcmc[ik, ip] <- ar_prop
              cur <- prp
            }
            # psi_.j | delta_j, rho_j ~ N(A^{-1} b, A^{-1})
            psi_mcmc[ik, ip, ] <- tri_bwd(cur$ch, cur$v + rnorm(n))
            old_res <- ytrans_mcmc_no_mean_mat[ikp, ]
            psi_delta_mcmc[ik, ip, ] <- delta_mcmc[ik, ip] * psi_mcmc[ik, ip, ]
            new_res <- ytrans_mcmc[ik, ip, ] - xalpha_mcmc[ik, ip, ] - psi_delta_mcmc[ik, ip, ]
            diff_res <- new_res - old_res
            ytrans_mcmc_no_mean_mat[ikp, ] <- new_res
            prec_times_obs <- prec_times_obs + sweep(prec_obs[, ikp, ], 2, diff_res, "*")
          }
        }
        delta_diag_mcmc[] <- diag(c(delta_mcmc))
        for (iobs in 1:n) {
          w_mcmc[, , iobs] <- abs(delta_mcmc) * psi_mcmc[, , iobs]
        }
        if (iter_sum < burnin) {
          if ((iter_sum %% n_batch) == 0) {
            molt <- a_adapt / (iter_sum + b_adapt)
            alpha_delta <- alpha_delta / n_batch
            sd_mat_delta <- exp(log(sd_mat_delta) + molt * (alpha_delta - acc_target))
            alpha_delta[] <- 0
          }
        }

        # MCMC6: two moves along directions where the likelihood is flat
        # (generalised Gibbs, Liu and Sabatti 2000), for each coordinate j:
        # (a) translation  psi_j. -> psi_j. + b,  alpha_j -> alpha_j - delta_j b
        #     (alpha_j = intercept coefficient). Exact Gaussian draw of b from
        #     AR(1) prior of psi_j. x prior of alpha.
        # (b) scale  psi_j. -> h psi_j.,  delta_j -> delta_j / h. Target of
        #     log h: (n - 1) log h + log AR prior + log prior delta; MH.
        # With high AR coefficients psi_j. behaves like a level/scale that is
        # confounded with alpha_j and delta_j (ESS of alpha, |delta|, AR ~ 5-20).
        Va_inv <- var_alpha_delta[1:(k * p * m), 1:(k * p * m), drop = FALSE]
        dd <- k * p
        Vd_inv <- var_alpha_delta[(k * p * m + 1):(k * p * m + dd), (k * p * m + 1):(k * p * m + dd), drop = FALSE]
        for (ip in 1:p)
        {
          for (ik in 1:k)
          {
            ikp <- (ip - 1) * k + ik
            rho <- ar_mcmc[ik, ip]
            q1 <- c(1 - rho, rep((1 - rho)^2, n - 2), 1 - rho) / (1 - rho^2)
            psi_j <- psi_mcmc[ik, ip, ]
            # (a) translation
            if (!is.na(int_col_xcov)) {
              ja <- (int_col_xcov - 1) * dd + ikp
              v_a <- c(alpha_mcmc) - prior_alpha$mean
              prec_b <- sum(q1) + delta_mcmc[ik, ip]^2 * Va_inv[ja, ja]
              h_b <- -sum(q1 * psi_j) + delta_mcmc[ik, ip] * sum(Va_inv[ja, ] * v_a)
              b <- rnorm(1, h_b / prec_b, 1 / sqrt(prec_b))
              psi_j <- psi_j + b
              alpha_mcmc[ik, ip, int_col_xcov] <- alpha_mcmc[ik, ip, int_col_xcov] - delta_mcmc[ik, ip] * b
            }
            # (b) scale
            Qpsi <- (c(psi_j[1] - rho * psi_j[2], (1 + rho^2) * psi_j[2:(n - 1)] - rho * (psi_j[1:(n - 2)] + psi_j[3:n]), psi_j[n] - rho * psi_j[n - 1])) / (1 - rho^2)
            quad_psi <- sum(psi_j * Qpsi)
            d_cur <- c(delta_mcmc)
            log_target_h <- function(t) {
              d_new <- d_cur
              d_new[ikp] <- d_cur[ikp] / exp(t)
              dl <- d_new - prior_delta$mean
              (n - 1) * t - 0.5 * exp(2 * t) * quad_psi - 0.5 * sum(dl * (Vd_inv %*% dl))
            }
            t_h <- 0
            lt <- log_target_h(0)
            for (it_h in 1:5) {
              t_p <- t_h + rnorm(1, 0, 1 / sqrt(2 * n))
              lt_p <- log_target_h(t_p)
              if (log(runif(1)) < lt_p - lt) {
                t_h <- t_p
                lt <- lt_p
              }
            }
            psi_j <- psi_j * exp(t_h)
            delta_mcmc[ik, ip] <- delta_mcmc[ik, ip] / exp(t_h)
            psi_mcmc[ik, ip, ] <- psi_j
          }
        }
        delta_diag_mcmc[] <- diag(c(delta_mcmc))
        for (iobs in 1:n) {
          psi_delta_mcmc[, , iobs] <- psi_mcmc[, , iobs] * delta_mcmc
          w_mcmc[, , iobs] <- abs(delta_mcmc) * psi_mcmc[, , iobs]
          xalpha_mcmc[, , iobs] <- xcov_ext[, , iobs] %*% c(alpha_mcmc)
        }
        if (iter_sum < burnin) {
          if ((iter_sum %% n_batch) == 0) {
            ## alpha
            molt <- a_adapt / (iter_sum + b_adapt)
            alpha_ar <- alpha_ar / n_batch

            sd_mat_ar <- exp(log(sd_mat_ar) + molt * (alpha_ar - acc_target))

            alpha_ar[] <- 0
          }
        }
      }

      # MCMC7: (delta_j, Sigma_jj) move along the ridge of constant marginal
      # variance and mean. The data identify mostly Omega_jj = Sigma_jj + c delta_j^2
      # (c = Var(psi) = 1 - 2/pi Skew, 1 Temp) and mu_j = alpha_j + kappa delta_j
      # (kappa = E psi = sqrt(2/pi) Skew, 0 Temp). For each coordinate j we propose
      # t = delta_j' (random walk) and set Sigma_jj' = Omega_jj - c t^2,
      # alpha_j' = mu_j - kappa t (intercept), all else fixed. The map
      # (delta_j, Sigma_jj, alpha_j) -> (t, Omega_jj, mu_j) has unit Jacobian, so this
      # is a plain MH on t; psi_.j is integrated out in the acceptance ratio
      # (Skew: half-normal integral in closed form; Temp: AR(1), tridiagonal) and
      # then redrawn from its full conditional. Sigma' differs from Sigma by a
      # rank-one diagonal change: Sherman-Morrison / determinant lemma on the
      # observation-specific (missing-integrated) precisions.
      if (model == "Skew" || model == "Temp") {
        c_var <- if (model == "Skew") 1 - 2 / pi else 1
        kappa <- if (model == "Skew" && !is.na(int_col_xcov)) sqrt(2 / pi) else 0
        Va_inv <- var_alpha_delta[1:(k * p * m), 1:(k * p * m), drop = FALSE]
        S_prior <- prior_sigma$Sigma
        nu_prior <- prior_sigma$df
        dd <- k * p
        res_r <- matrix(0, dd, n)
        for (iobs in 1:n) res_r[, iobs] <- c(ytrans_mcmc[, , iobs] - xalpha_mcmc[, , iobs]) - c(psi_mcmc[, , iobs] * delta_mcmc)
        pres <- res_r
        for (iobs in 1:n) pres[, iobs] <- prec_obs[, , iobs] %*% res_r[, iobs]
        for (ip in 1:p) {
          for (ik in 1:k) {
            j <- (ip - 1) * k + ik
            d0 <- delta_mcmc[ik, ip]
            psi_j <- psi_mcmc[ik, ip, ]
            pjj <- prec_obs[j, j, ]
            # residual without the psi_.j term: r = res + d0 psi_j e_j
            prj <- pres[j, ] + d0 * psi_j * pjj
            rpr <- colSums(res_r * pres) + 2 * d0 * psi_j * pres[j, ] + (d0 * psi_j)^2 * pjj
            sinv_jj <- sigma_inv_mcmc[j, j]
            sss_jj <- sum(sigma_inv_mcmc[j, ] * (S_prior %*% sigma_inv_mcmc[, j]))
            tr_ss <- sum(S_prior * sigma_inv_mcmc)
            rho_j <- ar_mcmc[ik, ip]
            ja <- if (kappa > 0) (int_col_xcov - 1) * dd + j else NA
            v_a <- c(alpha_mcmc) - prior_alpha$mean
            # log target as a function of t (constants in t dropped)
            log_target_t <- function(t, keep = FALSE) {
              Delta <- c_var * (d0^2 - t^2)
              f0 <- 1 + Delta * sinv_jj
              if (f0 <= 0) return(list(lt = -Inf))
              dsh <- -kappa * (d0 - t)      # change of residual of coordinate j (alpha_j' = alpha_j + kappa (d0 - t))
              prj2 <- prj + dsh * pjj
              rpr2 <- rpr + 2 * dsh * prj + dsh^2 * pjj
              f <- 1 + Delta * pjj
              a_i <- pjj / f
              b_i <- prj2 / f
              rpr3 <- rpr2 - Delta * prj2^2 / f
              lt <- sum(-0.5 * log(f) - 0.5 * rpr3)
              if (model == "Skew") {
                A_i <- 1 + t^2 * a_i
                B_i <- t * b_i
                lt <- lt + sum(-0.5 * log(A_i) + B_i^2 / (2 * A_i) + pnorm(B_i / sqrt(A_i), log.p = TRUE))
                ch <- NULL; v <- NULL
              } else {
                den <- 1 - rho_j^2
                ch <- tri_chol(c(1, rep(1 + rho_j^2, n - 2), 1) / den + t^2 * a_i, rep(-rho_j / den, n - 1))
                v <- tri_fwd(ch, t * b_i)
                lt <- lt + 0.5 * sum(v^2) - sum(log(ch$l))
              }
              # IW prior of Sigma': log|Sigma'| = log|Sigma| + log f0; tr(S Sigma'^-1) by Sherman-Morrison
              lt <- lt - (nu_prior + dd + 1) / 2 * log(f0) - 0.5 * (tr_ss - Delta * sss_jj / f0)
              # prior of delta and of alpha
              d_new <- c(delta_mcmc)
              d_new[j] <- t
              lt <- lt + log_prior_delta(d_new)
              if (kappa > 0) {
                da <- kappa * (d0 - t)
                lt <- lt - da * sum(Va_inv[ja, ] * v_a) - 0.5 * da^2 * Va_inv[ja, ja]
              }
              if (keep) list(lt = lt, a_i = a_i, b_i = b_i, ch = ch, v = v, Delta = Delta, f0 = f0) else list(lt = lt)
            }
            t_prop <- rnorm(1, d0, sd_mat_ridge[ik, ip])
            lt_prop <- log_target_t(t_prop)$lt
            lt_cur <- log_target_t(d0)$lt
            mh_ratio <- lt_prop - lt_cur
            alpha_ridge[ik, ip] <- alpha_ridge[ik, ip] + min(1, exp(mh_ratio))
            t_new <- if (log(runif(1)) < mh_ratio) t_prop else d0
            # MCMC7: sign flip of delta_j (Skew only): t -> -t on the same ridge, i.e.
            # Sigma_jj unchanged (t^2 unchanged) and alpha_j shifted so that the
            # marginal mean alpha_j + kappa delta_j is unchanged. The proposal is a
            # deterministic involution with unit Jacobian, so the MH ratio is the
            # ratio of the collapsed targets. Without it the sign of delta_j is
            # metastable: chains stay on opposite signs (found in the Skew tests).
            if (model == "Skew") {
              mh_flip <- log_target_t(-t_new)$lt - log_target_t(t_new)$lt
              if (log(runif(1)) < mh_flip) t_new <- -t_new
            }
            st <- log_target_t(t_new, keep = TRUE)
            # psi_.j | t, Sigma'
            if (model == "Skew") {
              A_i <- 1 + t_new^2 * st$a_i
              psi_new <- rtn_pos(t_new * st$b_i / A_i, 1 / sqrt(A_i))
            } else {
              psi_new <- tri_bwd(st$ch, st$v + rnorm(n))
            }
            if (t_new != d0) {
              # update Sigma, alpha_j, delta_j and all precisions
              sigma_mcmc[j, j] <- sigma_mcmc[j, j] + st$Delta
              chol_mcmc <- chol(sigma_mcmc)
              sigma_inv_mcmc <- chol2inv(chol_mcmc)
              prec_obs <- update_prec_obs(prec_obs, sigma_mcmc, sigma_inv_mcmc)
              if (kappa > 0) alpha_mcmc[ik, ip, int_col_xcov] <- alpha_mcmc[ik, ip, int_col_xcov] + kappa * (d0 - t_new)
              delta_mcmc[ik, ip] <- t_new
              for (iobs in 1:n) xalpha_mcmc[, , iobs] <- xcov_ext[, , iobs] %*% c(alpha_mcmc)
            }
            psi_mcmc[ik, ip, ] <- psi_new
            for (iobs in 1:n) res_r[, iobs] <- c(ytrans_mcmc[, , iobs] - xalpha_mcmc[, , iobs]) - c(psi_mcmc[, , iobs] * delta_mcmc)
            for (iobs in 1:n) pres[, iobs] <- prec_obs[, , iobs] %*% res_r[, iobs]
          }
        }
        delta_diag_mcmc[] <- diag(c(delta_mcmc))
        sign_delta_mcmc[] <- sign(delta_mcmc)
        for (iobs in 1:n) {
          psi_delta_mcmc[, , iobs] <- psi_mcmc[, , iobs] * delta_mcmc
          w_mcmc[, , iobs] <- abs(delta_mcmc) * psi_mcmc[, , iobs]
        }
        if (iter_sum < burnin) {
          if ((iter_sum %% n_batch) == 0) {
            molt <- a_adapt / (iter_sum + b_adapt)
            alpha_ridge <- alpha_ridge / n_batch
            sd_mat_ridge <- exp(log(sd_mat_ridge) + molt * (alpha_ridge - 0.44))
            alpha_ridge[] <- 0
          }
        }
      }
      # SECTION remove information
      # per i calcoli del tipo R otime S^{-1} è util partizionare la matrice di precision
      s11[] <- sigma_inv_mcmc[1:k, 1:k]
      s12[] <- sigma_inv_mcmc[1:k, (k + 1):(k * p)]
      s21[] <- sigma_inv_mcmc[(k + 1):(k * p), 1:k]
      s22[] <- sigma_inv_mcmc[(k + 1):(k * p), (k + 1):(k * p)]
      for(iobs in 1:n)
      {
        ytrans_mcmc_no_mean_mat[, iobs] <- ydata[, , iobs] %*% rmat_mcmc[, , iobs] %*% eimat_mcmc[, , iobs] / lambda_mcmc[1, iobs] - xalpha_mcmc[, , iobs] - psi_delta_mcmc[, , iobs]
      }
      for (iobs in 1:n)
      {
        if (remove_position == T) {
          # y senza tutto, tranne eta che campiono
          ytrans_mcmc_no_mean_mat[, iobs] <- ydata[, , iobs] %*% rmat_mcmc[, , iobs] %*% eimat_mcmc[, , iobs] / lambda_mcmc[1, iobs] - xalpha_mcmc[, , iobs] - psi_delta_mcmc[, , iobs]

          # ! questa è lenta ma so che funziona e si capisce
          d_re[1, 1:k] <- rmat_mcmc[1, 1, iobs] * eimat_mcmc[1, 1, iobs]
          d_re[1, (k + 1):(k * p)] <- rmat_mcmc[1, 2, iobs] * eimat_mcmc[2, 2, iobs]
          d_re[2, 1:k] <- rmat_mcmc[2, 1, iobs] * eimat_mcmc[1, 1, iobs]
          d_re[2, (k + 1):(k * p)] <- rmat_mcmc[2, 2, iobs] * eimat_mcmc[2, 2, iobs]

          var_post_eta[] <- d_re %*% prec_obs[, , iobs] %*% t(d_re) / lambda_mcmc[1, iobs]^2
          var_post_eta[] <- (var_post_eta + t(var_post_eta)) / 2
          var_post_eta[] <- chol2inv(chol(var_post_eta))

          mean_post_eta[] <- var_post_eta %*% d_re %*% prec_obs[, , iobs] %*% ytrans_mcmc_no_mean_mat[, iobs, drop = FALSE] / lambda_mcmc[1, iobs]


          if (TRUE == FALSE) {
            vv <- solve(t(d_eta) %*% t(kronecker(eimat_mcmc[, , iobs], diag(k)) %*% kronecker(t(rmat_mcmc[, , iobs]), diag(k))) %*% sigma_inv_mcmc %*% (kronecker(t(eimat_mcmc[, , iobs]), diag(k)) %*% kronecker(t(rmat_mcmc[, , iobs]), diag(k))) %*% d_eta / lambda_mcmc[1, iobs]^2)
            var_post_eta <- (var_post_eta + t(var_post_eta)) / 2

            mm <- vv %*% t(d_eta) %*% t(kronecker(eimat_mcmc[, , iobs], diag(k)) %*% kronecker(t(rmat_mcmc[, , iobs]), diag(k))) %*% prec_obs[, , iobs] %*% ytrans_mcmc_no_mean_mat[, iobs, drop = FALSE] / lambda_mcmc[1, iobs]
            if (!isTRUE(all.equal(var_post_eta, vv, tolerance = 1e-8))) {
              stop("var_post_eta and vv are not equal")
            }
            if (!isTRUE(all.equal(mean_post_eta, mm, tolerance = 1e-8))) {
              stop("mean_post_eta and mm are not equal")
            }
          }

          # MCMC7: log density of the draw computed from z (same result as dmvnorm, much faster)
          z_eta <- rnorm(2)
          R_eta <- chol(var_post_eta)
          eta_mcmc[, iobs] <- as.numeric(mean_post_eta + t(R_eta) %*% z_eta)
          dens_fc_eta_mcmc <- -log(2 * pi) - sum(log(diag(R_eta))) - 0.5 * sum(z_eta^2)
          eta_mat_mcmc[, 1, iobs] <- eta_mcmc[1, iobs]
          eta_mat_mcmc[, 2, iobs] <- eta_mcmc[2, iobs]


          if (remove_rotation == T) {
            # ! proposta congiunta eta, theta, e, se c'è
            theta_prop <- runif(1, 0, 2 * pi)

            rmat_prop[1, 1] <- cos(theta_prop)
            rmat_prop[1, 2] <- -sin(theta_prop)
            rmat_prop[2, 1] <- sin(theta_prop)
            rmat_prop[2, 2] <- cos(theta_prop)

            eimat_prop <- diag(1, 2)
            ei_prop <- 1
            if (remove_reflection == T) {
              ei_prop <- sample(c(-1, 1), size = 1)
              eimat_prop[2, 2] <- ei_prop
            }

            # calcolo la full conditiona con la nuova proposta
            ytrans_mcmc_no_mean_mat[, iobs] <- ydata[, , iobs] %*% rmat_prop %*% eimat_prop / lambda_mcmc[1, iobs] - xalpha_mcmc[, , iobs] - psi_delta_mcmc[, , iobs]

            # ! questa è lenta ma so che funziona e si capisce
            d_re[1, 1:k] <- rmat_prop[1, 1] * eimat_prop[1, 1]
            d_re[1, (k + 1):(k * p)] <- rmat_prop[1, 2] * eimat_prop[2, 2]
            d_re[2, 1:k] <- rmat_prop[2, 1] * eimat_prop[1, 1]
            d_re[2, (k + 1):(k * p)] <- rmat_prop[2, 2] * eimat_prop[2, 2]

            var_post_eta[] <- d_re %*% prec_obs[, , iobs] %*% t(d_re) / lambda_mcmc[1, iobs]^2
            var_post_eta[] <- (var_post_eta + t(var_post_eta)) / 2
            var_post_eta[] <- chol2inv(chol(var_post_eta))

            mean_post_eta[] <- var_post_eta %*% d_re %*% prec_obs[, , iobs] %*% ytrans_mcmc_no_mean_mat[, iobs, drop = FALSE] / lambda_mcmc[1, iobs]
            # MCMC7: log density of the draw computed from z (same result as dmvnorm, much faster)
            z_eta <- rnorm(2)
            R_eta <- chol(var_post_eta)
            eta_mcmc_prop <- as.numeric(mean_post_eta + t(R_eta) %*% z_eta)
            dens_fc_eta_prop <- -log(2 * pi) - sum(log(diag(R_eta))) - 0.5 * sum(z_eta^2)

            eta_mat_prop[, 1] <- eta_mcmc_prop[1]
            eta_mat_prop[, 2] <- eta_mcmc_prop[2]


            # adesso calcolo la verosimiglianza
            ytrans_mcmc_no_mean_mat[, iobs] <- (ydata[, , iobs] - eta_mat_mcmc[, , iobs]) %*% rmat_mcmc[, , iobs] %*% eimat_mcmc[, , iobs] / lambda_mcmc[1, iobs] - xalpha_mcmc[, , iobs] - psi_delta_mcmc[, , iobs]
            like_mcmc <- -0.5 * crossprod(ytrans_mcmc_no_mean_mat[, iobs, drop = F], prec_obs[, , iobs] %*% ytrans_mcmc_no_mean_mat[, iobs, drop = F])


            ytrans_mcmc_no_mean_mat_prop[, 1] <- (ydata[, , iobs] - eta_mat_prop) %*% rmat_prop %*% eimat_prop / lambda_mcmc[1, iobs] - xalpha_mcmc[, , iobs] - psi_delta_mcmc[, , iobs]
            like_mcmc_prop <- -0.5 * crossprod(ytrans_mcmc_no_mean_mat_prop, prec_obs[, , iobs] %*% ytrans_mcmc_no_mean_mat_prop)


            mh_ratio <- as.numeric((like_mcmc_prop + dens_fc_eta_mcmc) - (like_mcmc + dens_fc_eta_prop))

            if (log(runif(1)) < mh_ratio) {
              eta_mcmc[, iobs] <- eta_mcmc_prop
              eta_mat_mcmc[, 1, iobs] <- eta_mcmc[1, iobs]
              eta_mat_mcmc[, 2, iobs] <- eta_mcmc[2, iobs]
              theta_mcmc[1, iobs] <- theta_prop
              rmat_mcmc[, , iobs] <- rmat_prop
              eimat_mcmc[, , iobs] <- eimat_prop
              ei_mcmc[1, iobs] <- ei_prop
            }
            # eta_mat_mcmc[, 1, iobs] <- eta_mcmc[1, iobs]
            # eta_mat_mcmc[, 2, iobs] <- eta_mcmc[2, iobs]
          }
        } else {
          eta_mcmc[, iobs] <- 0
          eta_mat_mcmc[, 1, iobs] <- eta_mcmc[1, iobs]
          eta_mat_mcmc[, 2, iobs] <- eta_mcmc[2, iobs]
        }

        if (remove_rotation == T) {
          #
          theta_prop <- rnorm(1, mean = theta_mcmc[1, iobs], sd = sd_mat_theta[1, iobs]) %% (2 * pi)

          rmat_prop[1, 1] <- cos(theta_prop)
          rmat_prop[1, 2] <- -sin(theta_prop)
          rmat_prop[2, 1] <- sin(theta_prop)
          rmat_prop[2, 2] <- cos(theta_prop)

          ytrans_mcmc_no_mean_mat_prop[, 1] <- (ydata[, , iobs] - eta_mat_mcmc[, , iobs]) %*% rmat_prop %*% eimat_mcmc[, , iobs] / lambda_mcmc[1, iobs] - xalpha_mcmc[, , iobs] - psi_delta_mcmc[, , iobs]
          ytrans_mcmc_no_mean_mat[, iobs] <- (ydata[, , iobs] - eta_mat_mcmc[, , iobs]) %*% rmat_mcmc[, , iobs] %*% eimat_mcmc[, , iobs] / lambda_mcmc[1, iobs] - xalpha_mcmc[, , iobs] - psi_delta_mcmc[, , iobs]

          mh_ratio <- 0.0
          mh_ratio <- mh_ratio - 0.5 * crossprod(ytrans_mcmc_no_mean_mat_prop, prec_obs[, , iobs] %*% ytrans_mcmc_no_mean_mat_prop)
          mh_ratio <- mh_ratio + 0.5 * crossprod(ytrans_mcmc_no_mean_mat[, iobs, drop = F], prec_obs[, , iobs] %*% ytrans_mcmc_no_mean_mat[, iobs, drop = F])
          mh_ratio <- as.numeric(mh_ratio)
          alpha_theta[1, iobs] <- alpha_theta[1, iobs] + min(1, exp(mh_ratio))

          if (log(runif(1)) < mh_ratio) {
            theta_mcmc[1, iobs] <- theta_prop
            rmat_mcmc[, , iobs] <- rmat_prop
          }
          if (iter_sum < burnin) {
            if ((iter_sum %% n_batch) == 0) {
              ## alpha
              molt <- a_adapt / (iter_sum + b_adapt)
              alpha_theta[1, iobs] <- alpha_theta[1, iobs] / n_batch

              sd_mat_theta[1, iobs] <- exp(log(sd_mat_theta[1, iobs]) + molt * (alpha_theta[1, iobs] - acc_target))

              alpha_theta[1, iobs] <- 0
            }
          }
        } else {
          theta_mcmc[1, iobs] <- 0
          rmat_mcmc[, , iobs] <- diag(1, p)
        }
        if (remove_reflection == T) {
          # ! questo lo faccio solo nell'update di theta eta e e, che da oslo ha poco senso
        } else {
          ei_mcmc[1, iobs] <- 1
          eimat_mcmc[, , iobs] <- diag(1, p)
        }
        if (remove_size == T) {
          lambda_prop <- exp(rnorm(1, mean = log(lambda_mcmc[1, iobs]), sd = sd_mat_lambda[1, iobs]))


          if (lambda_prop > 0) {
            ytrans_mcmc_no_mean_mat_prop[, 1] <- (ydata[, , iobs] - eta_mat_mcmc[, , iobs]) %*% rmat_mcmc[, , iobs] %*% eimat_mcmc[, , iobs] / lambda_prop - xalpha_mcmc[, , iobs] - psi_delta_mcmc[, , iobs]
            ytrans_mcmc_no_mean_mat[, iobs] <- (ydata[, , iobs] - eta_mat_mcmc[, , iobs]) %*% rmat_mcmc[, , iobs] %*% eimat_mcmc[, , iobs] / lambda_mcmc[1, iobs] - xalpha_mcmc[, , iobs] - psi_delta_mcmc[, , iobs]

            mh_ratio <- 0.0
            mh_ratio <- mh_ratio - 0.5 * crossprod(ytrans_mcmc_no_mean_mat_prop, prec_obs[, , iobs] %*% ytrans_mcmc_no_mean_mat_prop)
            mh_ratio <- mh_ratio + 0.5 * crossprod(ytrans_mcmc_no_mean_mat[, iobs, drop = F], prec_obs[, , iobs] %*% ytrans_mcmc_no_mean_mat[, iobs, drop = F])
           mh_ratio <- mh_ratio + (-k_obs[iobs] * p) * log(lambda_prop) - (-k_obs[iobs] * p) * log(lambda_mcmc[1, iobs])
             #mh_ratio <- mh_ratio + (-k_obs[iobs] * p) * log(lambda_prop) - (-k_obs[iobs] * p) * log(lambda_mcmc[1, iobs])
            mh_ratio <- as.numeric(mh_ratio)
          } else {
            mh_ratio <- -Inf
          }
          # if(iobs == 1)
          # {
          #  print(round(c(lambda_prop, lambda_mcmc[1, iobs], min(1, exp(mh_ratio)), alpha_lambda[1, iobs], sd_mat_lambda[1, iobs]),5))
          # }


          alpha_lambda[1, iobs] <- alpha_lambda[1, iobs] + min(1, exp(mh_ratio))

          if (log(runif(1)) < mh_ratio) {
            lambda_mcmc[1, iobs] <- lambda_prop
          }
          if (iter_sum < burnin) {
            if ((iter_sum %% n_batch) == 0) {
              ## alpha
              molt <- a_adapt / (iter_sum + b_adapt)
              alpha_lambda[1, iobs] <- alpha_lambda[1, iobs] / n_batch

              sd_mat_lambda[1, iobs] <- exp(log(sd_mat_lambda[1, iobs]) + molt * (alpha_lambda[1, iobs] - acc_target))

              alpha_lambda[1, iobs] <- 0
            }
          }
        } else {
          lambda_mcmc[1, iobs] <- 1
        }
      }
    }
    thin_or_burnin <- thin

    # MCMC5: missing landmarks mapped back to the data space with the current
    # transformation, y = lambda u E R' + eta (output only).
    # MCMC7: the latent missing coordinates are re-drawn here from their
    # conditional given the observed ones and the final state of the iteration,
    # so that the saved landmark is consistent with the saved lambda, R, E, eta
    # (the draw made for Sigma is from an earlier state). Output only.
    if (n_miss > 0) {
      for (iobs in obs_with_miss) {
        im <- idx_miss_list[[iobs]]
        io <- idx_obs_list[[iobs]]
        u_cur <- c((ydata[, , iobs] - eta_mat_mcmc[, , iobs]) %*% rmat_mcmc[, , iobs] %*% eimat_mcmc[, , iobs] / lambda_mcmc[1, iobs])
        mean_cur <- c(xalpha_mcmc[, , iobs] + psi_delta_mcmc[, , iobs])
        chol_Q_mm <- chol(sigma_inv_mcmc[im, im, drop = FALSE])
        cond_mean <- -backsolve(chol_Q_mm, forwardsolve(t(chol_Q_mm), sigma_inv_mcmc[im, io, drop = FALSE] %*% (u_cur[io] - mean_cur[io])))
        u_miss_mcmc[[iobs]] <- mean_cur[im] + as.numeric(cond_mean + backsolve(chol_Q_mm, rnorm(length(im))))
        u_vec <- rep(0, k * p)
        u_vec[idx_miss_list[[iobs]]] <- u_miss_mcmc[[iobs]]
        u_mat <- matrix(u_vec, nrow = k, ncol = p)
        y_mat <- lambda_mcmc[1, iobs] * u_mat %*% eimat_mcmc[, , iobs] %*% t(rmat_mcmc[, , iobs]) + matrix(eta_mcmc[, iobs], nrow = k, ncol = p, byrow = TRUE)
        ydata_out[!obs_landmark[, iobs], , iobs] <- y_mat[!obs_landmark[, iobs], ]
      }
      for (imiss in 1:n_miss)
      {
        ik <- missing_indices[imiss, 1]
        iobs <- missing_indices[imiss, 2]

        missing_out[imiss, , imcmc] <- ydata_out[ik, , iobs]
      }
    }

    eta_out[, , imcmc] <- eta_mcmc
    theta_out[, imcmc] <- theta_mcmc[1, ] %% (2 * pi)
    ei_out[, imcmc] <- ei_mcmc[1, ]
    lambda_out[, imcmc] <- lambda_mcmc[1, ]


    alpha_out[, , , imcmc] <- alpha_mcmc
    if (model == "Temp") {
      delta_out[, , imcmc] <- abs(delta_mcmc)
    } else {
      delta_out[, , imcmc] <- delta_mcmc
    }
    delta_mat_out[, , imcmc] <- diag(c(delta_mcmc^2))

    ar_out[, , imcmc] <- ar_mcmc
    for (iobs in 1:n)
    {
      if (model == "Temp") {
        psi_out[, , iobs, imcmc] <- sign(delta_mcmc) * psi_mcmc[, , iobs]
      } else {
        psi_out[, , iobs, imcmc] <- psi_mcmc[, , iobs]
      }

      xalpha_out[, , iobs, imcmc] <- xcov_ext[, , iobs] %*% c(alpha_mcmc)
      psidelta_out[, , iobs, imcmc] <- psi_mcmc[, , iobs] * delta_mcmc
      xalpha_psidelta[, , iobs, imcmc] <- xalpha_out[, , iobs, imcmc] + psidelta_out[, , iobs, imcmc]

      # cond_mean_temp_out[, , iobs, imcmc] <- xalpha_psidelta[, , iobs, imcmc]
      # mean_norm_out[, , iobs, imcmc] <- xalpha_out[, , iobs, imcmc]
      mean_skew_out[, , iobs, imcmc] <- xalpha_out[, , iobs, imcmc] + delta_mcmc * sqrt(2 / pi)
    }
    sigma_out[, , imcmc] <- sigma_mcmc
    # var_norm_out[, , imcmc] <- sigma_out[, , imcmc]
    # h <- 1
    # for (ip in 1:p)
    # {
    #  for (ik in 1:k)
    #  {
    #    var_ar_out[ik, ip, , , imcmc] <- ar_mcmc[h]^abs(outer(1:n, 1:n, "-"))
    #    h <- h + 1
    #  }
    # }
    var_skew_out[, , imcmc] <- sigma_out[, , imcmc] + diag(c(delta_mcmc^2) * (1 - 2 / pi))
    var_marg_time_out[, , imcmc] <- sigma_out[, , imcmc] + diag(c(delta_mcmc^2))
    var_cond_ar_out[, , imcmc] <- sigma_out[, , imcmc] + diag(c(delta_mcmc^2) * (1 - c(ar_mcmc^2)))
  }

  ret_inf <- list(
    eta = eta_out,
    theta = theta_out,
    ei = ei_out,
    lambda = lambda_out
  )

  ret_model <- list(
    ydata = ydata_out,
    model = model,
    covariates = covariates,
    reg = reg,
    xcov = xcov,
    xcov_ext = xcov_ext
  )
  ret_parameters <- list(
    alpha = alpha_out,
    delta = delta_out,
    sigma = sigma_out,
    ar = ar_out,
    psi = psi_out
  )
  ret_par_trans <- list(
    xalpha = xalpha_out,
    psidelta = psidelta_out,
    xalpha_psidelta = xalpha_psidelta,
    delta_mat = delta_mat_out,
    # cond_mean_temp = cond_mean_temp_out,
    # mean_norm = mean_norm_out,
    mean_skew = mean_skew_out,
    # var_norm = var_norm_out,
    # var_ar = var_ar_out,
    var_skew = var_skew_out,
    var_marg_time = var_marg_time_out,
    var_cond_ar = var_cond_ar_out
  )

  return(list(model = ret_model, parameters = ret_parameters, transformed_parameters = ret_par_trans, nuisance_parameters = ret_inf, missing_indices = missing_indices, missing_out = missing_out))
}
