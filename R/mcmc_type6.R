mcmc_samp_type6 <- function(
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
  # ! alpha e cov
  xcov <- model.matrix(reg, data = data.frame(covariates))
  m <- ncol(xcov)
  # MCMC6: intercept column (needed by the translation move of the Temp model)
  int_col_xcov <- which(apply(xcov, 2, function(z) all(z == 1)))[1]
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

          eta_mcmc[, iobs] <- as.numeric(mean_post_eta + t(chol(var_post_eta)) %*% rnorm(2))
          dens_fc_eta_mcmc <- mvtnorm::dmvnorm(eta_mcmc[, iobs], mean = as.numeric(mean_post_eta), sigma = var_post_eta, log = TRUE)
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
            eta_mcmc_prop <- as.numeric(mean_post_eta + t(chol(var_post_eta)) %*% rnorm(2))
            dens_fc_eta_prop <- mvtnorm::dmvnorm(eta_mcmc_prop, mean = as.numeric(mean_post_eta), sigma = var_post_eta, log = TRUE)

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
          w_new <- sample_psi_gibbs_cpp(
            psi_i = w_old,
            mean_post_psi = as.numeric(mean_post_psi),
            prec_post_psi = prec_post_psi,
            n_gibbs = 5
          )

          if (all(is.finite(w_new)) && all(w_new >= 0)) {
            w_mcmc[, , iobs] <- w_new
          } else {
            w_mcmc[, , iobs] <- w_old
          }
          #if (!is.null(w_new) && all(is.finite(w_new))) {
          #  w_mcmc[, , iobs] <- w_new
          #} else {
          #  w_mcmc[, , iobs] <- w_old
          #}
        #  w_mcmc[, , iobs] <- sign_delta_mcmc * (w_plus_alpha_mcmc[, , iobs] - xalpha_mcmc[, , iobs])

          
          psi_mcmc[, , iobs] <- w_mcmc[, , iobs] / abs(delta_mcmc)
          psi_delta_mcmc[, , iobs] <- psi_mcmc[, , iobs] * delta_mcmc
        }
        
        # delta
        for (iobs in 1:n) {
          w_mcmc[, , iobs] <- abs(delta_mcmc) * psi_mcmc[, , iobs]
        }
        sign_delta_mcmc[] <- sign(delta_mcmc)
        ikp <-0
        for (ip in 1:p)
        {
          for (ik in 1:k)
          {
            ikp <- ikp + 1
            
            if(runif(1)<0.95)
            {
              delta_prop <-   rnorm(1, delta_mcmc[ik, ip], sd_mat_delta[ik, ip])
            }else{
              delta_prop <- rnorm(1, -delta_mcmc[ik, ip], sd_mat_delta[ik, ip])
            }
            sign_prop <- sign(delta_prop)

            mh_ratio <- 0
            mh_ratio <- mh_ratio + dnorm(delta_prop, prior_delta$mean[ikp], prior_delta$var[ikp, ikp]^0.5, log = T) - dnorm(delta_mcmc[ik, ip], prior_delta$mean[ikp], prior_delta$var[ikp, ikp]^0.5, log = T)
            #mh_ratio <- mh_ratio + log(abs(delta_prop)) - log(abs(delta_mcmc[ik, ip]))  # Jacobian for log transformation
            #for (iobs in 1:n)
            #{
            #  mh_ratio <- mh_ratio + dnorm(w_mcmc[ik, ip, iobs], 0, abs(delta_prop), log = T) - dnorm(w_mcmc[ik, ip, iobs], 0, abs(delta_mcmc[ik, ip]), log = T)
            #}
            w_j <- w_mcmc[ik, ip, ]

            sd_prop <- abs(delta_prop)
            sd_curr <- abs(delta_mcmc[ik, ip])
            mh_ratio <- mh_ratio + sum(dnorm(w_j, 0, sd_prop, log = TRUE)) - sum(dnorm(w_j, 0, sd_curr, log = TRUE))
            

            if (sign_prop != sign_delta_mcmc[ik, ip]) {
              for (iobs in 1:n)
              {
                # MCMC5: conditional of coordinate ikp given the other
                # observed coordinates; skipped if ikp is missing in iobs.
                cond_prec <- prec_obs[ikp, ikp, iobs]
                if (cond_prec == 0) next
                cond_var <- 1 / cond_prec
                cond_mean_app <- cond_var * (prec_obs[ikp, , iobs] %*% c(ytrans_mcmc[, , iobs] - xalpha_mcmc[, , iobs] - sign_delta_mcmc * w_mcmc[, , iobs]) - prec_obs[ikp, ikp, iobs] * (ytrans_mcmc[ik, ip, iobs] - xalpha_mcmc[ik, ip, iobs] - sign_delta_mcmc[ik, ip] * w_mcmc[ik, ip, iobs]))

                cond_mean_prop <- xalpha_mcmc[ik, ip, iobs] + sign_prop * w_mcmc[ik, ip, iobs] - cond_mean_app
                cond_mean_mcmc <- xalpha_mcmc[ik, ip, iobs] + sign_delta_mcmc[ik, ip] * w_mcmc[ik, ip, iobs] - cond_mean_app

                mh_ratio <- mh_ratio + dnorm(ytrans_mcmc[ik, ip, iobs], cond_mean_prop, cond_var^0.5, log = T) - dnorm(ytrans_mcmc[ik, ip, iobs], cond_mean_mcmc, cond_var^0.5, log = T)
              }
            }
            alpha_delta[ik, ip] <- alpha_delta[ik, ip] + min(1, exp(mh_ratio))

            if (log(runif(1)) < mh_ratio) {
              delta_mcmc[ik, ip] <- delta_prop
              sign_delta_mcmc[ik, ip] <- sign(delta_mcmc[ik, ip])
              #psi_delta_mcmc[ik, ip, iobs] <- psi_mcmc[, , iobs] * delta_mcmc
              delta_diag_mcmc[ikp,ikp] <- delta_mcmc[ik, ip]
            }
          }
        }
        for(iobs in 1:n)
        {
          psi_mcmc[, , iobs] <- w_mcmc[, , iobs] / abs(delta_mcmc)
          psi_delta_mcmc[, , iobs] <- psi_mcmc[, , iobs] * delta_mcmc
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


        for (ip in 1:p) {
          for (ik in 1:k) {
            # ikp <- (ip - 1) * k + ik

            # rho <- ar_mcmc[ik, ip]

            # delta_j <- delta_mcmc[ik, ip]
            # prec_jj <- sigma_inv_mcmc[ikp, ikp]

            ## Observation precision for this AR trajectory:
            ## delta_j^2 * Sigma^{-1}_{jj}.
            # obs_prec <- delta_j^2 * prec_jj

            ## Prior precision of a stationary AR(1) with unit marginal variance.
            # den <- 1 - rho^2
            # main_diag <- c(1, rep(1 + rho^2, n - 2), 1) / den + obs_prec
            # off_diag <- rep(-rho / den, n - 1)

            # var_ar_post <- Matrix::bandSparse(   n = n,   m = n,   k = c(-1, 0, 1), diagonals = list(off_diag, main_diag, off_diag)   )

            ## Conditional mean of y_j given the other coordinates under Sigma.
            ## cross_term removes the direct contribution of coordinate j.
            # cross_term <- prec_times_obs[ikp, ] - prec_jj * ytrans_mcmc_no_mean_mat[ikp, ]

            ## questa è lamedia condiuzionatas
            # y_cond_mean_without_psi <-   xalpha_mcmc[ik, ip, ] -   cross_term / prec_jj

            ## Effective response for psi_j across observations.
            # z_ar <- ytrans_mcmc[ik, ip, ] - y_cond_mean_without_psi

            ## Linear term h in the Gaussian full conditional:
            ## Q_post psi = h + noise.
            # mean_ar_post[] <- delta_j * z_ar * prec_jj

            # chol_Q <- Matrix::Cholesky(var_ar_post, LDL = FALSE, perm = FALSE)

            # mu <- Matrix::solve(chol_Q, mean_ar_post, system = "A")

            # z <- rnorm(n)

            # old_res <- ytrans_mcmc_no_mean_mat[ikp, ]

            # psi_mcmc[ik, ip, ] <- as.numeric(   mu + Matrix::solve(chol_Q, z, system = "Lt") )

            # psi_delta_mcmc[ik, ip, ] <- psi_mcmc[ik, ip, ] * delta_j

            # new_res <-   ytrans_mcmc[ik, ip, ] -   xalpha_mcmc[ik, ip, ] -   psi_delta_mcmc[ik, ip, ]

            # diff_res <- new_res - old_res

            ## Update the residual row that has changed.
            # ytrans_mcmc_no_mean_mat[ikp, ] <- new_res

            ## Update Sigma^{-1} residuals without recomputing the full product.
            # prec_times_obs <- prec_times_obs + sigma_inv_mcmc[, ikp, drop = FALSE] %*% matrix(diff_res, nrow = 1)

            # update using w
            ikp <- (ip - 1) * k + ik

            rho <- ar_mcmc[ik, ip]

            delta_j <- delta_mcmc[ik, ip]
            # MCMC5: prec_jj is a vector over time; it is 0 when coordinate
            # ikp of observation i is missing (no likelihood information).
            prec_jj <- prec_obs[ikp, ikp, ]
            sign_delta_j <- sign(delta_j)
            delta_abs_j <- abs(delta_j)
            # Observation precision for this AR trajectory:
            # delta_j^2 * Sigma^{-1}_{jj}.
            # obs_prec <- delta_j^2 * prec_jj

            ## Prior precision of a stationary AR(1) with unit marginal variance.
            den <- 1 - rho^2
            # main_diag <- c(1, rep(1 + rho^2, n - 2), 1) / den + obs_prec
            # off_diag <- rep(-rho / den, n - 1)

            # Since w = abs(delta) * psi, w has AR variance delta^2.
            # Therefore precision(w) = precision(psi) / delta^2.
            main_diag <- (c(1, rep(1 + rho^2, n - 2), 1) / den) / delta_abs_j^2 + prec_jj
            off_diag <- rep(-rho / den, n - 1) / delta_abs_j^2

            var_ar_post <- Matrix::bandSparse(n = n, m = n, k = c(-1, 0, 1), diagonals = list(off_diag, main_diag, off_diag))
            var_ar_post <- Matrix::forceSymmetric(var_ar_post)
            # Conditional mean of y_j given the other coordinates under Sigma.
            # cross_term removes the direct contribution of coordinate j.
            cross_term <- prec_times_obs[ikp, ] - prec_jj * ytrans_mcmc_no_mean_mat[ikp, ]

            # MCMC5: same linear term as version 4, written without dividing
            # by prec_jj (which is 0 for missing coordinates):
            # prec_jj * z_ar = prec_jj * (y - xalpha) + cross_term.
            # For a missing coordinate both terms are 0, so h = 0.
            mean_ar_post[] <- sign_delta_j * (prec_jj * (ytrans_mcmc[ik, ip, ] - xalpha_mcmc[ik, ip, ]) + cross_term)

            chol_Q <- Matrix::Cholesky(var_ar_post, LDL = FALSE, perm = FALSE)

            mu <- Matrix::solve(chol_Q, mean_ar_post, system = "A")

            z <- rnorm(n)

            old_res <- ytrans_mcmc_no_mean_mat[ikp, ]

            w_mcmc[ik, ip, ] <- as.numeric(mu + Matrix::solve(chol_Q, z, system = "Lt"))

            psi_mcmc[ik, ip, ] <- w_mcmc[ik, ip, ] / delta_abs_j
            psi_delta_mcmc[ik, ip, ] <- sign_delta_j * w_mcmc[ik, ip, ]

            new_res <- ytrans_mcmc[ik, ip, ] - xalpha_mcmc[ik, ip, ] - psi_delta_mcmc[ik, ip, ]

            diff_res <- new_res - old_res

            # Update the residual row that has changed.
            ytrans_mcmc_no_mean_mat[ikp, ] <- new_res

            # Update Sigma^{-1} residuals without recomputing the full product.
            # MCMC5: column ikp of each observation-specific precision.
            prec_times_obs <- prec_times_obs + sweep(prec_obs[, ikp, ], 2, diff_res, "*")
          }
        }
        # ar
        for (ip in 1:p)
        {
          for (ik in 1:k)
          {
            ar_prop <- plogis(qlogis(ar_mcmc[ik, ip]) + rnorm(1, mean = 0, sd = sd_mat_ar[ik, ip]))

            mh_ratio <- 0.0
            mh_ratio <- mh_ratio + sum(dnorm(psi_mcmc[ik, ip, -1], mean = ar_prop * psi_mcmc[ik, ip, -n], sd = (1 - ar_prop^2)^0.5, log = TRUE))
            mh_ratio <- mh_ratio - sum(dnorm(psi_mcmc[ik, ip, -1], mean = ar_mcmc[ik, ip] * psi_mcmc[ik, ip, -n], sd = (1 - ar_mcmc[ik, ip]^2)^0.5, log = TRUE))

            log_jac <- log(ar_prop) + log1p(-ar_prop) - log(ar_mcmc[ik, ip]) - log1p(-ar_mcmc[ik, ip])

            alpha_ar[ik, ip] <- alpha_ar[ik, ip] + min(1, exp(mh_ratio + log_jac))
            if (log(runif(1)) < mh_ratio + log_jac) {
              ar_mcmc[ik, ip] <- ar_prop
            }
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

          eta_mcmc[, iobs] <- as.numeric(mean_post_eta + t(chol(var_post_eta)) %*% rnorm(2))
          dens_fc_eta_mcmc <- mvtnorm::dmvnorm(eta_mcmc[, iobs], mean = as.numeric(mean_post_eta), sigma = var_post_eta, log = TRUE)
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
            eta_mcmc_prop <- as.numeric(mean_post_eta + t(chol(var_post_eta)) %*% rnorm(2))
            dens_fc_eta_prop <- mvtnorm::dmvnorm(eta_mcmc_prop, mean = as.numeric(mean_post_eta), sigma = var_post_eta, log = TRUE)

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
    if (n_miss > 0) {
      for (iobs in obs_with_miss) {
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
