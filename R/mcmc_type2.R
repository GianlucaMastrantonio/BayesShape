mcmc_samp_type2 <- function(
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
  sd_ar = 0.1,
  sd_theta = 0.1,
  sd_lambda = 0.1,
  sd_delta = 0.1,
  a_adapt = 1000,
  b_adapt = 1200,
  n_batch = 50,
  acc_target = 0.234
) {
  # ! fine parametri mcmc
  # )
  # {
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

  # SECTION MCMC OBJ

  # ! sigma
  if (any(dim(init_sigma) != c(k * p, k * p))) stop("init_sigma deve essere di dimensione kp x kp")
  sigma_mcmc <- init_sigma
  chol_mcmc <- chol(sigma_mcmc)
  sigma_inv_mcmc <- chol2inv(chol_mcmc)
  # ! alpha e cov
  xcov <- model.matrix(reg, data = data.frame(covariates))
  m <- ncol(xcov)
  if(m> 1)
  {
  stop("m>1 not implemented yet  and I don't know if it is possible to implement it for the skew")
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
  if(model == "Temp")
  {
    delta_mcmc <- abs(delta_mcmc)
  }
#  delta_diag_mcmc <- diag(c(delta_mcmc))

  # for (iobs in 1:n) {
  #  delta_diag_mcmc[[iobs]] <- Matrix::Matrix(diag(runif(k * p)), sparse = T)
  #  d
  # }
  if (model == "Skew" && any(init_psi < 0)) {
    init_psi <- abs(init_psi)
  }
  if (any(dim(init_psi) != c(k, p, n))) stop("init_psi deve essere una  di dimensione k*p*n")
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
  #psi_delta_mcmc <- array(0, dim = c(k, p, n))
  #for (iobs in 1:n) {
  #  psi_delta_mcmc[, , iobs] <- psi_mcmc[, , iobs] * delta_mcmc
  #}
  # questa è una riformulazione, definendo sign(delta) w = delta psi
  
  w_mcmc <- array(0, dim = c(k, p, n))
  w_plus_alpha_mcmc <- array(0, dim = c(k, p, n))
  sign_delta_mcmc <- sign(delta_mcmc)
  for (iobs in 1:n) {
    w_mcmc[, , iobs] <- abs(delta_mcmc) * psi_mcmc[, , iobs]
  }
  rm(psi_mcmc)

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
  mean_post_alpha <- matrix(0, nrow = k * p * m , ncol = 1)
  prec_post_alpha <- matrix(0, nrow = k * p * m , ncol = k * p * m )
  mean_post_alpha_m <- matrix(0, nrow =  m, ncol = 1)
  prec_post_alpha_m <- matrix(0, nrow =  m, ncol =   m)
  # mean_post_alpha_delta_Matrix <- Matrix::Matrix(0, nrow = k * p * m + k * p, ncol = 1, sparse = F)
  # var_post_alpha_delta_Matrix <- Matrix::Matrix(0, nrow = k * p * m + k * p, ncol = k * p * m + k * p, sparse = F)

  #xmat_psi <- array(0, dim = c(k * p, k * p * (m + 1), n))
  # xmat_psi[, 1:(k * p * m), ] <- xcov_ext

  # ! creo una matrice sparsea con la struttura di psi, devo far attenzione agli zeri

  # xcov_ext_app_sparse <- matrix(0,nrow=k * p, ncol=  k * p * m, n)
  # xcov_sparse_app <- matrix(1:ncol(xcov), nrow = nrow(xcov), ncol = ncol(xcov), byrow = T)
  #  xcov_ext_app_sparse <- create_cov_mat_ext(xcov, k, p, 1)
  # delta_diag_sparse_app <- diag(1:(k * p) + 10)

  # xmat_psi_sparse <- Matrix::Matrix(cbind(xcov_ext_app_sparse, delta_diag_sparse_app), sparse = T)


  ## var_post_alpha_delta <- Matrix::forceSymmetric(var_post_alpha_delta)

  mean_alpha <- prior_alpha[[1]]
  prec_alpha <- solve(prior_alpha[[2]])
  # sigma_inv_times_cov <- matrix(0, k * p * (m + 1), k * p)
  ## for sigma
  s_post <- matrix(0, nrow = k * p, ncol = k * p)
  # Ikp <- Matrix::Matrix(diag(k * p), sparse = T)
  ## for psi
  lower_psi <- rep(0, k * p)
  upper_psi <- rep(Inf, k * p)
  mean_post_psi <- matrix(0, nrow = k * p, ncol = 1)
  #var_post_psi <- matrix(0, nrow = k * p, ncol = k * p)
  prec_post_psi <- matrix(0, nrow = k * p, ncol = k * p)
  y_skew_time <- matrix(0, nrow = k * p, ncol = 1)
  iter_sum <- 0

  ar_prec <- ar1_precision_unitvar(n = n, rho = 0.5)
  ar_prec_sparse <- Matrix::forceSymmetric(Matrix::Matrix(ar_prec, sparse = T))
  n_el_sparse_ar <- length(ar_prec_sparse@x)
  seq_var_ar <- seq(1, n_el_sparse_ar, by = 2)
  ytrans_mcmc_no_mean_mat <- matrix(0, nrow = k * p, ncol = n)
  mean_ar_post <- matrix(0, nrow = n, ncol = 1)
  var_ar_post <- ar_prec_sparse
prec_post_w <- matrix(0, nrow = k * p, ncol = k * p)
mean_post_w <- matrix(0, nrow = k * p, ncol = 1)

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
  idx_miss_matrix <- matrix(NA, nrow = n_miss, ncol = 2)
  idx_obs_matrix <- matrix(NA, nrow = n_miss, ncol = k * p - 2)
  for(i_inf in 1:100)
  {
    if (n_miss > 0) {
      
      for (imiss in 1:n_miss)
      {
        ik <- missing_indices[imiss, 1]
        #      iobs <- missing_indices[imiss, 2]

        idx_miss_matrix[imiss, ] <- c(ik, k + ik)
        idx_obs_matrix[imiss, ] <- setdiff(seq_len(k * p), idx_miss_matrix[imiss, ])
      }
      for (test_miss in 1:100) {
        for (iobs in 1:n) {
          ytrans_mcmc[, , iobs] <- (ydata[, , iobs] - eta_mat_mcmc[, , iobs]) %*% rmat_mcmc[, , iobs] %*% eimat_mcmc[, , iobs] / lambda_mcmc[1, iobs]

          ytrans_mcmc_no_mean_mat[, iobs] <- c(ytrans_mcmc[, , iobs] - xalpha_mcmc[, , iobs] - sign_delta_mcmc * w_mcmc[, , iobs])
        }

        for (imiss in seq_len(n_miss)) {
          ik <- missing_indices[imiss, 1]
          iobs <- missing_indices[imiss, 2]

          idx_miss <- idx_miss_matrix[imiss, ]
          idx_obs <- idx_obs_matrix[imiss, ]

          z_obs <- ytrans_mcmc_no_mean_mat[idx_obs, iobs, drop = FALSE]

          Q_mm <- sigma_inv_mcmc[idx_miss, idx_miss, drop = FALSE]
          Q_mo <- sigma_inv_mcmc[idx_miss, idx_obs, drop = FALSE]

          cond_var <- chol2inv(chol(Q_mm))
          cond_mean <- -cond_var %*% Q_mo %*% z_obs

          z_miss <- as.numeric(cond_mean + t(chol(cond_var)) %*% rnorm(2))

          u_vec <- c(xalpha_mcmc[, , iobs] + sign_delta_mcmc * w_mcmc[, , iobs])
          u_vec[idx_miss] <- u_vec[idx_miss] + z_miss

          u_mat <- matrix(u_vec, nrow = k, ncol = p)

          y_row <- lambda_mcmc[1, iobs] * u_mat[ik, , drop = FALSE] %*% eimat_mcmc[, , iobs] %*% t(rmat_mcmc[, , iobs]) + matrix(eta_mcmc[, iobs], nrow = 1)

          ydata[ik, , iobs] <- as.numeric(y_row)
          ytrans_mcmc[, , iobs] <- (ydata[, , iobs] - eta_mat_mcmc[, , iobs]) %*% rmat_mcmc[, , iobs] %*% eimat_mcmc[, , iobs] / lambda_mcmc[1, iobs]
          ytrans_mcmc_no_mean_mat[, iobs] <- c(ytrans_mcmc[, , iobs] - xalpha_mcmc[, , iobs] - sign_delta_mcmc * w_mcmc[, , iobs])
        }
      }
    }
      s11[] <- sigma_inv_mcmc[1:k, 1:k]
      s12[] <- sigma_inv_mcmc[1:k, (k + 1):(k * p)]
      s21[] <- sigma_inv_mcmc[(k + 1):(k * p), 1:k]
      s22[] <- sigma_inv_mcmc[(k + 1):(k * p), (k + 1):(k * p)]
      for (iobs in 1:n)
      {
        if (remove_position == T) {
          # y senza tutto, tranne eta che campiono
          ytrans_mcmc_no_mean_mat[, iobs] <- ydata[, , iobs] %*% rmat_mcmc[, , iobs] %*% eimat_mcmc[, , iobs] / lambda_mcmc[1, iobs] - xalpha_mcmc[, , iobs] - sign_delta_mcmc * w_mcmc[, , iobs]

          # ! questa è lenta ma so che funziona e si capisce
          d_re[1, 1:k] <- rmat_mcmc[1, 1, iobs] * eimat_mcmc[1, 1, iobs]
          d_re[1, (k + 1):(k * p)] <- rmat_mcmc[1, 2, iobs] * eimat_mcmc[2, 2, iobs]
          d_re[2, 1:k] <- rmat_mcmc[2, 1, iobs] * eimat_mcmc[1, 1, iobs]
          d_re[2, (k + 1):(k * p)] <- rmat_mcmc[2, 2, iobs] * eimat_mcmc[2, 2, iobs]

          var_post_eta[] <- d_re %*% sigma_inv_mcmc %*% t(d_re) / lambda_mcmc[1, iobs]^2
          var_post_eta[] <- (var_post_eta + t(var_post_eta)) / 2
          var_post_eta[] <- chol2inv(chol(var_post_eta))

          mean_post_eta[] <- var_post_eta %*% d_re %*% sigma_inv_mcmc %*% ytrans_mcmc_no_mean_mat[, iobs, drop = FALSE] / lambda_mcmc[1, iobs]


          if (TRUE == FALSE) {
            vv <- solve(t(d_eta) %*% t(kronecker(eimat_mcmc[, , iobs], diag(k)) %*% kronecker(t(rmat_mcmc[, , iobs]), diag(k))) %*% sigma_inv_mcmc %*% (kronecker(t(eimat_mcmc[, , iobs]), diag(k)) %*% kronecker(t(rmat_mcmc[, , iobs]), diag(k))) %*% d_eta / lambda_mcmc[1, iobs]^2)
            var_post_eta <- (var_post_eta + t(var_post_eta)) / 2

            mm <- vv %*% t(d_eta) %*% t(kronecker(eimat_mcmc[, , iobs], diag(k)) %*% kronecker(t(rmat_mcmc[, , iobs]), diag(k))) %*% sigma_inv_mcmc %*% ytrans_mcmc_no_mean_mat[, iobs, drop = FALSE] / lambda_mcmc[1, iobs]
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
            ytrans_mcmc_no_mean_mat[, iobs] <- ydata[, , iobs] %*% rmat_prop %*% eimat_prop / lambda_mcmc[1, iobs] - xalpha_mcmc[, , iobs] - sign_delta_mcmc * w_mcmc[, , iobs]

            # ! questa è lenta ma so che funziona e si capisce
            d_re[1, 1:k] <- rmat_prop[1, 1] * eimat_prop[1, 1]
            d_re[1, (k + 1):(k * p)] <- rmat_prop[1, 2] * eimat_prop[2, 2]
            d_re[2, 1:k] <- rmat_prop[2, 1] * eimat_prop[1, 1]
            d_re[2, (k + 1):(k * p)] <- rmat_prop[2, 2] * eimat_prop[2, 2]

            var_post_eta[] <- d_re %*% sigma_inv_mcmc %*% t(d_re) / lambda_mcmc[1, iobs]^2
            var_post_eta[] <- (var_post_eta + t(var_post_eta)) / 2
            var_post_eta[] <- chol2inv(chol(var_post_eta))

            mean_post_eta[] <- var_post_eta %*% d_re %*% sigma_inv_mcmc %*% ytrans_mcmc_no_mean_mat[, iobs, drop = FALSE] / lambda_mcmc[1, iobs]
            eta_mcmc_prop <- as.numeric(mean_post_eta + t(chol(var_post_eta)) %*% rnorm(2))
            dens_fc_eta_prop <- mvtnorm::dmvnorm(eta_mcmc_prop, mean = as.numeric(mean_post_eta), sigma = var_post_eta, log = TRUE)

            eta_mat_prop[, 1] <- eta_mcmc_prop[1]
            eta_mat_prop[, 2] <- eta_mcmc_prop[2]


            # adesso calcolo la verosimiglianza
            ytrans_mcmc_no_mean_mat[, iobs] <- (ydata[, , iobs] - eta_mat_mcmc[, , iobs]) %*% rmat_mcmc[, , iobs] %*% eimat_mcmc[, , iobs] / lambda_mcmc[1, iobs] - xalpha_mcmc[, , iobs] - sign_delta_mcmc * w_mcmc[, , iobs]
            like_mcmc <- -0.5 * crossprod(ytrans_mcmc_no_mean_mat[, iobs, drop = F], sigma_inv_mcmc %*% ytrans_mcmc_no_mean_mat[, iobs, drop = F])


            ytrans_mcmc_no_mean_mat_prop[, 1] <- (ydata[, , iobs] - eta_mat_prop) %*% rmat_prop %*% eimat_prop / lambda_mcmc[1, iobs] - xalpha_mcmc[, , iobs] - sign_delta_mcmc * w_mcmc[, , iobs]
            like_mcmc_prop <- -0.5 * crossprod(ytrans_mcmc_no_mean_mat_prop, sigma_inv_mcmc %*% ytrans_mcmc_no_mean_mat_prop)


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

          ytrans_mcmc_no_mean_mat_prop[, 1] <- (ydata[, , iobs] - eta_mat_mcmc[, , iobs]) %*% rmat_prop %*% eimat_mcmc[, , iobs] / lambda_mcmc[1, iobs] - xalpha_mcmc[, , iobs] - sign_delta_mcmc * w_mcmc[, , iobs]
          ytrans_mcmc_no_mean_mat[, iobs] <- (ydata[, , iobs] - eta_mat_mcmc[, , iobs]) %*% rmat_mcmc[, , iobs] %*% eimat_mcmc[, , iobs] / lambda_mcmc[1, iobs] - xalpha_mcmc[, , iobs] - sign_delta_mcmc * w_mcmc[, , iobs]

          mh_ratio <- 0.0
          mh_ratio <- mh_ratio - 0.5 * crossprod(ytrans_mcmc_no_mean_mat_prop, sigma_inv_mcmc %*% ytrans_mcmc_no_mean_mat_prop)
          mh_ratio <- mh_ratio + 0.5 * crossprod(ytrans_mcmc_no_mean_mat[, iobs, drop = F], sigma_inv_mcmc %*% ytrans_mcmc_no_mean_mat[, iobs, drop = F])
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
          # the prior is ambda^(-(kp + 1))
          lambda_prop <- exp(rnorm(1, mean = log(lambda_mcmc[1, iobs]), sd = sd_mat_lambda[1, iobs]))


          if (lambda_prop > 0) {
            ytrans_mcmc_no_mean_mat_prop[, 1] <- (ydata[, , iobs] - eta_mat_mcmc[, , iobs]) %*% rmat_mcmc[, , iobs] %*% eimat_mcmc[, , iobs] / lambda_prop - xalpha_mcmc[, , iobs] - sign_delta_mcmc * w_mcmc[, , iobs]
            ytrans_mcmc_no_mean_mat[, iobs] <- (ydata[, , iobs] - eta_mat_mcmc[, , iobs]) %*% rmat_mcmc[, , iobs] %*% eimat_mcmc[, , iobs] / lambda_mcmc[1, iobs] - xalpha_mcmc[, , iobs] - sign_delta_mcmc * w_mcmc[, , iobs]

            mh_ratio <- 0.0
            mh_ratio <- mh_ratio - 0.5 * crossprod(ytrans_mcmc_no_mean_mat_prop, sigma_inv_mcmc %*% ytrans_mcmc_no_mean_mat_prop)
            mh_ratio <- mh_ratio + 0.5 * crossprod(ytrans_mcmc_no_mean_mat[, iobs, drop = F], sigma_inv_mcmc %*% ytrans_mcmc_no_mean_mat[, iobs, drop = F])

            mh_ratio <- mh_ratio + (-k * p) * log(lambda_prop) - (-k * p) * log(lambda_mcmc[1, iobs])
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
  alpha_lambda[, ] <- 0
  alpha_theta[, ] <- 0
  alpha_delta[, ] <- 0
  alpha_ar[, ] <- 0
  

  cat("Starting MCMC sampling...\n")
  for (imcmc in 1:samples_to_save)
  {
    for (jmcmc in 1:thin_or_burnin)
    {
      iter_sum <- iter_sum + 1
      if (iter_sum %% 50 == 0) {
        cat("Iteration", iter_sum, "of", iterations, "\n")
      }
      # missing
      if (n_miss > 0) {
        for (iobs in 1:n) {
          ytrans_mcmc[, , iobs] <- (ydata[, , iobs] - eta_mat_mcmc[, , iobs]) %*% rmat_mcmc[, , iobs] %*% eimat_mcmc[, , iobs] / lambda_mcmc[1, iobs]

          ytrans_mcmc_no_mean_mat[, iobs] <- c(ytrans_mcmc[, , iobs] - xalpha_mcmc[, , iobs] - sign_delta_mcmc * w_mcmc[, , iobs])
        }

        for (imiss in seq_len(n_miss)) {
          ik <- missing_indices[imiss, 1]
          iobs <- missing_indices[imiss, 2]

          idx_miss <- idx_miss_matrix[imiss, ]
          idx_obs <- idx_obs_matrix[imiss, ]

          z_obs <- ytrans_mcmc_no_mean_mat[idx_obs, iobs, drop = FALSE]

          Q_mm <- sigma_inv_mcmc[idx_miss, idx_miss, drop = FALSE]
          Q_mo <- sigma_inv_mcmc[idx_miss, idx_obs, drop = FALSE]

          cond_var <- chol2inv(chol(Q_mm))
          cond_mean <- -cond_var %*% Q_mo %*% z_obs

          z_miss <- as.numeric(cond_mean + t(chol(cond_var)) %*% rnorm(2))

          u_vec <- c(xalpha_mcmc[, , iobs] + sign_delta_mcmc * w_mcmc[, , iobs])
          u_vec[idx_miss] <- u_vec[idx_miss] + z_miss

          u_mat <- matrix(u_vec, nrow = k, ncol = p)

          y_row <- lambda_mcmc[1, iobs] * u_mat[ik, , drop = FALSE] %*% eimat_mcmc[, , iobs] %*% t(rmat_mcmc[, , iobs]) + matrix(eta_mcmc[, iobs], nrow = 1)

          ydata[ik, , iobs] <- as.numeric(y_row)
          ytrans_mcmc[, , iobs] <- (ydata[, , iobs] - eta_mat_mcmc[, , iobs]) %*% rmat_mcmc[, , iobs] %*% eimat_mcmc[, , iobs] / lambda_mcmc[1, iobs]
          ytrans_mcmc_no_mean_mat[, iobs] <- c(ytrans_mcmc[, , iobs] - xalpha_mcmc[, , iobs] - sign_delta_mcmc * w_mcmc[, , iobs])
        }
      }


      for (iobs in 1:n)
      {
        ytrans_mcmc[, , iobs] <- (ydata[, , iobs] - eta_mat_mcmc[, , iobs]) %*% rmat_mcmc[, , iobs] %*% eimat_mcmc[, , iobs] / lambda_mcmc[1, iobs]
        ytrans_mcmc_no_mean_mat[, iobs] <- c(ytrans_mcmc[, , iobs]  - sign_delta_mcmc * w_mcmc[, , iobs])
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
      #A1 <- matrix(rnorm(k*p*k*p), nrow=k*p)
      #A2 <- A1%*%t(A1)
      
      
      #t(xcov_ext[, , iobs]) %*% A2 %*% c(ytrans_mcmc[, , iobs]) - kronecker(t(xcov[iobs, , drop = F]), A2 %*% c(ytrans_mcmc[, , iobs]))
      #t(xcov_ext[, , iobs, drop = F]) %*% A2 %*% xcov_ext[, , iobs, drop = F] - kronecker(t(xcov[iobs, , drop = F]) %*% (xcov[iobs, , drop = F]), A2)
      
      if(model == "Temp")
      {
        
        
        for(iobs in 1:n)
        {
            w_plus_alpha_mcmc[, , iobs] <- xalpha_mcmc[, , iobs] + sign_delta_mcmc * w_mcmc[, , iobs]
        }
        prec_time <- diag(1 / c(delta_mcmc^2 * (1 - ar_mcmc^2)))
        for(ip in 1:p)
        {
          for(ik in 1:k)
          {
            ikp <- (ip-1)*k + ik
            index_m <- (0:(m - 1)) * k * p + ikp
            prec_post_alpha_m[, ] <- prec_alpha[index_m, index_m]
            mean_post_alpha_m[ ] <- prec_alpha[index_m, index_m] %*% mean_alpha[index_m]
            iobs <- 1

          
            prec_post_alpha_m[, ] <- prec_post_alpha_m[, ] + t(xcov[iobs, , drop = F]) %*% xcov[iobs, , drop = F] / delta_mcmc[ik, ip]^2
            mean_post_alpha_m[] <- mean_post_alpha_m[] + t(xcov[iobs, , drop = F]) * w_plus_alpha_mcmc[ik, ip, iobs] / delta_mcmc[ik, ip]^2
            for (iobs in 2:n)
            {
              prec_post_alpha_m[, ] <- prec_post_alpha_m[, ] + t(xcov[iobs, , drop = F] - ar_mcmc[ik, ip] * xcov[iobs - 1, , drop = F]) %*% (xcov[iobs, , drop = F] - ar_mcmc[ik, ip] * xcov[iobs - 1, , drop = F]) * prec_time[ikp, ikp]
              mean_post_alpha_m[, ] <- mean_post_alpha_m[, ] + t(xcov[iobs, , drop = F] - ar_mcmc[ik, ip] * xcov[iobs - 1, , drop = F]) * (w_plus_alpha_mcmc[ik, ip, iobs] - ar_mcmc[ik, ip] * w_plus_alpha_mcmc[ik, ip, iobs - 1]) * prec_time[ikp, ikp]
            }
            prec_post_alpha_m <- chol2inv(chol(prec_post_alpha_m))
            mean_post_alpha_m <- prec_post_alpha_m %*% mean_post_alpha_m


            alpha_mcmc[ik, ip, ] <- mean_post_alpha_m + t(chol(prec_post_alpha_m)) %*% rnorm(m)

          }
        }
        
      
        # FIne
        
        for (iobs in 1:n)
        {
          xalpha_mcmc[, , iobs] <- xcov_ext[, , iobs] %*% c(alpha_mcmc)
          w_mcmc[, , iobs] <- (w_plus_alpha_mcmc[, , iobs] - xalpha_mcmc[, , iobs])/sign_delta_mcmc
        }

      }
      if (model == "Skew") 
      {
        for (iobs in 1:n)
        {
          w_plus_alpha_mcmc[, , iobs] <- xalpha_mcmc[, , iobs] + sign_delta_mcmc * w_mcmc[, , iobs]
        }
        # prec_time <- diag(1 / c(delta_mcmc^2 * (1 - ar_mcmc^2)))
        for (ip in 1:p)
        {
          for (ik in 1:k)
          {
            ikp <- (ip - 1) * k + ik
            index_m <- (0:(m - 1)) * k * p + ikp
            prec_post_alpha_m[, ] <- prec_alpha[index_m, index_m]
            mean_post_alpha_m[] <- prec_alpha[index_m, index_m] %*% mean_alpha[index_m]
            iobs <- 1

            for (iobs in 1:n)
            {
              prec_post_alpha_m[, ] <- prec_post_alpha_m[, ] + t(xcov[iobs, , drop = F]) %*% xcov[iobs, , drop = F] / delta_mcmc[ik, ip]^2
              mean_post_alpha_m[] <- mean_post_alpha_m[] + t(xcov[iobs, , drop = F]) * w_plus_alpha_mcmc[ik, ip, iobs] / delta_mcmc[ik, ip]^2
            }

            prec_post_alpha_m <- chol2inv(chol(prec_post_alpha_m))
            mean_post_alpha_m <- prec_post_alpha_m %*% mean_post_alpha_m

            # ! ! ! STO ASUSMENDO CHE m  1, altrimenti non funziona
            lower_alpha <- -Inf
            upper_alpha <- Inf

            for (iobs in 1:n) {
              if (sign_delta_mcmc[ik, ip] > 0) {
                upper_alpha <- min(upper_alpha, w_plus_alpha_mcmc[ik, ip, iobs])
              } else {
                lower_alpha <- max(lower_alpha, w_plus_alpha_mcmc[ik, ip, iobs])
              }
            }
            alpha_mcmc[ik, ip, ] <- truncnorm::rtruncnorm(
              n = 1,
              a = lower_alpha,
              b = upper_alpha,
              mean = mean_post_alpha_m[1],
              sd = sqrt(prec_post_alpha_m[1, 1])
            )
          }
        }

        # FIne

        for (iobs in 1:n)
        {
          xalpha_mcmc[, , iobs] <- xcov_ext[, , iobs] %*% c(alpha_mcmc)
          w_mcmc[, , iobs] <- (w_plus_alpha_mcmc[, , iobs] - xalpha_mcmc[, , iobs]) / sign_delta_mcmc
        }
        #
      }
      if(model == "Norm")
      {

        

        prec_post_alpha[, ] <- prec_alpha
        mean_post_alpha[, ] <- prec_alpha %*% mean_alpha

        for (iobs in 1:n)
        {
          prec_post_alpha[, ] <- prec_post_alpha + kronecker(t(xcov[iobs, , drop = F]) %*% (xcov[iobs, , drop = F]), sigma_inv_mcmc)
          mean_post_alpha[, ] <- mean_post_alpha + kronecker(t(xcov[iobs, , drop = F]), sigma_inv_mcmc %*% c(ytrans_mcmc_no_mean_mat[, iobs]))
        }

        # FIne
        alpha_mcmc[] <- sample_from_param_fullcond_norm(mean_post_alpha, prec_post_alpha)
        for (iobs in 1:n) {
          xalpha_mcmc[, , iobs] <- xcov_ext[, , iobs] %*% c(alpha_mcmc)
        }
      }

      

      # sigma
      nu_post <- prior_sigma$df
      s_post[] <- prior_sigma$Sigma
      for (iobs in 1:n)
      {
        ytrans_mcmc_no_mean[, , iobs] <- ytrans_mcmc[, , iobs] - xalpha_mcmc[, , iobs] - sign_delta_mcmc * w_mcmc[, , iobs]

        nu_post <- nu_post + 1
        s_post[] <- s_post + matrix(ytrans_mcmc_no_mean[, , iobs], ncol = 1) %*% matrix(ytrans_mcmc_no_mean[, , iobs], nrow = 1)
      }
      s_post[] <- (s_post + t(s_post)) / 2

      sigma_mcmc <- LaplacesDemon::rinvwishart(nu_post, s_post)
      chol_mcmc <- chol(sigma_mcmc)
      sigma_inv_mcmc <- chol2inv(chol_mcmc)

      # ! psi
      if (model == "Skew") {
        #for (iobs in 1:n) {
        #  w_mcmc[, , iobs] <- abs(delta_mcmc) * psi_mcmc[, , iobs]
        #}
        #sign_delta_mcmc[] <- sign(delta_mcmc)
        for (iobs in 1:n)
        {
          w_plus_alpha_mcmc[, , iobs] <- xalpha_mcmc[, , iobs] + sign_delta_mcmc * w_mcmc[, , iobs]
        }
        for (iobs in 1:n)
        {        
          # updata w
          y_skew_time[] <- ytrans_mcmc[, , iobs] #- xalpha_mcmc[, , iobs]
          #prec_post_psi[] <- sigma_inv_mcmc * tcrossprod(c(sign_delta_mcmc))
          #diag(prec_post_psi) <- diag(prec_post_psi) + c(1 / delta_mcmc)^2
          
          #var_post_psi <- chol2inv(chol(prec_post_psi))
          #mean_post_psi[] <- var_post_psi %*% (c(sign_delta_mcmc) * (sigma_inv_mcmc %*% y_skew_time))

          
    
          prec_post_psi[, ] <- sigma_inv_mcmc
          diag(prec_post_psi) <- diag(prec_post_psi) + c(1 / delta_mcmc)^2
          
          mean_post_psi[] <- sigma_inv_mcmc %*% c(y_skew_time )
          mean_post_psi[] <- mean_post_psi +   c(xalpha_mcmc[, , iobs]) / c(delta_mcmc)^2

          var_post_psi <- chol2inv(chol(prec_post_psi))
          mean_post_psi <- var_post_psi %*% mean_post_psi

          lower_w_plus <- rep(-Inf, k * p)
          upper_w_plus <- rep(Inf, k * p)

          idx_pos <- c(sign_delta_mcmc) > 0
          idx_neg <- c(sign_delta_mcmc) < 0

          lower_w_plus[idx_pos] <- c(xalpha_mcmc[, , iobs])[idx_pos]
          upper_w_plus[idx_neg] <- c(xalpha_mcmc[, , iobs])[idx_neg]

          w_old <- w_plus_alpha_mcmc[, , iobs]

          #w_old <- w_mcmc[, , iobs]
          w_new <- tmvtnorm::rtmvnorm(1, mean = c(mean_post_psi), 
            #sigma = var_post_psi,
            lower=lower_w_plus, 
            upper=upper_w_plus,
            #D = diag(length(mean)),
            H = prec_post_psi, 
            algorithm=c("rejection", "gibbs", "gibbsR")[2],
            burn.in.samples = 4,
            thinning = 1,
            start.value = c(w_old)
            )
            if (!is.null(w_new) && all(is.finite(w_new))) {
              w_plus_alpha_mcmc[, , iobs] <- w_new
            } else {
              w_plus_alpha_mcmc[, , iobs] <- w_old
            }
            w_mcmc[, , iobs] <- sign_delta_mcmc * (w_plus_alpha_mcmc[, , iobs] - xalpha_mcmc[, , iobs])

        }
        
        # ! delta
        for (iobs in 1:n)
        {
          ytrans_mcmc[, , iobs] <- (ydata[, , iobs] - eta_mat_mcmc[, , iobs]) %*% rmat_mcmc[, , iobs] %*% eimat_mcmc[, , iobs] / lambda_mcmc[1, iobs]
          
        }
        ikp <- 0
        for(ip in 1:p)
        {
          for(ik in 1:k)
          {
            ikp <- ikp +1
            delta_prop <- rnorm(1,delta_mcmc[ik, ip], sd_mat_delta[ik, ip])
            sign_prop <- sign(delta_prop)

            mh_ratio <- 0
            mh_ratio <- mh_ratio + dnorm(delta_prop, prior_delta$mean[ikp], prior_delta$var[ikp, ikp]^0.5, log = T) - dnorm(delta_mcmc[ik, ip], prior_delta$mean[ikp], prior_delta$var[ikp, ikp]^0.5, log = T)
            for(iobs in 1:n)
            {
              mh_ratio <- mh_ratio + dnorm(w_mcmc[ik, ip, iobs], 0, abs(delta_prop), log = T) - dnorm(w_mcmc[ik, ip, iobs], 0, abs(delta_mcmc[ik, ip]), log = T)
            }
            if(sign_prop != sign_delta_mcmc[ik, ip])
            {
              cond_prec <- sigma_inv_mcmc[ikp, ikp]
              cond_var <- 1 / cond_prec
              
              for(iobs in 1:n)
              {
                cond_mean_app <- cond_var * (sigma_inv_mcmc[ikp, ] %*% c(ytrans_mcmc[, , iobs] - xalpha_mcmc[, , iobs] - sign_delta_mcmc * w_mcmc[, , iobs]) - sigma_inv_mcmc[ikp, ikp]*(ytrans_mcmc[ik, ip, iobs] - xalpha_mcmc[ik, ip, iobs] - sign_delta_mcmc[ik, ip] * w_mcmc[ik, ip, iobs]))

                cond_mean_prop <- xalpha_mcmc[ik, ip, iobs] + sign_prop * w_mcmc[ik, ip, iobs] - cond_mean_app
                cond_mean_mcmc <- xalpha_mcmc[ik, ip, iobs] + sign_delta_mcmc[ik, ip] * w_mcmc[ik, ip, iobs] - cond_mean_app

                mh_ratio <- mh_ratio + dnorm(ytrans_mcmc[ik, ip, iobs], cond_mean_prop, cond_var^0.5, log = T) - dnorm(ytrans_mcmc[ik, ip, iobs], cond_mean_mcmc, cond_var^0.5, log = T)
              }
              
            }
            alpha_delta[ik, ip] <- alpha_delta[ik, ip] + min(1, exp(mh_ratio))

            if(log(runif(1)) < mh_ratio)
            {
              delta_mcmc[ik, ip] <- delta_prop
              sign_delta_mcmc[ik, ip] <- sign_prop
            }
          }
          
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
        # ! delta only sign
        ikp <- 0
        for (ip in 1:p)
        {
          for (ik in 1:k)
          {
            ikp <- ikp + 1
            sign_prop <- - sign_delta_mcmc[ik, ip]
            delta_prop <- - delta_mcmc[ik, ip] 
            

            mh_ratio <- 0
            mh_ratio <- mh_ratio + dnorm(delta_prop, prior_delta$mean[ikp], prior_delta$var[ikp, ikp]^0.5, log = T) - dnorm(delta_mcmc[ik, ip], prior_delta$mean[ikp], prior_delta$var[ikp, ikp]^0.5, log = T)
            #for (iobs in 1:n)
            #{
            #  mh_ratio <- mh_ratio + dnorm(w_mcmc[ik, ip, iobs], 0, abs(delta_prop), log = T) - dnorm(w_mcmc[ik, ip, iobs], 0, abs(delta_mcmc[ik, ip]), log = T)
            #}
            if (sign_prop != sign_delta_mcmc[ik, ip]) {
              cond_prec <- sigma_inv_mcmc[ikp, ikp]
              cond_var <- 1 / cond_prec

              for (iobs in 1:n)
              {
                cond_mean_app <- cond_var * (sigma_inv_mcmc[ikp, ] %*% c(ytrans_mcmc[, , iobs] - xalpha_mcmc[, , iobs] - sign_delta_mcmc * w_mcmc[, , iobs]) - sigma_inv_mcmc[ikp, ikp] * (ytrans_mcmc[ik, ip, iobs] - xalpha_mcmc[ik, ip, iobs] - sign_delta_mcmc[ik, ip] * w_mcmc[ik, ip, iobs]))

                cond_mean_prop <- xalpha_mcmc[ik, ip, iobs] + sign_prop * w_mcmc[ik, ip, iobs] - cond_mean_app
                cond_mean_mcmc <- xalpha_mcmc[ik, ip, iobs] + sign_delta_mcmc[ik, ip] * w_mcmc[ik, ip, iobs] - cond_mean_app

                mh_ratio <- mh_ratio + dnorm(ytrans_mcmc[ik, ip, iobs], cond_mean_prop, cond_var^0.5, log = T) - dnorm(ytrans_mcmc[ik, ip, iobs], cond_mean_mcmc, cond_var^0.5, log = T)
              }
            }
            #alpha_delta[ik, ip] <- alpha_delta[ik, ip] + min(1, exp(mh_ratio))

            if (log(runif(1)) < mh_ratio) {
              delta_mcmc[ik, ip] <- delta_prop
              sign_delta_mcmc[ik, ip] <- sign_prop
            }
          }
        }


          #psi_mcmc[, , iobs] <- w_mcmc[, , iobs] / abs(delta_mcmc)
          #psi_delta_mcmc[, , iobs] <- psi_mcmc[, , iobs] * delta_mcmc
      }
      

      if (model == "Temp") {
        # w
        diag_prec_time_cond <- 1 / (c(delta_mcmc)^2 * (1 - c(ar_mcmc^2)))
        
        
        for (iobs in 1:n)
        {
          w_plus_alpha_mcmc[, , iobs] <- xalpha_mcmc[, , iobs] + sign_delta_mcmc * w_mcmc[, , iobs]
        }
        for(iobs in 1:n)
        {

          y_skew_time[] <- ytrans_mcmc[, , iobs]# - xalpha_mcmc[, , iobs]

          if(iobs == 1)
          {
            # time serie contribution
            prec_post_w[, ] <- diag(1 / c(delta_mcmc)^2)
            mean_post_w[] <- c(xalpha_mcmc[, , iobs]) / c(delta_mcmc)^2
          }else{
            # time serie contribution
            prec_post_w[, ] <- diag(diag_prec_time_cond)
            mean_post_w[] <- diag_prec_time_cond *  c(xalpha_mcmc[, , iobs] + ar_mcmc* w_plus_alpha_mcmc[, , iobs - 1] - ar_mcmc *xalpha_mcmc[, , iobs-1])
          }

          if(iobs < n)
          {
            # future contribution
            diag(prec_post_w) <- diag(prec_post_w) + diag_prec_time_cond * c(ar_mcmc^2)
            mean_post_w[] <- mean_post_w + c(ar_mcmc) * diag_prec_time_cond * c(w_plus_alpha_mcmc[, , iobs + 1] - xalpha_mcmc[, , iobs + 1] + ar_mcmc * xalpha_mcmc[, , iobs])
          }
        
          # obs conbtribution
          #prec_post_w[, ] <- prec_post_w + sigma_inv_mcmc * tcrossprod(c(sign_delta_mcmc))
          #mean_post_w[] <- mean_post_w + c(sign_delta_mcmc) * (sigma_inv_mcmc %*% y_skew_time)

          #w_plus_alpha_mcmc[, , iobs] <- sample_from_param_fullcond_norm(mean_post_w, prec_post_w)

          # obs contribution: ytrans = w_plus_alpha + error
          prec_post_w[, ] <- prec_post_w + sigma_inv_mcmc

          mean_post_w[] <- mean_post_w + sigma_inv_mcmc %*% c(y_skew_time)

          w_plus_alpha_mcmc[, , iobs] <-   sample_from_param_fullcond_norm(mean_post_w, prec_post_w)

          w_mcmc[, , iobs] <-   sign_delta_mcmc * (w_plus_alpha_mcmc[, , iobs] - xalpha_mcmc[, , iobs])
        }
        # ! delta
        for (iobs in 1:n)
        {
          ytrans_mcmc[, , iobs] <- (ydata[, , iobs] - eta_mat_mcmc[, , iobs]) %*% rmat_mcmc[, , iobs] %*% eimat_mcmc[, , iobs] / lambda_mcmc[1, iobs]
        }
        ikp <- 0
        for (ip in 1:p)
        {
          for (ik in 1:k)
          {
            ikp <- ikp + 1
            delta_prop <- rnorm(1, delta_mcmc[ik, ip], sd_mat_delta[ik, ip])
            sign_prop <- 1

            mh_ratio <- 0
            if(delta_prop > 0)
            {
              
              mh_ratio <- mh_ratio + dnorm(delta_prop, prior_delta$mean[ikp], prior_delta$var[ikp, ikp]^0.5, log = T) - dnorm(delta_mcmc[ik, ip], prior_delta$mean[ikp], prior_delta$var[ikp, ikp]^0.5, log = T)
              
              iobs <- 1
              mh_ratio <- mh_ratio + dnorm(w_mcmc[ik, ip, iobs], 0, abs(delta_prop), log = T) - dnorm(w_mcmc[ik, ip, iobs], 0, abs(delta_mcmc[ik, ip]), log = T)
              for (iobs in 2:n)
              {
                mh_ratio <- mh_ratio + dnorm(w_mcmc[ik, ip, iobs], ar_mcmc[ik, ip] * w_mcmc[ik, ip, iobs - 1], abs(delta_prop) * sqrt(1 - ar_mcmc[ik, ip]^2), log = T) - dnorm(w_mcmc[ik, ip, iobs], ar_mcmc[ik, ip] * w_mcmc[ik, ip, iobs - 1], abs(delta_mcmc[ik, ip]) * sqrt(1 - ar_mcmc[ik, ip]^2), log = T)
              }
            }else{
              mh_ratio <- -Inf
            }
          
            alpha_delta[ik, ip] <- alpha_delta[ik, ip] + min(1, exp(mh_ratio))

            if (log(runif(1)) < mh_ratio) {
              delta_mcmc[ik, ip] <- delta_prop
              sign_delta_mcmc[ik, ip] <- sign_prop
            }
            
          }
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

        # ar
        for (ip in 1:p)
        {
          for (ik in 1:k)
          {
            ar_prop <- plogis(qlogis(ar_mcmc[ik, ip]) + rnorm(1, mean = 0, sd = sd_mat_ar[ik, ip]))

            mh_ratio <- 0.0
            mh_ratio <- mh_ratio + sum(dnorm(w_mcmc[ik, ip, -1], mean = ar_prop * w_mcmc[ik, ip, -n], sd = delta_mcmc[ik,ip]*(1 - ar_prop^2)^0.5, log = TRUE))
            mh_ratio <- mh_ratio - sum(dnorm(w_mcmc[ik, ip, -1], mean = ar_mcmc[ik, ip] * w_mcmc[ik, ip, -n], sd = delta_mcmc[ik, ip] * (1 - ar_mcmc[ik, ip]^2)^0.5, log = TRUE))

            log_jac <- log(ar_prop) + log1p(-ar_prop) - log(ar_mcmc[ik, ip]) - log1p(-ar_mcmc[ik, ip])

            alpha_ar[ik, ip] <- alpha_ar[ik, ip] + min(1, exp(mh_ratio + log_jac))
            if (log(runif(1)) < mh_ratio + log_jac) {
              ar_mcmc[ik, ip] <- ar_prop
            }
          }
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
      for (iobs in 1:n) {
        w_plus_alpha_mcmc[, , iobs] <- xalpha_mcmc[, , iobs] + sign_delta_mcmc * w_mcmc[, , iobs]
      }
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
          ytrans_mcmc_no_mean_mat[, iobs] <- ydata[, , iobs] %*% rmat_mcmc[, , iobs] %*% eimat_mcmc[, , iobs] / lambda_mcmc[1, iobs] - xalpha_mcmc[, , iobs] - sign_delta_mcmc * w_mcmc[, , iobs]

          # ! questa è lenta ma so che funziona e si capisce
          d_re[1, 1:k] <- rmat_mcmc[1, 1, iobs] * eimat_mcmc[1, 1, iobs]
          d_re[1, (k + 1):(k * p)] <- rmat_mcmc[1, 2, iobs] * eimat_mcmc[2, 2, iobs]
          d_re[2, 1:k] <- rmat_mcmc[2, 1, iobs] * eimat_mcmc[1, 1, iobs]
          d_re[2, (k + 1):(k * p)] <- rmat_mcmc[2, 2, iobs] * eimat_mcmc[2, 2, iobs]

          var_post_eta[] <- d_re %*% sigma_inv_mcmc %*% t(d_re) / lambda_mcmc[1, iobs]^2
          var_post_eta[] <- (var_post_eta + t(var_post_eta)) / 2
          var_post_eta[] <- chol2inv(chol(var_post_eta))

          mean_post_eta[] <- var_post_eta %*% d_re %*% sigma_inv_mcmc %*% ytrans_mcmc_no_mean_mat[, iobs, drop = FALSE] / lambda_mcmc[1, iobs]


          if (TRUE == FALSE) {
            vv <- solve(t(d_eta) %*% t(kronecker(eimat_mcmc[, , iobs], diag(k)) %*% kronecker(t(rmat_mcmc[, , iobs]), diag(k))) %*% sigma_inv_mcmc %*% (kronecker(t(eimat_mcmc[, , iobs]), diag(k)) %*% kronecker(t(rmat_mcmc[, , iobs]), diag(k))) %*% d_eta / lambda_mcmc[1, iobs]^2)
            var_post_eta <- (var_post_eta + t(var_post_eta)) / 2

            mm <- vv %*% t(d_eta) %*% t(kronecker(eimat_mcmc[, , iobs], diag(k)) %*% kronecker(t(rmat_mcmc[, , iobs]), diag(k))) %*% sigma_inv_mcmc %*% ytrans_mcmc_no_mean_mat[, iobs, drop = FALSE] / lambda_mcmc[1, iobs]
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
            ytrans_mcmc_no_mean_mat[, iobs] <- ydata[, , iobs] %*% rmat_prop %*% eimat_prop / lambda_mcmc[1, iobs] - xalpha_mcmc[, , iobs] - sign_delta_mcmc * w_mcmc[, , iobs]

            # ! questa è lenta ma so che funziona e si capisce
            d_re[1, 1:k] <- rmat_prop[1, 1] * eimat_prop[1, 1]
            d_re[1, (k + 1):(k * p)] <- rmat_prop[1, 2] * eimat_prop[2, 2]
            d_re[2, 1:k] <- rmat_prop[2, 1] * eimat_prop[1, 1]
            d_re[2, (k + 1):(k * p)] <- rmat_prop[2, 2] * eimat_prop[2, 2]

            var_post_eta[] <- d_re %*% sigma_inv_mcmc %*% t(d_re) / lambda_mcmc[1, iobs]^2
            var_post_eta[] <- (var_post_eta + t(var_post_eta)) / 2
            var_post_eta[] <- chol2inv(chol(var_post_eta))

            mean_post_eta[] <- var_post_eta %*% d_re %*% sigma_inv_mcmc %*% ytrans_mcmc_no_mean_mat[, iobs, drop = FALSE] / lambda_mcmc[1, iobs]
            eta_mcmc_prop <- as.numeric(mean_post_eta + t(chol(var_post_eta)) %*% rnorm(2))
            dens_fc_eta_prop <- mvtnorm::dmvnorm(eta_mcmc_prop, mean = as.numeric(mean_post_eta), sigma = var_post_eta, log = TRUE)

            eta_mat_prop[, 1] <- eta_mcmc_prop[1]
            eta_mat_prop[, 2] <- eta_mcmc_prop[2]


            # adesso calcolo la verosimiglianza
            ytrans_mcmc_no_mean_mat[, iobs] <- (ydata[, , iobs] - eta_mat_mcmc[, , iobs]) %*% rmat_mcmc[, , iobs] %*% eimat_mcmc[, , iobs] / lambda_mcmc[1, iobs] - xalpha_mcmc[, , iobs] - sign_delta_mcmc * w_mcmc[, , iobs]
            like_mcmc <- -0.5 * crossprod(ytrans_mcmc_no_mean_mat[, iobs, drop = F], sigma_inv_mcmc %*% ytrans_mcmc_no_mean_mat[, iobs, drop = F])


            ytrans_mcmc_no_mean_mat_prop[, 1] <- (ydata[, , iobs] - eta_mat_prop) %*% rmat_prop %*% eimat_prop / lambda_mcmc[1, iobs] - xalpha_mcmc[, , iobs] - sign_delta_mcmc * w_mcmc[, , iobs]
            like_mcmc_prop <- -0.5 * crossprod(ytrans_mcmc_no_mean_mat_prop, sigma_inv_mcmc %*% ytrans_mcmc_no_mean_mat_prop)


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

          ytrans_mcmc_no_mean_mat_prop[, 1] <- (ydata[, , iobs] - eta_mat_mcmc[, , iobs]) %*% rmat_prop %*% eimat_mcmc[, , iobs] / lambda_mcmc[1, iobs] - xalpha_mcmc[, , iobs] - sign_delta_mcmc * w_mcmc[, , iobs]
          ytrans_mcmc_no_mean_mat[, iobs] <- (ydata[, , iobs] - eta_mat_mcmc[, , iobs]) %*% rmat_mcmc[, , iobs] %*% eimat_mcmc[, , iobs] / lambda_mcmc[1, iobs] - xalpha_mcmc[, , iobs] - sign_delta_mcmc * w_mcmc[, , iobs]

          mh_ratio <- 0.0
          mh_ratio <- mh_ratio - 0.5 * crossprod(ytrans_mcmc_no_mean_mat_prop, sigma_inv_mcmc %*% ytrans_mcmc_no_mean_mat_prop)
          mh_ratio <- mh_ratio + 0.5 * crossprod(ytrans_mcmc_no_mean_mat[, iobs, drop = F], sigma_inv_mcmc %*% ytrans_mcmc_no_mean_mat[, iobs, drop = F])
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
          # the prior is ambda^(-(kp + 1))
          lambda_prop <- exp(rnorm(1, mean = log(lambda_mcmc[1, iobs]), sd = sd_mat_lambda[1, iobs]))


          if (lambda_prop > 0) {
            ytrans_mcmc_no_mean_mat_prop[, 1] <- (ydata[, , iobs] - eta_mat_mcmc[, , iobs]) %*% rmat_mcmc[, , iobs] %*% eimat_mcmc[, , iobs] / lambda_prop - xalpha_mcmc[, , iobs] - sign_delta_mcmc * w_mcmc[, , iobs]
            ytrans_mcmc_no_mean_mat[, iobs] <- (ydata[, , iobs] - eta_mat_mcmc[, , iobs]) %*% rmat_mcmc[, , iobs] %*% eimat_mcmc[, , iobs] / lambda_mcmc[1, iobs] - xalpha_mcmc[, , iobs] - sign_delta_mcmc * w_mcmc[, , iobs]

            mh_ratio <- 0.0
            mh_ratio <- mh_ratio - 0.5 * crossprod(ytrans_mcmc_no_mean_mat_prop, sigma_inv_mcmc %*% ytrans_mcmc_no_mean_mat_prop)
            mh_ratio <- mh_ratio + 0.5 * crossprod(ytrans_mcmc_no_mean_mat[, iobs, drop = F], sigma_inv_mcmc %*% ytrans_mcmc_no_mean_mat[, iobs, drop = F])
            
            mh_ratio <- mh_ratio + (-k * p) * log(lambda_prop) - (-k * p) * log(lambda_mcmc[1, iobs])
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

    if (n_miss > 0) {
      for (imiss in 1:n_miss)
      {
        ik <- missing_indices[imiss, 1]
        iobs <- missing_indices[imiss, 2]

        missing_out[imiss, , imcmc] <- ydata[ik, , iobs]
      }
    }

    eta_out[, , imcmc] <- eta_mcmc
    theta_out[, imcmc] <- theta_mcmc[1, ] %% (2 * pi)
    ei_out[, imcmc] <- ei_mcmc[1, ]
    lambda_out[, imcmc] <- lambda_mcmc[1, ]


    alpha_out[, , , imcmc] <- alpha_mcmc
    if (model == "Temp") {
      delta_out[, , imcmc] <- delta_mcmc
    } else {
      delta_out[, , imcmc] <- delta_mcmc
    }
    delta_mat_out[, , imcmc] <- diag(c(delta_mcmc))

    ar_out[, , imcmc] <- ar_mcmc
    for (iobs in 1:n)
    {
      if (model == "Temp") {
        psi_out[, , iobs, imcmc] <- w_mcmc[, , iobs] / abs(delta_mcmc)
      } else {
        psi_out[, , iobs, imcmc] <- w_mcmc[, , iobs] / abs(delta_mcmc)
      }

      xalpha_out[, , iobs, imcmc] <- xcov_ext[, , iobs] %*% c(alpha_mcmc)
      psidelta_out[, , iobs, imcmc] <- psi_out[, , iobs, imcmc] * delta_mcmc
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
    var_cond_ar_out[, , imcmc] <- sigma_out[, , imcmc] + diag(c(delta_mcmc^2)*(1 - c(ar_mcmc^2))) 
  }

  ret_inf <- list(
    eta = eta_out,
    theta = theta_out,
    ei = ei_out,
    lambda = lambda_out
  )

  ret_model <- list(
    ydata = ydata,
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
