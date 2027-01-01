# ==============================================================================
# Identification of the posterior samples (version 2026-12-16, exact).
# The previous version is in indentifiability_legacy.R (functions with suffix _legacy).
#
# Model, vectorised (length kp, x block then y block): U = x_1 alpha_1 + ... + x_d alpha_d + diag(delta) psi + eps.
# For every observation i and iteration b one matrix M_i^b is computed from a base configuration Z_i^b
# (selector `type` of obj_for_identification(): "Ith_Mean" = E[U_i], "Xalpha" = x_i alpha,
# "Group_level" = intercept + factor effects, "XalphaDeltaPsi" = x_i alpha + delta * psi_i).
# The SAME M_i^b multiplies every piece of the linear model, so the identification is exact:
#   M U = sum_j x_j (M alpha_j) + (M diag(delta)) psi + M eps,  M eps ~ N(0, M Sigma M').
# Hence: alpha_j -> M alpha_j, delta (vector) -> M delta, loading diag(delta) -> M diag(delta) (columns put
# in canonical order by the axis permutation of rot_disc), Sigma and the other covariances S -> M S M',
# means -> M mean, psi and ar unchanged.
# Exceptions kept from the previous version (invariant, but not of the form M x): delta_disc_id = delta R_q E / size
# (or |delta| |R_q| / size in Temp), ar_mean_id and ar_disc_id (ar has no geometry; only the x/y axes can swap).
#
# Standard identification (ret_id), Bookstein: M = S E C H
#   H: fixed matrix subtracting landmark k_loc (k_loc of every piece goes to (0, 0); its variances are 0)
#   C: rotation putting k_rot of the base on the x axis;  E: reflection making y of k_ref >= 0;
#   S: division by the x of k_rot (distance k_loc - k_rot of the base).
# Alternative identification (ret_id_alt), Procrustes: M = S G K
#   K: fixed centring matrix;  G: rotation (and reflection) aligning the centred base to the pole;
#   S: division by the centroid size of the base. Pole: posterior mean (over iterations and observations)
#   of the Bookstein-identified bases, with the coordinate means set to 0.
# Each step is used only if the corresponding remove_* flag is TRUE.
#
# Row-vector convention as in the rest of the package: Z %*% R(theta), with
# R(theta) = [[cos, -sin], [sin, cos]]; vec() is column-major.
# ==============================================================================

.ident_rot_mat <- function(theta) {
  matrix(c(cos(theta), sin(theta), -sin(theta), cos(theta)), nrow = 2, ncol = 2)
}


# Bookstein map for one configuration
.bookstein_one <- function(Z, k_loc, k_rot, k_ref, remove_loc, remove_rot, remove_ref, remove_size) {
  loc <- if (remove_loc) Z[k_loc, ] else c(0, 0)
  Z1 <- sweep(Z, 2, loc)
  theta <- if (remove_rot) atan2(Z1[k_rot, 2], Z1[k_rot, 1]) else 0
  Z2 <- Z1 %*% .ident_rot_mat(theta)
  ref <- if (remove_ref) ifelse(Z2[k_ref, 2] >= 0, 1, -1) else 1
  Z3 <- Z2 %*% diag(c(1, ref))
  size <- if (remove_size) Z3[k_rot, 1] else 1
  if (abs(size) < .Machine$double.eps) {
    stop("Size normalization is zero")
  }
  list(loc = loc, rot = theta, ref = ref, size = size, Z = Z3 / size)
}

# Procrustes map for one configuration, aligned to the (centred) pole
.procrustes_one <- function(Z, pole, remove_loc, remove_rot, remove_ref, remove_size) {
  loc <- if (remove_loc) colMeans(Z) else c(0, 0)
  Z1 <- sweep(Z, 2, loc)
  size <- if (remove_size) sqrt(sum(Z1^2)) else 1
  if (size < .Machine$double.eps) {
    stop("Size normalization is zero")
  }
  Z2 <- Z1 / size
  ref <- 1
  theta <- 0
  if (remove_rot || remove_ref) {
    pz <- complex(real = pole[, 1], imaginary = pole[, 2])
    refs <- if (remove_ref) c(1, -1) else 1
    best <- -Inf
    for (rr in refs) {
      zr <- complex(real = Z2[, 1], imaginary = rr * Z2[, 2])
      a <- sum(Conj(zr) * pz)
      fit <- if (remove_rot) Mod(a) else Re(a)
      if (fit > best) {
        best <- fit
        ref <- rr
        # Z %*% R(theta) rotates by -theta: theta = -Arg(a) gives the rotation by +Arg(a)
        theta <- if (remove_rot) -Arg(a) else 0
      }
    }
  }
  Z4 <- Z2 %*% diag(c(1, ref)) %*% .ident_rot_mat(theta)
  list(loc = loc, rot = theta, ref = ref, size = size, Z = Z4)
}

# Matrices of one identification for observation iobs and sample isim
.ident_G <- function(part, iobs, isim, alt) {
  R <- .ident_rot_mat(part$rot[iobs, isim])
  E <- diag(c(1, part$ref[iobs, isim]))
  if (alt) E %*% R else R %*% E
}

# The matrix M (kp x kp) of one identification for observation iobs and iteration isim:
# Bookstein S E C H, Procrustes S G K (location step only if remove_loc).
.ident_M <- function(part, ipar, iobs, isim, alt, k) {
  if (isTRUE(ipar$remove_loc)) {
    if (alt) {
      loc_block <- diag(k) - matrix(1 / k, k, k)
    } else {
      loc_block <- diag(k)
      loc_block[, ipar$k_loc] <- loc_block[, ipar$k_loc] - 1
    }
  } else {
    loc_block <- diag(k)
  }
  G <- .ident_G(part, iobs, isim, alt)
  kronecker(t(G), diag(k)) %*% kronecker(diag(2), loc_block) / part$size[iobs, isim]
}

.ident_check_par <- function(ipar) {
  needed <- c("k_loc", "k_rot", "remove_loc", "remove_rot", "remove_ref", "remove_size")
  miss <- needed[!needed %in% names(ipar)]
  if (length(miss) > 0) {
    stop("obj_for_ident$par lacks ", paste(miss, collapse = ", "),
         ": build it with the current obj_for_identification() (legacy objects go with the _legacy functions)")
  }
}

#' Compute identification parameters for landmark configurations
#'
#' Internal helper used by [obj_for_identification()]. For every observation and
#' posterior sample it computes the Bookstein identification (`ret_id`) and the
#' Procrustes identification aligned to a pole (`ret_id_alt`).
#'
#' @param obj_to_ident Numeric array `k x p x n x nsim` of mean configurations.
#' @param k_loc,k_rot,k_ref Landmark indices for location, rotation and reflection.
#' @param p_rot Must be 2.
#' @param remove_loc,remove_rot,remove_ref,remove_size Logical flags.
#' @param ref_angle Angle used for the discrete pi/2 quadrant `rot_disc`.
#' @param pole Optional `k x p` pole for the Procrustes identification. If `NULL`
#'   it is the mean over samples and observations of the Bookstein-identified
#'   configurations, with column means set to zero.
#'
#' @return A list with `ret_id` (Bookstein: `loc`, `rot`, `ref`, `size`,
#'   `obj_to_ident`, `rot_disc`) and `ret_id_alt` (Procrustes: the same fields
#'   plus `pole`).
#'
#' @keywords internal
compute_ident_par <- function(obj_to_ident, k_loc, k_rot, p_rot, k_ref, remove_loc, remove_rot, remove_ref, remove_size, ref_angle = 0, pole = NULL) {
  dims <- dim(obj_to_ident)
  k <- dims[1]
  p <- dims[2]
  n <- dims[3]
  nsim <- dims[4]
  if (p != 2 || p_rot != 2) {
    stop("only p = 2 and p_rot = 2 are implemented")
  }

  # ! Bookstein
  loc <- array(0, dim = c(p, n, nsim))
  rot <- array(0, dim = c(n, nsim))
  ref <- array(1, dim = c(n, nsim))
  size <- array(1, dim = c(n, nsim))
  obj_id <- obj_to_ident
  for (iobs in 1:n)
  {
    for (isim in 1:nsim)
    {
      b <- .bookstein_one(obj_to_ident[, , iobs, isim], k_loc, k_rot, k_ref, remove_loc, remove_rot, remove_ref, remove_size)
      loc[, iobs, isim] <- b$loc
      rot[iobs, isim] <- b$rot
      ref[iobs, isim] <- b$ref
      size[iobs, isim] <- b$size
      obj_id[, , iobs, isim] <- b$Z
    }
  }
  rot_disc <- array(0, dim = c(n, nsim))
  if (remove_rot == T) {
    rot_disc[, ] <- round((rot - ref_angle) / (pi / 2))
  }

  # ! pole: posterior mean of the Bookstein means, column means set to zero
  if (is.null(pole)) {
    pole <- apply(obj_id, c(1, 2), mean)
  }
  pole <- sweep(pole, 2, colMeans(pole))

  # ! Procrustes on the pole
  loc_alt <- array(0, dim = c(p, n, nsim))
  rot_alt <- array(0, dim = c(n, nsim))
  ref_alt <- array(1, dim = c(n, nsim))
  size_alt <- array(1, dim = c(n, nsim))
  obj_id_alt <- obj_to_ident
  for (iobs in 1:n)
  {
    for (isim in 1:nsim)
    {
      a <- .procrustes_one(obj_to_ident[, , iobs, isim], pole, remove_loc, remove_rot, remove_ref, remove_size)
      loc_alt[, iobs, isim] <- a$loc
      rot_alt[iobs, isim] <- a$rot
      ref_alt[iobs, isim] <- a$ref
      size_alt[iobs, isim] <- a$size
      obj_id_alt[, , iobs, isim] <- a$Z
    }
  }
  rot_disc_alt <- array(0, dim = c(n, nsim))
  if (remove_rot == T) {
    rot_disc_alt[, ] <- round((rot_alt - ref_angle) / (pi / 2))
  }

  ret_id <- list(loc = loc, rot = rot, ref = ref, size = size, obj_to_ident = obj_id, rot_disc = rot_disc)
  ret_id_alt <- list(loc = loc_alt, rot = rot_alt, ref = ref_alt, size = size_alt, obj_to_ident = obj_id_alt, rot_disc = rot_disc_alt, pole = pole)
  return(list(ret_id = ret_id, ret_id_alt = ret_id_alt))
}

#' Build identified landmark matrices from posterior samples
#'
#' Selects the mean configuration to identify (`type`) and computes the
#' Bookstein identification (`ret_id`) and the Procrustes identification on the
#' pole (`ret_id_alt`) for every observation and posterior sample.
#'
#' @param model_out Output from [mcmc_samp()].
#' @param type One of `"Group_level"`, `"Ith_Mean"`, `"Xalpha"`,
#'   `"XalphaDeltaPsi"`. `"Ith_Mean"` uses `xalpha` for Norm and Temp and
#'   `mean_skew` for Skew.
#' @param k_loc,k_rot,k_ref Landmark indices (all different).
#' @param p_rot Must be 2.
#' @param remove_loc,remove_rot,remove_ref,remove_size Logical flags.
#' @param ref_angle Angle used for the discrete pi/2 quadrant `rot_disc`.
#'
#' @return A list with `ret_id`, `ret_id_alt` (which contains the `pole`),
#'   `par` (identification settings) and `model`.
#'
#' @export
obj_for_identification <- function(model_out, type = c("Group_level", "Ith_Mean", "Xalpha", "XalphaDeltaPsi"), k_loc, k_rot, p_rot, k_ref, remove_loc, remove_rot, remove_ref, remove_size, ref_angle = 0) {
  type <- match.arg(type)
  ks <- c(k_loc, k_rot, k_ref)
  if (p_rot != 2) {
    stop("p_rot must be equal to 2 (p_rot = 1 is not implemented correctly)")
  }
  if (length(unique(ks)) != length(ks)) {
    stop("k_loc, k_rot,  k_ref  must all be different")
  }

  k <- dim(model_out$model$ydata)[1]
  p <- dim(model_out$model$ydata)[2]
  n <- dim(model_out$model$ydata)[3]
  if (p != 2) {
    stop("p must be equal to 2")
  }
  nsim <- dim(model_out$parameters$alpha)[4]
  obj_to_ident <- array(NA, dim = c(k, p, n, nsim))
  model_mcmc <- model_out$model$model

  if (type == "Group_level") {
    index_factor_and_intercept <- find_index_factor_reg(model_out$model$reg, model_out$model$covariates)
    xcov <- model_out$model$xcov
    alpha_out <- model_out$parameters$alpha
    for (ik in 1:k)
    {
      for (ip in 1:p)
      {
        for (iobs in 1:n)
        {
          for (isim in 1:nsim)
          {
            obj_to_ident[ik, ip, iobs, isim] <- sum(alpha_out[ik, ip, index_factor_and_intercept, isim] * xcov[iobs, index_factor_and_intercept])
          }
        }
      }
    }
  }
  if (type == "Ith_Mean") {
    if (model_mcmc == "Norm") {
      obj_to_ident <- model_out$transformed_parameters$xalpha
    }
    if (model_mcmc == "Temp") {
      obj_to_ident <- model_out$transformed_parameters$xalpha
    }
    if (model_mcmc == "Skew") {
      obj_to_ident <- model_out$transformed_parameters$mean_skew
    }
  }
  if (type == "Xalpha") {
    obj_to_ident <- model_out$transformed_parameters$xalpha
  }
  if (type == "XalphaDeltaPsi") {
    obj_to_ident <- model_out$transformed_parameters$xalpha_psidelta
  }
  dim(obj_to_ident) <- c(k, p, n, nsim)

  ret_func <- compute_ident_par(obj_to_ident = obj_to_ident, k_loc = k_loc, k_rot = k_rot, p_rot = p_rot, k_ref = k_ref, remove_loc = remove_loc, remove_rot = remove_rot, remove_ref = remove_ref, remove_size = remove_size, ref_angle = ref_angle)
  par <- list(
    type = type, k_loc = k_loc, k_rot = k_rot, p_rot = p_rot, k_ref = k_ref,
    remove_loc = remove_loc, remove_rot = remove_rot, remove_ref = remove_ref, remove_size = remove_size,
    ref_angle = ref_angle
  )
  return(list(ret_id = ret_func$ret_id, ret_id_alt = ret_func$ret_id_alt, par = par, model = model_mcmc))
}

#' Identify true model values using posterior identification settings
#'
#' Applies the same identification to the true values of a simulated dataset.
#' The Procrustes identification uses the pole of the posterior identification
#' (`identification$ret_id_alt$pole`), so true values and posterior samples are
#' aligned to the same reference.
#'
#' @param identification Output from [obj_for_identification()].
#' @param dataset Simulated dataset object (one element of
#'   `create_datasets(...)$models`).
#' @param remove_loc,remove_rot,remove_ref,remove_size Logical flags. If
#'   missing or `NULL`, they are taken from `identification$par` (the posterior
#'   identification), so that true values and samples use the same settings.
#'
#' @return A list with `ret_id`, `ret_id_alt` and `par`.
#'
#' @export
obj_for_identification_real_par <- function(identification, dataset, remove_loc = NULL, remove_rot = NULL, remove_ref = NULL, remove_size = NULL) {
  if (is.null(remove_loc)) remove_loc <- identification$par$remove_loc
  if (is.null(remove_rot)) remove_rot <- identification$par$remove_rot
  if (is.null(remove_ref)) remove_ref <- identification$par$remove_ref
  if (is.null(remove_size)) remove_size <- identification$par$remove_size
  type <- identification$par$type
  k_loc <- identification$par$k_loc
  k_rot <- identification$par$k_rot
  p_rot <- identification$par$p_rot
  k_ref <- identification$par$k_ref
  ref_angle <- if (is.null(identification$par$ref_angle)) 0 else identification$par$ref_angle

  k <- dim(dataset$U)[1]
  p <- dim(dataset$U)[2]
  n <- dim(dataset$U)[3]
  nsim <- 1
  model_mcmc <- identification$model
  obj_to_ident <- array(NA, dim = c(k, p, n, nsim))

  if (type == "Group_level") {
    index_factor_and_intercept <- find_index_factor_reg(dataset$reg, dataset$covariates)
    xcov <- model.matrix(dataset$reg, data = dataset$covariates)
    alpha_out <- dataset$reg_coef
    for (ik in 1:k)
    {
      for (ip in 1:p)
      {
        for (iobs in 1:n)
        {
          obj_to_ident[ik, ip, iobs, 1] <- sum(alpha_out[ik, ip, index_factor_and_intercept] * xcov[iobs, index_factor_and_intercept])
        }
      }
    }
  }
  if (type %in% c("Ith_Mean", "Xalpha", "XalphaDeltaPsi")) {
    xcov <- model.matrix(dataset$reg, data = dataset$covariates)
    alpha_out <- dataset$reg_coef
    xalpha <- array(NA, dim = c(k, p, n, nsim))
    for (ik in 1:k)
    {
      for (ip in 1:p)
      {
        for (iobs in 1:n)
        {
          xalpha[ik, ip, iobs, 1] <- sum(alpha_out[ik, ip, ] * xcov[iobs, ])
        }
      }
    }
    if (type == "Xalpha" || (type == "Ith_Mean" && model_mcmc %in% c("Norm", "Temp"))) {
      obj_to_ident <- xalpha
    }
    if (type == "Ith_Mean" && model_mcmc == "Skew") {
      for (iobs in 1:n)
      {
        obj_to_ident[, , iobs, 1] <- xalpha[, , iobs, 1] + dataset$delta * sqrt(2 / pi)
      }
    }
    if (type == "XalphaDeltaPsi") {
      for (iobs in 1:n)
      {
        obj_to_ident[, , iobs, 1] <- xalpha[, , iobs, 1] + dataset$delta * dataset$psi[, , iobs]
      }
    }
  }

  ret_func <- compute_ident_par(
    obj_to_ident = obj_to_ident, k_loc = k_loc, k_rot = k_rot, p_rot = p_rot, k_ref = k_ref,
    remove_loc = remove_loc, remove_rot = remove_rot, remove_ref = remove_ref, remove_size = remove_size,
    ref_angle = ref_angle, pole = identification$ret_id_alt$pole
  )
  par <- list(
    type = type, k_loc = k_loc, k_rot = k_rot, p_rot = p_rot, k_ref = k_ref,
    remove_loc = remove_loc, remove_rot = remove_rot, remove_ref = remove_ref, remove_size = remove_size,
    ref_angle = ref_angle
  )
  return(list(ret_id = ret_func$ret_id, ret_id_alt = ret_func$ret_id_alt, par = par, model = model_mcmc))
}


######

#' Identify posterior MCMC samples
#'
#' Applies the identification in `obj_for_ident` to the posterior samples. For
#' every observation and iteration one matrix `M` (Bookstein `S E C H` for
#' `ret_id`, Procrustes `S G K` for `ret_id_alt`) multiplies every piece of the
#' linear model: `alpha_m -> M alpha_m`, `delta -> M delta`, `psidelta -> M
#' psidelta`, means `-> M mean`, covariances (`sigma`, `var_skew`,
#' `var_marg_time`, `var_cond_ar`, `delta_mat = diag(delta^2)`) `-> M S M'`,
#' Skew loading `delta_load_id = M diag(delta) (P_q x I_k)` (`P_q`: permutation of
#' the axes of the quadrant `rot_disc`, canonical order of the columns). Hence
#' `sum_m x_im (M alpha_m) = M x_i alpha` exactly. `ar` is returned as is.
#'
#' @param obj_for_ident Output from [obj_for_identification()].
#' @param model_out Output from [mcmc_samp()].
#' @param model One of `"Norm"`, `"Temp"`, `"Skew"`.
#' @param observ Integer vector of observation indices.
#' @param cov_par Logical. `FALSE`: mean and parameter quantities; `TRUE`:
#'   covariance quantities.
#' @param which_save One of `"all"`, `"alternative"`, `"standard"`.
#' @param approx_dec Number of decimals for rounding.
#'
#' @return A list with `observ`, `cov_par`, `h_set`, `ret_id`, `ret_id_alt`,
#'   with the same element names as before.
#'
#' @export
identification_mcmc <- function(obj_for_ident, model_out, model = c("Norm", "Temp", "Skew"), observ, cov_par, which_save = c("all", "alternative", "standard"), approx_dec = 13) {
  model <- match.arg(model)
  which_save <- match.arg(which_save)
  .ident_check_par(obj_for_ident$par)

  k <- dim(model_out$model$ydata)[1]
  p <- dim(model_out$model$ydata)[2]
  m <- dim(model_out$parameters$alpha)[3]
  nsim <- dim(model_out$parameters$alpha)[4]
  n <- length(observ)

  if (cov_par == F) {
    alpha_id <- array(NA, dim = c(k, p, m, n, nsim))
    alpha_id_alt <- alpha_id
    xalpha_id <- array(NA, dim = c(k, p, n, nsim))
    xalpha_id_alt <- xalpha_id
    psidelta_id <- array(NA, dim = c(k, p, n, nsim))
    psidelta_id_alt <- psidelta_id
    xalpha_psidelta_id <- array(NA, dim = c(k, p, n, nsim))
    xalpha_psidelta_id_alt <- xalpha_psidelta_id
    mean_skew_id <- array(NA, dim = c(k, p, n, nsim))
    mean_skew_id_alt <- mean_skew_id
    delta_id <- array(NA, dim = c(k, p, n, nsim))
    delta_id_alt <- delta_id
    delta_norm_id <- array(NA, dim = c(k, n, nsim))
    delta_norm_id_alt <- delta_norm_id
    ar_id <- array(NA, dim = c(k, p, nsim))
    ar_id_alt <- ar_id
    ar_mean_id <- array(NA, dim = c(k, nsim))
    ar_mean_id_alt <- ar_mean_id
    delta_disc_id <- array(NA, dim = c(k, p, n, nsim))
    delta_disc_id_alt <- delta_disc_id
    ar_disc_id <- array(NA, dim = c(k, p, n, nsim))
    ar_disc_id_alt <- ar_disc_id

    sigma_id <- NULL
    sigma_id_alt <- NULL
    var_skew_id <- NULL
    var_skew_id_alt <- NULL
    delta_mat_id <- NULL
    delta_mat_id_alt <- NULL
    delta_load_id <- NULL
    delta_load_id_alt <- NULL
    var_marg_time_id <- NULL
    var_marg_time_id_alt <- NULL
    var_cond_ar_id <- NULL
    var_cond_ar_id_alt <- NULL
  } else {
    sigma_id <- array(NA, dim = c(k * p, k * p, n, nsim))
    sigma_id_alt <- sigma_id
    var_skew_id <- array(NA, dim = c(k * p, k * p, n, nsim))
    var_skew_id_alt <- var_skew_id
    var_marg_time_id <- array(NA, dim = c(k * p, k * p, n, nsim))
    var_marg_time_id_alt <- var_marg_time_id
    var_cond_ar_id <- array(NA, dim = c(k * p, k * p, n, nsim))
    var_cond_ar_id_alt <- var_cond_ar_id
    delta_mat_id <- array(NA, dim = c(k * p, k * p, n, nsim))
    delta_mat_id_alt <- delta_mat_id
    delta_load_id <- NULL
    delta_load_id_alt <- NULL
    if (model == "Skew") {
      delta_load_id <- array(NA, dim = c(k * p, k * p, n, nsim))
      delta_load_id_alt <- delta_load_id
    }

    alpha_id <- NULL
    alpha_id_alt <- NULL
    xalpha_id <- NULL
    xalpha_id_alt <- NULL
    psidelta_id <- NULL
    psidelta_id_alt <- NULL
    xalpha_psidelta_id <- NULL
    xalpha_psidelta_id_alt <- NULL
    mean_skew_id <- NULL
    mean_skew_id_alt <- NULL
    delta_id <- NULL
    delta_id_alt <- NULL
    delta_norm_id <- NULL
    delta_norm_id_alt <- NULL
    delta_disc_id <- NULL
    delta_disc_id_alt <- NULL
    ar_disc_id <- NULL
    ar_disc_id_alt <- NULL
    ar_id <- NULL
    ar_id_alt <- NULL
    ar_mean_id <- NULL
    ar_mean_id_alt <- NULL
  }

  get_kp <- function(x, iobs = NULL) {
    # k x p x nsim slice of a k x p (x n) x nsim object
    if (is.null(iobs)) {
      out <- x
    } else {
      out <- x[, , iobs, ]
    }
    dim(out) <- c(k, p, nsim)
    out
  }
  get_sq <- function(x) {
    dim(x) <- c(k * p, k * p, nsim)
    x
  }

  h_set <- 1
  for (iobs in observ)
  {
    if ((iobs %% 1) == 0) {
      print(iobs)
    }

    if (cov_par == F) {
      # alpha: every coefficient loses its own location (a common translation of alpha_m is absorbed by eta_i)
      for (im in 1:m)
      {
        par <- model_out$parameters$alpha[, , im, ]
        dim(par) <- c(k, p, nsim)
        ret <- identify_coef_obj(par, ident = obj_for_ident, iobs = iobs, k = k, p = p, nsim = nsim)
        alpha_id[, , im, h_set, ] <- round(ret$par, approx_dec)
        alpha_id_alt[, , im, h_set, ] <- round(ret$par_alt, approx_dec)
      }

      # xalpha
      ret <- identify_k_times_p_obj(get_kp(model_out$transformed_parameters$xalpha, iobs), ident = obj_for_ident, iobs = iobs, k = k, p = p, nsim = nsim, rm_loc = T)
      xalpha_id[, , h_set, ] <- round(ret$par, approx_dec)
      xalpha_id_alt[, , h_set, ] <- round(ret$par_alt, approx_dec)

      # delta: M delta
      if (!is.null(model_out$parameters$delta)) {
        par_delta <- get_kp(model_out$parameters$delta)
        ret <- identify_vec_obj(par_delta, ident = obj_for_ident, iobs = iobs, k = k, p = p, nsim = nsim)
        delta_id[, , h_set, ] <- round(ret$par, approx_dec)
        delta_id_alt[, , h_set, ] <- round(ret$par_alt, approx_dec)
        for (isim in 1:nsim)
        {
          delta_norm_id[, h_set, isim] <- round(sqrt(rowSums(ret$par[, , isim]^2)), approx_dec)
          delta_norm_id_alt[, h_set, isim] <- round(sqrt(rowSums(ret$par_alt[, , isim]^2)), approx_dec)
          # delta_disc: rotation by q*pi/2 (signed permutation of the axes), as in the previous version
          for (alt in c(FALSE, TRUE))
          {
            part <- if (alt) obj_for_ident$ret_id_alt else obj_for_ident$ret_id
            q_disc <- part$rot_disc[iobs, isim]
            rmat_q <- round(matrix(c(cos(q_disc * pi / 2), sin(q_disc * pi / 2), -sin(q_disc * pi / 2), cos(q_disc * pi / 2)), nrow = p))
            if (model == "Temp") {
              delta_q <- (par_delta[, , isim] %*% abs(rmat_q)) / part$size[iobs, isim]
            } else if (alt) {
              # Procrustes: reflection then rotation (G = E R)
              delta_q <- (par_delta[, , isim] %*% diag(c(1, part$ref[iobs, isim])) %*% rmat_q) / part$size[iobs, isim]
            } else {
              # Bookstein: rotation then reflection (G = R E)
              delta_q <- (par_delta[, , isim] %*% rmat_q %*% diag(c(1, part$ref[iobs, isim]))) / part$size[iobs, isim]
            }
            if (alt) {
              delta_disc_id_alt[, , h_set, isim] <- round(delta_q, approx_dec)
            } else {
              delta_disc_id[, , h_set, isim] <- round(delta_q, approx_dec)
            }
          }
        }
      }
    }

    if (cov_par == T) {
      ret <- identify_square_obj(get_sq(model_out$parameters$sigma), ident = obj_for_ident, iobs = iobs, k = k, p = p, dim_mat = k * p, nsim = nsim)
      sigma_id[, , h_set, ] <- round(ret$par, approx_dec)
      sigma_id_alt[, , h_set, ] <- round(ret$par_alt, approx_dec)
    }

    if ((model == "Temp") || (model == "Skew")) {
      if (cov_par == F) {
        # psidelta: M psidelta
        ret <- identify_vec_obj(get_kp(model_out$transformed_parameters$psidelta, iobs), ident = obj_for_ident, iobs = iobs, k = k, p = p, nsim = nsim)
        psidelta_id[, , h_set, ] <- round(ret$par, approx_dec)
        psidelta_id_alt[, , h_set, ] <- round(ret$par_alt, approx_dec)

        # xalpha_psidelta: mean-type
        ret <- identify_k_times_p_obj(get_kp(model_out$transformed_parameters$xalpha_psidelta, iobs), ident = obj_for_ident, iobs = iobs, k = k, p = p, nsim = nsim, rm_loc = T)
        xalpha_psidelta_id[, , h_set, ] <- round(ret$par, approx_dec)
        xalpha_psidelta_id_alt[, , h_set, ] <- round(ret$par_alt, approx_dec)
      }
    }

    if (model == "Temp") {
      if (cov_par == F) {
        # ar: invariant, returned as is
        ar_id[, , ] <- model_out$parameters$ar[, , ]
        ar_id_alt[, , ] <- model_out$parameters$ar[, , ]
        ar_mean_id[, ] <- (model_out$parameters$ar[, 1, ] + model_out$parameters$ar[, 2, ]) / 2
        ar_mean_id_alt[, ] <- ar_mean_id
        for (isim in 1:nsim)
        {
          for (alt in c(FALSE, TRUE))
          {
            part <- if (alt) obj_for_ident$ret_id_alt else obj_for_ident$ret_id
            q_disc <- part$rot_disc[iobs, isim]
            rmat_q <- round(matrix(c(cos(q_disc * pi / 2), sin(q_disc * pi / 2), -sin(q_disc * pi / 2), cos(q_disc * pi / 2)), nrow = p))
            if (alt) {
              ar_disc_id_alt[, , h_set, isim] <- model_out$parameters$ar[, , isim] %*% abs(rmat_q)
            } else {
              ar_disc_id[, , h_set, isim] <- model_out$parameters$ar[, , isim] %*% abs(rmat_q)
            }
          }
        }
      }
      if (cov_par == T) {
        ret <- identify_square_obj(get_sq(model_out$transformed_parameters$var_marg_time), ident = obj_for_ident, iobs = iobs, k = k, p = p, dim_mat = k * p, nsim = nsim)
        var_marg_time_id[, , h_set, ] <- round(ret$par, approx_dec)
        var_marg_time_id_alt[, , h_set, ] <- round(ret$par_alt, approx_dec)

        ret <- identify_square_obj(get_sq(model_out$transformed_parameters$var_cond_ar), ident = obj_for_ident, iobs = iobs, k = k, p = p, dim_mat = k * p, nsim = nsim)
        var_cond_ar_id[, , h_set, ] <- round(ret$par, approx_dec)
        var_cond_ar_id_alt[, , h_set, ] <- round(ret$par_alt, approx_dec)

        # delta_mat = diag(delta^2) is a covariance contribution: M D M'
        ret <- identify_square_obj(get_sq(model_out$transformed_parameters$delta_mat), ident = obj_for_ident, iobs = iobs, k = k, p = p, dim_mat = k * p, nsim = nsim)
        delta_mat_id[, , h_set, ] <- round(ret$par, approx_dec)
        delta_mat_id_alt[, , h_set, ] <- round(ret$par_alt, approx_dec)
      }
    }

    if (model == "Skew") {
      if (cov_par == F) {
        ret <- identify_k_times_p_obj(get_kp(model_out$transformed_parameters$mean_skew, iobs), ident = obj_for_ident, iobs = iobs, k = k, p = p, nsim = nsim, rm_loc = T)
        mean_skew_id[, , h_set, ] <- round(ret$par, approx_dec)
        mean_skew_id_alt[, , h_set, ] <- round(ret$par_alt, approx_dec)
      }
      if (cov_par == T) {
        ret <- identify_square_obj(get_sq(model_out$transformed_parameters$var_skew), ident = obj_for_ident, iobs = iobs, k = k, p = p, dim_mat = k * p, nsim = nsim)
        var_skew_id[, , h_set, ] <- round(ret$par, approx_dec)
        var_skew_id_alt[, , h_set, ] <- round(ret$par_alt, approx_dec)

        # delta_mat = diag(delta^2) is a covariance contribution: M D M'
        ret <- identify_square_obj(get_sq(model_out$transformed_parameters$delta_mat), ident = obj_for_ident, iobs = iobs, k = k, p = p, dim_mat = k * p, nsim = nsim)
        delta_mat_id[, , h_set, ] <- round(ret$par, approx_dec)
        delta_mat_id_alt[, , h_set, ] <- round(ret$par_alt, approx_dec)

        # loading diag(delta): M diag(delta) (P_q x I_k), columns in canonical order
        ret <- identify_diagonal_obj(get_kp(model_out$parameters$delta), ident = obj_for_ident, iobs = iobs, k = k, p = p, nsim = nsim)
        delta_load_id[, , h_set, ] <- round(ret$par, approx_dec)
        delta_load_id_alt[, , h_set, ] <- round(ret$par_alt, approx_dec)
      }
    }
    h_set <- h_set + 1
  }

  # Covariance contrasts, kept for compatibility. With M S M' the location is already
  # removed (rows of k_loc zero for Bookstein, centred for Procrustes), so these
  # coincide with the corresponding *_id objects.
  sigma_contr_id <- NULL
  sigma_contr_id_alt <- NULL
  var_skew_contr_id <- NULL
  var_skew_contr_id_alt <- NULL
  var_marg_time_contr_id <- NULL
  var_marg_time_contr_id_alt <- NULL
  var_cond_ar_contr_id <- NULL
  var_cond_ar_contr_id_alt <- NULL
  if ((cov_par == T) && isTRUE(obj_for_ident$par$remove_loc)) {
    e_kloc <- matrix(0, nrow = 1, ncol = k)
    e_kloc[1, obj_for_ident$par$k_loc] <- 1
    l_contr <- kronecker(diag(p), diag(k) - matrix(1, nrow = k, ncol = 1) %*% e_kloc)
    l_contr_alt <- kronecker(diag(p), diag(k) - matrix(1 / k, nrow = k, ncol = k))
    sigma_contr_id <- contrast_square_obj(sigma_id, l_contr, approx_dec)
    sigma_contr_id_alt <- contrast_square_obj(sigma_id_alt, l_contr_alt, approx_dec)
    if ((model == "Temp") || (model == "Skew")) {
      var_skew_contr_id <- contrast_square_obj(var_skew_id, l_contr, approx_dec)
      var_skew_contr_id_alt <- contrast_square_obj(var_skew_id_alt, l_contr_alt, approx_dec)
    }
    if (model == "Temp") {
      var_marg_time_contr_id <- contrast_square_obj(var_marg_time_id, l_contr, approx_dec)
      var_marg_time_contr_id_alt <- contrast_square_obj(var_marg_time_id_alt, l_contr_alt, approx_dec)
      var_cond_ar_contr_id <- contrast_square_obj(var_cond_ar_id, l_contr, approx_dec)
      var_cond_ar_contr_id_alt <- contrast_square_obj(var_cond_ar_id_alt, l_contr_alt, approx_dec)
    }
  }

  ret_id <- list(
    alpha_id = alpha_id,
    xalpha_id = xalpha_id,
    psidelta_id = psidelta_id,
    xalpha_psidelta_id = xalpha_psidelta_id,
    mean_skew_id = mean_skew_id,
    delta_id = delta_id,
    delta_norm_id = delta_norm_id,
    sigma_id = sigma_id,
    delta_mat_id = delta_mat_id,
    delta_load_id = delta_load_id,
    var_skew_id = var_skew_id,
    var_marg_time_id = var_marg_time_id,
    var_cond_ar_id = var_cond_ar_id,
    sigma_contr_id = sigma_contr_id,
    var_skew_contr_id = var_skew_contr_id,
    var_marg_time_contr_id = var_marg_time_contr_id,
    var_cond_ar_contr_id = var_cond_ar_contr_id,
    ar_id = ar_id,
    ar_mean_id = ar_mean_id,
    delta_disc_id = delta_disc_id,
    ar_disc_id = ar_disc_id
  )
  ret_id_alt <- list(
    alpha_id = alpha_id_alt,
    xalpha_id = xalpha_id_alt,
    psidelta_id = psidelta_id_alt,
    xalpha_psidelta_id = xalpha_psidelta_id_alt,
    mean_skew_id = mean_skew_id_alt,
    delta_id = delta_id_alt,
    delta_norm_id = delta_norm_id_alt,
    sigma_id = sigma_id_alt,
    delta_mat_id = delta_mat_id_alt,
    delta_load_id = delta_load_id_alt,
    var_skew_id = var_skew_id_alt,
    var_marg_time_id = var_marg_time_id_alt,
    var_cond_ar_id = var_cond_ar_id_alt,
    sigma_contr_id = sigma_contr_id_alt,
    var_skew_contr_id = var_skew_contr_id_alt,
    var_marg_time_contr_id = var_marg_time_contr_id_alt,
    var_cond_ar_contr_id = var_cond_ar_contr_id_alt,
    ar_id = ar_id_alt,
    ar_mean_id = ar_mean_id_alt,
    delta_disc_id = delta_disc_id_alt,
    ar_disc_id = ar_disc_id_alt
  )

  if (which_save == "all") {
    return(list(observ = observ, cov_par = cov_par, h_set = h_set, ret_id = ret_id, ret_id_alt = ret_id_alt))
  }
  if (which_save == "alternative") {
    return(list(observ = observ, cov_par = cov_par, h_set = h_set, ret_id = NULL, ret_id_alt = ret_id_alt))
  }
  if (which_save == "standard") {
    return(list(observ = observ, cov_par = cov_par, h_set = h_set, ret_id = ret_id, ret_id_alt = NULL))
  }
}


# L par L' for every observation and posterior sample (covariance contrasts)
contrast_square_obj <- function(par, l_contr, approx_dec) {
  if (is.null(par)) {
    return(NULL)
  }
  dims <- dim(par)
  for (h in 1:dims[3])
  {
    for (isim in 1:dims[4])
    {
      par[, , h, isim] <- round(l_contr %*% par[, , h, isim] %*% t(l_contr), approx_dec)
    }
  }
  return(par)
}

#' Identify a mean-type `k x p` posterior object
#'
#' `vec(Z) -> M vec(Z)`: own location removed (row `k_loc` for Bookstein,
#' centroid for Procrustes), then `G / size`, with `G = R E` (Bookstein) or
#' `G = E R` (Procrustes). `rm_loc` is ignored (kept for compatibility).
#'
#' @param par Numeric array `k x p x nsim`.
#' @param ident Output of [obj_for_identification()].
#' @param iobs Observation index.
#' @param k,p,nsim Dimensions.
#' @param rm_loc Logical.
#'
#' @return A list with `par` (Bookstein) and `par_alt` (Procrustes).
#'
#' @keywords internal
identify_k_times_p_obj <- function(par, ident, iobs, k, p, nsim, rm_loc = T) {
  par_alt <- par
  par_orig <- par
  for (isim in 1:nsim)
  {
    for (alt in c(FALSE, TRUE))
    {
      part <- if (alt) ident$ret_id_alt else ident$ret_id
      Z <- par_orig[, , isim]
      # rm_loc is kept in the signature for compatibility; every object is multiplied by the same M
      Z <- matrix(.ident_M(part, ident$par, iobs, isim, alt, k) %*% c(Z), nrow = k, ncol = p)
      if (alt) {
        par_alt[, , isim] <- Z
      } else {
        par[, , isim] <- Z
      }
    }
  }
  return(list(par = par, par_alt = par_alt))
}

#' Identify an error-space `k x p` posterior object
#'
#' `vec(x) -> M vec(x)`, with `M` of the Bookstein (`par`) or Procrustes
#' (`par_alt`) identification. Used for `delta` and `psidelta`.
#'
#' @param par Numeric array `k x p x nsim`.
#' @param ident Output of [obj_for_identification()].
#' @param iobs Observation index.
#' @param k,p,nsim Dimensions.
#'
#' @return A list with `par` and `par_alt`.
#'
#' @keywords internal
identify_vec_obj <- function(par, ident, iobs, k, p, nsim) {
  par_alt <- par
  for (isim in 1:nsim)
  {
    x <- c(par[, , isim])
    par[, , isim] <- matrix(.ident_M(ident$ret_id, ident$par, iobs, isim, FALSE, k) %*% x, nrow = k, ncol = p)
    par_alt[, , isim] <- matrix(.ident_M(ident$ret_id_alt, ident$par, iobs, isim, TRUE, k) %*% x, nrow = k, ncol = p)
  }
  return(list(par = par, par_alt = par_alt))
}

#' Identify the Skew loading matrix
#'
#' `delta -> M diag(delta) (P_q x I_k)`, where `P_q = |R_q|` is the permutation of
#' the axes of the discrete quadrant `rot_disc` of the identification (it puts
#' the columns, i.e. the sources psi, in a canonical order). Used for
#' `delta_load_id`.
#'
#' @param par Numeric array `k x p x nsim` (delta).
#' @param ident Output of [obj_for_identification()].
#' @param iobs Observation index.
#' @param k,p,nsim Dimensions.
#'
#' @return A list with `par` and `par_alt`, arrays `(k p) x (k p) x nsim`.
#'
#' @keywords internal
identify_diagonal_obj <- function(par, ident, iobs, k, p, nsim) {
  out <- array(NA, dim = c(k * p, k * p, nsim))
  out_alt <- out
  for (isim in 1:nsim)
  {
    D <- diag(c(par[, , isim]))
    for (alt in c(FALSE, TRUE))
    {
      part <- if (alt) ident$ret_id_alt else ident$ret_id
      q <- part$rot_disc[iobs, isim]
      Pq <- abs(round(.ident_rot_mat(q * pi / 2)))
      val <- .ident_M(part, ident$par, iobs, isim, alt, k) %*% D %*% kronecker(Pq, diag(k))
      if (alt) out_alt[, , isim] <- val else out[, , isim] <- val
    }
  }
  return(list(par = out, par_alt = out_alt))
}

#' Identify a regression coefficient
#'
#' `alpha_m -> (alpha_m - 1 loc_m') G / size`, with `loc_m` the row `k_loc` of
#' `alpha_m` (Bookstein) or its centroid (Procrustes), only when the location is
#' removed. Since the location of the mean is `sum_m x_im loc_m`, the identified
#' coefficients satisfy `sum_m x_im alpha_m* = ` identified `x_i alpha`.
#'
#' @param par Numeric array `k x p x nsim`.
#' @param ident Output of [obj_for_identification()].
#' @param iobs Observation index.
#' @param k,p,nsim Dimensions.
#'
#' @return A list with `par` and `par_alt`.
#'
#' @keywords internal
identify_coef_obj <- function(par, ident, iobs, k, p, nsim) {
  out <- par
  out_alt <- par
  for (isim in 1:nsim)
  {
    for (alt in c(FALSE, TRUE))
    {
      part <- if (alt) ident$ret_id_alt else ident$ret_id
      Z <- par[, , isim]
      if (isTRUE(ident$par$remove_loc)) {
        loc_m <- if (alt) colMeans(Z) else Z[ident$par$k_loc, ]
        Z <- sweep(Z, 2, loc_m)
      }
      Z <- Z %*% .ident_G(part, iobs, isim, alt) / part$size[iobs, isim]
      if (alt) out_alt[, , isim] <- Z else out[, , isim] <- Z
    }
  }
  return(list(par = out, par_alt = out_alt))
}

#' Identify a square covariance posterior object
#'
#' `S -> M S M'`, with `M` of the Bookstein (`par`) or Procrustes (`par_alt`)
#' identification.
#'
#' @param par Numeric array `dim_mat x dim_mat x nsim`.
#' @param ident Output of [obj_for_identification()].
#' @param iobs Observation index.
#' @param k,p Dimensions.
#' @param dim_mat Usually `k * p`.
#' @param nsim Number of posterior samples.
#'
#' @return A list with `par` and `par_alt`.
#'
#' @keywords internal
identify_square_obj <- function(par, ident, iobs, k, p, dim_mat, nsim) {
  par_alt <- par
  for (isim in 1:nsim)
  {
    L_alt <- .ident_M(ident$ret_id_alt, ident$par, iobs, isim, TRUE, k)
    par_alt[, , isim] <- L_alt %*% par[, , isim] %*% t(L_alt)
    L <- .ident_M(ident$ret_id, ident$par, iobs, isim, FALSE, k)
    par[, , isim] <- L %*% par[, , isim] %*% t(L)
  }
  return(list(par = par, par_alt = par_alt))
}


#' Identify true simulated parameter values
#'
#' Applies the same identification used for the posterior samples to the true
#' values stored in a simulated dataset, as a single artificial iteration.
#'
#' @param obj_for_ident_real Output of [obj_for_identification_real_par()].
#' @param dataset Simulated dataset with the true values.
#' @param model_out Output of [mcmc_samp()] (for dimensions and model information).
#' @param model One of `"Norm"`, `"Temp"`, `"Skew"`.
#' @param observ Integer vector of observation indices.
#' @param cov_par Logical, as in [identification_mcmc()].
#' @param which_save One of `"all"`, `"alternative"`, `"standard"`.
#'
#' @return The output of [identification_mcmc()] for the true values.
#'
#' @seealso [identification_mcmc()]
#' @export
identification_real <- function(obj_for_ident_real, dataset, model_out, model = c("Norm", "Temp", "Skew"), observ, cov_par, which_save = c("all", "alternative", "standard")) {
  model <- match.arg(model)

  data_as_post_samples <- list(model = NA, parameters = NA, transformed_parameters = NA)
  data_as_post_samples$model <- model_out$model

  k <- dim(model_out$model$ydata)[1]
  p <- dim(model_out$model$ydata)[2]
  n <- dim(model_out$model$ydata)[3]
  m <- dim(model_out$parameters$alpha)[3]

  ar <- array(0, dim = c(k, p, 1))
  if (model == "Temp") {
    ar <- array(dataset$ar, dim = c(k, p, 1))
  }
  data_as_post_samples$parameters <- list(
    alpha = array(dataset$alpha, dim = c(k, p, m, 1)),
    delta = array(dataset$delta, dim = c(k, p, 1)),
    sigma = array(dataset$sigma, dim = c(k * p, k * p, 1)),
    psi = array(dataset$psi, dim = c(k, p, n, 1)),
    ar = ar
  )

  psidelta <- array(NA, dim = c(k, p, n, 1))
  mean_skew <- array(NA, dim = c(k, p, n, 1))
  for (iobs in 1:n)
  {
    psidelta[, , iobs, 1] <- c(dataset$psi[, , iobs]) * c(dataset$delta)
    mean_skew[, , iobs, 1] <- dataset$mu[, , iobs] + dataset$delta * sqrt(2 / pi)
  }
  var_skew <- array(NA, dim = c(k * p, k * p, 1))
  var_skew[, , 1] <- dataset$sigma + diag(c(dataset$delta)^2) * (1 - 2 / pi)

  var_marg_time <- array(0, dim = c(k * p, k * p, 1))
  var_cond_ar <- array(0, dim = c(k * p, k * p, 1))
  if (model == "Temp") {
    var_marg_time[, , 1] <- dataset$var_marg_time
    var_cond_ar[, , 1] <- dataset$var_cond_ar
  }
  data_as_post_samples$transformed_parameters <- list(
    xalpha = array(dataset$mu, dim = c(k, p, n, 1)),
    psidelta = psidelta,
    xalpha_psidelta = array(psidelta[, , , 1] + dataset$mu, dim = c(k, p, n, 1)),
    mean_skew = mean_skew,
    var_skew = var_skew,
    delta_mat = array(diag(c(dataset$delta)^2), dim = c(k * p, k * p, 1)), # as saved by mcmc_type7: diag(delta^2)
    var_marg_time = array(var_marg_time, dim = c(k * p, k * p, 1)),
    var_cond_ar = array(var_cond_ar, dim = c(k * p, k * p, 1))
  )

  return(identification_mcmc(obj_for_ident = obj_for_ident_real, model_out = data_as_post_samples, model = model, observ = observ, cov_par = cov_par, which_save = which_save))
}
