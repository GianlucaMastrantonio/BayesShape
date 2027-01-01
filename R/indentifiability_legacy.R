# LEGACY (until 2026-12-16): previous identification. Functions renamed with suffix _legacy.
# The current version is in indentifiability.R.

#' Compute identification parameters for landmark configurations
#'
#' Internal helper used by [obj_for_identification_legacy()] to remove location,
#' rotation, reflection and size from posterior landmark configurations. The
#' primary identification uses selected landmark constraints. An additional
#' all-landmark normalization is also computed.
#'
#' @param obj_to_ident Numeric array of landmark configurations with dimension
#'   `k x p x n x nsim`, where `obj_to_ident[, , i, s]` is the `k x p`
#'   configuration for observation `i` and posterior sample `s`.
#' @param k_loc Integer. Landmark index used to remove location.
#' @param k_rot Integer. Landmark index used to remove rotation and size.
#' @param p_rot Integer. Coordinate index to set to zero by rotation. Must be
#'   either `1` or `2`.
#' @param k_ref Integer. Landmark index used to choose the reflection sign.
#'
#' @return A list with:
#' \describe{
#'   \item{ret_id}{Selected-landmark identification. Contains `loc`, `rot`,
#'   `ref`, `size` and `obj_to_ident`.}
#'   \item{ret_id_alt}{All-landmark normalization. Contains `rot_alt`,
#'   `ref_alt`, `size_alt` and `obj_to_ident_alt`.}
#' }
#'
#' @keywords internal

compute_ident_par_legacy <- function(obj_to_ident, k_loc, k_rot, p_rot, k_ref, remove_loc, remove_rot, remove_ref, remove_size, ref_angle = 0) {
  dims <- dim(obj_to_ident)
  k <- dims[1]
  p <- dims[2]
  n <- dims[3]
  nsim <- dims[4]

  # !loc
  loc <- array(0, dim = c(p, n, nsim))
  for (ip in 1:p)
  {
    for (iobs in 1:n)
    {
      loc[ip, iobs, ] <- obj_to_ident[k_loc, ip, iobs, ]
      if(remove_loc == F)
      {
        loc[ip, iobs, ] <- 0
      }
    }
  }
  locmat <- array(0, dim = c(k, p))
  for (iobs in 1:n)
  {
    for (isim in 1:nsim)
    {
      for (ip in 1:p)
      {
        locmat[, ip] <- loc[ip, iobs, isim]
        
      }
      obj_to_ident[, , iobs, isim] <- obj_to_ident[, , iobs, isim] - locmat
      # obj_to_ident[k_loc, , iobs, isim] <- 0.0
    }
  }
  # ! rot
  p1_rot <- c(1, 2)[-p_rot]
  rot <- array(0, dim = c(n, nsim))
  rmat <- matrix(0, nrow = p, ncol = p)
  for (iobs in 1:n)
  {
    rot[iobs, ] <- atan2(obj_to_ident[k_rot, p_rot, iobs, ], obj_to_ident[k_rot, p1_rot, iobs, ])
    if(remove_rot == F)
    {
      rot[iobs, ] <- 0
    }
    for (isim in 1:nsim)
    {
      rmat[1, 1] <- cos(rot[iobs, isim])
      rmat[1, 2] <- -sin(rot[iobs, isim])
      rmat[2, 1] <- sin(rot[iobs, isim])
      rmat[2, 2] <- cos(rot[iobs, isim])

      obj_to_ident[, , iobs, isim] <- obj_to_ident[, , iobs, isim] %*% rmat
    #  obj_to_ident[k_rot, p_rot, iobs, isim] <- 0.0
    }
  }
  # IDENT 2026-12-07: discrete quadrant for the pi/2 equivalences of delta and ar (Skew/Temp, rotation removed).
  # rot_disc = q, with q = round((rot - ref_angle) / (pi/2)); the canonical baseline angle rot - q*pi/2 lies in
  # (ref_angle - pi/4, ref_angle + pi/4]. ref_angle changes only the labels of the axes (multiples of pi/2).
  rot_disc <- array(0, dim = c(n, nsim))
  if (remove_rot == T) {
    rot_disc[, ] <- round((rot - ref_angle) / (pi / 2))
  }

  # iobs <- 4
  # isim <- 3

  # ! ref
  ref <- array(0, dim = c(n, nsim))
  eimat <- diag(1, p)
  for (iobs in 1:n)
  {
    # ref[iobs, ] <- sign(obj_to_ident[k_ref, p_rot, iobs, ])
    ref[iobs, ] <- ifelse(obj_to_ident[k_ref, p_rot, iobs, ] >= 0, 1, -1)
    if(remove_ref == F)
    {
      ref[iobs, ] <- 1
    }
    for (isim in 1:nsim)
    {
      eimat[p_rot, p_rot] <- ref[iobs, isim]
      obj_to_ident[, , iobs, isim] <- obj_to_ident[, , iobs, isim] %*% eimat
    }
  }


  # ! size
  size <- array(0, dim = c(n, nsim))
  for (iobs in 1:n)
  {
    size[iobs, ] <- obj_to_ident[k_rot, p1_rot, iobs, ]
    if(remove_size == F)
    {
      size[iobs, ] <- 1
    }
    for (isim in 1:nsim)
    {
      if (abs(size[iobs, isim]) < .Machine$double.eps) {
        stop("Size normalization is zero")
      }
      obj_to_ident[, , iobs, isim] <- obj_to_ident[, , iobs, isim] / size[iobs, isim]
      #obj_to_ident[k_rot, p1_rot, iobs, isim] <- 1.0
    }
  }
  # SECTION: ne faccio una in cui le trasformazioni dipendono da tutti i punti
  # ! size alternative
  obj_to_ident_alt <- obj_to_ident
  size_alt <- array(0, dim = c(n, nsim))
  for (iobs in 1:n)
  {
    for (isim in 1:nsim)
    {
      size_alt[iobs, isim] <- sqrt(mean(rowSums(obj_to_ident_alt[, , iobs, isim]^2)))
      if (remove_size == F) {
        size_alt[iobs, isim] <- 1
      }
      obj_to_ident_alt[, , iobs, isim] <- obj_to_ident_alt[, , iobs, isim] / size_alt[iobs, isim]
    }
  }
  # ! ref"
  # ! questa non so che fare, direi di alsciarla così
  ref_alt <- array(0, dim = c(n, nsim))
  eimat_alt <- diag(1, p)
  for (iobs in 1:n)
  {
    ref_alt[iobs, ] <- 1
    if(remove_ref == F)
    {
      ref_alt[iobs, ] <- 1
    }
    for (isim in 1:nsim)
    {
      eimat_alt[p_rot, p_rot] <- ref_alt[iobs, isim]
      #  obj_to_ident_alt[, , iobs, isim] <- obj_to_ident_alt[, , iobs, isim] %*% eimat_alt
    }
  }
  # ! rot
  # p1_rot <- c(1, 2)[-p_rot]
  rot_alt <- array(0, dim = c(n, nsim))
  rmat_alt <- matrix(0, nrow = p, ncol = p)
  for (iobs in 1:n)
  {
    for (isim in 1:nsim)
    {
      all_angles <- atan2(obj_to_ident_alt[, 2, iobs, isim], obj_to_ident_alt[, 1, iobs, isim])
      rot_alt[iobs, isim] <- atan2(mean(sin(all_angles)), mean(cos(all_angles)))
      if(remove_rot == F)
      {
        rot_alt[iobs, isim] <- 0
      }
      rmat_alt[1, 1] <- cos(rot_alt[iobs, isim])
      rmat_alt[1, 2] <- -sin(rot_alt[iobs, isim])
      rmat_alt[2, 1] <- sin(rot_alt[iobs, isim])
      rmat_alt[2, 2] <- cos(rot_alt[iobs, isim])

      obj_to_ident_alt[, , iobs, isim] <- obj_to_ident_alt[, , iobs, isim] %*% rmat_alt
    }
  }
  # !loc
  loc_alt <- array(0, dim = c(p, n, nsim))
  for (ip in 1:p)
  {
    for (iobs in 1:n)
    {
      for (isim in 1:nsim)
      {
        loc_alt[ip, iobs, isim] <- mean(obj_to_ident_alt[, ip, iobs, isim])
        if (remove_loc == F) 
        {
          loc_alt[ip, iobs, isim] <- 0
        }
      }
    }
  }
  locmat_alt <- array(0, dim = c(k, p))
  for (iobs in 1:n)
  {
    for (isim in 1:nsim)
    {
      for (ip in 1:p)
      {
        locmat_alt[, ip] <- loc_alt[ip, iobs, isim]
      }
      obj_to_ident_alt[, , iobs, isim] <- obj_to_ident_alt[, , iobs, isim] - locmat_alt
    }
  }

  ret_id <- list(loc = loc, rot = rot, ref = ref, size = size, obj_to_ident = obj_to_ident, rot_disc = rot_disc) # IDENT 2026-12-07: rot_disc added
  ret_id_alt <- list(loc = loc_alt, rot = rot_alt, ref = ref_alt, size = size_alt, obj_to_ident = obj_to_ident_alt)

  # par <- list(type = type, k_loc = k_loc, k_rot = k_rot, p_rot = p_rot, k_ref = k_ref)

  return(list(ret_id = ret_id, ret_id_alt = ret_id_alt))
}

#' Build identified landmark matrices from posterior samples
#'
#' Constructs identified posterior landmark configurations by removing location,
#' rotation, reflection and size from group-level posterior means. The primary
#' identification uses selected landmarks as constraints. An additional
#' all-landmark normalization is also returned.
#'
#' @param model_out Output object from `mcmc_samp()`. Must contain
#'   `model$ydata`, `model$reg`, `model$covariates`, `model$xcov` and posterior
#'   samples in `parameters$alpha`.
#' @param type Character string specifying the object to identify. Currently
#'   only `"Group_level"` is implemented.
#' @param k_loc Integer. Landmark index used to remove location.
#' @param k_rot Integer. Landmark index used to remove rotation and size.
#' @param p_rot Integer. Coordinate index used for the rotation/size convention.
#'   Must be either `1` or `2`.
#' @param k_ref Integer. Landmark index used to choose the reflection sign.
#'
#' @return A list with:
#' \describe{
#'   \item{ret_id}{Selected-landmark identification. Contains `loc`, `rot`,
#'   `ref`, `size` and `obj_to_ident`.}
#'   \item{ret_id_alt}{All-landmark normalization. Contains `rot_alt`,
#'   `ref_alt`, `size_alt` and `obj_to_ident_alt`.}
#'   \item{par}{List of identification settings.}
#' }
#'
#' @export
obj_for_identification_legacy <- function(model_out, type = c("Group_level", "Ith_Mean", "Xalpha", "XalphaDeltaPsi"), k_loc, k_rot, p_rot, k_ref, remove_loc, remove_rot, remove_ref, remove_size, ref_angle = 0) {
  #
  type <- match.arg(type)
  ks <- c(k_loc, k_rot, k_ref)
  # IDENT 2026-12-07: p_rot = 1 is not handled correctly (rotation angle and reflection axis assume p_rot = 2)
  if (p_rot != 2) {
    stop("p_rot must be equal to 2 (p_rot = 1 is not implemented correctly)")
  }
  if (length(unique(ks)) != length(ks)) {
    stop("k_loc, k_rot,  k_ref  must all be different")
  }

  # model_out <- model_out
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
    # ! trov chi sono i fattori della regressione
    index_factor_and_intercept <- find_index_factor_reg(model_out$model$reg, model_out$model$covariates)

    # calcolo le medie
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
  if (type == "Ith_Mean")
  {
    if(model_mcmc == "Norm")
    {
      obj_to_ident <- model_out$transformed_parameters$xalpha
    }
    if(model_mcmc == "Temp")
    {
      obj_to_ident <- model_out$transformed_parameters$xalpha
    }
    if (model_mcmc == "Skew") {
      obj_to_ident <- model_out$transformed_parameters$mean_skew
    }
  }

  if(type == "Xalpha")
  {
    obj_to_ident <- model_out$transformed_parameters$xalpha
  }
  if (type == "XalphaDeltaPsi") {
    obj_to_ident <- model_out$transformed_parameters$xalpha_psidelta
  }
  
  ret_func <- compute_ident_par_legacy(obj_to_ident = obj_to_ident, k_loc = k_loc, k_rot = k_rot, p_rot = p_rot, k_ref = k_ref, remove_loc = remove_loc, remove_rot = remove_rot, remove_ref = remove_ref, remove_size = remove_size, ref_angle = ref_angle)
  par <- list(type = type, k_loc = k_loc, k_rot = k_rot, p_rot = p_rot, k_ref = k_ref, remove_loc = remove_loc, ref_angle = ref_angle) # IDENT 2026-12-07: remove_loc, ref_angle added

  return(list(ret_id = ret_func$ret_id, ret_id_alt = ret_func$ret_id_alt, par = par, model = model_mcmc))
}

#' Identify true model values using posterior identification settings
#'
#' Applies the same identification constraints used for posterior samples to the
#' true model values stored in a simulated dataset object. This is useful for
#' comparing identified posterior samples with the corresponding identified
#' ground truth.
#'
#' The function reads the identification settings from `identification$par`,
#' builds the true object to identify from `dataset$reg_coef`, and then calls
#' [compute_ident_par_legacy()] to remove location, rotation, reflection and size.
#'
#' @param identification Output from [obj_for_identification_legacy()]. Must contain
#'   `par$type`, `par$k_loc`, `par$k_rot`, `par$p_rot` and `par$k_ref`.
#' @param dataset Simulated dataset object, typically one element of
#'   `create_datasets(...)$models`. Must contain `reg`, `covariates` and
#'   `reg_coef`.
#'
#' @return A list with:
#' \describe{
#'   \item{ret_id}{Selected-landmark identification of the true values.
#'   Contains `loc`, `rot`, `ref`, `size` and `obj_to_ident`.}
#'   \item{ret_id_alt}{All-landmark normalization of the true values. Contains
#'   `rot_alt`, `ref_alt`, `size_alt` and `obj_to_ident_alt`.}
#'   \item{par}{List of identification settings used.}
#' }
#'
#' @export
obj_for_identification_real_par_legacy <- function(identification, dataset, remove_loc, remove_rot, remove_ref, remove_size) {
  type <- identification$par$type
  k_loc <- identification$par$k_loc
  k_rot <- identification$par$k_rot
  p_rot <- identification$par$p_rot
  k_ref <- identification$par$k_ref
  ref_angle <- if (is.null(identification$par$ref_angle)) 0 else identification$par$ref_angle # IDENT 2026-12-07

  k <- dim(dataset$U)[1]
  p <- dim(dataset$U)[2]
  n <- dim(dataset$U)[3]


  nsim <- 1
    model_mcmc = identification$model
  obj_to_ident <- array(NA, dim = c(k, p, n, nsim))
  if (type == "Group_level") {
    # ! trov chi sono i fattori della regressione
    index_factor_and_intercept <- find_index_factor_reg(dataset$reg, dataset$covariates)

    # calcolo le medie
    xcov <- model.matrix(dataset$reg, data = dataset$covariates)
    alpha_out <- dataset$reg_coef
    for (ik in 1:k)
    {
      for (ip in 1:p)
      {
        for (iobs in 1:n)
        {
          for (isim in 1:nsim)
          {
            obj_to_ident[ik, ip, iobs, 1] <- sum(alpha_out[ik, ip, index_factor_and_intercept] * xcov[iobs, index_factor_and_intercept])
          }
        }
      }
    }
  }
  if (type == "Ith_Mean") {
    xcov <- model.matrix(dataset$reg, data = dataset$covariates)
    alpha_out <- dataset$reg_coef
    xalpha <- array(NA, dim = c(k, p, n, nsim))

    for (ik in 1:k)
    {
      for (ip in 1:p)
      {
        for (iobs in 1:n)
        {
          for (isim in 1:nsim)
          {
            xalpha[ik, ip, iobs, 1] <- sum(alpha_out[ik, ip, ] * xcov[iobs, ])
          }
        }
      }
    }
    if (model_mcmc == "Norm") {
      obj_to_ident <- xalpha
    }
    if (model_mcmc == "Temp") {
      obj_to_ident <- xalpha
    }
    if (model_mcmc == "Skew") {
      for (ik in 1:k)
      {
        for (ip in 1:p)
        {
          for (iobs in 1:n)
          {
            for (isim in 1:nsim)
            {
              obj_to_ident[ik, ip, iobs, 1] <- xalpha[ik,ip,iobs,1] + dataset$delta[ik,ip]*sqrt(2/pi)
            }
          }
        }
      }
       
    }
  }

  if (type == "Xalpha") {
    xcov <- model.matrix(dataset$reg, data = dataset$covariates)
    alpha_out <- dataset$reg_coef
    xalpha <- array(NA, dim = c(k, p, n, nsim))
    #obj_to_ident <- model_out$transformed_parameters$xalpha
    for (ik in 1:k)
    {
      for (ip in 1:p)
      {
        for (iobs in 1:n)
        {
          for (isim in 1:nsim)
          {
            obj_to_ident[ik, ip, iobs, 1] <- sum(alpha_out[ik, ip, ] * xcov[iobs, ])
          }
        }
      }
    }
  }
  if (type == "XalphaDeltaPsi") {
    xcov <- model.matrix(dataset$reg, data = dataset$covariates)
    alpha_out <- dataset$reg_coef
    xalpha <- array(NA, dim = c(k, p, n, nsim))
    for (ik in 1:k)
    {
      for (ip in 1:p)
      {
        for (iobs in 1:n)
        {
          for (isim in 1:nsim)
          {
            obj_to_ident[ik, ip, iobs, 1] <- sum(alpha_out[ik, ip, ] * xcov[iobs, ]) + dataset$delta[ik,ip]*dataset$psi[ik,ip,iobs]
          }
        }
      }
    }
  
  }
  ret_func <- compute_ident_par_legacy(obj_to_ident = obj_to_ident, k_loc = k_loc, k_rot = k_rot, p_rot = p_rot, k_ref = k_ref, remove_loc = remove_loc, remove_rot = remove_rot, remove_ref = remove_ref, remove_size = remove_size, ref_angle = ref_angle)
  par <- list(type = type, k_loc = k_loc, k_rot = k_rot, p_rot = p_rot, k_ref = k_ref, remove_loc = remove_loc, ref_angle = ref_angle) # IDENT 2026-12-07: remove_loc, ref_angle added
  return(list(ret_id = ret_func$ret_id, ret_id_alt = ret_func$ret_id_alt, par = par))
}





######

#' Identify posterior MCMC samples
#'
#' Applies the identification transformations stored in `obj_for_ident` to
#' posterior MCMC samples and derived posterior quantities. The function can
#' identify either mean/parameter-type quantities or covariance/variance-type
#' quantities, depending on `cov_par`.
#'
#' @param obj_for_ident Output from [obj_for_identification_legacy()]. Must contain
#'   `ret_id` and `ret_id_alt` with location, rotation, reflection and size
#'   identification parameters.
#' @param model_out Output from [mcmc_samp()]. Must contain posterior samples in
#'   `parameters` and derived samples in `transformed_parameters`.
#' @param model Character string specifying the fitted model. One of `"Norm"`,
#'   `"Temp"` or `"Skew"`.
#' @param observ Integer vector of observation indices to identify. Output
#'   arrays use `length(observ)` as their observation dimension.
#' @param cov_par Logical. If `FALSE`, identifies parameter and mean-type
#'   quantities such as `alpha`, `delta`, `xalpha`, `mean_norm`, `psidelta`,
#'   `xalpha_psidelta`, `cond_mean_temp` and `mean_skew`. If `TRUE`, identifies
#'   covariance or variance-type quantities such as `sigma`, `var_norm` and
#'   `var_skew`.
#' @param which_save Character string specifying which identification output to
#'   return. One of:
#'   \describe{
#'     \item{`"all"`}{Return both selected-landmark and alternative
#'     identification outputs.}
#'     \item{`"standard"`}{Return only the selected-landmark identification in
#'     `ret_id`; `ret_id_alt` is returned as `NULL`.}
#'     \item{`"alternative"`}{Return only the alternative all-landmark
#'     identification in `ret_id_alt`; `ret_id` is returned as `NULL`.}
#'   }
#'
#' @return A list with:
#' \describe{
#'   \item{cov_par}{The value of the input argument `cov_par`.}
#'   \item{h_set}{Final internal counter value after processing `observ`.}
#'   \item{ret_id}{Identified posterior quantities under the selected-landmark
#'   identification, or `NULL` when `which_save = "alternative"`. Entries not
#'   relevant for the selected `model` and `cov_par` are returned as `NULL`.}
#'   \item{ret_id_alt}{Identified posterior quantities under the alternative
#'   all-landmark identification, or `NULL` when `which_save = "standard"`.
#'   Entries not relevant for the selected `model` and `cov_par` are returned as
#'   `NULL`.}
#' }
#'
#' @details
#' For `cov_par = FALSE`, returned arrays generally have observation dimension
#' `length(observ)` and posterior sample dimension `nsim`. For example,
#' `xalpha_id` has dimension `k x p x length(observ) x nsim`, while `alpha_id`
#' has dimension `k x p x m x length(observ) x nsim`.
#'
#' For `cov_par = TRUE`, square matrix quantities have dimension
#' `(k * p) x (k * p) x length(observ) x nsim`.
#'
#' @export
identification_mcmc_legacy <- function(obj_for_ident, model_out, model = c("Norm", "Temp", "Skew"), observ, cov_par, which_save = c("all", "alternative", "standard"), approx_dec = 13) {
  model <- match.arg(model)
  which_save <- match.arg(which_save)

  k <- dim(model_out$model$ydata)[1]
  p <- dim(model_out$model$ydata)[2]
  n <- dim(model_out$model$ydata)[3]
  m <- dim(model_out$parameters$alpha)[3]
  nsim <- dim(model_out$parameters$alpha)[4]
  n <- length(observ)

  set_drop <- T
  if (nsim == 1) {
    set_drop <- F
  }

  if (cov_par == F) {
    alpha_id <- array(NA, dim = c(k, p, m, n, nsim))
    alpha_id_alt <- alpha_id

    xalpha_id <- array(NA, dim = c(k, p, n, nsim))
    xalpha_id_alt <- xalpha_id

    psidelta_id <- array(NA, dim = c(k, p, n, nsim))
    psidelta_id_alt <- psidelta_id

    xalpha_psidelta_id <- array(NA, dim = c(k, p, n, nsim))
    xalpha_psidelta_id_alt <- xalpha_psidelta_id

    # cond_mean_temp_id <- array(NA, dim = c(k, p, n, nsim))
    # cond_mean_temp_id_alt <- cond_mean_temp_id

    # mean_norm_id <- array(NA, dim = c(k, p, n, nsim))
    # mean_norm_id_alt <- mean_norm_id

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

    # IDENT 2026-12-07: delta and ar with the discrete (pi/2) canonicalisation, added to delta_id and ar_id
    delta_disc_id <- array(NA, dim = c(k, p, n, nsim))
    delta_disc_id_alt <- delta_disc_id
    ar_disc_id <- array(NA, dim = c(k, p, n, nsim))
    ar_disc_id_alt <- ar_disc_id

    sigma_id <- NULL
    sigma_id_alt <- NULL

    # var_norm_id <- NULL
    # var_norm_id_alt <- NULL

    var_skew_id <- NULL
    var_skew_id_alt <- NULL

    delta_mat_id <- NULL
    delta_mat_id_alt <- NULL

    var_marg_time_id <- NULL
    var_marg_time_id_alt <- NULL

    var_cond_ar_id <- NULL
    var_cond_ar_id_alt <- NULL

    # " da controllare e sistemare"
    # var_ar_id <- NULL
    # var_ar_id_alt <- NULL
  } else {
    sigma_id <- array(NA, dim = c(k * p, k * p, n, nsim))
    sigma_id_alt <- sigma_id

    # var_norm_id <- array(NA, dim = c(k * p, k * p, n, nsim))
    # var_norm_id_alt <- var_norm_id

    var_skew_id <- array(NA, dim = c(k * p, k * p, n, nsim))
    var_skew_id_alt <- var_skew_id

    var_marg_time_id <- array(NA, dim = c(k * p, k * p, n, nsim))
    var_marg_time_id_alt <- var_marg_time_id

    var_cond_ar_id <- array(NA, dim = c(k * p, k * p, n, nsim))
    var_cond_ar_id_alt <- var_cond_ar_id

    delta_mat_id <- array(NA, dim = c(k * p, k * p, n, nsim))
    delta_mat_id_alt <- delta_mat_id

    # " da controllare e sistemare"
    # var_ar_id <- model_out$transformed_parameters$var_ar
    # var_ar_id_alt <- model_out$transformed_parameters$var_ar


    alpha_id <- NULL
    alpha_id_alt <- NULL

    xalpha_id <- NULL
    xalpha_id_alt <- NULL

    psidelta_id <- NULL
    psidelta_id_alt <- NULL

    xalpha_psidelta_id <- NULL
    xalpha_psidelta_id_alt <- NULL

    # cond_mean_temp_id <- NULL
    # cond_mean_temp_id_alt <- NULL

    # mean_norm_id <- NULL
    # mean_norm_id_alt <- NULL

    mean_skew_id <- NULL
    mean_skew_id_alt <- NULL

    delta_id <- NULL
    delta_id_alt <- NULL

    delta_norm_id <- NULL
    delta_norm_id_alt <- NULL

    delta_disc_id <- NULL # IDENT 2026-12-07
    delta_disc_id_alt <- NULL
    ar_disc_id <- NULL
    ar_disc_id_alt <- NULL

    ar_id <- NULL
    ar_id_alt <- NULL

    ar_mean_id <- NULL
    ar_mean_id_alt <- NULL
  }


  h_set <- 1
  for (iobs in observ)
  {
    if ((iobs %% 1) == 0) {
      print(iobs)
    }

    if (cov_par == F) {
      # alpha
      # all'intercetta gli levo anche la posizione


      par <- model_out$parameters$alpha[, , 1, ]
      dim(par) <- c(k, p, nsim)
      ret <- identify_k_times_p_obj_legacy(par, ident = obj_for_ident, iobs = iobs, k = k, p = p, nsim = nsim, rm_loc = T)
      alpha_id[, , 1, h_set, ] <- round(ret$par, approx_dec)
      alpha_id_alt[, , 1, h_set, ] <- round(ret$par_alt, approx_dec)


      if (m > 1) {
        for (im in 2:m)
        {
          par <- model_out$parameters$alpha[, , im, ]
          dim(par) <- c(k, p, nsim)
          ret <- identify_k_times_p_obj_legacy(par, ident = obj_for_ident, iobs = iobs, k = k, p = p, nsim = nsim, rm_loc = F)
          alpha_id[, , im, h_set, ] <- round(ret$par, approx_dec)
          alpha_id_alt[, , im, h_set, ] <- round(ret$par_alt, approx_dec)
        }
      }


      # xalpha
      par <- model_out$transformed_parameters$xalpha[, , iobs, ]
      dim(par) <- c(k, p, nsim)
      ret <- identify_k_times_p_obj_legacy(par, ident = obj_for_ident, iobs = iobs, k = k, p = p, nsim = nsim, rm_loc = T)
      xalpha_id[, , h_set, ] <- round(ret$par, approx_dec)
      xalpha_id_alt[, , h_set, ] <- round(ret$par_alt, approx_dec)

      # delta: diagonal loading along its own latent axes, not a configuration.
      # Only the scale (and, for Skew, the sign of axis 2 under reflection) is removed.
      # delta_norm: per-landmark norm, invariant also to the orientation of the latent axes
      for (isim in 1:nsim)
      {
        delta_s <- model_out$parameters$delta[, , isim] / obj_for_ident$ret_id$size[iobs, isim]
        if (model == "Skew") {
          delta_s[, 2] <- delta_s[, 2] * obj_for_ident$ret_id$ref[iobs, isim]
        }
        delta_id[, , h_set, isim] <- round(delta_s, approx_dec)
        delta_id_alt[, , h_set, isim] <- round(delta_s / obj_for_ident$ret_id_alt$size[iobs, isim], approx_dec)
        delta_norm_id[, h_set, isim] <- round(sqrt(rowSums(delta_s^2)), approx_dec)
        delta_norm_id_alt[, h_set, isim] <- round(sqrt(rowSums(delta_s^2)) / obj_for_ident$ret_id_alt$size[iobs, isim], approx_dec)

        # IDENT 2026-12-07: delta_disc. Rotation by q*pi/2 (q = rot_disc), a signed permutation of the axes.
        # Skew (and Norm): delta %*% R_q %*% diag(1, ref) / size, invariant to the pi/2 rotations and to reflection.
        # Temp: |delta| %*% |R_q| / size (only the permutation of the axes; the sign is folded).
        q_disc <- obj_for_ident$ret_id$rot_disc[iobs, isim]
        rmat_q <- round(matrix(c(cos(q_disc * pi / 2), sin(q_disc * pi / 2), -sin(q_disc * pi / 2), cos(q_disc * pi / 2)), nrow = p))
        if (model == "Temp") {
          delta_q <- (model_out$parameters$delta[, , isim] %*% abs(rmat_q)) / obj_for_ident$ret_id$size[iobs, isim]
        } else {
          delta_q <- (model_out$parameters$delta[, , isim] %*% rmat_q %*% diag(c(1, obj_for_ident$ret_id$ref[iobs, isim]))) / obj_for_ident$ret_id$size[iobs, isim]
        }
        delta_disc_id[, , h_set, isim] <- round(delta_q, approx_dec)
        delta_disc_id_alt[, , h_set, isim] <- round(delta_q / obj_for_ident$ret_id_alt$size[iobs, isim], approx_dec)
      }

      # mean_norm
      # par <- model_out$transformed_parameters$mean_norm[, , iobs, ]
      # ret <- identify_k_times_p_obj_legacy(par, ident = obj_for_ident, iobs = iobs, k = k, p = p, nsim = nsim, rm_loc = F)
      # mean_norm_id[, , h_set, ] <- ret$par
      # mean_norm_id_alt[, , h_set, ] <- ret$par_alt
    }

    if (cov_par == T) {
      par <- model_out$parameters$sigma
      dim(par) <- c(k * p, k * p, nsim)
      ret <- identify_square_obj_legacy(par, ident = obj_for_ident, iobs = iobs, k = k, p = p, dim_mat = k * p, nsim = nsim)
      sigma_id[, , h_set, ] <- round(ret$par, approx_dec)
      sigma_id_alt[, , h_set, ] <- round(ret$par_alt, approx_dec)
    }


    if ((model == "Temp") || (model == "Skew")) {
      if (cov_par == F) {
        # psidelta_id
        par <- model_out$transformed_parameters$psidelta[, , iobs, ]
        dim(par) <- c(k, p, nsim)
        ret <- identify_k_times_p_obj_legacy(par, ident = obj_for_ident, iobs = iobs, k = k, p = p, nsim = nsim, rm_loc = F)
        psidelta_id[, , h_set, ] <- round(ret$par, approx_dec)
        psidelta_id_alt[, , h_set, ] <- round(ret$par_alt, approx_dec)

        # xalpha_psidelta_id
        par <- model_out$transformed_parameters$xalpha_psidelta[, , iobs, ]
        dim(par) <- c(k, p, nsim)
        ret <- identify_k_times_p_obj_legacy(par, ident = obj_for_ident, iobs = iobs, k = k, p = p, nsim = nsim, rm_loc = T)
        xalpha_psidelta_id[, , h_set, ] <- round(ret$par, approx_dec)
        xalpha_psidelta_id_alt[, , h_set, ] <- round(ret$par_alt, approx_dec)
      }
    }

    if (model == "Temp") {
      #
      if (cov_par == F) {
         # ar
        # par <- model_out$parameters$ar[, , iobs, ]
        # ret <- identify_k_times_p_obj_legacy(par, ident = obj_for_ident, iobs = iobs, k = k, p = p, nsim = nsim, rm_loc = F)
         # ! da controllare  ma a me sembra che questo apraemtro sia empre identificabile
         ar_id[, ,   ] <- model_out$parameters$ar[, ,   ]
         ar_id_alt[, ,   ] <- model_out$parameters$ar[, ,   ]
         # ar_mean: per-landmark mean over the two axes, invariant also to the orientation of the latent axes
         ar_mean_id[, ] <- (model_out$parameters$ar[, 1, ] + model_out$parameters$ar[, 2, ]) / 2
         ar_mean_id_alt[, ] <- ar_mean_id
         # IDENT 2026-12-07: ar_disc, ar %*% |R_q| (permutation of the axes for rotations by odd multiples of pi/2)
         for (isim in 1:nsim)
         {
           q_disc <- obj_for_ident$ret_id$rot_disc[iobs, isim]
           rmat_q <- round(matrix(c(cos(q_disc * pi / 2), sin(q_disc * pi / 2), -sin(q_disc * pi / 2), cos(q_disc * pi / 2)), nrow = p))
           ar_disc_id[, , h_set, isim] <- model_out$parameters$ar[, , isim] %*% abs(rmat_q)
           ar_disc_id_alt[, , h_set, isim] <- ar_disc_id[, , h_set, isim]
         }
      }
    }
    if (model == "Skew") {
      #
      if (cov_par == F) {
        # mean_skew
        par <- model_out$transformed_parameters$mean_skew[, , iobs, ]
        dim(par) <- c(k, p, nsim)
        ret <- identify_k_times_p_obj_legacy(par, ident = obj_for_ident, iobs = iobs, k = k, p = p, nsim = nsim, rm_loc = T)
        mean_skew_id[, , h_set, ] <- round(ret$par, approx_dec)
        mean_skew_id_alt[, , h_set, ] <- round(ret$par_alt, approx_dec)
      }

      if (cov_par == T) 
      {
        par <- model_out$transformed_parameters$var_skew
        dim(par) <- c(k * p, k * p, nsim)
        ret <- identify_square_obj_legacy(par, ident = obj_for_ident, iobs = iobs, k = k, p = p, dim_mat = k * p, nsim = nsim)
        var_skew_id[, , h_set, ] <- round(ret$par, approx_dec)
        var_skew_id_alt[, , h_set, ] <- round(ret$par_alt, approx_dec)
        #
        # identify_diagonal_obj_legacy(par, ident, iobs, k, p, nsim)
        par <- model_out$transformed_parameters$delta_mat
        dim(par) <- c(k * p, k * p, nsim)
        ret <- identify_square_obj_legacy(par, ident = obj_for_ident, iobs = iobs, k = k, p = p, dim_mat = k * p, nsim = nsim)
        delta_mat_id[, , h_set, ] <- round(ret$par, approx_dec)
        delta_mat_id_alt[, , h_set, ] <- round(ret$par_alt, approx_dec)
      }
    }

    if(model == "Temp")
    {
      if(cov_par ==T)
      {
        par <- model_out$transformed_parameters$var_marg_time
        dim(par) <- c(k * p, k * p, nsim)
        ret <- identify_square_obj_legacy(par, ident = obj_for_ident, iobs = iobs, k = k, p = p, dim_mat = k * p, nsim = nsim)
        var_marg_time_id[, , h_set, ] <- round(ret$par, approx_dec)
        var_marg_time_id_alt[, , h_set, ] <- round(ret$par_alt, approx_dec)

        par <- model_out$transformed_parameters$var_cond_ar
        dim(par) <- c(k * p, k * p, nsim)
        ret <- identify_square_obj_legacy(par, ident = obj_for_ident, iobs = iobs, k = k, p = p, dim_mat = k * p, nsim = nsim)
        var_cond_ar_id[, , h_set, ] <- round(ret$par, approx_dec)
        var_cond_ar_id_alt[, , h_set, ] <- round(ret$par_alt, approx_dec)

        par <- model_out$transformed_parameters$delta_mat
        dim(par) <- c(k * p, k * p, nsim)
        ret <- identify_square_obj_legacy(par, ident = obj_for_ident, iobs = iobs, k = k, p = p, dim_mat = k * p, nsim = nsim)
        delta_mat_id[, , h_set, ] <- round(ret$par, approx_dec)
        delta_mat_id_alt[, , h_set, ] <- round(ret$par_alt, approx_dec)
      }
      if(cov_par == F)
      {

      }
    }

    if (model == "Norm") {
      if (cov_par == T) {
        # par <- model_out$transformed_parameters$var_norm
        # ret <- identify_square_obj_legacy(par, ident = obj_for_ident, iobs = iobs, k = k, p = p, dim_mat = k * p, nsim = nsim)
        # var_norm_id[, , h_set, ] <- ret$par
        # var_norm_id_alt[, , h_set, ] <- ret$par_alt
      }
    }
    h_set <- h_set + 1
  }

  # IDENT 2026-12-07: covariance contrasts.
  # When location is removed, Sigma is identified only up to Sigma + (I_p x 1_k) A (I_p x 1_k)'
  # (independent random translations), so the centroid component is not identified.
  # Identified version: L Sigma_id L', with L = I_p x (I_k - 1_k e_kloc') for the standard identification
  # (differences from landmark k_loc) and L = I_p x (I_k - 1_k 1_k'/k) for the alternative one (centring).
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
    sigma_contr_id <- contrast_square_obj_legacy(sigma_id, l_contr, approx_dec)
    sigma_contr_id_alt <- contrast_square_obj_legacy(sigma_id_alt, l_contr_alt, approx_dec)
    if ((model == "Temp") || (model == "Skew")) {
      var_skew_contr_id <- contrast_square_obj_legacy(var_skew_id, l_contr, approx_dec)
      var_skew_contr_id_alt <- contrast_square_obj_legacy(var_skew_id_alt, l_contr_alt, approx_dec)
    }
    if (model == "Temp") {
      var_marg_time_contr_id <- contrast_square_obj_legacy(var_marg_time_id, l_contr, approx_dec)
      var_marg_time_contr_id_alt <- contrast_square_obj_legacy(var_marg_time_id_alt, l_contr_alt, approx_dec)
      var_cond_ar_contr_id <- contrast_square_obj_legacy(var_cond_ar_id, l_contr, approx_dec)
      var_cond_ar_contr_id_alt <- contrast_square_obj_legacy(var_cond_ar_id_alt, l_contr_alt, approx_dec)
    }
  }

  ret_id <- list(
    alpha_id = alpha_id,
    xalpha_id = xalpha_id,
    psidelta_id = psidelta_id,
    xalpha_psidelta_id = xalpha_psidelta_id,
    # cond_mean_temp_id = cond_mean_temp_id,
    # mean_norm_id = mean_norm_id,
    mean_skew_id = mean_skew_id,
    delta_id = delta_id,
    delta_norm_id = delta_norm_id,
    sigma_id = sigma_id,
    delta_mat_id = delta_mat_id,
    # var_ar_id = var_ar_id,
    # var_norm_id = var_norm_id,
    var_skew_id = var_skew_id,
    var_marg_time_id = var_marg_time_id,
    var_cond_ar_id = var_cond_ar_id,
    sigma_contr_id = sigma_contr_id, # IDENT 2026-12-07
    var_skew_contr_id = var_skew_contr_id, # IDENT 2026-12-07
    var_marg_time_contr_id = var_marg_time_contr_id, # IDENT 2026-12-07
    var_cond_ar_contr_id = var_cond_ar_contr_id, # IDENT 2026-12-07
    ar_id = ar_id,
    ar_mean_id = ar_mean_id,
    delta_disc_id = delta_disc_id, # IDENT 2026-12-07
    ar_disc_id = ar_disc_id # IDENT 2026-12-07
  )
  ret_id_alt <- list(
    alpha_id = alpha_id_alt,
    xalpha_id = xalpha_id_alt,
    psidelta_id = psidelta_id_alt,
    xalpha_psidelta_id = xalpha_psidelta_id_alt,
    #  cond_mean_temp_id = cond_mean_temp_id_alt,
    # mean_norm_id = mean_norm_id_alt,
    mean_skew_id = mean_skew_id_alt,
    delta_id = delta_id_alt,
    delta_norm_id = delta_norm_id_alt,
    sigma_id = sigma_id_alt,
    delta_mat_id = delta_mat_id_alt,
    #  var_ar_id = var_ar_id_alt,
    #  var_norm_id = var_norm_id_alt,
    var_skew_id = var_skew_id_alt,
    var_marg_time_id = var_marg_time_id_alt,
    var_cond_ar_id = var_cond_ar_id_alt,
    sigma_contr_id = sigma_contr_id_alt, # IDENT 2026-12-07
    var_skew_contr_id = var_skew_contr_id_alt, # IDENT 2026-12-07
    var_marg_time_contr_id = var_marg_time_contr_id_alt, # IDENT 2026-12-07
    var_cond_ar_contr_id = var_cond_ar_contr_id_alt, # IDENT 2026-12-07
    ar_id = ar_id_alt,
    ar_mean_id = ar_mean_id_alt,
    delta_disc_id = delta_disc_id_alt, # IDENT 2026-12-07
    ar_disc_id = ar_disc_id_alt # IDENT 2026-12-07
  )

  if (which_save == "all") {
    return(list(observ= observ, cov_par = cov_par, h_set = h_set, ret_id = ret_id, ret_id_alt = ret_id_alt))
  }
  if (which_save == "alternative") {
    return(list(observ = observ, cov_par = cov_par, h_set = h_set, ret_id = NULL, ret_id_alt = ret_id_alt))
  }
  if (which_save == "standard") {
    return(list(observ = observ, cov_par = cov_par, h_set = h_set, ret_id = ret_id, ret_id_alt = NULL))
  }
}


# IDENT 2026-12-07: L par L' for every observation and posterior sample (covariance contrasts)
contrast_square_obj_legacy <- function(par, l_contr, approx_dec) {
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

#' Identify a `k x p` posterior object
#'
#' Internal helper used by [identification_mcmc_legacy()] to apply location, rotation,
#' reflection and size identification to posterior samples represented as
#' `k x p x nsim` arrays.
#'
#' @param par Numeric array with dimension `k x p x nsim`.
#' @param ident Identification object returned by `obj_for_identification_legacy()`.
#' @param iobs Integer. Observation index.
#' @param k Integer. Number of landmarks.
#' @param p Integer. Number of coordinates.
#' @param nsim Integer. Number of posterior samples.
#' @param rm_loc Logical. If `TRUE`, remove the identified location shift.
#'
#' @return A list with `par` and `par_alt`, the identified versions under the
#'   selected-landmark and alternative identifications.
#'
#' @keywords internal
identify_k_times_p_obj_legacy <- function(par, ident, iobs, k, p, nsim, rm_loc = T) {
  # questa è per tutti quei parametri che quando li srotoli, pososno essere scrivvi come un vettore
  # loc_mat <- matrix(0, nrow = k, ncol = p)

  par_alt <- par
  for (isim in 1:nsim)
  {
    if (rm_loc == T) {
      for (ip in 1:p)
      {
        par[, ip, isim] <- par[, ip, isim] - ident$ret_id$loc[ip, iobs, isim]
      }
    }
    rmat <- matrix(0, nrow = p, ncol = p)
    theta <- ident$ret_id$rot[iobs, isim]
    rmat[1, 1] <- cos(theta)
    rmat[1, 2] <- -sin(theta)
    rmat[2, 1] <- sin(theta)
    rmat[2, 2] <- cos(theta)

    par[, , isim] <- par[, , isim] %*% rmat

    eimat <- diag(1, 2)
    eimat[2, 2] <- ident$ret_id$ref[iobs, isim]
    par[, , isim] <- par[, , isim] %*% eimat

    par[, , isim] <- par[, , isim] / ident$ret_id$size[iobs, isim]

    par_alt[, , isim] <- par[, , isim]

    par_alt[, , isim] <- par_alt[, , isim] / ident$ret_id_alt$size[iobs, isim]

    eimat_alt <- diag(1, 2)
    eimat_alt[2, 2] <- ident$ret_id_alt$ref[iobs, isim]
    par_alt[, , isim] <- par_alt[, , isim] %*% eimat_alt

    rmat_alt <- matrix(0, nrow = p, ncol = p)
    theta_alt <- ident$ret_id_alt$rot[iobs, isim]
    rmat_alt[1, 1] <- cos(theta_alt)
    rmat_alt[1, 2] <- -sin(theta_alt)
    rmat_alt[2, 1] <- sin(theta_alt)
    rmat_alt[2, 2] <- cos(theta_alt)

    par_alt[, , isim] <- par_alt[, , isim] %*% rmat_alt

    if (rm_loc == T) {
      for (ip in 1:p)
      {
        par_alt[, ip, isim] <- par_alt[, ip, isim] - ident$ret_id_alt$loc[ip, iobs, isim]
      }
    }
  }
  return(list(par = par, par_alt = par_alt))
}


#' Identify a vectorized diagonal posterior object
#'
#' Internal helper used by [identification_mcmc_legacy()] for parameters that are stored
#' as vectorized `k x p` objects, such as diagonal loadings. The input is treated
#' as a `k * p` vector for each posterior sample.
#'
#' @param par Numeric matrix with dimension `(k * p) x nsim`.
#' @param ident Identification object returned by `obj_for_identification_legacy()`.
#' @param iobs Integer. Observation index.
#' @param k Integer. Number of landmarks.
#' @param p Integer. Number of coordinates.
#' @param nsim Integer. Number of posterior samples.
#'
#' @return A list with `par` and `par_alt`, the identified versions under the
#'   selected-landmark and alternative identifications.
#'
#' @keywords internal
identify_diagonal_obj_legacy <- function(par, ident, iobs, k, p, nsim) {
  # loc_mat <- matrix(0, nrow = k, ncol = p)

  par_alt <- par
  for (isim in 1:nsim)
  {
    # if (rm_loc == T) {
    #  for (ip in 1:p)
    #  {
    #    par[, ip, isim] <- par[, ip, isim] - ident$ret_id$loc[ip, iobs, isim]
    #  }
    # }
    rmat <- matrix(0, nrow = p, ncol = p)
    theta <- ident$ret_id$rot[iobs, isim]
    rmat[1, 1] <- cos(theta)
    rmat[1, 2] <- -sin(theta)
    rmat[2, 1] <- sin(theta)
    rmat[2, 2] <- cos(theta)

    rmat_k <- kronecker(rmat, diag(k))
    
    par[, ,isim] <- t(rmat_k) %*% par[, ,isim ]

    eimat <- diag(1, 2)
    eimat[2, 2] <- ident$ret_id$ref[iobs, isim]
    eimat_k <- kronecker(eimat, diag(k))
    par[, , isim] <- eimat_k %*% par[, , isim ]

    par[, , isim] <- par[, , isim ] / ident$ret_id$size[iobs, isim]

    par_alt[, ,isim] <- par[, ,isim ]

    par_alt[, , isim] <- par_alt[,, isim ] / ident$ret_id_alt$size[iobs, isim]

    eimat_alt <- diag(1, 2)
    eimat_alt[2, 2] <- ident$ret_id_alt$ref[iobs, isim]
    eimat_alt_k <- kronecker(eimat_alt, diag(k))
    par_alt[, , isim] <- eimat_alt_k %*% par_alt[, , isim ]

    rmat_alt <- matrix(0, nrow = p, ncol = p)
    theta_alt <- ident$ret_id_alt$rot[iobs, isim]
    rmat_alt[1, 1] <- cos(theta_alt)
    rmat_alt[1, 2] <- -sin(theta_alt)
    rmat_alt[2, 1] <- sin(theta_alt)
    rmat_alt[2, 2] <- cos(theta_alt)
    rmat_alt_k <- kronecker(rmat_alt, diag(k))

    par_alt[, , isim] <- t(rmat_alt_k) %*% par_alt[, , isim ]

    # if (rm_loc == T) {
    #  for (ip in 1:p)
    #  {
    #    par_alt[, ip, isim] <- par_alt[, ip, isim] - ident$ret_id_alt$loc_alt[ip, iobs, isim]
    #  }
    # }
  }
  return(list(par = par, par_alt = par_alt))
}

identify_diagonal_obj_wrong_legacy <- function(par, ident, iobs, k, p, nsim) {
  # questo è per delta e forse ar parameter è per tutti quei parametri che quando li srotoli, pososno essere scrivvi come un a matrice diagonale
  # loc_mat <- matrix(0, nrow = k, ncol = p)

  par_alt <- par
  for (isim in 1:nsim)
  {
    # if (rm_loc == T) {
    #  for (ip in 1:p)
    #  {
    #    par[, ip, isim] <- par[, ip, isim] - ident$ret_id$loc[ip, iobs, isim]
    #  }
    # }
    rmat <- matrix(0, nrow = p, ncol = p)
    theta <- ident$ret_id$rot[iobs, isim]
    rmat[1, 1] <- cos(theta)
    rmat[1, 2] <- -sin(theta)
    rmat[2, 1] <- sin(theta)
    rmat[2, 2] <- cos(theta)

    rmat_k <- kronecker(rmat, diag(k))
    par[, isim] <- t(rmat_k) %*% par[, isim, drop = F]

    eimat <- diag(1, 2)
    eimat[2, 2] <- ident$ret_id$ref[iobs, isim]
    eimat_k <- kronecker(eimat, diag(k))
    par[, isim] <- eimat_k %*% par[, isim, drop = F]

    par[, isim] <- par[, isim] / ident$ret_id$size[iobs, isim]

    par_alt[, isim] <- par[, isim, drop = F]

    par_alt[, isim] <- par_alt[, isim, drop = F] / ident$ret_id_alt$size[iobs, isim]

    eimat_alt <- diag(1, 2)
    eimat_alt[2, 2] <- ident$ret_id_alt$ref[iobs, isim]
    eimat_alt_k <- kronecker(eimat_alt, diag(k))
    par_alt[, isim] <- eimat_alt_k %*% par_alt[, isim, drop = F]

    rmat_alt <- matrix(0, nrow = p, ncol = p)
    theta_alt <- ident$ret_id_alt$rot[iobs, isim]
    rmat_alt[1, 1] <- cos(theta_alt)
    rmat_alt[1, 2] <- -sin(theta_alt)
    rmat_alt[2, 1] <- sin(theta_alt)
    rmat_alt[2, 2] <- cos(theta_alt)
    rmat_alt_k <- kronecker(rmat_alt, diag(k))

    par_alt[, isim] <- t(rmat_alt_k) %*% par_alt[, isim, drop = F]

    # if (rm_loc == T) {
    #  for (ip in 1:p)
    #  {
    #    par_alt[, ip, isim] <- par_alt[, ip, isim] - ident$ret_id_alt$loc_alt[ip, iobs, isim]
    #  }
    # }
  }
  return(list(par = par, par_alt = par_alt))
}

#' Identify a square covariance or variance posterior object
#'
#' Internal helper used by [identification_mcmc_legacy()] for square matrix-valued
#' posterior quantities, such as covariance matrices. Each posterior sample is
#' transformed by the rotation, reflection and size identification.
#'
#' @param par Numeric array with dimension `dim_mat x dim_mat x nsim`.
#' @param ident Identification object returned by `obj_for_identification_legacy()`.
#' @param iobs Integer. Observation index.
#' @param k Integer. Number of landmarks.
#' @param p Integer. Number of coordinates.
#' @param dim_mat Integer. Dimension of the square matrices, usually `k * p`.
#' @param nsim Integer. Number of posterior samples.
#'
#' @return A list with `par` and `par_alt`, the identified versions under the
#'   selected-landmark and alternative identifications.
#'
#' @keywords internal
identify_square_obj_legacy <- function(par, ident, iobs, k, p, dim_mat, nsim) {
  # questo è per le matrici di varianza e covarianza


  par_alt <- par
  for (isim in 1:nsim)
  {
    # if (rm_loc == T) {
    #  for (ip in 1:p)
    #  {
    #    par[, ip, isim] <- par[, ip, isim] - ident$ret_id$loc[ip, iobs, isim]
    #  }
    # }
    rmat <- matrix(0, nrow = p, ncol = p)
    theta <- ident$ret_id$rot[iobs, isim]
    rmat[1, 1] <- cos(theta)
    rmat[1, 2] <- -sin(theta)
    rmat[2, 1] <- sin(theta)
    rmat[2, 2] <- cos(theta)

    rmat_k <- kronecker(rmat, diag(k))
    par[, , isim] <- t(rmat_k) %*% par[, , isim] %*% rmat_k

    eimat <- diag(1, 2)
    eimat[2, 2] <- ident$ret_id$ref[iobs, isim]
    eimat_k <- kronecker(eimat, diag(k))
    par[, , isim] <- eimat_k %*% par[, , isim] %*% eimat_k

    par[, , isim] <- par[, , isim] / ident$ret_id$size[iobs, isim]^2

    par_alt[, , isim] <- par[, , isim]

    par_alt[, , isim] <- par_alt[, , isim] / ident$ret_id_alt$size[iobs, isim]^2

    eimat_alt <- diag(1, 2)
    eimat_alt[2, 2] <- ident$ret_id_alt$ref[iobs, isim]
    eimat_alt_k <- kronecker(eimat_alt, diag(k))
    par_alt[, , isim] <- eimat_alt_k %*% par_alt[, , isim] %*% eimat_alt_k

    rmat_alt <- matrix(0, nrow = p, ncol = p)
    theta_alt <- ident$ret_id_alt$rot[iobs, isim]
    rmat_alt[1, 1] <- cos(theta_alt)
    rmat_alt[1, 2] <- -sin(theta_alt)
    rmat_alt[2, 1] <- sin(theta_alt)
    rmat_alt[2, 2] <- cos(theta_alt)
    rmat_alt_k <- kronecker(rmat_alt, diag(k))

    par_alt[, , isim] <- t(rmat_alt_k) %*% par_alt[, , isim] %*% rmat_alt_k

    # if (rm_loc == T) {
    #  for (ip in 1:p)
    #  {
    #    par_alt[, ip, isim] <- par_alt[, ip, isim] - ident$ret_id_alt$loc_alt[ip, iobs, isim]
    #  }
    # }
  }
  return(list(par = par, par_alt = par_alt))
}


#' Identify true simulated parameter values
#'
#' Applies the same identification transformations used for posterior MCMC
#' samples to the true parameter values stored in a simulated dataset.
#'
#' The function converts the true simulated values into the same object structure
#' expected by [identification_mcmc_legacy()], with a single artificial iteration. This
#' allows the true values and posterior samples to be identified using exactly
#' the same location, rotation, reflection and size transformations.
#'
#' @param obj_for_ident_real Identification object used to define the
#'   transformations. Usually produced by the identification step applied to the
#'   true values or to a reference configuration.
#' @param dataset Simulated dataset containing the true parameter values. It must
#'   contain at least `alpha`, `delta`, `sigma`, `psi` and `mu`.
#' @param model_out Output object from the MCMC sampler. Its `model` component is
#'   used to recover the data dimensions and model information.
#' @param model Character string specifying the model. One of `"Norm"`, `"Temp"`
#'   or `"Skew"`.
#' @param observ Integer vector giving the observation indices for which the
#'   identified quantities are returned.
#' @param cov_par Logical. If `FALSE`, identifies mean and parameter quantities.
#'   If `TRUE`, identifies covariance quantities.
#' @param which_save Character string specifying which identification output to
#'   return. One of:
#'   \describe{
#'     \item{`"all"`}{Return both the standard and alternative identified
#'     quantities.}
#'     \item{`"standard"`}{Return only the standard identification output.}
#'     \item{`"alternative"`}{Return only the alternative identification output.}
#'   }
#'
#' @return The output of [identification_mcmc_legacy()] applied to the true simulated
#'   values, formatted as if they were posterior samples with one iteration.
#'   Depending on `which_save`, the returned list contains `ret_id`,
#'   `ret_id_alt`, or both.
#'
#' @details
#' The function builds a temporary object with the same structure as an MCMC
#' output:
#' \describe{
#'   \item{`parameters$alpha`}{Array of dimension \eqn{k \times p \times m \times 1}.}
#'   \item{`parameters$delta`}{Array of dimension \eqn{k \times p \times 1}.}
#'   \item{`parameters$sigma`}{Array of dimension \eqn{kp \times kp \times 1}.}
#'   \item{`parameters$psi`}{Array of dimension \eqn{k \times p \times n \times 1}.}
#' }
#'
#' It also creates transformed quantities:
#' \describe{
#'   \item{`xalpha`}{The true regression mean `mu`.}
#'   \item{`psidelta`}{Element-wise product between `psi` and `delta`.}
#'   \item{`xalpha_psidelta`}{The mean plus the skew/random-effect contribution.}
#'   \item{`mean_skew`}{The marginal skew-normal mean,
#'   `mu + psidelta * sqrt(2 / pi)`.}
#'   \item{`var_skew`}{The marginal skew-normal covariance,
#'   `sigma + diag(c(delta)^2) * (1 - 2 / pi)`.}
#' }
#'
#' @seealso [identification_mcmc_legacy()]
#' @export
identification_real_legacy <- function(obj_for_ident_real, dataset, model_out, model = c("Norm", "Temp", "Skew"), observ, cov_par, which_save = c("all", "alternative", "standard")) {
  #
  model <- match.arg(model)

  data_as_post_samples <- list(model = NA, parameters = NA, transformed_parameters = NA)
  data_as_post_samples$model <- model_out$model

  k <- dim(model_out$model$ydata)[1]
  p <- dim(model_out$model$ydata)[2]
  n <- dim(model_out$model$ydata)[3]
  m <- dim(model_out$parameters$alpha)[3]

  ar <- array(0, dim = c(k, p, 1))
  if(model == "Temp")
  {
    ar <-  array(dataset$ar, dim = c(k, p, 1))
  }
  data_as_post_samples$parameters <- list(
    alpha = array(dataset$alpha, dim = c(k, p, m, 1)),
    delta = array(dataset$delta, dim = c(k, p, 1)),
    sigma = array(dataset$sigma, dim = c(k * p, k * p, 1)),
    psi = array(dataset$psi, dim = c(k, p, n, 1)),
    ar = ar
  )
  
  #data_as_post_samples$parameters <- list(
  #  alpha = array(dataset$alpha, dim = c(k, p, m, 1)),
  #  delta = array(dataset$delta, dim = c(k, p, 1)),
  #  sigma = array(dataset$sigma, dim = c(k * p, k * p, 1)),
  #  psi = array(dataset$psi, dim = c(k, p, n, 1)),
  #  ar = array(dataset$ar, dim = c(k, p, 1))
  #)

  psidelta <- array(NA, dim = c(k, p, n, 1))
  mean_skew <- array(NA, dim = c(k, p, n, 1))
  for (iobs in 1:n)
  {
    psidelta[, , iobs, 1] <- c(dataset$psi[, , iobs]) * c(dataset$delta)
    # IDENT 2026-12-07: mean of the skew-normal is mu + delta * sqrt(2/pi), as in the sampler (before: psi * delta * sqrt(2/pi))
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
    delta_mat = array(dataset$delta_mat, dim = c(k * p, k * p, 1)),
    var_marg_time = array(var_marg_time, dim = c(k * p, k * p, 1)),
    var_cond_ar = array(var_cond_ar, dim = c(k * p, k * p, 1))
  )

  return(identification_mcmc_legacy(obj_for_ident = obj_for_ident_real, model_out = data_as_post_samples, model = model, observ = observ, cov_par = cov_par, which_save = which_save))
}
