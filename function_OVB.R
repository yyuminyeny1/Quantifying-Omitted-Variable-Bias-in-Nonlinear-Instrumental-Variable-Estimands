## Functions for OVB
## -------------------------------------------------------------------------
## Cross-fitted (DML) estimation of the LATE with random-forest nuisance
## functions, plus the nuisance parameters needed for the omitted-variable-bias
## bounds:
##   lambda  : intention-to-treat effect, E[Y | Z=1, X] - E[Y | Z=0, X]
##   gamma   : first stage,               E[D | Z=1, X] - E[D | Z=0, X]
##   LATE    : lambda / gamma
##   nu2     : E[alpha^2], alpha = Z/p(X) - (1-Z)/(1-p(X))  (Riesz representer),
##             estimated with the debiased score 2*m(W; alpha) - alpha^2,
##             where m(W; alpha) = alpha(1,X) - alpha(0,X) = 1/(p(X)(1-p(X)))
##             (Chernozhukov, Cinelli, Newey, Sharma & Syrgkanis, "Long Story Short")
##   sig_y2  : E[(Y - E[Y | Z, X])^2]
##   sig_d2  : E[(D - E[D | Z, X])^2]   (or E[Var(D | Z, X)] if D is binary)
##
## Cross-fitting follows Chernozhukov et al. (2018). Fold-level estimates of lambda 
## and gamma are averaged (DML2). Aggregation across repeated sample splits (the "median"
## version) is done by the caller.
##
## Inputs : y, d, z (numeric vectors; z binary 0/1), x (data.frame or matrix)
## Output : list with point estimates, standard errors, influence functions
## Requires: ranger

ovb_late_rf <- function(y, d, z, x,
                        n_folds  = 5,
                        random   = TRUE,
                        d_binary = FALSE) {
  
  n <- length(y)
  x <- as.data.frame(x)
  
  ## ---- Fold assignment ------------------------------------------------------
  fold_id <- rep(seq_len(n_folds), times = ceiling(n / n_folds))
  fold_id <- if (random) fold_id[sample.int(n)] else fold_id[seq_len(n)]
  folds   <- split(seq_len(n), fold_id)
  K       <- length(folds)
  
  ## ---- Storage --------------------------------------------------------------
  # observation-level scores
  psi_y      <- numeric(n)   # DR score for lambda
  psi_d      <- numeric(n)   # DR score for gamma
  psi_nu2    <- numeric(n)
  psi_sig_y2 <- numeric(n)
  psi_sig_d2 <- numeric(n)
  # fold-level estimates
  lambda_k <- numeric(K)
  gamma_k  <- numeric(K)
  nu2_k    <- numeric(K)
  sig_y2_k <- numeric(K)
  sig_d2_k <- numeric(K)
  
  ## ---- Cross-fitting --------------------------------------------------------
  for (k in seq_len(K)) {
    test <- folds[[k]]
    x_tr <- x[-test, , drop = FALSE]
    x_te <- x[ test, , drop = FALSE]
    z_te <- z[test]
    y_te <- y[test]
    d_te <- d[test]
    
    # Nuisance models fitted on the training folds
    # (fit order z, d, y kept identical to the original script)
    mod_z <- ranger::ranger(z ~ ., data = data.frame(z = z[-test], x_tr))
    mod_d <- ranger::ranger(d ~ ., data = data.frame(d = d[-test], z = z[-test], x_tr))
    mod_y <- ranger::ranger(y ~ ., data = data.frame(y = y[-test], z = z[-test], x_tr))
    
    # Predictions on the held-out fold
    nd_obs <- data.frame(z = z_te, x_te)   # at observed z
    nd_z1  <- data.frame(z = 1,    x_te)   # at z = 1
    nd_z0  <- data.frame(z = 0,    x_te)   # at z = 0
    pred   <- function(mod, nd) predict(mod, data = nd)$predictions
    
    p_hat  <- pred(mod_z, nd_obs)          # propensity P(Z = 1 | X)
    y_hat  <- pred(mod_y, nd_obs)
    y1_hat <- pred(mod_y, nd_z1)
    y0_hat <- pred(mod_y, nd_z0)
    d_hat  <- pred(mod_d, nd_obs)
    d1_hat <- pred(mod_d, nd_z1)
    d0_hat <- pred(mod_d, nd_z0)
    
    if (any(p_hat <= 0 | p_hat >= 1)) {
      warning(sprintf("Fold %d: estimated propensity at 0 or 1; scores are not finite.", k))
    }
    
    # Riesz representer and doubly robust scores
    alpha   <- z_te / p_hat - (1 - z_te) / (1 - p_hat)
    psi_y_k <- alpha * (y_te - ifelse(z_te == 1, y1_hat, y0_hat)) + y1_hat - y0_hat
    psi_d_k <- alpha * (d_te - ifelse(z_te == 1, d1_hat, d0_hat)) + d1_hat - d0_hat
    
    # Debiased score for nu2: 2 * m(W; alpha) - alpha^2
    m_alpha   <- 1 / (p_hat * (1 - p_hat))
    nu2_score <- 2 * m_alpha - alpha^2
    
    resid_y <- y_te - y_hat
    resid_d <- d_te - d_hat
    
    # Fold-level estimates
    lambda_k[k] <- mean(psi_y_k)
    gamma_k[k]  <- mean(psi_d_k)
    nu2_k[k]    <- mean(nu2_score)
    sig_y2_k[k] <- mean(resid_y^2)
    sig_d2_k[k] <- if (d_binary) mean(d_hat * (1 - d_hat)) else mean(resid_d^2)
    
    # Observation-level scores (centred after the loop)
    psi_y[test]      <- psi_y_k
    psi_d[test]      <- psi_d_k
    psi_nu2[test]    <- nu2_score
    psi_sig_y2[test] <- resid_y^2
    psi_sig_d2[test] <- resid_d^2
  }
  
  ## ---- Point estimates (DML2: average of fold estimates of lambda and gamma) --------------------
  lambda <- mean(lambda_k)
  gamma  <- mean(gamma_k)
  late   <- lambda / gamma
  nu2    <- mean(nu2_k)
  sig_y2 <- mean(sig_y2_k)
  sig_d2 <- mean(sig_d2_k)
  
  ## ---- Influence functions --------------------------------------------------
  if_lambda <- psi_y      - lambda
  if_gamma  <- psi_d      - gamma
  if_nu2    <- psi_nu2    - nu2
  if_sig_y2 <- psi_sig_y2 - sig_y2
  if_sig_d2 <- psi_sig_d2 - sig_d2
  if_late   <- (if_lambda - late * if_gamma) / gamma   # delta method
  
  ## ---- Variance -------------------------------------------------------------
  # Each parameter is a plain mean, so the Jacobian is -I and the sandwich
  # J^{-1} Omega J^{-1} reduces to Omega.
  if_main <- cbind(lambda = if_lambda, gamma = if_gamma, nu2 = if_nu2,
                   sig_y2 = if_sig_y2, sig_d2 = if_sig_d2)
  omega   <- crossprod(if_main) / n          # asymptotic covariance
  se      <- sqrt(diag(omega) / n)
  
  list(
    late   = late,   se_late   = sqrt(mean(if_late^2) / n),  # Frolich (2007), eq. (26)
    lambda = lambda, se_lambda = unname(se["lambda"]),
    gamma  = gamma,  se_gamma  = unname(se["gamma"]),
    nu2    = nu2,
    sig_y2 = sig_y2,
    sig_d2 = sig_d2,
    omega  = omega,       # covariance of (lambda, gamma, nu2, sig_y2, sig_d2)
    if_main = if_main,    # n x 5 influence-function matrix
    if_late = if_late,
    folds   = folds
  )
}
## ---------------------------------------------------------------------------
## Trim the estimated propensity score
## Cross-fitted (DML) estimation of the LATE with random-forest nuisance
## functions, plus the nuisance parameters needed for the omitted-variable-bias
## bounds:
##   lambda  : intention-to-treat effect, E[Y | Z=1, X] - E[Y | Z=0, X]
##   gamma   : first stage,               E[D | Z=1, X] - E[D | Z=0, X]
##   LATE    : lambda / gamma
##   nu2     : E[alpha^2], alpha = Z/p(X) - (1-Z)/(1-p(X))  (Riesz representer),
##             estimated with the debiased score 2*m(W; alpha) - alpha^2,
##             where m(W; alpha) = alpha(1,X) - alpha(0,X) = 1/(p(X)(1-p(X)))
##             (Chernozhukov, Cinelli, Newey, Sharma & Syrgkanis, "Long Story Short")
##   sig_y2  : E[(Y - E[Y | Z, X])^2]
##   sig_d2  : E[(D - E[D | Z, X])^2]   (or E[Var(D | Z, X)] if D is binary)
##
## Cross-fitting follows Chernozhukov et al. (2018). Fold-level estimates of 
## lambda and gamma are averaged (DML2). As in the authors' replication code (VC2015/DMLonGitHub,
## Moment_Functions.R), held-out observations whose estimated propensity lies
## outside (trim[1], trim[2]) are dropped before computing the scores; set
## trim = NULL to keep all observations.
## Aggregation across repeated sample splits (the "median" version) is done
## by the caller.
##
## Inputs : y, d, z (numeric vectors; z binary 0/1), x (data.frame or matrix)
## Output : list with point estimates, standard errors, influence functions,
##          the number of observations used (n_eff) and the trimming indicator
## Requires: ranger
ovb_late_rf_trim <- function(y, d, z, x,
                             n_folds  = 5,
                             random   = TRUE,
                             d_binary = FALSE,
                             trim     = c(0.01, 0.99)) {
  
  n <- length(y)
  x <- as.data.frame(x)
  
  ## ---- Fold assignment ------------------------------------------------------
  fold_id <- rep(seq_len(n_folds), times = ceiling(n / n_folds))
  fold_id <- if (random) fold_id[sample.int(n)] else fold_id[seq_len(n)]
  folds   <- split(seq_len(n), fold_id)
  K       <- length(folds)
  
  ## ---- Storage --------------------------------------------------------------
  # observation-level scores
  psi_y      <- numeric(n)   # DR score for lambda
  psi_d      <- numeric(n)   # DR score for gamma
  psi_nu2    <- numeric(n)
  psi_sig_y2 <- numeric(n)
  psi_sig_d2 <- numeric(n)
  keep       <- logical(n)   # TRUE if the observation survives trimming
  # fold-level estimates
  lambda_k <- numeric(K)
  gamma_k  <- numeric(K)
  nu2_k    <- numeric(K)
  sig_y2_k <- numeric(K)
  sig_d2_k <- numeric(K)
  
  ## ---- Cross-fitting --------------------------------------------------------
  for (k in seq_len(K)) {
    test <- folds[[k]]
    x_tr <- x[-test, , drop = FALSE]
    x_te <- x[ test, , drop = FALSE]
    z_te <- z[test]
    y_te <- y[test]
    d_te <- d[test]
    
    # Nuisance models fitted on the training folds
    # (fit order z, d, y kept identical to the original script)
    mod_z <- ranger::ranger(z ~ ., data = data.frame(z = z[-test], x_tr))
    mod_d <- ranger::ranger(d ~ ., data = data.frame(d = d[-test], z = z[-test], x_tr))
    mod_y <- ranger::ranger(y ~ ., data = data.frame(y = y[-test], z = z[-test], x_tr))
    
    # Predictions on the held-out fold
    nd_obs <- data.frame(z = z_te, x_te)   # at observed z
    nd_z1  <- data.frame(z = 1,    x_te)   # at z = 1
    nd_z0  <- data.frame(z = 0,    x_te)   # at z = 0
    pred   <- function(mod, nd) predict(mod, data = nd)$predictions
    
    p_hat  <- pred(mod_z, nd_obs)          # propensity P(Z = 1 | X)
    y_hat  <- pred(mod_y, nd_obs)
    y1_hat <- pred(mod_y, nd_z1)
    y0_hat <- pred(mod_y, nd_z0)
    d_hat  <- pred(mod_d, nd_obs)
    d1_hat <- pred(mod_d, nd_z1)
    d0_hat <- pred(mod_d, nd_z0)
    
    # Propensity trimming: drop held-out observations with extreme p_hat
    keep_k <- if (is.null(trim)) rep(TRUE, length(test)) else p_hat > trim[1] & p_hat < trim[2]
    if (any(p_hat[keep_k] <= 0 | p_hat[keep_k] >= 1)) {
      warning(sprintf("Fold %d: estimated propensity at 0 or 1; scores are not finite.", k))
    }
    keep[test] <- keep_k
    
    # Riesz representer and doubly robust scores
    alpha   <- z_te / p_hat - (1 - z_te) / (1 - p_hat)
    psi_y_k <- alpha * (y_te - ifelse(z_te == 1, y1_hat, y0_hat)) + y1_hat - y0_hat
    psi_d_k <- alpha * (d_te - ifelse(z_te == 1, d1_hat, d0_hat)) + d1_hat - d0_hat
    
    # Debiased score for nu2: 2 * m(W; alpha) - alpha^2
    m_alpha   <- 1 / (p_hat * (1 - p_hat))
    nu2_score <- 2 * m_alpha - alpha^2
    
    resid_y <- y_te - y_hat
    resid_d <- d_te - d_hat
    
    # Fold-level estimates (over observations kept after trimming)
    lambda_k[k] <- mean(psi_y_k[keep_k])
    gamma_k[k]  <- mean(psi_d_k[keep_k])
    nu2_k[k]    <- mean(nu2_score[keep_k])
    sig_y2_k[k] <- mean(resid_y[keep_k]^2)
    sig_d2_k[k] <- if (d_binary) mean((d_hat * (1 - d_hat))[keep_k]) else mean(resid_d[keep_k]^2)
    
    # Observation-level scores (centred after the loop)
    psi_y[test]      <- psi_y_k
    psi_d[test]      <- psi_d_k
    psi_nu2[test]    <- nu2_score
    psi_sig_y2[test] <- resid_y^2
    psi_sig_d2[test] <- resid_d^2
  }
  
  ## ---- Point estimates (DML2: average of fold estimates of lambda and gamma) --------------------
  lambda <- mean(lambda_k)
  gamma  <- mean(gamma_k)
  late   <- lambda / gamma
  nu2    <- mean(nu2_k)
  sig_y2 <- mean(sig_y2_k)
  sig_d2 <- mean(sig_d2_k)
  
  ## ---- Influence functions (kept observations only) -------------------------
  n_eff      <- sum(keep)
  psi_y      <- psi_y[keep]
  psi_d      <- psi_d[keep]
  psi_nu2    <- psi_nu2[keep]
  psi_sig_y2 <- psi_sig_y2[keep]
  psi_sig_d2 <- psi_sig_d2[keep]
  
  if_lambda <- psi_y      - lambda
  if_gamma  <- psi_d      - gamma
  if_nu2    <- psi_nu2    - nu2
  if_sig_y2 <- psi_sig_y2 - sig_y2
  if_sig_d2 <- psi_sig_d2 - sig_d2
  if_late   <- (if_lambda - late * if_gamma) / gamma   # delta method
  
  ## ---- Variance -------------------------------------------------------------
  # Each parameter is a plain mean, so the Jacobian is -I and the sandwich
  # J^{-1} Omega J^{-1} reduces to Omega.
  if_main <- cbind(lambda = if_lambda, gamma = if_gamma, nu2 = if_nu2,
                   sig_y2 = if_sig_y2, sig_d2 = if_sig_d2)
  omega   <- crossprod(if_main) / n_eff      # sqrt(n)-scale asymptotic covariance
  se      <- sqrt(diag(omega) / n_eff)
  
  list(
    late   = late,   se_late   = sqrt(mean(if_late^2) / n_eff),  # Frolich (2007), eq. (26)
    lambda = lambda, se_lambda = unname(se["lambda"]),
    gamma  = gamma,  se_gamma  = unname(se["gamma"]),
    nu2    = nu2,
    sig_y2 = sig_y2,
    sig_d2 = sig_d2,
    omega  = omega,           # sqrt(n)-scale covariance of (lambda, gamma, nu2, sig_y2, sig_d2)
    vcov   = omega / n_eff,   # same, on the estimator scale (use this in the median step)
    n_eff  = n_eff,           # observations used after trimming
    keep   = keep,            # length-n indicator of observations kept
    if_main = if_main,        # n_eff x 5 influence-function matrix
    if_late = if_late,
    folds   = folds
  )
}
## =============================================================================
## ovb_late_rf_bm.R
##
## Benchmarking for the OVB sensitivity analysis: re-estimates the nuisance
## quantities after dropping one group of observed covariates at a time
## ("short" models without X_j):
##   nu2_j    : E[alpha_j^2], alpha_j = Z/p_j(X_-j) - (1-Z)/(1-p_j(X_-j)),
##              debiased score 2*m(W; alpha_j) - alpha_j^2
##   sig_y2_j : E[(Y - E[Y | Z, X_-j])^2]
##   sig_d2_j : E[(D - E[D | Z, X_-j])^2]   (or E[Var(D | Z, X_-j)] if D is binary)
## Comparing these with the full-model values from ovb_late_rf() calibrates the
## sensitivity parameters (C_alpha, C_Y, C_D) against observed covariates.
##
## Estimation mirrors ovb_late_rf(): random forests (ranger), K-fold
## cross-fitting, fold-level averages of lambda and gamma (DML2), and 
## propensity trimming that drops held-out observations with p_hat outside (trim[1], trim[2]).
##
## Arguments: as ovb_late_rf(), plus
##   groups : named list; each element gives the covariates dropped together,
##            by column name (recommended) or column position in x
##   folds  : optional list of fold indices, e.g. ovb_late_rf(...)$folds, so the
##            short models use the same sample split as the full model.
##            If NULL, folds are drawn as in ovb_late_rf().
## Output : data.frame, one row per group: nu2, sig_y2, sig_d2, n_eff
## Requires: ranger

ovb_late_rf_bm <- function(y, d, z, x,
                           n_folds  = 5,
                           random   = TRUE,
                           d_binary = FALSE,
                           trim     = c(0.01, 0.99),
                           groups,
                           folds    = NULL) {
  
  n <- length(y)
  x <- as.data.frame(x)
  
  ## ---- Covariate groups: convert positions to names and check -------------
  if (is.null(names(groups)) || any(names(groups) == "")) {
    stop("'groups' must be a named list.")
  }
  groups <- lapply(groups, function(g) if (is.numeric(g)) names(x)[g] else g)
  unknown <- setdiff(unlist(groups), names(x))
  if (length(unknown) > 0) {
    stop("Unknown covariates in 'groups': ", paste(unknown, collapse = ", "))
  }
  
  ## ---- Fold assignment (same rule as ovb_late_rf) --------------------------
  if (is.null(folds)) {
    fold_id <- rep(seq_len(n_folds), times = ceiling(n / n_folds))
    fold_id <- if (random) fold_id[sample.int(n)] else fold_id[seq_len(n)]
    folds   <- split(seq_len(n), fold_id)
  }
  K <- length(folds)
  
  out <- data.frame(group  = names(groups),
                    nu2    = NA_real_, sig_y2 = NA_real_, sig_d2 = NA_real_,
                    n_eff  = NA_integer_)
  
  ## ---- Loop over benchmark groups ------------------------------------------
  for (j in seq_along(groups)) {
    x_j <- x[, setdiff(names(x), groups[[j]]), drop = FALSE]   # X without group j
    
    nu2_k    <- numeric(K)
    sig_y2_k <- numeric(K)
    sig_d2_k <- numeric(K)
    n_kept   <- 0L
    
    for (k in seq_len(K)) {
      test <- folds[[k]]
      x_tr <- x_j[-test, , drop = FALSE]
      x_te <- x_j[ test, , drop = FALSE]
      z_te <- z[test]
      
      # Short nuisance models (fit order z, d, y as in ovb_late_rf)
      mod_z <- ranger::ranger(z ~ ., data = data.frame(z = z[-test], x_tr))
      mod_d <- ranger::ranger(d ~ ., data = data.frame(d = d[-test], z = z[-test], x_tr))
      mod_y <- ranger::ranger(y ~ ., data = data.frame(y = y[-test], z = z[-test], x_tr))
      
      nd_obs <- data.frame(z = z_te, x_te)
      p_hat  <- predict(mod_z, data = nd_obs)$predictions
      d_hat  <- predict(mod_d, data = nd_obs)$predictions
      y_hat  <- predict(mod_y, data = nd_obs)$predictions
      
      # Propensity trimming
      keep_k <- if (is.null(trim)) rep(TRUE, length(test)) else p_hat > trim[1] & p_hat < trim[2]
      if (any(p_hat[keep_k] <= 0 | p_hat[keep_k] >= 1)) {
        warning(sprintf("Group '%s', fold %d: estimated propensity at 0 or 1.", names(groups)[j], k))
      }
      
      # Debiased nu2 score, residual variances
      alpha     <- z_te / p_hat - (1 - z_te) / (1 - p_hat)
      nu2_score <- 2 / (p_hat * (1 - p_hat)) - alpha^2
      resid_y   <- y[test] - y_hat
      resid_d   <- d[test] - d_hat
      
      nu2_k[k]    <- mean(nu2_score[keep_k])
      sig_y2_k[k] <- mean(resid_y[keep_k]^2)
      sig_d2_k[k] <- if (d_binary) mean((d_hat * (1 - d_hat))[keep_k]) else mean(resid_d[keep_k]^2)
      n_kept      <- n_kept + sum(keep_k)
    }
    
    out$nu2[j]    <- mean(nu2_k)
    out$sig_y2[j] <- mean(sig_y2_k)
    out$sig_d2[j] <- mean(sig_d2_k)
    out$n_eff[j]  <- n_kept
  }
  
  out
}

## -------------------------------------------------------------------------
## Cross-fitted (DML) estimation of the LATT with random-forest nuisance
## functions, plus the nuisance parameters needed for the omitted-variable-bias
## bounds:
##   lambda  : intention-to-treat effect on the instrumented,
##             E[E[Y | Z=1, X] - E[Y | Z=0, X] | Z=1]
##   gamma   : first stage on the instrumented,
##             E[E[D | Z=1, X] - E[D | Z=0, X] | Z=1]
##   LATT    : lambda / gamma
##   nu2     : E[alpha^2], alpha = (Z - (1-Z) p(X)/(1-p(X))) / P_Z  (Riesz representer,
##             P_Z = P(Z = 1); paper eq. (9)),
##             estimated with the debiased score 2*m(W; alpha) - alpha^2,
##             where m(W; alpha) = Z/P_Z * (alpha(1,X) - alpha(0,X)) = Z/(P_Z^2 (1-p(X)))
##             (Chernozhukov, Cinelli, Newey, Sharma & Syrgkanis, "Long Story Short")
##   sig_y2  : E[(Y - E[Y | Z, X])^2]
##   sig_d2  : E[(D - E[D | Z, X])^2]   (or E[Var(D | Z, X)] if D is binary)
##
## Cross-fitting follows Chernozhukov et al. (2018). Fold-level estimates of lambda and gamma 
## are averaged (DML2). P_Z is estimated by the share of Z = 1 in each held-out fold,
## and the influence functions account for its estimation (Hahn, 1998). Aggregation across repeated sample splits (the "median"
## version) is done by the caller.
##
## Inputs : y, d, z (numeric vectors; z binary 0/1), x (data.frame or matrix)
## Output : list with point estimates, standard errors, influence functions
## Requires: ranger

ovb_latt_rf <- function(y, d, z, x,
                        n_folds  = 5,
                        random   = TRUE,
                        d_binary = FALSE) {
  
  n <- length(y)
  x <- as.data.frame(x)
  
  ## ---- Fold assignment ------------------------------------------------------
  fold_id <- rep(seq_len(n_folds), times = ceiling(n / n_folds))
  fold_id <- if (random) fold_id[sample.int(n)] else fold_id[seq_len(n)]
  folds   <- split(seq_len(n), fold_id)
  K       <- length(folds)
  
  ## ---- Storage --------------------------------------------------------------
  # observation-level scores
  psi_y      <- numeric(n)   # DR score for lambda
  psi_d      <- numeric(n)   # DR score for gamma
  psi_nu2    <- numeric(n)
  psi_sig_y2 <- numeric(n)
  psi_sig_d2 <- numeric(n)
  # fold-level estimates
  lambda_k <- numeric(K)
  gamma_k  <- numeric(K)
  nu2_k    <- numeric(K)
  sig_y2_k <- numeric(K)
  sig_d2_k <- numeric(K)
  
  ## ---- Cross-fitting --------------------------------------------------------
  for (k in seq_len(K)) {
    test <- folds[[k]]
    x_tr <- x[-test, , drop = FALSE]
    x_te <- x[ test, , drop = FALSE]
    z_te <- z[test]
    y_te <- y[test]
    d_te <- d[test]
    
    # Nuisance models fitted on the training folds
    # (fit order z, d, y kept identical to the original script)
    mod_z <- ranger::ranger(z ~ ., data = data.frame(z = z[-test], x_tr))
    mod_d <- ranger::ranger(d ~ ., data = data.frame(d = d[-test], z = z[-test], x_tr))
    mod_y <- ranger::ranger(y ~ ., data = data.frame(y = y[-test], z = z[-test], x_tr))
    
    # Predictions on the held-out fold
    nd_obs <- data.frame(z = z_te, x_te)   # at observed z
    nd_z1  <- data.frame(z = 1,    x_te)   # at z = 1
    nd_z0  <- data.frame(z = 0,    x_te)   # at z = 0
    pred   <- function(mod, nd) predict(mod, data = nd)$predictions
    
    p_hat  <- pred(mod_z, nd_obs)          # propensity P(Z = 1 | X)
    y_hat  <- pred(mod_y, nd_obs)
    y1_hat <- pred(mod_y, nd_z1)
    y0_hat <- pred(mod_y, nd_z0)
    d_hat  <- pred(mod_d, nd_obs)
    d1_hat <- pred(mod_d, nd_z1)
    d0_hat <- pred(mod_d, nd_z0)
    
    if (any(p_hat <= 0 | p_hat >= 1)) {
      warning(sprintf("Fold %d: estimated propensity at 0 or 1; scores are not finite.", k))
    }
    p_z <- mean(z_te)                      # P(Z = 1)
    
    # Riesz representer and doubly robust scores
    # (paper eqs. (9) and (30))
    alpha   <- (z_te - (1 - z_te) * p_hat / (1 - p_hat)) / p_z
    psi_y_k <- alpha * (y_te - ifelse(z_te == 1, y1_hat, y0_hat)) + z_te / p_z * (y1_hat - y0_hat)
    psi_d_k <- alpha * (d_te - ifelse(z_te == 1, d1_hat, d0_hat)) + z_te / p_z * (d1_hat - d0_hat)
    
    # Debiased score for nu2: 2 * m(W; alpha) - alpha^2
    m_alpha   <- z_te / (p_z^2 * (1 - p_hat))
    nu2_score <- 2 * m_alpha - alpha^2
    
    resid_y <- y_te - y_hat
    resid_d <- d_te - d_hat
    
    # Fold-level estimates
    lambda_k[k] <- mean(psi_y_k)
    gamma_k[k]  <- mean(psi_d_k)
    nu2_k[k]    <- mean(nu2_score)
    sig_y2_k[k] <- mean(resid_y^2)
    sig_d2_k[k] <- if (d_binary) mean(d_hat * (1 - d_hat)) else mean(resid_d^2)
    
    # Observation-level scores (centred after the loop)
    psi_y[test]      <- psi_y_k
    psi_d[test]      <- psi_d_k
    psi_nu2[test]    <- nu2_score
    psi_sig_y2[test] <- resid_y^2
    psi_sig_d2[test] <- resid_d^2
  }
  
  ## ---- Point estimates (DML2: average of fold estimates of lambda and gamma) --------------------
  lambda <- mean(lambda_k)
  gamma  <- mean(gamma_k)
  latt   <- lambda / gamma
  nu2    <- mean(nu2_k)
  sig_y2 <- mean(sig_y2_k)
  sig_d2 <- mean(sig_d2_k)
  
  ## ---- Influence functions --------------------------------------------------
  z_if <- z
  p_z  <- mean(z_if)
  # the extra terms account for the estimation of P_Z (paper eq. (30))
  if_lambda <- psi_y      - z_if * lambda / p_z
  if_gamma  <- psi_d      - z_if * gamma  / p_z
  if_nu2    <- psi_nu2    - nu2 - 2 * nu2 * (z_if - p_z) / p_z
  if_sig_y2 <- psi_sig_y2 - sig_y2
  if_sig_d2 <- psi_sig_d2 - sig_d2
  if_latt   <- (if_lambda - latt * if_gamma) / gamma   # delta method
  
  ## ---- Variance -------------------------------------------------------------
  # Each parameter is a plain mean, so the Jacobian is -I and the sandwich
  # J^{-1} Omega J^{-1} reduces to Omega.
  if_main <- cbind(lambda = if_lambda, gamma = if_gamma, nu2 = if_nu2,
                   sig_y2 = if_sig_y2, sig_d2 = if_sig_d2)
  omega   <- crossprod(if_main) / n          # asymptotic covariance
  se      <- sqrt(diag(omega) / n)
  
  list(
    latt   = latt,   se_latt   = sqrt(mean(if_latt^2) / n),  # Frolich (2007), eq. (26)
    lambda = lambda, se_lambda = unname(se["lambda"]),
    gamma  = gamma,  se_gamma  = unname(se["gamma"]),
    nu2    = nu2,
    sig_y2 = sig_y2,
    sig_d2 = sig_d2,
    omega  = omega,       # covariance of (lambda, gamma, nu2, sig_y2, sig_d2)
    if_main = if_main,    # n x 5 influence-function matrix
    if_latt = if_latt,
    folds   = folds
  )
}
## ---------------------------------------------------------------------------
## Trim the estimated propensity score
## Cross-fitted (DML) estimation of the LATT with random-forest nuisance
## functions, plus the nuisance parameters needed for the omitted-variable-bias
## bounds:
##   lambda  : intention-to-treat effect on the instrumented,
##             E[E[Y | Z=1, X] - E[Y | Z=0, X] | Z=1]
##   gamma   : first stage on the instrumented,
##             E[E[D | Z=1, X] - E[D | Z=0, X] | Z=1]
##   LATT    : lambda / gamma
##   nu2     : E[alpha^2], alpha = (Z - (1-Z) p(X)/(1-p(X))) / P_Z  (Riesz representer,
##             P_Z = P(Z = 1); paper eq. (9)),
##             estimated with the debiased score 2*m(W; alpha) - alpha^2,
##             where m(W; alpha) = Z/P_Z * (alpha(1,X) - alpha(0,X)) = Z/(P_Z^2 (1-p(X)))
##             (Chernozhukov, Cinelli, Newey, Sharma & Syrgkanis, "Long Story Short")
##   sig_y2  : E[(Y - E[Y | Z, X])^2]
##   sig_d2  : E[(D - E[D | Z, X])^2]   (or E[Var(D | Z, X)] if D is binary)
##
## Cross-fitting follows Chernozhukov et al. (2018). Fold-level estimates of lambda and gamma 
## are averaged (DML2). P_Z is estimated by the share of Z = 1 in each held-out fold,
## and the influence functions account for its estimation (Hahn, 1998). As in the authors' replication code (VC2015/DMLonGitHub,
## Moment_Functions.R), held-out observations whose estimated propensity lies
## outside (trim[1], trim[2]) are dropped before computing the scores; set
## trim = NULL to keep all observations.
## Aggregation across repeated sample splits (the "median" version) is done
## by the caller.
##
## Inputs : y, d, z (numeric vectors; z binary 0/1), x (data.frame or matrix)
## Output : list with point estimates, standard errors, influence functions,
##          the number of observations used (n_eff) and the trimming indicator
## Requires: ranger
ovb_latt_rf_trim <- function(y, d, z, x,
                             n_folds  = 5,
                             random   = TRUE,
                             d_binary = FALSE,
                             trim     = c(0.01, 0.99)) {
  
  n <- length(y)
  x <- as.data.frame(x)
  
  ## ---- Fold assignment ------------------------------------------------------
  fold_id <- rep(seq_len(n_folds), times = ceiling(n / n_folds))
  fold_id <- if (random) fold_id[sample.int(n)] else fold_id[seq_len(n)]
  folds   <- split(seq_len(n), fold_id)
  K       <- length(folds)
  
  ## ---- Storage --------------------------------------------------------------
  # observation-level scores
  psi_y      <- numeric(n)   # DR score for lambda
  psi_d      <- numeric(n)   # DR score for gamma
  psi_nu2    <- numeric(n)
  psi_sig_y2 <- numeric(n)
  psi_sig_d2 <- numeric(n)
  keep       <- logical(n)   # TRUE if the observation survives trimming
  # fold-level estimates
  lambda_k <- numeric(K)
  gamma_k  <- numeric(K)
  nu2_k    <- numeric(K)
  sig_y2_k <- numeric(K)
  sig_d2_k <- numeric(K)
  
  ## ---- Cross-fitting --------------------------------------------------------
  for (k in seq_len(K)) {
    test <- folds[[k]]
    x_tr <- x[-test, , drop = FALSE]
    x_te <- x[ test, , drop = FALSE]
    z_te <- z[test]
    y_te <- y[test]
    d_te <- d[test]
    
    # Nuisance models fitted on the training folds
    # (fit order z, d, y kept identical to the original script)
    mod_z <- ranger::ranger(z ~ ., data = data.frame(z = z[-test], x_tr))
    mod_d <- ranger::ranger(d ~ ., data = data.frame(d = d[-test], z = z[-test], x_tr))
    mod_y <- ranger::ranger(y ~ ., data = data.frame(y = y[-test], z = z[-test], x_tr))
    
    # Predictions on the held-out fold
    nd_obs <- data.frame(z = z_te, x_te)   # at observed z
    nd_z1  <- data.frame(z = 1,    x_te)   # at z = 1
    nd_z0  <- data.frame(z = 0,    x_te)   # at z = 0
    pred   <- function(mod, nd) predict(mod, data = nd)$predictions
    
    p_hat  <- pred(mod_z, nd_obs)          # propensity P(Z = 1 | X)
    y_hat  <- pred(mod_y, nd_obs)
    y1_hat <- pred(mod_y, nd_z1)
    y0_hat <- pred(mod_y, nd_z0)
    d_hat  <- pred(mod_d, nd_obs)
    d1_hat <- pred(mod_d, nd_z1)
    d0_hat <- pred(mod_d, nd_z0)
    
    # Propensity trimming: drop held-out observations with extreme p_hat
    keep_k <- if (is.null(trim)) rep(TRUE, length(test)) else p_hat > trim[1] & p_hat < trim[2]
    if (any(p_hat[keep_k] <= 0 | p_hat[keep_k] >= 1)) {
      warning(sprintf("Fold %d: estimated propensity at 0 or 1; scores are not finite.", k))
    }
    keep[test] <- keep_k
    p_z <- mean(z_te[keep_k])              # P(Z = 1) among kept observations
    
    # Riesz representer and doubly robust scores
    # (paper eqs. (9) and (30))
    alpha   <- (z_te - (1 - z_te) * p_hat / (1 - p_hat)) / p_z
    psi_y_k <- alpha * (y_te - ifelse(z_te == 1, y1_hat, y0_hat)) + z_te / p_z * (y1_hat - y0_hat)
    psi_d_k <- alpha * (d_te - ifelse(z_te == 1, d1_hat, d0_hat)) + z_te / p_z * (d1_hat - d0_hat)
    
    # Debiased score for nu2: 2 * m(W; alpha) - alpha^2
    m_alpha   <- z_te / (p_z^2 * (1 - p_hat))
    nu2_score <- 2 * m_alpha - alpha^2
    
    resid_y <- y_te - y_hat
    resid_d <- d_te - d_hat
    
    # Fold-level estimates (over observations kept after trimming)
    lambda_k[k] <- mean(psi_y_k[keep_k])
    gamma_k[k]  <- mean(psi_d_k[keep_k])
    nu2_k[k]    <- mean(nu2_score[keep_k])
    sig_y2_k[k] <- mean(resid_y[keep_k]^2)
    sig_d2_k[k] <- if (d_binary) mean((d_hat * (1 - d_hat))[keep_k]) else mean(resid_d[keep_k]^2)
    
    # Observation-level scores (centred after the loop)
    psi_y[test]      <- psi_y_k
    psi_d[test]      <- psi_d_k
    psi_nu2[test]    <- nu2_score
    psi_sig_y2[test] <- resid_y^2
    psi_sig_d2[test] <- resid_d^2
  }
  
  ## ---- Point estimates (DML2: average of fold estimates of lambda and gamma) --------------------
  lambda <- mean(lambda_k)
  gamma  <- mean(gamma_k)
  latt   <- lambda / gamma
  nu2    <- mean(nu2_k)
  sig_y2 <- mean(sig_y2_k)
  sig_d2 <- mean(sig_d2_k)
  
  ## ---- Influence functions (kept observations only) -------------------------
  n_eff      <- sum(keep)
  psi_y      <- psi_y[keep]
  psi_d      <- psi_d[keep]
  psi_nu2    <- psi_nu2[keep]
  psi_sig_y2 <- psi_sig_y2[keep]
  psi_sig_d2 <- psi_sig_d2[keep]
  z_if       <- z[keep]
  p_z        <- mean(z_if)
  
  # the extra terms account for the estimation of P_Z (paper eq. (30))
  if_lambda <- psi_y      - z_if * lambda / p_z
  if_gamma  <- psi_d      - z_if * gamma  / p_z
  if_nu2    <- psi_nu2    - nu2 - 2 * nu2 * (z_if - p_z) / p_z
  if_sig_y2 <- psi_sig_y2 - sig_y2
  if_sig_d2 <- psi_sig_d2 - sig_d2
  if_latt   <- (if_lambda - latt * if_gamma) / gamma   # delta method
  
  ## ---- Variance -------------------------------------------------------------
  # Each parameter is a plain mean, so the Jacobian is -I and the sandwich
  # J^{-1} Omega J^{-1} reduces to Omega.
  if_main <- cbind(lambda = if_lambda, gamma = if_gamma, nu2 = if_nu2,
                   sig_y2 = if_sig_y2, sig_d2 = if_sig_d2)
  omega   <- crossprod(if_main) / n_eff      # sqrt(n)-scale asymptotic covariance
  se      <- sqrt(diag(omega) / n_eff)
  
  list(
    latt   = latt,   se_latt   = sqrt(mean(if_latt^2) / n_eff),  # Frolich (2007), eq. (26)
    lambda = lambda, se_lambda = unname(se["lambda"]),
    gamma  = gamma,  se_gamma  = unname(se["gamma"]),
    nu2    = nu2,
    sig_y2 = sig_y2,
    sig_d2 = sig_d2,
    omega  = omega,           # sqrt(n)-scale covariance of (lambda, gamma, nu2, sig_y2, sig_d2)
    vcov   = omega / n_eff,   # same, on the estimator scale (use this in the median step)
    n_eff  = n_eff,           # observations used after trimming
    keep   = keep,            # length-n indicator of observations kept
    if_main = if_main,        # n_eff x 5 influence-function matrix
    if_latt = if_latt,
    folds   = folds
  )
}
## =============================================================================
## ovb_latt_rf_bm.R
##
## Benchmarking for the OVB sensitivity analysis: re-estimates the nuisance
## quantities after dropping one group of observed covariates at a time
## ("short" models without X_j):
##   nu2_j    : E[alpha_j^2], alpha_j = (Z - (1-Z) p_j(X_-j)/(1-p_j(X_-j))) / P_Z,
##              debiased score 2*m(W; alpha_j) - alpha_j^2,
##              m(W; alpha_j) = Z/(P_Z^2 (1-p_j(X_-j)))  (LATT, paper eq. (10))
##   sig_y2_j : E[(Y - E[Y | Z, X_-j])^2]
##   sig_d2_j : E[(D - E[D | Z, X_-j])^2]   (or E[Var(D | Z, X_-j)] if D is binary)
## Comparing these with the full-model values from ovb_latt_rf() calibrates the
## sensitivity parameters (C_alpha, C_Y, C_D) against observed covariates.
##
## Estimation mirrors ovb_latt_rf(): random forests (ranger), K-fold
## cross-fitting, fold-level averages of lambda and gamma (DML2), and 
## propensity trimming that drops held-out observations with p_hat outside (trim[1], trim[2]).
##
## Arguments: as ovb_latt_rf(), plus
##   groups : named list; each element gives the covariates dropped together,
##            by column name (recommended) or column position in x
##   folds  : optional list of fold indices, e.g. ovb_latt_rf(...)$folds, so the
##            short models use the same sample split as the full model.
##            If NULL, folds are drawn as in ovb_latt_rf().
## Output : data.frame, one row per group: nu2, sig_y2, sig_d2, n_eff
## Requires: ranger

ovb_latt_rf_bm <- function(y, d, z, x,
                           n_folds  = 5,
                           random   = TRUE,
                           d_binary = FALSE,
                           trim     = c(0.01, 0.99),
                           groups,
                           folds    = NULL) {
  
  n <- length(y)
  x <- as.data.frame(x)
  
  ## ---- Covariate groups: convert positions to names and check -------------
  if (is.null(names(groups)) || any(names(groups) == "")) {
    stop("'groups' must be a named list.")
  }
  groups <- lapply(groups, function(g) if (is.numeric(g)) names(x)[g] else g)
  unknown <- setdiff(unlist(groups), names(x))
  if (length(unknown) > 0) {
    stop("Unknown covariates in 'groups': ", paste(unknown, collapse = ", "))
  }
  
  ## ---- Fold assignment (same rule as ovb_latt_rf) --------------------------
  if (is.null(folds)) {
    fold_id <- rep(seq_len(n_folds), times = ceiling(n / n_folds))
    fold_id <- if (random) fold_id[sample.int(n)] else fold_id[seq_len(n)]
    folds   <- split(seq_len(n), fold_id)
  }
  K <- length(folds)
  
  out <- data.frame(group  = names(groups),
                    nu2    = NA_real_, sig_y2 = NA_real_, sig_d2 = NA_real_,
                    n_eff  = NA_integer_)
  
  ## ---- Loop over benchmark groups ------------------------------------------
  for (j in seq_along(groups)) {
    x_j <- x[, setdiff(names(x), groups[[j]]), drop = FALSE]   # X without group j
    
    nu2_k    <- numeric(K)
    sig_y2_k <- numeric(K)
    sig_d2_k <- numeric(K)
    n_kept   <- 0L
    
    for (k in seq_len(K)) {
      test <- folds[[k]]
      x_tr <- x_j[-test, , drop = FALSE]
      x_te <- x_j[ test, , drop = FALSE]
      z_te <- z[test]
      
      # Short nuisance models (fit order z, d, y as in ovb_latt_rf)
      mod_z <- ranger::ranger(z ~ ., data = data.frame(z = z[-test], x_tr))
      mod_d <- ranger::ranger(d ~ ., data = data.frame(d = d[-test], z = z[-test], x_tr))
      mod_y <- ranger::ranger(y ~ ., data = data.frame(y = y[-test], z = z[-test], x_tr))
      
      nd_obs <- data.frame(z = z_te, x_te)
      p_hat  <- predict(mod_z, data = nd_obs)$predictions
      d_hat  <- predict(mod_d, data = nd_obs)$predictions
      y_hat  <- predict(mod_y, data = nd_obs)$predictions
      
      # Propensity trimming
      keep_k <- if (is.null(trim)) rep(TRUE, length(test)) else p_hat > trim[1] & p_hat < trim[2]
      if (any(p_hat[keep_k] <= 0 | p_hat[keep_k] >= 1)) {
        warning(sprintf("Group '%s', fold %d: estimated propensity at 0 or 1.", names(groups)[j], k))
      }
      p_z <- mean(z_te[keep_k])            # P(Z = 1) among kept observations
      
      # Debiased nu2 score, residual variances
      alpha     <- (z_te - (1 - z_te) * p_hat / (1 - p_hat)) / p_z
      nu2_score <- 2 * z_te / (p_z^2 * (1 - p_hat)) - alpha^2
      resid_y   <- y[test] - y_hat
      resid_d   <- d[test] - d_hat
      
      nu2_k[k]    <- mean(nu2_score[keep_k])
      sig_y2_k[k] <- mean(resid_y[keep_k]^2)
      sig_d2_k[k] <- if (d_binary) mean((d_hat * (1 - d_hat))[keep_k]) else mean(resid_d[keep_k]^2)
      n_kept      <- n_kept + sum(keep_k)
    }
    
    out$nu2[j]    <- mean(nu2_k)
    out$sig_y2[j] <- mean(sig_y2_k)
    out$sig_d2[j] <- mean(sig_d2_k)
    out$n_eff[j]  <- n_kept
  }
  
  out
}

## ----------------------------------------------------------------
## For cut-off value of the lower bound of OVB CI
temp_lam_sen<-function(x, ax, bx, cx, dx, covx, tx, nx){
  
  c_theta<-c(1, 0, x*cx, x*dx, 0)
  se<-sqrt(t(c_theta)%*%covx%*%c_theta)/sqrt(nx)
  ax + x*bx + tx * se 
  
}
temp_gam_sen<-function(x, ax, bx, cx, dx, covx, tx, nx){
  
  c_theta<-c(0, 1, x*cx, 0, x*dx)
  se<-sqrt(t(c_theta)%*%covx%*%c_theta)/sqrt(nx)
  ax + x*bx + tx * se 
  
}

## ----------------------------------------------------------------
## OVB bound for theta0 (Corollary 1): min/max of the four corner ratios
## lam_m, lam_p: estimates of lambda^-, lambda^+;  gam_m, gam_p: gamma^-, gamma^+
theta0_ovb<-function(lam_p, lam_m, gam_p, gam_m){           ## estimates of lambda_plus_minus (pm) and gamma_pm
  
  stopifnot(length(lam_m) == 1, length(lam_p) == 1, 
            length(gam_m) == 1, length(gam_p) == 1,
            lam_m <= lam_p, gam_m <= gam_p)
  
  if (gam_m * gam_p <= 0) {
    warning("0 lies in the estimated partial identification region of gamma: the OVB bound for theta0 is unbounded (Theorem 1, point 3).")
    return(c(lower = NA_real_, upper = NA_real_))
  }
  
  r <- c(lam_m / gam_m, lam_m / gam_p, lam_p / gam_m, lam_p / gam_p)
  
  c(lower = min(r), upper = max(r))
  
  }

# function for solving unit root for one-sided coverage of theta0  
temp_theta<-function(x, lams, gams, zeta_y, zeta_d, 
                     cx, dx, ex, fx, covx, tx, nx){  ## lam, gam, zeta
  ## cx, dx, ex, fx: coefs for C_plus and C_minus
  c_theta<-c(1, -x, cx+dx*abs(x), ex, fx*abs(x))
  se<-sqrt(t(c_theta)%*%covx%*%c_theta)/sqrt(nx)
  lams + zeta_y + gams*x + zeta_d*abs(x) + tx * se
  
}

##-----------------------------------------------------------
## Solve the minimization problem of Stoye (2009)
stoye_ci_min_length<-function(theta_l, theta_u, sigma_l,
                              sigma_u, N, rho, tau = 0.05) {
  
  # 1. Shrinkage of the width (Stoye 2009, p.1306-1307)
  # b_N -> 0 and sqrt(N) * b_N -> Inf; in t-stat units the threshold is sqrt(log log N)
  delta_hat <- theta_u - theta_l
  b_N <- sqrt(log(log(N)) / N)*max(sigma_u, sigma_l)
  delta_star <- if (delta_hat > b_N) delta_hat else 0
  
  eval_f <- function(x) x[1] * sigma_l + x[2] * sigma_u
  
  # nloptr: inequality constraints must satisfy g(x) <= 0
  eval_g_ineq <- function(x) {
    cl <- x[1]
    cu <- x[2]
    r <- rho
    term_u <- (sqrt(N) * delta_star) / sigma_u
    term_l <- (sqrt(N) * delta_star) / sigma_l
    
    if (r < 0.999 && r > -0.999) {
      denom <- sqrt(1 - r^2)
      prob1 <- integrate(function(z) pnorm((r * z + cu + term_u) / denom) * dnorm(z),
                         lower = -Inf, upper = cl)$value
      prob2 <- integrate(function(z) pnorm((r * z + cl + term_l) / denom) * dnorm(z),
                         lower = -Inf, upper = cu)$value
    } else if (r >= 0.999) {
      prob1 <- max(0, pnorm(cl) - pnorm(-cu - term_u))
      prob2 <- max(0, pnorm(cu) - pnorm(-cl - term_l))
    } else {
      prob1 <- pnorm(min(cl, cu + term_u))
      prob2 <- pnorm(min(cu, cl + term_l))
    }
    c((1 - tau) - prob1, (1 - tau) - prob2)
  }
  
  x0 <- c(qnorm(1 - tau / 2), qnorm(1 - tau / 2))  # feasible start
  opts <- list("algorithm" = "NLOPT_LN_COBYLA", "xtol_rel" = 1.0e-6, "maxeval" = 1000)
  res <- nloptr(x0 = x0, eval_f = eval_f, eval_g_ineq = eval_g_ineq, opts = opts)
  
  c_l_opt <- res$solution[1]
  c_u_opt <- res$solution[2]
  ci_lower <- theta_l - c_l_opt * (sigma_l / sqrt(N))
  ci_upper <- theta_u + c_u_opt * (sigma_u / sqrt(N))
  
  # Empty set only if the interval inverts, as in eq. (39) of the paper
  if (ci_lower > ci_upper) {
    ci_lower <- NA
    ci_upper <- NA
  }
  
  list(ci_lower = ci_lower, ci_upper = ci_upper,
       c_l = c_l_opt, c_u = c_u_opt,
       ci_length = ci_upper - ci_lower,
       delta_star = delta_star) #b_N = b_N, nloptr_status = res$status)
}

## Refine each endpoint with the two grid points around it
refine <- function(i_in, i_out) {
  if (i_out < 1 || i_out > nrow(result)) return(result$x[i_in])
  r <- result[c(i_in, i_out), ]
  f <- if (r$ci_lower[2] > 0) r$ci_lower else r$ci_upper   # which end crossed 0
  if (anyNA(f)) return(result$x[i_in])
  approx(x = f, y = r$x, xout = 0)$y
}