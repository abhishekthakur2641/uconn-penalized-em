library(MASS)

# ============================================================
# 1. DATA GENERATOR
# ============================================================

generate_scenario_data <- function(scenario, n = NULL, p = NULL, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  
  Sigma1 <- 1
  Sigma2 <- 1
  pii <- c(0.3, 0.7)
  
  if (scenario == 1) {
    if (is.null(n)) n <- 200
    p <- 10
    
    x <- matrix(runif(n * p, -1, 1), ncol = p)
    betas1 <- c(1.5, 2.0, 1.0, 2.5, rep(0, p - 4))
    betas2 <- c(2.5, -1.5, -2.0, rep(0, p - 3))
  }
  
  if (scenario == 2) {
    if (is.null(n)) n <- 200
    p <- 10
    rho <- 0.6
    SigmaX <- outer(1:p, 1:p, function(i, j) rho^abs(i - j))
    x <- MASS::mvrnorm(n = n, mu = rep(0, p), Sigma = SigmaX)
    betas1 <- c(1.5, 2.0, 1.0, 2.5, rep(0, p - 4))
    betas2 <- c(2.5, -1.5, -2.0, rep(0, p - 3))
  }
  
  if (scenario == 3) {
    if (is.null(n)) n <- 200
    p <- 20
    rho <- 0.6
    SigmaX <- outer(1:p, 1:p, function(i, j) rho^abs(i - j))
    x <- MASS::mvrnorm(n = n, mu = rep(0, p), Sigma = SigmaX)
    betas1 <- c(1.5, 1.2, 1.0, 0.8, 0, 0.7, 0, rep(0, p - 7))
    betas2 <- c(1.5, 0, 0, 1.0, 1.2, 0, 0.9, rep(0, p - 7))
  }
  
  if (scenario == 4) {
    n <- 200
    p <- 100
    x <- matrix(runif(n * p, -1, 1), ncol = p)
    x <- scale(x)
    
    betas1 <- rep(0, p)
    betas2 <- rep(0, p)
    betas1[1:5] <- c(1.5, 1.2, 1.0, 0.8, 0.7)
    betas2[c(1, 4, 5, 6, 7)] <- c(1.5, 1.0, 1.2, 0.9, 0.8)
  }
  
  if (scenario == 5) {
    n <- 100
    p <- 200
    x <- matrix(runif(n * p, -1, 1), ncol = p)
    x <- scale(x)
    
    betas1 <- rep(0, p)
    betas2 <- rep(0, p)
    betas1[1:8] <- c(1.5, 1.3, 1.1, 1.0, 0.9, 0.8, 0.7, 0.6)
    betas2[c(1, 4, 5, 9, 10, 11, 12, 13)] <- c(1.4, 1.1, 1.0, 0.9, 0.8, 0.8, 0.7, 0.6)
  }
  
  if (!scenario %in% 1:5) stop("Unknown scenario.")
  
  mu1 <- as.vector(x %*% betas1)
  mu2 <- as.vector(x %*% betas2)
  
  z_true <- sample(1:2, size = n, replace = TRUE, prob = pii)
  y <- numeric(n)
  
  for (i in 1:n) {
    if (z_true[i] == 1) {
      y[i] <- rnorm(1, mean = mu1[i], sd = sqrt(Sigma1))
    } else {
      y[i] <- rnorm(1, mean = mu2[i], sd = sqrt(Sigma2))
    }
  }
  
  return(list(
    x = x,
    y = matrix(y, ncol = 1),
    z_true = z_true,
    betas1 = betas1,
    betas2 = betas2,
    pii = pii,
    Sigma1 = Sigma1,
    Sigma2 = Sigma2,
    scenario = scenario,
    n = n,
    p = p
  ))
}

# ============================================================
# 2. FIT WRAPPER
# ============================================================

fit_mix_model <- function(scenario, y, x) {
  if (scenario %in% c(1, 2, 3)) {
    return(
      mixReg.lasso.effic(
        y, x, g = 2,
        get.init = TRUE,
        criteria = TRUE,
        group = FALSE,
        error = 0.00001,
        iter.max = 100,
        obs.prob = TRUE,
        kmeans.param = NULL
      )
    )
  }
  
  if (scenario %in% c(4, 5)) {
    return(
      mixReg.lasso.effic1(
        y, x, g = 2,
        get.init = TRUE,
        criteria = TRUE,
        group = FALSE,
        error = 0.00001,
        iter.max = 100,
        obs.prob = TRUE,
        kmeans.param = NULL
      )
    )
  }
  
  stop("Unknown scenario.")
}

# ============================================================
# 3. EXTRACTION HELPERS
# ============================================================

extract_beta_hat <- function(est_obj, p) {
  A <- est_obj$Abetas
  
  if (!is.matrix(A)) stop("Abetas is not a matrix.")
  if (nrow(A) == p && ncol(A) == 2) return(A)
  if (nrow(A) == 2 && ncol(A) == p) return(t(A))
  if (length(A) == 2 * p) return(matrix(A, nrow = p, ncol = 2))
  
  stop("Could not extract p x 2 beta matrix from Abetas.")
}

extract_posterior <- function(fit) {
  possible_names <- c(
    "posterior",
    "obs.prob",
    "obs_prob",
    "tau",
    "E",
    "prob",
    "zprob"
  )
  
  for (nm in possible_names) {
    if (!is.null(fit[[nm]]) && is.matrix(fit[[nm]])) {
      P <- fit[[nm]]
      if (ncol(P) == 2) return(P)
      if (nrow(P) == 2) return(t(P))
    }
  }
  
  return(NULL)
}

extract_fit_indices <- function(est_obj) {
  c(
    aic = if (!is.null(est_obj$aic)) est_obj$aic else NA_real_,
    bic = if (!is.null(est_obj$bic)) est_obj$bic else NA_real_,
    icl = if (!is.null(est_obj$icl)) est_obj$icl else NA_real_,
    BICp = if (!is.null(est_obj$BICp)) est_obj$BICp else NA_real_,
    edc = if (!is.null(est_obj$edc)) est_obj$edc else NA_real_,
    iter = if (!is.null(est_obj$iter)) est_obj$iter else NA_real_,
    pii1 = if (!is.null(est_obj$pii)) est_obj$pii[1] else NA_real_,
    pii2 = if (!is.null(est_obj$pii)) est_obj$pii[2] else NA_real_,
    lambda1 = if (!is.null(est_obj$lambda)) est_obj$lambda[1, 1] else NA_real_,
    lambda2 = if (!is.null(est_obj$lambda)) est_obj$lambda[2, 1] else NA_real_,
    sigma21 = if (!is.null(est_obj$sigma2)) est_obj$sigma2[1] else NA_real_,
    sigma22 = if (!is.null(est_obj$sigma2)) est_obj$sigma2[2] else NA_real_
  )
}

# ============================================================
# 4. LABEL MATCHING
# ============================================================

match_labels <- function(beta_hat, beta1_true, beta2_true) {
  loss_identity <-
    sum((beta_hat[, 1] - beta1_true)^2) +
    sum((beta_hat[, 2] - beta2_true)^2)
  
  loss_swap <-
    sum((beta_hat[, 1] - beta2_true)^2) +
    sum((beta_hat[, 2] - beta1_true)^2)
  
  if (loss_identity <= loss_swap) {
    list(beta_hat = beta_hat, swapped = FALSE)
  } else {
    list(beta_hat = beta_hat[, c(2, 1), drop = FALSE], swapped = TRUE)
  }
}

# ============================================================
# 5. METRICS
# ============================================================

compute_mse <- function(beta_est, beta_true) {
  mean((beta_est - beta_true)^2)
}

selection_metrics <- function(beta_est, beta_true, tol = 1e-6) {
  est_nonzero <- abs(beta_est) > tol
  true_nonzero <- abs(beta_true) > tol
  
  TP <- sum(est_nonzero & true_nonzero)
  TN <- sum(!est_nonzero & !true_nonzero)
  FP <- sum(est_nonzero & !true_nonzero)
  FN <- sum(!est_nonzero & true_nonzero)
  
  sensitivity <- ifelse((TP + FN) == 0, NA, TP / (TP + FN))
  specificity <- ifelse((TN + FP) == 0, NA, TN / (TN + FP))
  precision <- ifelse((TP + FP) == 0, NA, TP / (TP + FP))
  accuracy <- (TP + TN) / length(beta_true)
  f1 <- ifelse(
    is.na(precision) || is.na(sensitivity) || (precision + sensitivity) == 0,
    NA,
    2 * precision * sensitivity / (precision + sensitivity)
  )
  exact_support <- as.integer(all(est_nonzero == true_nonzero))
  
  c(
    sensitivity = sensitivity,
    specificity = specificity,
    precision = precision,
    accuracy = accuracy,
    f1 = f1,
    exact_support = exact_support
  )
}

# ============================================================
# 6. ONE REPLICATION
# ============================================================

run_one_rep <- function(scenario, n = NULL, p = NULL, seed = NULL) {
  dat <- generate_scenario_data(scenario = scenario, n = n, p = p, seed = seed)
  
  fit_warning <- FALSE
  
  fit <- withCallingHandlers(
    try(fit_mix_model(dat$scenario, dat$y, dat$x), silent = TRUE),
    warning = function(w) {
      fit_warning <<- TRUE
      invokeRestart("muffleWarning")
    }
  )
  
  empty_result <- function(converged_value) {
    data.frame(
      scenario = scenario,
      n = dat$n,
      p = dat$p,
      converged = converged_value,
      warning_flag = as.integer(fit_warning),
      
      rmse1 = NA,
      rmse2 = NA,
      rmse_total = NA,
      class_error = NA,
      
      sens1 = NA, spec1 = NA, prec1 = NA, acc1 = NA, f1_1 = NA, exact1 = NA,
      sens2 = NA, spec2 = NA, prec2 = NA, acc2 = NA, f1_2 = NA, exact2 = NA,
      
      aic = NA, bic = NA, icl = NA, BICp = NA, edc = NA, iter = NA,
      pii1 = NA, pii2 = NA,
      lambda1 = NA, lambda2 = NA,
      sigma21 = NA, sigma22 = NA,
      
      swapped = NA
    )
  }
  
  if (inherits(fit, "try-error")) return(empty_result(0))
  
  beta_hat <- try(extract_beta_hat(fit, dat$p), silent = TRUE)
  if (inherits(beta_hat, "try-error")) return(empty_result(0))
  
  matched <- match_labels(beta_hat, dat$betas1, dat$betas2)
  beta_hat_m <- matched$beta_hat
  
  post_prob <- extract_posterior(fit)
  class_error <- NA
  
  if (!is.null(post_prob)) {
    z_hat <- apply(post_prob, 1, which.max)
    
    if (matched$swapped) {
      z_hat <- ifelse(z_hat == 1, 2, 1)
    }
    
    class_error <- mean(z_hat != dat$z_true)
  }
  
  m1 <- selection_metrics(beta_hat_m[, 1], dat$betas1)
  m2 <- selection_metrics(beta_hat_m[, 2], dat$betas2)
  
  rmse1 <- sqrt(compute_mse(beta_hat_m[, 1], dat$betas1))
  rmse2 <- sqrt(compute_mse(beta_hat_m[, 2], dat$betas2))
  
  fit_idx <- extract_fit_indices(fit)
  
  data.frame(
    scenario = scenario,
    n = dat$n,
    p = dat$p,
    converged = 1,
    warning_flag = as.integer(fit_warning),
    
    rmse1 = rmse1,
    rmse2 = rmse2,
    rmse_total = rmse1 + rmse2,
    class_error = class_error,
    
    sens1 = unname(m1["sensitivity"]),
    spec1 = unname(m1["specificity"]),
    prec1 = unname(m1["precision"]),
    acc1 = unname(m1["accuracy"]),
    f1_1 = unname(m1["f1"]),
    exact1 = unname(m1["exact_support"]),
    
    sens2 = unname(m2["sensitivity"]),
    spec2 = unname(m2["specificity"]),
    prec2 = unname(m2["precision"]),
    acc2 = unname(m2["accuracy"]),
    f1_2 = unname(m2["f1"]),
    exact2 = unname(m2["exact_support"]),
    
    aic = unname(fit_idx["aic"]),
    bic = unname(fit_idx["bic"]),
    icl = unname(fit_idx["icl"]),
    BICp = unname(fit_idx["BICp"]),
    edc = unname(fit_idx["edc"]),
    iter = unname(fit_idx["iter"]),
    pii1 = unname(fit_idx["pii1"]),
    pii2 = unname(fit_idx["pii2"]),
    lambda1 = unname(fit_idx["lambda1"]),
    lambda2 = unname(fit_idx["lambda2"]),
    sigma21 = unname(fit_idx["sigma21"]),
    sigma22 = unname(fit_idx["sigma22"]),
    
    swapped = matched$swapped
  )
}

# ============================================================
# 7. MONTE CARLO RUNNER
# ============================================================

run_mc <- function(scenario, n = NULL, p = NULL, R = 100, seed = 123) {
  out <- vector("list", R)
  
  for (r in 1:R) {
    out[[r]] <- run_one_rep(
      scenario = scenario,
      n = n,
      p = p,
      seed = seed + r
    )
    
    if (r %% 10 == 0) {
      cat("Scenario", scenario, "| replication", r, "of", R, "\n")
    }
  }
  
  do.call(rbind, out)
}

# ============================================================
# 8. SAFE SUMMARY
# ============================================================

safe_mean <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0) return(NA_real_)
  mean(x)
}

summarize_mc <- function(res) {
  ok <- res[res$converged == 1, , drop = FALSE]
  
  data.frame(
    scenario = unique(res$scenario),
    n = unique(res$n),
    p = unique(res$p),
    R = nrow(res),
    
    conv_rate = safe_mean(res$converged),
    warning_rate = safe_mean(res$warning_flag),
    swap_rate = safe_mean(ok$swapped),
    
    rmse1 = safe_mean(ok$rmse1),
    rmse2 = safe_mean(ok$rmse2),
    rmse_avg = safe_mean((ok$rmse1 + ok$rmse2) / 2),
    rmse_total = safe_mean(ok$rmse_total),
    class_error = safe_mean(ok$class_error),
    
    sens = safe_mean((ok$sens1 + ok$sens2) / 2),
    spec = safe_mean((ok$spec1 + ok$spec2) / 2),
    prec = safe_mean((ok$prec1 + ok$prec2) / 2),
    acc = safe_mean((ok$acc1 + ok$acc2) / 2),
    f1 = safe_mean((ok$f1_1 + ok$f1_2) / 2),
    exact = safe_mean((ok$exact1 + ok$exact2) / 2),
    
    avg_aic = safe_mean(ok$aic),
    avg_bic = safe_mean(ok$bic),
    avg_icl = safe_mean(ok$icl),
    avg_BICp = safe_mean(ok$BICp),
    avg_edc = safe_mean(ok$edc),
    avg_iter = safe_mean(ok$iter),
    
    avg_pii1 = safe_mean(ok$pii1),
    avg_pii2 = safe_mean(ok$pii2),
    avg_lambda1 = safe_mean(ok$lambda1),
    avg_lambda2 = safe_mean(ok$lambda2),
    avg_sigma21 = safe_mean(ok$sigma21),
    avg_sigma22 = safe_mean(ok$sigma22)
  )
}

# ============================================================
# 9. RUN ALL SCENARIOS
# ============================================================

mc1 <- run_mc(scenario = 1, n = 200, R = 100)
sum1 <- summarize_mc(mc1)

mc2 <- run_mc(scenario = 2, n = 200, R = 100)
sum2 <- summarize_mc(mc2)

mc3 <- run_mc(scenario = 3, n = 200, R = 100)
sum3 <- summarize_mc(mc3)

mc4A <- run_mc(scenario = 4, n = 200, p = 100, R = 100)
sum4A <- summarize_mc(mc4A)

mc4B <- run_mc(scenario = 5, n = 100, p = 200, R = 100)
sum4B <- summarize_mc(mc4B)

all_results <- rbind(sum1, sum2, sum3, sum4A, sum4B)

all_results

all_results[, c(
  "scenario", "n", "p", "conv_rate", "warning_rate", "swap_rate",
  "rmse_total", "class_error",
  "sens", "spec", "prec", "acc", "f1",
  "avg_aic", "avg_bic", "avg_iter"
)]