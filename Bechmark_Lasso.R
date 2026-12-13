library(glmnet)

# ============================================================
# 1. Fit standard LASSO with BIC-selected lambda
# ============================================================

fit_standard_lasso_bic <- function(y, x) {
  
  y <- as.numeric(y)
  n <- nrow(x)
  p <- ncol(x)
  
  fit <- glmnet(
    x = x,
    y = y,
    alpha = 1,
    intercept = TRUE,
    standardize = FALSE
  )
  
  lambda_seq <- fit$lambda
  
  bic_values <- numeric(length(lambda_seq))
  rss_values <- numeric(length(lambda_seq))
  k_values <- numeric(length(lambda_seq))
  
  for (j in seq_along(lambda_seq)) {
    
    beta_j <- as.numeric(coef(fit, s = lambda_seq[j]))
    
    intercept_j <- beta_j[1]
    slopes_j <- beta_j[-1]
    
    y_hat <- intercept_j + x %*% slopes_j
    rss <- sum((y - y_hat)^2)
    
    k <- sum(abs(slopes_j) > 1e-6)
    
    # Gaussian log-likelihood based BIC
    # -2 logLik = n * log(RSS/n) up to constants
    bic <- n * log(rss / n) + k * log(n)
    
    bic_values[j] <- bic
    rss_values[j] <- rss
    k_values[j] <- k
  }
  
  best_id <- which.min(bic_values)
  best_lambda <- lambda_seq[best_id]
  
  beta_best <- as.numeric(coef(fit, s = best_lambda))
  
  list(
    beta0 = beta_best[1],
    beta = beta_best[-1],
    lambda = best_lambda,
    bic = bic_values[best_id],
    rss = rss_values[best_id],
    k = k_values[best_id],
    glmnet_fit = fit,
    bic_path = data.frame(
      lambda = lambda_seq,
      bic = bic_values,
      rss = rss_values,
      k = k_values
    )
  )
}


# ============================================================
# 2. Selection metrics for pooled benchmark
# ============================================================

selection_metrics_binary <- function(beta_est, beta1_true, beta2_true, tol = 1e-6) {
  
  est_nonzero <- abs(beta_est) > tol
  
  # Union support: relevant if nonzero in either mixture component
  true_nonzero <- (abs(beta1_true) > tol) | (abs(beta2_true) > tol)
  
  TP <- sum(est_nonzero & true_nonzero)
  TN <- sum(!est_nonzero & !true_nonzero)
  FP <- sum(est_nonzero & !true_nonzero)
  FN <- sum(!est_nonzero & true_nonzero)
  
  sensitivity <- ifelse((TP + FN) == 0, NA, TP / (TP + FN))
  specificity <- ifelse((TN + FP) == 0, NA, TN / (TN + FP))
  precision   <- ifelse((TP + FP) == 0, NA, TP / (TP + FP))
  accuracy    <- (TP + TN) / length(beta_est)
  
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
    exact_support = exact_support,
    TP = TP,
    TN = TN,
    FP = FP,
    FN = FN
  )
}

# ============================================================
# 3. One replication for standard LASSO benchmark
# ============================================================

run_one_rep_lasso_benchmark <- function(scenario, n = NULL, p = NULL, seed = NULL) {
  
  dat <- generate_scenario_data(
    scenario = scenario,
    n = n,
    p = p
  )
  
  fit_warning <- FALSE
  
  fit <- withCallingHandlers(
    try(fit_standard_lasso_bic(dat$y, dat$x), silent = TRUE),
    warning = function(w) {
      fit_warning <<- TRUE
      invokeRestart("muffleWarning")
    }
  )
  
  if (inherits(fit, "try-error")) {
    return(data.frame(
      scenario = scenario,
      n = dat$n,
      p = dat$p,
      converged = 0,
      warning_flag = as.integer(fit_warning),
      lambda = NA,
      bic = NA,
      rss = NA,
      k = NA,
      sens = NA,
      spec = NA,
      prec = NA,
      acc = NA,
      f1 = NA,
      exact = NA
    ))
  }
  
  m <- selection_metrics_binary(
    beta_est = fit$beta,
    beta1_true = dat$betas1,
    beta2_true = dat$betas2
  )
  
  data.frame(
    scenario = scenario,
    n = dat$n,
    p = dat$p,
    converged = 1,
    warning_flag = as.integer(fit_warning),
    
    lambda = fit$lambda,
    bic = fit$bic,
    rss = fit$rss,
    k = fit$k,
    
    sens = unname(m["sensitivity"]),
    spec = unname(m["specificity"]),
    prec = unname(m["precision"]),
    acc = unname(m["accuracy"]),
    f1 = unname(m["f1"]),
    exact = unname(m["exact_support"]),
    
    TP = unname(m["TP"]),
    TN = unname(m["TN"]),
    FP = unname(m["FP"]),
    FN = unname(m["FN"])
  )
}

# ============================================================
# 4. Monte Carlo runner
# ============================================================

run_mc_lasso_benchmark <- function(scenario, n = NULL, p = NULL, R = 100) {
  
  out <- vector("list", R)
  
  for (r in 1:R) {
    out[[r]] <- run_one_rep_lasso_benchmark(
      scenario = scenario,
      n = n,
      p = p,
      seed = seed + r
    )
    
    if (r %% 10 == 0) {
      cat("Benchmark LASSO | Scenario", scenario, "| replication", r, "of", R, "\n")
    }
  }
  
  do.call(rbind, out)
}

# ============================================================
# 5. Summary function
# ============================================================

safe_mean <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0) return(NA_real_)
  mean(x)
}

summarize_lasso_benchmark <- function(res) {
  
  ok <- res[res$converged == 1, , drop = FALSE]
  
  data.frame(
    scenario = unique(res$scenario),
    n = unique(res$n),
    p = unique(res$p),
    R = nrow(res),
    
    conv_rate = safe_mean(res$converged),
    warning_rate = safe_mean(res$warning_flag),
    
    avg_lambda = safe_mean(ok$lambda),
    avg_bic = safe_mean(ok$bic),
    avg_rss = safe_mean(ok$rss),
    avg_k = safe_mean(ok$k),
    
    sens = safe_mean(ok$sens),
    spec = safe_mean(ok$spec),
    prec = safe_mean(ok$prec),
    acc = safe_mean(ok$acc),
    f1 = safe_mean(ok$f1),
    exact = safe_mean(ok$exact),
    
    avg_TP = safe_mean(ok$TP),
    avg_TN = safe_mean(ok$TN),
    avg_FP = safe_mean(ok$FP),
    avg_FN = safe_mean(ok$FN)
  )
}

bench1 <- run_mc_lasso_benchmark(scenario = 1, n = 200, R = 100)
sum_bench1 <- summarize_lasso_benchmark(bench1)

bench2 <- run_mc_lasso_benchmark(scenario = 2, n = 200, R = 100)
sum_bench2 <- summarize_lasso_benchmark(bench2)

bench3 <- run_mc_lasso_benchmark(scenario = 3, n = 200, R = 100)
sum_bench3 <- summarize_lasso_benchmark(bench3)

bench4A <- run_mc_lasso_benchmark(scenario = 4, n = 200, p = 100, R = 100)
sum_bench4A <- summarize_lasso_benchmark(bench4A)

bench4B <- run_mc_lasso_benchmark(scenario = 5, n = 100, p = 200, R = 100)
sum_bench4B <- summarize_lasso_benchmark(bench4B)

benchmark_results <- rbind(
  sum_bench1,
  sum_bench2,
  sum_bench3,
  sum_bench4A,
  sum_bench4B
)

benchmark_results
