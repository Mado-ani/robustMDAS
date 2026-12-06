#' Sensitivity Analysis for MCD Coverage Parameter
#'
#' @param X_train Training data matrix.
#' @param X_test Test data matrix.
#' @param alpha_values Vector of coverage parameters to test.
#' @param n_replications Monte Carlo replications.
#' @return Data frame with results for each alpha.
#'
#' @export
sensitivity_mcd_alpha <- function(
    X_train,
    X_test,
    alpha_values = c(0.5, 0.6, 0.75, 0.85, 0.9),
    n_replications = 200
) {
  
  results <- data.frame()
  
  for (alpha in alpha_values) {
    cat("Testing alpha =", alpha, "\n")
    
    mdas_res <- robust_mdas(X_train, X_test, alpha = alpha, return_components = TRUE)
    
    X_full <- rbind(X_train, X_test)
    n_total <- nrow(X_full)
    n_tr <- nrow(X_train)
    
    ref_values <- numeric(n_replications)
    for (i in 1:n_replications) {
      idx_train <- sample(n_total, n_tr)
      # Use nsamp = 500 to match the main diagnostic and avoid exhaustive
      # subset search (nsamp = "best") which is prohibitively slow.
      ref_mdas <- robustbase::covMcd(X_full[idx_train, ], alpha = alpha,
                                     nsamp = 500, maxcsteps = 200)
      ref_tr   <- robustbase::covMcd(X_full[idx_train, ], alpha = alpha,
                                     nsamp = 500, maxcsteps = 200)
      ref_te   <- robustbase::covMcd(X_full[-idx_train, ], alpha = alpha,
                                     nsamp = 500, maxcsteps = 200)
      n_tr_ref <- length(idx_train)
      n_te_ref <- n_total - n_tr_ref
      Sp <- ((n_tr_ref-1)*ref_tr$cov + (n_te_ref-1)*ref_te$cov) / (n_tr_ref+n_te_ref-2)
      ev <- eigen(Sp, symmetric = TRUE, only.values = TRUE)$values
      if (min(ev) < 1e-8) Sp <- Sp + diag(1e-6, ncol(Sp))
      Si <- solve(Sp)
      dXY <- mean(apply(sweep(X_full[idx_train,],  2, ref_te$center), 1,
                        function(x) as.numeric(t(x) %*% Si %*% x)))
      dYX <- mean(apply(sweep(X_full[-idx_train,], 2, ref_tr$center), 1,
                        function(x) as.numeric(t(x) %*% Si %*% x)))
      ref_values[i] <- (dXY + dYX) / 2
    }
    
    p_value <- empirical_p_value(mdas_res$lambda, ref_values)
    
    results <- rbind(results, data.frame(
      alpha = alpha,
      breakdown = 1 - alpha,
      observed_mdas = mdas_res$lambda,
      mean_ref = mean(ref_values),
      sd_ref = sd(ref_values),
      p_value = p_value,
      reject = p_value < 0.05,
      mean_component = mdas_res$mean_component,
      cov_component = mdas_res$cov_component
    ))
  }
  
  results
}
