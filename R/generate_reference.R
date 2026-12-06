#' Generate Monte Carlo Reference Distribution
#'
#' Generates a reference distribution by repeatedly resplitting the full
#' (combined) dataset and computing each measure on each resplit. Because
#' the same pool — including any contamination — is used for both the
#' observed statistics and every reference split, the resulting empirical
#' p-values answer a coherent permutation null: "is the observed split
#' unusual relative to random splits of these same data?"
#'
#' All four measures (MDAS, energy distance, MMD, and the max Bonferroni-
#' adjusted KS statistic) are computed on each resplit so that every
#' component p-value is derived from the same contamination-matched
#' reference distribution before Cauchy combination.
#'
#' @param X_full Full data matrix (combined training + test).
#' @param split_ratio Training proportion (default 0.8).
#' @param n_replications Number of Monte Carlo replications (default 500).
#' @param alpha_mcd MCD coverage parameter (default 0.75).
#' @param n_cores Number of cores for parallel computation.
#' @param verbose Print progress messages.
#' @return Data frame with columns mdas, energy, mmd, ks_max (one row per
#'   replication). Rows with any NA are removed.
#' @export
generate_reference <- function(
    X_full,
    split_ratio = 0.8,
    n_replications = 500,
    alpha_mcd = 0.75,
    n_cores = 1,
    verbose = TRUE
) {
  X_full <- as.matrix(X_full)
  n_total <- nrow(X_full)
  n_train <- floor(n_total * split_ratio)
  p <- ncol(X_full)
  measures <- c("mdas", "energy", "mmd", "ks_max")

  if (n_cores > 1) {
    cl <- parallel::makeCluster(n_cores)
    doParallel::registerDoParallel(cl)
    `%dopar%` <- foreach::`%dopar%`
  } else {
    `%dopar%` <- foreach::`%do%`
  }

  results <- foreach::foreach(
    rep = 1:n_replications,
    .combine = rbind,
    .packages = c("robustbase", "energy", "MASS")
  ) %dopar% {
    idx_train <- sample(n_total, n_train)
    X_tr <- X_full[idx_train, ]
    X_te <- X_full[-idx_train, ]

    # Max KS statistic across features (same quantity as ks_battery$max_stat).
    # Computed on each resplit so the empirical p-value shares the same
    # contamination-matched reference as the other three measures.
    ks_tests  <- lapply(seq_len(p), function(j)
      suppressWarnings(ks.test(X_tr[, j], X_te[, j], exact = FALSE)))
    ks_max_stat <- max(sapply(ks_tests, `[[`, "statistic"))

    c(
      mdas   = robust_mdas(X_tr, X_te, alpha = alpha_mcd)$lambda,
      energy = energy_distance(X_tr, X_te),
      mmd    = mmd(X_tr, X_te),
      ks_max = ks_max_stat
    )
  }

  if (n_cores > 1) parallel::stopCluster(cl)

  results_df <- as.data.frame(results)
  colnames(results_df) <- measures
  na.omit(results_df)
}
