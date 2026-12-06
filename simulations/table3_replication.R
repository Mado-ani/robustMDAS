# rerun_table3.R  — fast version
#
# Place in the REPO ROOT (same folder that contains the R/ subfolder).
# Then:
#   setwd(".../robustMDAS-main")
#   source("rerun_table3.R")
#
# Runtime: ~5-15 minutes single-threaded.
# Required packages: robustbase, energy, MASS

set.seed(2024)

# Source every file in R/ (not this script — this file is in the root)
for (f in list.files("R", pattern = "\\.R$", full.names = TRUE)) {
  tryCatch(source(f), error = function(e)
    cat("Note: could not source", basename(f), ":", conditionMessage(e), "\n"))
}

# --- Fast MCD wrapper: fixed nsamp instead of "best" ---
fast_mcd <- function(X, alpha = 0.75) {
  robustbase::covMcd(X, alpha = alpha, nsamp = 500, maxcsteps = 200)
}

# --- Fast robust_mdas using fixed-nsamp MCD ---
fast_robust_mdas <- function(X_train, X_test, alpha_mcd = 0.75) {
  X_train <- as.matrix(X_train)
  X_test  <- as.matrix(X_test)
  n_tr <- nrow(X_train);  n_te <- nrow(X_test);  p <- ncol(X_train)

  mcd_tr <- fast_mcd(X_train, alpha = alpha_mcd)
  mcd_te <- fast_mcd(X_test,  alpha = alpha_mcd)

  Sp <- ((n_tr-1)*mcd_tr$cov + (n_te-1)*mcd_te$cov) / (n_tr+n_te-2)
  ev <- eigen(Sp, symmetric=TRUE, only.values=TRUE)$values
  if (min(ev) < 1e-8) Sp <- Sp + diag(1e-6, p)
  Si <- solve(Sp)

  dXY <- mean(apply(sweep(X_train,2,mcd_te$center), 1,
                    function(x) as.numeric(t(x) %*% Si %*% x)))
  dYX <- mean(apply(sweep(X_test, 2,mcd_tr$center), 1,
                    function(x) as.numeric(t(x) %*% Si %*% x)))
  (dXY + dYX) / 2
}

# --- Self-contained generate_reference (plain loop, fast MCD, no foreach) ---
generate_reference <- function(X_full, split_ratio = 0.8,
                                n_replications = 200, alpha_mcd = 0.75,
                                verbose = TRUE) {
  X_full  <- as.matrix(X_full)
  n_total <- nrow(X_full);  n_train <- floor(n_total * split_ratio)
  p       <- ncol(X_full)
  out <- matrix(NA_real_, nrow=n_replications, ncol=4,
                dimnames=list(NULL, c("mdas","energy","mmd","ks_max")))
  for (rep in seq_len(n_replications)) {
    if (verbose && rep %% 50 == 0)
      cat("    ref rep", rep, "/", n_replications, "\n")
    idx <- sample(n_total, n_train)
    Xtr <- X_full[idx,];  Xte <- X_full[-idx,]
    ks_st <- sapply(seq_len(p), function(j)
      suppressWarnings(ks.test(Xtr[,j], Xte[,j], exact=FALSE)$statistic))
    out[rep,] <- c(
      mdas   = tryCatch(fast_robust_mdas(Xtr, Xte, alpha_mcd), error=function(e) NA),
      energy = tryCatch(energy_distance(Xtr, Xte),              error=function(e) NA),
      mmd    = tryCatch(mmd(Xtr, Xte),                          error=function(e) NA),
      ks_max = max(ks_st)
    )
  }
  as.data.frame(na.omit(out))
}

# --- Experiment parameters ---
n_total        <- 200
split_ratio    <- 0.8
n_contam       <- 5
n_replications <- 200   # reference replications per outer sim
n_sim          <- 50    # outer simulations (sufficient for a stable table)
alpha          <- 0.05

cat("Table 3 rerun (fast): n =", n_total, "| outliers =", n_contam,
    "| ref reps =", n_replications, "| outer sims =", n_sim, "\n\n")

results_rows <- vector("list", n_sim)

for (sim in seq_len(n_sim)) {
  set.seed(1000 + sim)
  cat("Outer sim", sim, "/", n_sim, "\n")

  dat   <- simulate_clinical_data(n=n_total, task="sepsis",
                                  contamination_rate=0, seed=1000+sim)
  dat   <- preprocess_clinical_data(dat)
  fcols <- setdiff(names(dat), "outcome")
  X     <- as.matrix(dat[, fcols])

  n_train   <- floor(n_total * split_ratio)
  train_idx <- sample(n_total, n_train)
  Xtr <- X[train_idx,];  Xte <- X[-train_idx,]

  # Inject outliers into test set only
  cidx <- sample(nrow(Xte), min(n_contam, nrow(Xte)))
  Xte[cidx, "creatinine"] <- Xte[cidx, "creatinine"] * runif(length(cidx), 5, 15)

  Xfull <- rbind(Xtr, Xte)

  # Robust MDAS — corrected contamination-matched reference
  ref <- generate_reference(Xfull, split_ratio=split_ratio,
                             n_replications=n_replications,
                             alpha_mcd=0.75, verbose=TRUE)

  obs_ks <- max(sapply(seq_len(ncol(Xtr)), function(j)
    suppressWarnings(ks.test(Xtr[,j], Xte[,j], exact=FALSE)$statistic)))

  pv <- c(
    mdas   = empirical_p_value(fast_robust_mdas(Xtr,Xte), ref$mdas),
    energy = empirical_p_value(energy_distance(Xtr,Xte),  ref$energy),
    mmd    = empirical_p_value(mmd(Xtr,Xte),              ref$mmd),
    ks     = empirical_p_value(obs_ks,                    ref$ks_max)
  )
  p_robust <- cauchy_combination(pv)

  # Energy permutation test (R=199 for speed)
  energy_p <- energy::eqdist.etest(Xfull, sizes=c(nrow(Xtr),nrow(Xte)), R=199)$p.value

  # MMD permutation (199 permutations)
  obs_mmd2 <- mmd(Xtr, Xte)
  mmd_perm <- replicate(199, {
    pm <- sample(nrow(Xfull))
    mmd(Xfull[pm[seq_len(nrow(Xtr))],], Xfull[pm[(nrow(Xtr)+1):nrow(Xfull)],])
  })
  mmd_p <- (1 + sum(mmd_perm >= obs_mmd2)) / 200

  results_rows[[sim]] <- data.frame(
    sim=sim,
    robust_p=p_robust,  robust_reject=(p_robust <= alpha),
    energy_p=energy_p,  energy_reject=(energy_p <= alpha),
    mmd_p=mmd_p,        mmd_reject=(mmd_p <= alpha)
  )
}

results <- do.call(rbind, results_rows)

cat("\n===== Table 3 (corrected) =====\n")
cat(sprintf("%-32s %8s %16s\n","Method","Mean p","False-reject rate"))
cat(strrep("-",58),"\n")
cat(sprintf("%-32s %8.3f %15.1f%%\n","Robust MDAS (corrected)",
            mean(results$robust_p), 100*mean(results$robust_reject)))
cat(sprintf("%-32s %8.3f %15.1f%%\n","Energy Test (permutation)",
            mean(results$energy_p), 100*mean(results$energy_reject)))
cat(sprintf("%-32s %8.3f %15.1f%%\n","MMD Permutation",
            mean(results$mmd_p),    100*mean(results$mmd_reject)))
cat(strrep("-",58),"\n")
cat("Nominal alpha:", alpha,
    "| Correct = NOT reject (data not shifted, only contaminated)\n")

write.csv(results, "table3_corrected_raw.csv", row.names=FALSE)
cat("Raw results saved to table3_corrected_raw.csv\n")
