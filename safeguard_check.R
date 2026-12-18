############################################################
# SAFEGUARD FOR THE POWER SPECIFICATION AT EVERY AGE
# (second-round review, Reviewer 2, comment 3)
#
# Rule: at development age j, the power specification (7) is used for a
# projected cell only if the development factor it implies,
# a_j * C^(gamma_j - 1), lies within the range of the individual factors
# C_{i,j+1} / C_{i,j} observed at that age. Otherwise the Chain-Ladder
# factor is used for that cell. The rule prevents the extrapolation of a
# power curve fitted on a few observations far outside the observed data.
#
# The script
#   1. regenerates every triangle of the validation set with its own seed
#      (same seeds as run_sim_v2, so the triangles are identical to those
#      of sim_v2_raw.csv) and recomputes the power reserve with and
#      without the safeguard (no diagnostic is rerun: decisions are taken
#      from sim_v2_raw.csv);
#   2. checks that the regenerated triangles are the original ones
#      (true reserve and power reserve without safeguard must match);
#   3. writes the new errors (Table 8) and the frequency of extreme errors;
#   4. recomputes the power reserve with the safeguard on the twelve
#      triangles (Tables 9 and 14).
#
# Run (R 4.4.1, folder containing the v2 files and sim_v2_raw.csv):
#   source("CL_DDS_v2_3.R"); source("simulation_v2.R"); source("safeguard_check.R")
#   res <- run_safeguard_check(cores = 6)      # about 10 to 30 minutes
# Outputs: safeguard_raw.csv, safeguard_table8.csv, safeguard_extremes.csv,
#          safeguard_twelve.csv
############################################################

library(parallel)

structural_mean_reserve_safe <- function(triangle, min_obs = 4, safeguard = TRUE){
  tri <- unclass(triangle); n <- nrow(tri); A <- ncol(tri) - 1
  f_cl <- cl_factors(tri)
  rng <- lapply(1:A, function(j) { d <- prepare_dev_data(tri, j); range(d$Ci_j1 / d$Ci_j) })
  pw  <- lapply(1:A, function(j) {
    d <- prepare_dev_data(tri, j)
    if (nrow(d) < min_obs || any(d$Ci_j <= 0 | d$Ci_j1 <= 0)) NULL else
      tryCatch(suppressWarnings(fit_power(d)), error = function(e) NULL)
  })
  latest <- apply(tri, 1, function(x) tail(x[!is.na(x)], 1))
  lastj  <- apply(tri, 1, function(x) max(which(!is.na(x))))
  n_fall <- 0; n_pow <- 0
  total <- 0
  for (i in 1:n) {
    cv <- latest[i]
    if (lastj[i] <= A) for (j in lastj[i]:A) {
      if (is.null(pw[[j]]) || cv <= 0) { cv <- f_cl[j] * cv; next }
      fac <- pw[[j]]$coef[["a"]] * cv^(pw[[j]]$coef[["g"]] - 1)
      if (!is.finite(fac)) { cv <- f_cl[j] * cv; n_fall <- n_fall + 1; next }
      if (safeguard && (fac < rng[[j]][1] || fac > rng[[j]][2])) {
        # safeguard: the implied factor is truncated to the range of the
        # individual factors observed at age j
        fac <- min(max(fac, rng[[j]][1]), rng[[j]][2]); n_fall <- n_fall + 1
      } else n_pow <- n_pow + 1
      cv <- fac * cv
    }
    total <- total + cv - latest[i]
  }
  list(reserve_det = total, n_fallback = n_fall, n_power = n_pow)
}

safeguard_task <- function(rep, row, scen, seed){
  set.seed(seed + 100000 * row + rep)                 # same seed as sim_task()
  sc <- scen[row, ]
  s  <- sim_triangle(sc$n, sc$dgp, sc$par, sc$onset)
  a  <- tryCatch(structural_mean_reserve_safe(s$tri, safeguard = FALSE), error = function(e) NULL)
  b  <- tryCatch(structural_mean_reserve_safe(s$tri, safeguard = TRUE),  error = function(e) NULL)
  data.frame(id = sc$id, rep = rep, true_check = s$true_reserve,
             POW_check = if (is.null(a)) NA else a$reserve_det,
             POW_safe  = if (is.null(b)) NA else b$reserve_det,
             n_fallback = if (is.null(b)) NA else b$n_fallback,
             n_power    = if (is.null(b)) NA else b$n_power)
}

rmse_pct <- function(est, true) 100 * sqrt(mean(((est - true) / true)^2, na.rm = TRUE))
bias_pct <- function(est, true) 100 * mean((est - true) / true, na.rm = TRUE)

run_safeguard_check <- function(raw_file = "sim_v2_raw.csv", nsim = 1000, seed = 2026,
                                cores = max(1, detectCores() - 1),
                                files = c("CL_DDS_v2_3.R", "simulation_v2.R", "safeguard_check.R"),
                                reuse = TRUE){
  if (!file.exists(raw_file)) stop("File not found: ", raw_file,
                                   " -- use raw_file = file.choose() to select sim_v2_raw.csv")
  scen <- sim_scenarios()
  rows <- scen$id[scen$set == "validation"]
  cl <- NULL
  if (cores > 1 && !(reuse && file.exists("safeguard_raw.csv"))) {
    cl <- makeCluster(cores); on.exit(stopCluster(cl))
    clusterCall(cl, function(d, f) { setwd(d); for (x in f) source(x); NULL }, getwd(), files)
  }
  if (reuse && file.exists("safeguard_raw.csv")) {
    cat("Reusing safeguard_raw.csv (simulation already done)\n")
    sg <- read.csv("safeguard_raw.csv")
  } else {
  out <- list()
  for (row in rows) {
    t1 <- Sys.time()
    r <- if (is.null(cl)) lapply(1:nsim, safeguard_task, row = row, scen = scen, seed = seed) else
         parLapply(cl, 1:nsim, safeguard_task, row = row, scen = scen, seed = seed)
    out[[length(out) + 1]] <- do.call(rbind, r)
    cat(sprintf("%-45s %.1f min\n", scen$label[row], as.numeric(difftime(Sys.time(), t1, units = "mins"))))
  }
  sg <- do.call(rbind, out)
  write.csv(sg, "safeguard_raw.csv", row.names = FALSE)
  }

  # ---- merge with the original simulation and check reproduction
  raw <- read.csv(raw_file)
  m <- merge(raw, sg, by = c("id", "rep"))
  ok_true <- mean(abs(m$true - m$true_check) / m$true < 1e-8, na.rm = TRUE)
  ok_pow  <- mean(abs(m$POW - m$POW_check) / abs(m$true) < 1e-6, na.rm = TRUE)
  cat(sprintf("\nReproduction check: true reserve identical in %.1f%% of triangles, ", 100 * ok_true),
      sprintf("power reserve without safeguard identical in %.1f%%\n", 100 * ok_pow))
  if (ok_true < 0.99) warning("Triangles not reproduced: check that the same files and seed are used.")

  # ---- selected estimate with and without safeguard
  sel <- function(pow) ifelse(m$decision == "STRUCTURAL-CALENDAR" & !is.na(m$AP), m$AP,
                       ifelse(m$decision == "STRUCTURAL-MEAN" & !is.na(pow), pow, m$DDS))
  m$SEL      <- sel(m$POW)
  m$SEL_safe <- sel(m$POW_safe)
  m <- merge(m, scen[, c("id", "label")], by = "id")

  tab <- do.call(rbind, lapply(split(m, m$id), function(x) data.frame(
    id = x$id[1], scenario = x$label[1],
    CL = rmse_pct(x$CL, x$true), DDS = rmse_pct(x$DDS, x$true),
    POW = rmse_pct(x$POW, x$true), POW_safe = rmse_pct(x$POW_safe, x$true),
    SEL = rmse_pct(x$SEL, x$true), SEL_safe = rmse_pct(x$SEL_safe, x$true),
    bias_POW_safe = bias_pct(x$POW_safe, x$true), bias_SEL_safe = bias_pct(x$SEL_safe, x$true),
    POW_gt100 = sum(abs(x$POW - x$true) / x$true > 1, na.rm = TRUE),
    POW_safe_gt100 = sum(abs(x$POW_safe - x$true) / x$true > 1, na.rm = TRUE),
    SEL_gt100 = sum(abs(x$SEL - x$true) / x$true > 1, na.rm = TRUE),
    SEL_safe_gt100 = sum(abs(x$SEL_safe - x$true) / x$true > 1, na.rm = TRUE),
    max_err_POW = 100 * max(abs(x$POW - x$true) / x$true, na.rm = TRUE),
    max_err_POW_safe = 100 * max(abs(x$POW_safe - x$true) / x$true, na.rm = TRUE),
    pct_cells_truncated = 100 * sum(x$n_fallback, na.rm = TRUE) /
                         sum(x$n_fallback + x$n_power, na.rm = TRUE))))
  write.csv(tab, "safeguard_table8.csv", row.names = FALSE)

  ext <- m[abs(m$POW - m$true) / m$true > 1 & !is.na(m$POW),
           c("id", "label", "rep", "decision", "specs", "true", "POW", "POW_safe", "SEL", "SEL_safe", "n_fallback")]
  write.csv(ext, "safeguard_extremes.csv", row.names = FALSE)

  # ---- twelve triangles
  tw <- do.call(rbind, lapply(TRI_NAMES_SG, function(nm) {
    e <- new.env(); data(list = nm, package = "ChainLadder", envir = e)
    tri <- unclass(as.triangle(get(nm, envir = e)))
    if (nm == "M3IR5") tri <- unclass(incr2cum(as.triangle(tri)))
    tri <- matrix(as.numeric(tri), nrow(tri), ncol(tri))
    a <- structural_mean_reserve_safe(tri, safeguard = FALSE)
    b <- structural_mean_reserve_safe(tri, safeguard = TRUE)
    cl <- cl_reserve(tri)
    data.frame(triangle = nm, CL = cl, POW = a$reserve_det, POW_safe = b$reserve_det,
               diff_POW = 100 * (a$reserve_det / cl - 1), diff_POW_safe = 100 * (b$reserve_det / cl - 1),
               cells_truncated = b$n_fallback, cells_power = b$n_power)
  }))
  write.csv(tw, "safeguard_twelve.csv", row.names = FALSE)

  cat("\n--- Table 8 (RMSE %), power and selected estimates, with and without safeguard\n")
  print(tab[, c("scenario", "CL", "POW", "POW_safe", "SEL", "SEL_safe", "POW_gt100", "POW_safe_gt100")], digits = 3, row.names = FALSE)
  cat("\n--- Twelve triangles\n"); print(tw, digits = 6, row.names = FALSE)
  invisible(list(table8 = tab, extremes = ext, twelve = tw, merged = m))
}

TRI_NAMES_SG <- c("RAA", "GenIns", "MW2014", "ABC", "M3IR5", "MCLpaid", "MCLincurred",
                  "MW2008", "Mortgage", "UKMotor", "USAApaid", "USAAincurred")
