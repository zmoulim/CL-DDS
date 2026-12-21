############################################################
# Round 3 (Reviewer 2): additional analyses and replication code
#   1) Simulation: effective sample sizes, naive rule, common replications,
#      complete results for the 30 validation scenarios (Table S1)
#   2) Backtest: triangle-level permutation tests (statistics made explicit)
#   3) Backtest of the recommended procedure with the safeguard (ABC, k = 10)
#   4) Bootstrap of USAApaid with the safeguard (structural (mean) projections)
#
# Folder: the v2 code + sim_v2_raw.csv + backtest_v2_cells.csv
#   source("CL_DDS_v2_3.R"); source("simulation_v2.R")
#   source("bootstrap_cl_dds_v2.R"); source("backtest_v2.R")
#   source("round3_checks.R")
#   s1 <- simulation_table_S1()          # 1  (seconds)
#   pt <- permutation_tests()            # 2  (seconds)
#   bs <- backtest_safeguard_ABC()       # 3  (seconds)
#   bb <- bootstrap_USAApaid_safeguard() # 4  (about the time of the round-1 bootstrap)
############################################################
library(ChainLadder)

rmse <- function(e) 100 * sqrt(mean(e^2, na.rm = TRUE))
bias <- function(e) 100 * mean(e, na.rm = TRUE)

# ---------------------------------------------------------------- 1
# Naive rule: age-period model as soon as H1 or H2 is rejected at one tested
# age; Chain-Ladder otherwise, and Chain-Ladder when the AP model cannot be
# fitted. Selected: AP if structural (trend), power if structural (mean),
# CL-DDS otherwise, and CL-DDS when the AP model cannot be fitted.
simulation_table_S1 <- function(raw_file = "sim_v2_raw.csv", alpha = 0.05){
  raw  <- read.csv(raw_file); scen <- sim_scenarios()
  raw  <- merge(raw, scen[, c("id", "label", "set")], by = "id")
  raw  <- raw[raw$set == "validation", ]
  hcol <- grep("^H[12]\\.", names(raw))
  raw$anyrej <- apply(raw[, hcol], 1, function(p) any(p < alpha, na.rm = TRUE))
  raw$SEL <- ifelse(raw$decision == "STRUCTURAL-CALENDAR" & !is.na(raw$AP), raw$AP,
             ifelse(raw$decision == "STRUCTURAL-MEAN", raw$POW, raw$DDS))
  raw$NAIVE <- ifelse(raw$anyrej & !is.na(raw$AP), raw$AP, raw$CL)
  M <- c("CL", "DDS", "POW", "AP", "SEL", "NAIVE")
  for (m in M) raw[[paste0("e_", m)]] <- raw[[m]] / raw$true - 1
  out <- do.call(rbind, lapply(split(raw, raw$id), function(g){
    ok <- !is.na(g$AP)
    data.frame(id = g$id[1], scenario = g$label[1], N = nrow(g), N_AP = sum(ok),
               naive_switch_pct = round(100 * mean(g$anyrej), 1),
               t(sapply(M, function(m) round(rmse(g[[paste0("e_", m)]]), 1))),
               setNames(as.list(round(sapply(M, function(m) rmse(g[[paste0("e_", m)]][ok])), 1)),
                        paste0(M, "_common")), check.names = FALSE)
  }))
  write.csv(out, "table_S1_simulation.csv", row.names = FALSE)
  cat("CL-DDS more accurate than CL in", sum(out$DDS < out$CL), "of", nrow(out), "scenarios\n")
  print(out, row.names = FALSE)
  invisible(out)
}

# ---------------------------------------------------------------- 2
# Unit = triangle. d_t is computed on the cells where the CL-DDS and CL
# predictions differ; the statistic is |mean_t d_t|; the null distribution
# is obtained by flipping the sign of each d_t (2^T permutations, exact).
#   (a) d_t = mean over corrected cells of log(|err CL-DDS| / |err CL|)
#   (b) d_t = log( sum |err CL-DDS| / sum |err CL| )   (total absolute error)
permutation_tests <- function(cells_file = "backtest_v2_cells.csv",
                              paid = c("RAA", "GenIns", "MW2014", "ABC", "M3IR5", "MCLpaid",
                                       "MW2008", "Mortgage", "UKMotor", "USAApaid")){
  c <- read.csv(cells_file); c <- c[c$Triangle %in% paid, ]
  d <- c[abs(c$CL_DDS - c$CL) > 1e-8 * abs(c$CL), ]
  X <- d$Actual - d$C_obs
  d$eC <- abs(d$CL - d$C_obs - X); d$eD <- abs(d$CL_DDS - d$C_obs - X)
  da <- tapply(log(d$eD / d$eC), d$Triangle, mean)
  db <- log(tapply(d$eD, d$Triangle, sum) / tapply(d$eC, d$Triangle, sum))
  perm <- function(dt){
    S <- as.matrix(expand.grid(rep(list(c(-1, 1)), length(dt))))
    mean(abs(S %*% dt / length(dt)) >= abs(mean(dt)) - 1e-12)
  }
  cat("Corrected cells:", nrow(d), "| improved:", sum(d$eD < d$eC), "\n")
  cat("Triangles with a lower total absolute error:", sum(db < 0), "of", length(db), "\n")
  cat("Permutation p-value (a) mean cell log ratio:", perm(da), "\n")
  cat("Permutation p-value (b) ratio of total absolute errors:", perm(db), "\n")
  # leave-one-triangle-out sign tests
  loo <- t(sapply(names(db), function(tn){
    k <- d$Triangle != tn; x <- sum((d$eD < d$eC)[k]); m <- sum(k)
    c(improved = x, corrected = m, p = binom.test(x, m)$p.value)
  }))
  print(round(loo, 3))
  invisible(list(cells = d, d_a = da, d_b = db, loo = loo))
}

# ---------------------------------------------------------------- 3
# Recommended procedure (power at every age WITH the safeguard) at the only
# backtest point with a structural (mean) decision: ABC, k = 10.
backtest_safeguard_ABC <- function(cells_file = "backtest_v2_cells.csv", k = 10){
  c <- read.csv(cells_file); a <- c[c$Triangle == "ABC" & c$k == k, ]
  e <- new.env(); data("ABC", package = "ChainLadder", envir = e)
  tri <- unclass(as.matrix(e$ABC))[1:k, 1:k]
  tri[row(tri) + col(tri) - 1 > k] <- NA
  A <- ncol(tri) - 1; f <- cl_factors(tri)
  pw <- lapply(1:A, function(j){ d <- prepare_dev_data(tri, j)
    if (nrow(d) < 4) NULL else fit_power(d) })
  rg <- lapply(1:A, function(j){ d <- prepare_dev_data(tri, j); range(d$Ci_j1 / d$Ci_j) })
  pred <- function(safe) sapply(seq_len(nrow(a)), function(r){
    j <- a$Dev[r]; C <- a$C_obs[r]
    if (is.null(pw[[j]])) return(f[j] * C)
    fac <- pw[[j]]$coef[["a"]] * C^(pw[[j]]$coef[["g"]] - 1)
    if (safe) fac <- min(max(fac, rg[[j]][1]), rg[[j]][2])
    fac * C })
  a$POW_safe <- pred(TRUE); a$POW_check <- pred(FALSE)
  X <- a$Actual - a$C_obs
  meas <- function(p){ i <- p - a$C_obs
    c(cell_WAPE = 100 * sum(abs(i - X)) / sum(abs(X)), total = 100 * abs(sum(i) - sum(X)) / abs(sum(X))) }
  res <- rbind(CL = meas(a$CL), CL_DDS = meas(a$CL_DDS),
               power_unrestricted = meas(a$SELECTED), power_safeguard = meas(a$POW_safe))
  cat("Check (unrestricted power reproduces SELECTED):", all.equal(a$POW_check, a$SELECTED), "\n")
  print(round(res, 2))
  invisible(res)
}

# ---------------------------------------------------------------- 4
# Bootstrap with the safeguard: the factor implied by a power fit used in a
# structural (mean) projection (fit_given("POW")) is truncated to the range of
# the individual factors of the (pseudo-)observations at that age.
bootstrap_USAApaid_safeguard <- function(B = 5000, seed = 123){
  if (!exists("fit_given_orig")) fit_given_orig <<- fit_given
  if (!exists("mean_fun_orig"))  mean_fun_orig  <<- mean_fun
  fit_given <<- function(spec, d, min_obs_pow = 4){
    f <- fit_given_orig(spec, d, min_obs_pow)
    if (identical(f$spec, "POW")) f$rng <- range(d$Ci_j1 / d$Ci_j)
    f }
  mean_fun <<- function(fit, c, t){
    m <- mean_fun_orig(fit, c, t)
    if (!is.null(fit$rng)) m <- ifelse(c > 0, pmin(pmax(m / c, fit$rng[1]), fit$rng[2]) * c, m)
    m }
  on.exit({ fit_given <<- fit_given_orig; mean_fun <<- mean_fun_orig })
  data(USAApaid, package = "ChainLadder")
  full  <- bootstrap_cl_dds_v2(unclass(USAApaid), B = B, seed = seed, mode = "full")
  fixed <- bootstrap_cl_dds_v2(unclass(USAApaid), B = B, seed = seed, mode = "fixed")
  tab <- rbind(fixed = with(fixed, c(reserve_det, boot_mean, se, se / reserve_det,
                                    quantiles[["95%"]], quantiles[["99.5%"]], mcse[["q99.5"]])),
               reselection = with(full, c(reserve_det, boot_mean, se, se / reserve_det,
                                          quantiles[["95%"]], quantiles[["99.5%"]], mcse[["q99.5"]])))
  colnames(tab) <- c("Reserve", "Boot_mean", "SE", "CV", "q95", "q99.5", "MCSE")
  print(round(tab, 3)); print(round(full$decision_freq, 3))
  write.csv(tab, "bootstrap_USAApaid_safeguard.csv")
  invisible(list(full = full, fixed = fixed, table = tab))
}
