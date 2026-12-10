############################################################
# CL-DDS v2 : SIMULATION STUDY OF THE DECISION RULE (step 3)
# Revision for Risks (risks-4667799).
# Requires CL_DDS_v2_3.R (diagnostic_global, structural_mean_reserve,
# cl_factors). This file only DEFINES functions; the commands to run are
# at the end (commented).
#
############################################################

library(ChainLadder)
library(lmtest)
library(clmplus)
library(parallel)

if (!exists("diagnostic_global") || !exists("structural_mean_reserve"))
  stop("Run CL_DDS_v2_3.R first.")

############################################################
# SCENARIOS
############################################################
sim_scenarios <- function(){
  S <- function(set, dgp, n, par = 0, onset = "mid")
    data.frame(set = set, dgp = dgp, n = n, par = par, onset = onset)
  cal <- rbind(
    S("calibration", "null", c(10, 14)),
    S("calibration", "cal", rep(c(10, 14), each = 3), rep(c(0.02, 0.05, 0.10), 2)))
  val <- rbind(
    S("validation", "null",   c(8, 10, 14)),
    S("validation", "var",    c(10, 14)),
    S("validation", "heavy",  c(10, 14)),
    S("validation", "hetero", c(10, 14)),
    S("validation", "cal",    rep(c(10, 14), each = 3), rep(c(0.02, 0.05, 0.10), 2)),
    S("validation", "cal",    c(10, 14), 0.10, "late"),
    S("validation", "cal",    8, 0.10),
    S("validation", "shift",  rep(c(10, 14), each = 2), rep(c(0.25, 0.50), 2)),
    S("validation", "cohort", rep(c(10, 14), each = 2), rep(c(0.25, 0.50), 2)),
    S("validation", "power",  rep(c(10, 14), each = 2), rep(c(0.85, 0.70), 2)))
  sc <- rbind(cal, val)
  sc$id <- seq_len(nrow(sc))
  sc$label <- with(sc, paste0(set, ": ", dgp, " n=", n,
                              ifelse(dgp %in% c("null", "var", "heavy", "hetero"), "", paste0(" par=", par)),
                              ifelse(dgp == "cal", paste0(" (", onset, ")"), "")))
  sc
}

############################################################
# DATA GENERATING PROCESS
############################################################
# Mack-type recursive gamma model. Baseline (dgp = "null"):
#   C_{i,1} ~ Gamma(mean e_i P_1, CV 10%), e_i = 1000 * 1.03^(i-1),
#   C_{i,j+1} | C_{i,j} ~ Gamma(mean C_{i,j} (1 + g_j), var phi g_j C_{i,j}),
#   g_j = f_j - 1, f_j from the payment pattern j^1.5 exp(-j/2), phi = 3.
# L_j = typical level at age j (mean exposure x P_j), used to keep the
# alternatives on the same scale as the baseline at typical volumes.
sim_triangle <- function(n, dgp = "null", par = 0, onset = "mid", phi = 3){
  e  <- 1000 * 1.03^(0:(n - 1))
  L  <- mean(e)
  if (dgp %in% c("hetero", "power")) e <- e * exp(rnorm(n, 0, 0.4))     # random volumes
  p  <- (1:n)^1.5 * exp(-(1:n) / 2); P <- cumsum(p) / sum(p)
  g  <- P[-1] / P[-n] - 1; L <- L * P
  u  <- if (dgp == "hetero") rgamma(n, shape = 1 / 0.15^2, scale = 0.15^2) else rep(1, n)
  t0 <- if (onset == "mid") floor(n / 2) else n - 1
  i0 <- floor(n / 2) + 1
  C  <- matrix(0, n, n)
  C[, 1] <- rgamma(n, shape = 100, scale = e * P[1] / 100)
  for (i in 1:n) for (j in 1:(n - 1)) {
    t <- i + j; c0 <- C[i, j]; gj <- g[j] * u[i]
    m <- switch(dgp,
      cal    = c0 * (1 + gj * exp(par * max(0, t - t0))),
      shift  = c0 * (1 + gj * (1 + par * (t >= t0))),
      cohort = c0 * (1 + gj * (1 + par * (i >= i0))),
      power  = c0 + gj * c0^par * L[j]^(1 - par),
      c0 * (1 + gj))
    v <- if (dgp == "var") phi * gj * c0^2 / L[j] else phi * gj * c0
    if (dgp == "heavy") { v <- v / (1 - 0.05 + 0.05 * 20); if (runif(1) < 0.05) v <- v * 20 }
    C[i, j + 1] <- rgamma(1, shape = m^2 / v, scale = v / m)
  }
  obs <- (outer(1:n, 1:n, "+") - 1) <= n
  tri <- C; tri[!obs] <- NA
  list(tri = tri, true_reserve = sum(C[, n]) - sum(C[cbind(1:n, n:1)]))
}

############################################################
# RESERVES
############################################################
cl_reserve <- function(tri){
  f <- cl_factors(tri); n <- nrow(tri); m <- ncol(tri)
  latest <- apply(tri, 1, function(x) tail(x[!is.na(x)], 1))
  lastj  <- apply(tri, 1, function(x) max(which(!is.na(x))))
  ult <- sapply(1:n, function(i) if (lastj[i] < m) latest[i] * prod(f[lastj[i]:(m - 1)]) else latest[i])
  sum(ult) - sum(latest)
}

ap_reserve <- function(tri){
  pp <- AggregateDataPP(cumulative.payments.triangle = tri, eta = 1/2)
  sum(predict(clmplus(pp, hazard.model = "ap"),
              ckj.fc.model = "a", ckj.order = c(0, 1, 0))$reserve)
}

# [S2-7] evaluate expr without altering the random stream of the simulation
keep_rng <- function(expr){
  old <- get(".Random.seed", envir = .GlobalEnv)
  on.exit(assign(".Random.seed", old, envir = .GlobalEnv))
  expr
}

MAXK <- 6
one_run_v2 <- function(sc){
  s   <- sim_triangle(sc$n, sc$dgp, sc$par, sc$onset)
  tri <- s$tri
  d   <- keep_rng(tryCatch(suppressWarnings(diagnostic_global(tri, n_forward = 1, verbose = FALSE)),
                           error = function(e) NULL))
  pw  <- keep_rng(tryCatch(suppressWarnings(structural_mean_reserve(tri, n_forward = 1)$reserve_det),
                           error = function(e) NA))
  ap  <- tryCatch(suppressWarnings(ap_reserve(tri)), error = function(e) NA)
  pv  <- matrix(NA_real_, 4, MAXK); K <- NA; dec <- NA; specs <- NA; ncorr <- NA; dds <- NA
  if (!is.null(d)) {
    K <- d$diagnostic_zone; dec <- d$final_decision; dds <- d$reserve_det
    st <- d$summary_tests
    if (K > 0) {
      pv[, 1:K] <- rbind(st$H1_p, st$H2_p, st$H3_p, st$H4_p)
      specs <- paste(st$Spec, collapse = "|")
      ncorr <- sum(!(st$Spec %in% c("CL", "CL_FLAG")))
    }
  }
  colnames(pv) <- 1:MAXK
  data.frame(id = sc$id, true = s$true_reserve, CL = cl_reserve(tri), DDS = dds, POW = pw, AP = ap,
             K = K, decision = dec, n_corr = ncorr, specs = specs,
             H1 = t(pv[1, ]), H2 = t(pv[2, ]), H3 = t(pv[3, ]), H4 = t(pv[4, ]))
}

############################################################
# RUNNER (parallel, resumable)
############################################################
sim_task <- function(row, rep, scen, seed){
  set.seed(seed + 100000 * row + rep)                       # one seed per replication
  sc <- scen[row, ]
  r <- tryCatch(one_run_v2(sc), error = function(e) NULL)
  if (is.null(r)) return(NULL)
  cbind(rep = rep, r)
}

sim_worker <- function(r, row, scen, seed) sim_task(row, r, scen, seed)

run_sim_v2 <- function(nsim = 1000, seed = 2026, scen = sim_scenarios(),
                       cores = max(1, detectCores() - 1), out = "sim_v2_raw.csv",
                       files = c("CL_DDS_v2_3.R", "simulation_v2.R")){
  done <- if (file.exists(out)) unique(read.csv(out)$id) else integer(0)
  todo <- setdiff(scen$id, done)
  if (length(done)) cat("Resuming:", length(done), "scenarios already in", out, "\n")
  cl <- NULL
  if (cores > 1) {
    cl <- makeCluster(cores); on.exit(stopCluster(cl))
    clusterCall(cl, function(d, f) { setwd(d); for (x in f) source(x); NULL }, getwd(), files)
  }
  for (row in todo) {
    t1 <- Sys.time()
    res <- if (is.null(cl)) lapply(1:nsim, function(r) sim_task(row, r, scen, seed)) else
           parLapply(cl, 1:nsim, sim_worker, row = row, scen = scen, seed = seed)
    res <- do.call(rbind, res)
    if (!file.exists(out)) write.csv(res, out, row.names = FALSE)
    else write.table(res, out, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
    done <- c(done, row)
    cat(sprintf("[%d/%d] %-45s %4d runs  %.1f min\n", which(todo == row), length(todo),
                scen$label[row], nrow(res), as.numeric(difftime(Sys.time(), t1, units = "mins"))))
  }
  invisible(read.csv(out))
}

############################################################
# ANALYSIS
############################################################
wilson <- function(x, n, z = 1.96){
  if (n == 0) return(c(est = NA, lo = NA, hi = NA))
  p <- x / n; den <- 1 + z^2 / n
  ctr <- (p + z^2 / (2 * n)) / den
  h <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / den
  100 * c(est = p, lo = ctr - h, hi = ctr + h)
}

# Decision from the stored p-values of one triangle
rule_decision <- function(p1, p2, K, alpha = 0.05, adjust = "none", agg = "separate",
                          share = 0.5, Kmin = 4){
  if (is.na(K) || K < Kmin) return("INCONCLUSIVE")
  p1 <- p1[1:K]; p2 <- p2[1:K]; p <- c(p1, p2); ok <- !is.na(p)
  if (adjust != "none") p[ok] <- p.adjust(p[ok], method = adjust)
  r1 <- p[1:K] < alpha; r2 <- p[K + 1:K] < alpha
  R1 <- sum(r1, na.rm = TRUE); R2 <- sum(r2, na.rm = TRUE); thr <- ceiling(share * K)
  if (agg == "separate") {
    if (R2 >= thr) "STRUCTURAL-CALENDAR" else if (R1 >= thr) "STRUCTURAL-MEAN" else "LOCAL"
  } else {                                   # "union": ages where H1 or H2 is rejected
    Ru <- sum(r1 | r2, na.rm = TRUE)
    if (Ru < thr) "LOCAL" else if (R2 >= R1) "STRUCTURAL-CALENDAR" else "STRUCTURAL-MEAN"
  }
}

RULES <- list(
  "Rule (16): alpha 5%"   = list(),
  "alpha 1%"              = list(alpha = 0.01),
  "alpha 10%"             = list(alpha = 0.10),
  "Holm"                  = list(adjust = "holm"),
  "Benjamini-Hochberg"    = list(adjust = "BH"),
  "Bonferroni"            = list(adjust = "bonferroni"),
  "Union of H1 and H2"    = list(agg = "union"),
  "share 3/4"             = list(share = 0.75),
  "K_min = 6"             = list(Kmin = 6))

apply_rule <- function(raw, args){
  P1 <- as.matrix(raw[, paste0("H1.", 1:MAXK)]); P2 <- as.matrix(raw[, paste0("H2.", 1:MAXK)])
  vapply(seq_len(nrow(raw)), function(r)
    do.call(rule_decision, c(list(p1 = P1[r, ], p2 = P2[r, ], K = raw$K[r]), args)), "")
}

analyze_sim_v2 <- function(raw = read.csv("sim_v2_raw.csv"), scen = sim_scenarios(), prefix = "sim_v2_"){
  raw <- merge(raw, scen, by = "id")
  raw <- raw[!is.na(raw$K), ]
  nulls <- c("null", "var", "heavy", "hetero")

  # ---- decisions of the rule and of its variants
  for (nm in names(RULES)) raw[[paste0("D_", nm)]] <- apply_rule(raw, RULES[[nm]])
  agree <- mean(raw[["D_Rule (16): alpha 5%"]] == raw$decision, na.rm = TRUE)
  cat("Agreement of the recomputed decision with diagnostic_global():", round(100 * agree, 2), "%\n")
  raw$structural <- raw[["D_Rule (16): alpha 5%"]] %in% c("STRUCTURAL-MEAN", "STRUCTURAL-CALENDAR")

  # ---- selected estimate
  dec <- raw[["D_Rule (16): alpha 5%"]]
  raw$SEL <- ifelse(dec == "STRUCTURAL-CALENDAR" & !is.na(raw$AP), raw$AP,
             ifelse(dec == "STRUCTURAL-MEAN" & !is.na(raw$POW), raw$POW, raw$DDS))

  by_scen <- split(raw, raw$id)

  # ---- 1. size of the tests (null scenarios, validation set), per tested age
  size <- do.call(rbind, lapply(by_scen, function(df) {
    if (!(df$dgp[1] %in% nulls) || df$set[1] != "validation") return(NULL)
    do.call(rbind, lapply(paste0("H", 1:4), function(h) {
      p <- unlist(df[, paste0(h, ".", 1:MAXK)]); p <- p[!is.na(p)]
      w <- wilson(sum(p < 0.05), length(p))
      data.frame(scenario = df$label[1], test = h, ages_tested = length(p),
                 reject = round(w[1], 1), lo = round(w[2], 1), hi = round(w[3], 1))
    }))
  }))

  # ---- 2. decisions by scenario (rule (16))
  decisions <- do.call(rbind, lapply(by_scen, function(df) {
    d <- df[["D_Rule (16): alpha 5%"]]; N <- nrow(df)
    w <- wilson(sum(df$structural), N)
    data.frame(id = df$id[1], scenario = df$label[1], N = N,
               local = round(100 * mean(d == "LOCAL"), 1),
               structural_mean = round(100 * mean(d == "STRUCTURAL-MEAN"), 1),
               structural_trend = round(100 * mean(d == "STRUCTURAL-CALENDAR"), 1),
               inconclusive = round(100 * mean(d == "INCONCLUSIVE"), 1),
               structural = round(w[1], 1), lo = round(w[2], 1), hi = round(w[3], 1))
  }))

  # ---- 3. sensitivity of the rule: % structural by variant
  rules <- do.call(rbind, lapply(by_scen, function(df) {
    v <- sapply(names(RULES), function(nm)
      round(100 * mean(df[[paste0("D_", nm)]] %in% c("STRUCTURAL-MEAN", "STRUCTURAL-CALENDAR")), 1))
    data.frame(id = df$id[1], scenario = df$label[1], t(v), check.names = FALSE)
  }))

  # ---- 4. calibration vs validation of candidate thresholds
  cand <- expand.grid(Kmin = c(4, 6), share = c(0.5, 0.75, 1))
  calib <- do.call(rbind, lapply(seq_len(nrow(cand)), function(k) {
    a <- list(Kmin = cand$Kmin[k], share = cand$share[k])
    d <- apply_rule(raw, a) %in% c("STRUCTURAL-MEAN", "STRUCTURAL-CALENDAR")
    f <- function(set, dg, nn, pr = NULL, on = "mid") {
      s <- raw$set == set & raw$dgp == dg & raw$n == nn & raw$onset == on
      if (!is.null(pr)) s <- s & raw$par == pr
      w <- wilson(sum(d[s]), sum(s)); sprintf("%.1f [%.1f; %.1f]", w[1], w[2], w[3])
    }
    data.frame(rule = sprintf("K>=%d, share %.2f", cand$Kmin[k], cand$share[k]),
               cal_null_n10 = f("calibration", "null", 10), cal_null_n14 = f("calibration", "null", 14),
               cal_d05_n10 = f("calibration", "cal", 10, 0.05), cal_d05_n14 = f("calibration", "cal", 14, 0.05),
               cal_d10_n10 = f("calibration", "cal", 10, 0.10), cal_d10_n14 = f("calibration", "cal", 14, 0.10),
               val_null_n10 = f("validation", "null", 10), val_null_n14 = f("validation", "null", 14),
               val_d05_n10 = f("validation", "cal", 10, 0.05), val_d05_n14 = f("validation", "cal", 14, 0.05))
  }))

  # ---- 5. reserve errors (% of the true reserve)
  errors <- do.call(rbind, lapply(by_scen, function(df) {
    do.call(rbind, lapply(c("CL", "DDS", "POW", "AP", "SEL"), function(m) {
      e <- (df[[m]] - df$true) / df$true; e <- e[is.finite(e)]
      data.frame(id = df$id[1], scenario = df$label[1], method = m, N = length(e),
                 bias = round(100 * mean(e), 2), rmse = round(100 * sqrt(mean(e^2)), 2),
                 mcse_rmse = round(100 * sd(e^2) / (2 * sqrt(mean(e^2)) * sqrt(length(e))), 2))
    }))
  }))

  # ---- 6. false local corrections under the null scenarios
  falsecorr <- do.call(rbind, lapply(by_scen, function(df) {
    if (!(df$dgp[1] %in% nulls)) return(NULL)
    tested <- sum(df$K, na.rm = TRUE); corr <- sum(df$n_corr, na.rm = TRUE)
    w <- wilson(corr, tested); any_c <- df$n_corr > 0
    rel <- abs(df$DDS - df$CL) / df$CL
    data.frame(scenario = df$label[1], ages_corrected = round(w[1], 1), lo = round(w[2], 1), hi = round(w[3], 1),
               triangles_with_correction = round(100 * mean(any_c, na.rm = TRUE), 1),
               mean_abs_change_if_corrected = round(100 * mean(rel[which(any_c)]), 2),
               rmse_CL  = round(100 * sqrt(mean(((df$CL  - df$true) / df$true)^2)), 2),
               rmse_DDS = round(100 * sqrt(mean(((df$DDS - df$true) / df$true)^2)), 2))
  }))

  cat("\nAP failures:", sum(is.na(raw$AP)), "| power-reserve failures:", sum(is.na(raw$POW)),
      "| diagnostic failures:", sum(is.na(raw$DDS)), "of", nrow(raw), "\n")
  out <- list(size = size, decisions = decisions, rules = rules, calibration = calib,
              errors = errors, false_corrections = falsecorr)
  for (nm in names(out)) write.csv(out[[nm]], paste0(prefix, nm, ".csv"), row.names = FALSE)
  invisible(out)
}

############################################################
# RUN (step 3)
############################################################
# source("CL_DDS_v2_3.R"); source("simulation_v2.R")
#
# # 1) timing test: 20 replications of every scenario, in a separate file
#system.time(run_sim_v2(nsim = 20, out = "sim_v2_test.csv"))
# a <- analyze_sim_v2(read.csv("sim_v2_test.csv"), prefix = "test_")
# a$decisions
#
# # 2) full study: 1,000 replications (long; can be interrupted and resumed
# #    by running the same command again)
# run_sim_v2(nsim = 1000)
# res <- analyze_sim_v2()
# res$decisions; res$rules; res$calibration
