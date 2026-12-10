############################################################
# CL-DDS v2 : INFLATION-ADJUSTED CHAIN-LADDER AND TEMPORARY SHOCKS
# Revision for Risks (risks-4667799), Reviewer 1, comment 4.
# Requires, in this order:
#   source("CL_DDS_v2_3.R"); source("simulation_v2.R"); source("simulation_v2_inflation.R")
#
#  [I-1] New scenario "shock": temporary calendar-year shock. The
#        development increments of ONE calendar period ts = floor(n/2) are
#        multiplied by (1 + par); the shock does not persist (future cells
#        and the other periods are unaffected).
#  [I-2] Inflation-adjusted Chain-Ladder (IACL): incremental development
#        amounts are deflated with a calendar-period index, the Chain-Ladder
#        is applied to the deflated triangle, and future increments are
#        re-inflated with the same index. Two versions:
#          IACL_true : index equal to the inflation of the data generating
#                      process (best case: past and future inflation known);
#          IACL_half : index understating that inflation by one half
#                      (external index that does not reflect claims
#                      inflation).
#        For the shock scenario, the "index" is the shock itself.
#  [I-4] Payment-level scenarios (the classical setting of inflation-
#        adjusted Chain-Ladder): "pinf" = payments inflated by a calendar
#        index exp(par * max(0, t - n/2)), past and future; "pshock" = the
#        payments of ONE calendar period multiplied by (1 + par), temporary.
#        "cal" (development-rate inflation, Section 4) is kept for reference.
#  [I-3] Runs only the inflation and shock scenarios (and the null model
#        for reference) in a separate file, sim_v2_inflation_raw.csv.
############################################################

if (!exists("run_sim_v2")) stop("Source CL_DDS_v2_3.R and simulation_v2.R first.")

# ---- scenarios
sim_scenarios_infl <- function(){
  S <- function(dgp, n, par = 0, onset = "mid")
    data.frame(set = "validation", dgp = dgp, n = n, par = par, onset = onset)
  sc <- rbind(
    S("null",   c(10, 14)),
    S("pinf",   rep(c(10, 14), each = 3), rep(c(0.02, 0.05, 0.10), 2)),
    S("pshock", rep(c(10, 14), each = 2), rep(c(0.20, 0.50), 2)),
    S("cal",    rep(c(10, 14), each = 2), rep(c(0.05, 0.10), 2)))
  sc$id <- seq_len(nrow(sc))
  sc$label <- with(sc, paste0(dgp, " n=", n, ifelse(dgp == "null", "", paste0(" par=", par)),
                              ifelse(dgp == "cal", " (development-rate)", "")))
  sc
}

# ---- data generating process (same as simulation_v2.R, plus "shock")
sim_triangle <- function(n, dgp = "null", par = 0, onset = "mid", phi = 3){
  e  <- 1000 * 1.03^(0:(n - 1))
  L  <- mean(e)
  if (dgp %in% c("hetero", "power")) e <- e * exp(rnorm(n, 0, 0.4))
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
      shock  = c0 * (1 + gj * (1 + par * (t == floor(n / 2)))),
      power  = c0 + gj * c0^par * L[j]^(1 - par),
      c0 * (1 + gj))
    v <- if (dgp == "var") phi * gj * c0^2 / L[j] else phi * gj * c0
    if (dgp == "heavy") { v <- v / (1 - 0.05 + 0.05 * 20); if (runif(1) < 0.05) v <- v * 20 }
    C[i, j + 1] <- rgamma(1, shape = m^2 / v, scale = v / m)
  }
  obs <- (outer(1:n, 1:n, "+") - 1) <= n
  if (dgp %in% c("pinf", "pshock")) {
    # payment-level calendar effect: the incremental payments of the null
    # model are multiplied by a calendar-period index I_t (all cells, incl.
    # the first development year), t = i + k - 1 for cell (i, k)
    X <- C; X[, -1] <- C[, -1] - C[, -n]
    tt <- outer(1:n, 1:n, "+") - 1; t0p <- floor(n / 2)
    I <- if (dgp == "pinf") exp(par * pmax(0, tt - t0p)) else ifelse(tt == t0p + 1, 1 + par, 1)
    Xn <- X * I; C <- t(apply(Xn, 1, cumsum))
    tri <- C; tri[!obs] <- NA
    return(list(tri = tri, true_reserve = sum(Xn[!obs])))
  }
  tri <- C; tri[!obs] <- NA
  list(tri = tri, true_reserve = sum(C[, n]) - sum(C[cbind(1:n, n:1)]))
}

# ---- index of the development increment of cell (i, k), k >= 2 (calendar i + k - 1)
infl_index <- function(sc, share = 1){
  n <- sc$n; par <- share * sc$par
  t0 <- if (sc$onset == "mid") floor(n / 2) else n - 1
  function(i, k) {
    t <- i + k - 1
    if (sc$dgp == "pinf")   return(exp(par * max(0, t - floor(n / 2))))
    if (sc$dgp == "pshock") return(if (t == floor(n / 2) + 1) 1 + par else 1)
    if (k == 1) return(1)
    switch(sc$dgp,
      cal   = exp(par * max(0, t - t0)),
      shock = 1 + par * (t == floor(n / 2)),
      1)
  }
}

# ---- inflation-adjusted Chain-Ladder
iacl_reserve <- function(tri, I){
  n <- nrow(tri); m <- ncol(tri)
  inc <- tri; inc[, -1] <- tri[, -1] - tri[, -m]
  D <- inc
  for (i in 1:n) for (k in 1:m) if (!is.na(inc[i, k])) D[i, k] <- inc[i, k] / I(i, k)
  Cd <- t(apply(D, 1, function(x) { y <- cumsum(ifelse(is.na(x), 0, x)); y[is.na(x)] <- NA; y }))
  f <- cl_factors(Cd); res <- 0
  for (i in 2:n) {
    last <- max(which(!is.na(Cd[i, ]))); cd <- Cd[i, last]
    if (last < m) for (k in (last + 1):m) { cn <- cd * f[k - 1]; res <- res + (cn - cd) * I(i, k); cd <- cn }
  }
  res
}

# ---- one replication (as in simulation_v2.R, plus the two IACL reserves)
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
             IACL_true = iacl_reserve(tri, infl_index(sc, 1)),
             IACL_half = iacl_reserve(tri, infl_index(sc, 0.5)),
             K = K, decision = dec, n_corr = ncorr, specs = specs,
             H1 = t(pv[1, ]), H2 = t(pv[2, ]), H3 = t(pv[3, ]), H4 = t(pv[4, ]))
}

# ---- analysis
analyze_infl <- function(raw = read.csv("sim_v2_inflation_raw.csv"), scen = sim_scenarios_infl(),
                         out = "sim_v2_inflation_results.csv"){
  raw <- merge(raw, scen, by = "id"); raw <- raw[!is.na(raw$K), ]
  raw$SEL <- ifelse(raw$decision == "STRUCTURAL-CALENDAR" & !is.na(raw$AP), raw$AP,
             ifelse(raw$decision == "STRUCTURAL-MEAN" & !is.na(raw$POW), raw$POW, raw$DDS))
  res <- do.call(rbind, lapply(split(raw, raw$id), function(df) {
    rm <- function(m) { e <- (df[[m]] - df$true) / df$true; e <- e[is.finite(e)]
      sprintf("%.1f (%.1f)", 100 * sqrt(mean(e^2)), 100 * mean(e)) }
    data.frame(scenario = df$label[1], N = nrow(df),
               structural = round(100 * mean(df$decision %in% c("STRUCTURAL-MEAN", "STRUCTURAL-CALENDAR")), 1),
               ages_corrected = round(100 * sum(df$n_corr, na.rm = TRUE) / sum(df$K, na.rm = TRUE), 1),
               CL = rm("CL"), CL_DDS = rm("DDS"), Selected = rm("SEL"), AP = rm("AP"),
               IACL_true = rm("IACL_true"), IACL_half = rm("IACL_half"))
  }))
  rownames(res) <- NULL
  write.csv(res, out, row.names = FALSE)
  cat("RMSE (bias) in % of the true reserve; structural = % of structural decisions;",
      "ages_corrected = % of tested ages with a local correction\n")
  print(res, row.names = FALSE)
  invisible(res)
}

############################################################
# RUN
############################################################
# source("CL_DDS_v2_3.R"); source("simulation_v2.R"); source("simulation_v2_inflation.R")
# tempdir(check = TRUE)
#run_sim_v2(nsim = 1000, scen = sim_scenarios_infl(), out = "sim_v2_inflation_raw.csv",
#            files = c("CL_DDS_v2_3.R", "simulation_v2.R", "simulation_v2_inflation.R"))
# inf <- analyze_infl()
