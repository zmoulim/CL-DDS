############################################################
# CL-DDS v2 : BOOTSTRAP OF THE RESERVE (step 2)
# Revision for Risks (risks-4667799).
# Requires CL_DDS_v2_3.R (fit_power, prepare_dev_data, f_pvalue, wrss,
# cl_factors, diagnostic_global, structural_mean_reserve). Run it first.
############################################################

if (!exists("fit_power") || !exists("diagnostic_global"))
  stop("Run CL_DDS_v2_3.R first.")

SPECS <- c("CL", "CL+CAL", "CL_FLAG", "CL_FLAG+CAL", "POW", "POWCAL")
NPAR  <- c("CL" = 1, "CL+CAL" = 2, "CL_FLAG" = 1, "CL_FLAG+CAL" = 2, "POW" = 2, "POWCAL" = 3)

# Weighted RSS of a linear regression (fast, no formula)
rss_wls <- function(X, y, w) { f <- lm.wfit(as.matrix(X), y, w); list(rss = sum(w * f$residuals^2), fit = f) }

# Conditional mean of C_{j+1} given C_j = c at calendar time t (vectorised)
mean_fun <- function(fit, c, t){
  s <- fit$spec
  if (s %in% c("CL", "CL_FLAG")) return(fit$f * c)
  if (s %in% c("CL+CAL", "CL_FLAG+CAL")) return((fit$b[[1]] + fit$b[[2]] * pmin(t, fit$tmax)) * c)
  a <- fit$coef[["a"]]; g <- fit$coef[["g"]]
  m <- ifelse(c > 0, a * pmax(c, 0)^g, 0)
  if (s == "POWCAL") m <- m * exp(fit$coef[["l"]] * (pmin(t, fit$tmax) - fit$tbar))
  m
}

cl_fit <- function(d, spec = "CL"){
  f <- sum(d$Ci_j1) / sum(d$Ci_j)
  list(spec = spec, f = f, mu = f * d$Ci_j)
}

# ---- Selection at one tested age: same rules as diagnostic_global() (v2.3)
select_age <- function(d, alpha = 0.05){
  k <- nrow(d); x <- d$Ci_j; y <- d$Ci_j1; t <- d$Calendar; w <- 1 / x
  cl <- cl_fit(d); rss_cl <- wrss(y, cl$mu, w)
  z  <- x / mean(x)
  p1 <- f_pvalue(rss_cl, rss_wls(cbind(x, z^2, z^3), y, w)$rss, 2, k - 3)   # H1 (RESET)
  info <- list(p1 = p1, p2 = NA, failed = FALSE, nonpos = FALSE)
  spec <- "CL"; pw <- NULL
  if (isTRUE(p1 < alpha)) {
    if (all(x > 0 & y > 0)) {
      pw <- fit_power(d)
      if (is.null(pw)) info$failed <- TRUE
    } else info$nonpos <- TRUE
    spec <- if (!is.null(pw) && isTRUE(f_pvalue(rss_cl, pw$rss, 1, k - 2) < alpha)) "POW" else "CL_FLAG"
  }
  if (spec == "POW") {                                                    # H2 on the power model
    pwc <- fit_power(d, calendar = TRUE, start = pw$coef)
    if (!is.null(pwc)) {
      p2 <- f_pvalue(pw$rss, pwc$rss, 1, k - 3)
    } else {                                                              # LM form (v2.3)
      sw <- sqrt(w); a <- pw$coef[["a"]]; g <- pw$coef[["g"]]
      e  <- (y - pw$mu) * sw
      G  <- cbind(x^g, a * x^g * log(x)) * sw
      Zt <- pw$mu * (t - mean(t)) * sw
      p2 <- f_pvalue(sum(lm.fit(G, e)$residuals^2), sum(lm.fit(cbind(G, Zt), e)$residuals^2), 1, k - 3)
    }
    if (isTRUE(p2 < alpha) && !is.null(pwc)) { fit <- pwc; fit$spec <- "POWCAL" }
    else { fit <- pw; fit$spec <- "POW" }
  } else {                                                                # H2 on the Chain-Ladder
    rc <- rss_wls(cbind(x, x * t), y, w)
    p2 <- f_pvalue(rss_cl, rc$rss, 1, k - 2)
    if (isTRUE(p2 < alpha)) {
      fit <- list(spec = paste0(spec, "+CAL"), b = rc$fit$coefficients, tmax = max(t),
                  mu = y - rc$fit$residuals)
    } else fit <- cl_fit(d, spec)
  }
  info$p2 <- p2; info$fit <- fit
  info
}

# ---- Fit a GIVEN specification (fixed mode, structural alternative)
fit_given <- function(spec, d, min_obs_pow = 4){
  x <- d$Ci_j; y <- d$Ci_j1; t <- d$Calendar
  if (spec %in% c("CL", "CL_FLAG")) return(cl_fit(d, spec))
  if (spec %in% c("CL+CAL", "CL_FLAG+CAL")) {
    rc <- rss_wls(cbind(x, x * t), y, 1 / x)
    return(list(spec = spec, b = rc$fit$coefficients, tmax = max(t), mu = y - rc$fit$residuals))
  }
  # POW / POWCAL; on failure fall back to POW, then to the Chain-Ladder
  if (nrow(d) < min_obs_pow) return(cl_fit(d))           # too few observations: Chain-Ladder
  if (any(x <= 0 | y <= 0)) { f <- cl_fit(d); f$failed <- TRUE; return(f) }
  pw <- fit_power(d)
  if (is.null(pw)) { f <- cl_fit(d); f$failed <- TRUE; return(f) }
  pw$spec <- "POW"
  if (spec == "POWCAL") {
    pwc <- fit_power(d, calendar = TRUE, start = pw$coef)
    if (!is.null(pwc)) { pwc$spec <- "POWCAL"; return(pwc) }
    pw$failed <- TRUE
  }
  pw
}

decide <- function(p1, p2, K, alpha, min_ages_structural, share_structural){
  R1 <- sum(p1 < alpha, na.rm = TRUE); R2 <- sum(p2 < alpha, na.rm = TRUE)
  thr <- ceiling(share_structural * K)
  if (K < min_ages_structural) "INCONCLUSIVE" else if (R2 >= thr) "STRUCTURAL-CALENDAR" else
  if (R1 >= thr) "STRUCTURAL-MEAN" else "LOCAL"
}

############################################################
# MAIN FUNCTION
############################################################
bootstrap_cl_dds_v2 <- function(triangle, B = 5000, seed = 123,
                                mode       = c("full", "fixed", "classical"),
                                structural = c("follow", "ignore"),
                                residuals  = c("pooled", "age"),
                                process    = c("gamma", "lognormal"),
                                alpha = 0.05, diagnostic_prop = 0.5, min_obs = 5,
                                min_ages_structural = 4, share_structural = 0.5,
                                min_obs_pow = 4, min_age_resid = 5,
                                n_mcse = 1000, progress = TRUE){
  mode <- match.arg(mode); structural <- match.arg(structural)
  residuals <- match.arg(residuals); process <- match.arg(process)
  tri <- unclass(triangle); n <- nrow(tri); A <- ncol(tri) - 1

  # ---- tested zone (same as diagnostic_global)
  K <- floor(diagnostic_prop * A)
  while (K > 0 && nrow(prepare_dev_data(tri, K)) < min_obs) K <- K - 1
  dat <- lapply(1:A, function(j) prepare_dev_data(tri, j))

  # ---- model retained on the observed triangle
  sel0 <- lapply(seq_len(K), function(j) select_age(dat[[j]], alpha))
  dec0 <- if (K > 0) decide(sapply(sel0, `[[`, "p1"), sapply(sel0, `[[`, "p2"), K, alpha,
                            min_ages_structural, share_structural) else "INCONCLUSIVE"
  power_all <- function(dd) lapply(1:A, function(j) fit_given("POW", dd[[j]], min_obs_pow))
  local_fits <- function(dd, sel) lapply(1:A, function(j) if (j <= K) sel[[j]]$fit else cl_fit(dd[[j]]))
  fits0 <- if (mode == "classical") lapply(dat, cl_fit) else
           if (structural == "follow" && dec0 == "STRUCTURAL-MEAN") power_all(dat) else local_fits(dat, sel0)
  spec0 <- sapply(fits0, `[[`, "spec")

  # consistency with diagnostic_global()
  if (K > 0) {
    dg <- diagnostic_global(tri, alpha = alpha, diagnostic_prop = diagnostic_prop, min_obs = min_obs,
                            min_ages_structural = min_ages_structural, share_structural = share_structural,
                            n_forward = 1, verbose = FALSE)
    if (!identical(as.character(dg$summary_tests$Spec), sapply(sel0, function(s) s$fit$spec)) ||
        dg$final_decision != dec0)
      warning("Selection differs from diagnostic_global(): check that CL_DDS_v2_3.R is loaded.")
  }

  # ---- sigma_j^2 and standardized residuals of the retained model
  s2 <- rep(NA_real_, A); res <- vector("list", A)
  for (j in 1:A) {
    d <- dat[[j]]; k <- nrow(d); p <- NPAR[[spec0[j]]]
    if (k - p > 0) {
      e <- (d$Ci_j1 - fits0[[j]]$mu) / sqrt(d$Ci_j)
      s2[j] <- sum(e^2) / (k - p)
      if (s2[j] > 0) res[[j]] <- e / sqrt(s2[j]) * sqrt(k / (k - p))
    }
  }
  for (j in 1:A) if (is.na(s2[j]) && j > 2)                # Mack (1993) extrapolation
    s2[j] <- min(s2[j - 1]^2 / s2[j - 2], s2[j - 2], s2[j - 1])
  pool  <- unlist(res); pool <- pool - mean(pool)
  res_c <- lapply(res, function(r) if (length(r)) r - mean(r) else r)

  latest <- apply(tri, 1, function(x) tail(x[!is.na(x)], 1))
  lastj  <- apply(tri, 1, function(x) max(which(!is.na(x))))

  draw <- function(mv, v){
    if (mv <= 0) return(max(mv, 0))
    if (v <= 0) return(mv)
    if (process == "gamma") rgamma(1, shape = mv^2 / v, scale = v / mv)
    else { sl2 <- log(1 + v / mv^2); rlnorm(1, log(mv) - sl2 / 2, sqrt(sl2)) }
  }
  project <- function(pp, simulate){
    tot <- 0
    for (i in 1:n) {
      cv <- latest[i]
      if (lastj[i] <= A) for (j in lastj[i]:A) {
        mv <- mean_fun(pp[[j]], cv, i + j - 1)
        cv <- if (simulate) draw(mv, s2[j] * cv) else mv
      }
      tot <- tot + cv
    }
    unname(tot - sum(latest))
  }
  R_det <- project(fits0, FALSE)

  # ---- bootstrap loop
  set.seed(seed)
  sims <- rep(NA_real_, B); decs <- rep(NA_character_, B)
  chosen <- matrix(NA_character_, B, max(K, 1))
  n_nonpos_obs <- 0; n_obs <- 0; n_failed <- 0; n_nonpos_age <- 0
  if (progress) pb <- txtProgressBar(0, B, style = 3)
  for (b in 1:B) {
    out <- tryCatch({
      ds <- dat
      for (j in 1:A) {
        d <- dat[[j]]; k <- nrow(d)
        if (is.na(s2[j]) || k == 0) next
        es <- if (residuals == "age" && length(res_c[[j]]) >= min_age_resid)
                sample(res_c[[j]], k, replace = TRUE) else sample(pool, k, replace = TRUE)
        ds[[j]]$Ci_j1 <- fits0[[j]]$mu + sqrt(s2[j] * d$Ci_j) * es
        n_obs <- n_obs + k; n_nonpos_obs <- n_nonpos_obs + sum(ds[[j]]$Ci_j1 <= 0)
      }
      dec_b <- NA_character_
      if (mode == "classical") {
        pp <- lapply(ds, cl_fit)
      } else if (mode == "fixed") {
        pp <- lapply(1:A, function(j) fit_given(spec0[j], ds[[j]], min_obs_pow))
      } else {
        sel <- lapply(seq_len(K), function(j) select_age(ds[[j]], alpha))
        if (K > 0) {
          chosen[b, 1:K] <- sapply(sel, function(s) s$fit$spec)
          n_failed     <- n_failed + sum(sapply(sel, `[[`, "failed"))
          n_nonpos_age <- n_nonpos_age + sum(sapply(sel, `[[`, "nonpos"))
          dec_b <- decide(sapply(sel, `[[`, "p1"), sapply(sel, `[[`, "p2"), K, alpha,
                          min_ages_structural, share_structural)
        }
        pp <- if (structural == "follow" && identical(dec_b, "STRUCTURAL-MEAN")) power_all(ds) else local_fits(ds, sel)
      }
      if (mode != "classical")
        n_failed <- n_failed + sum(sapply(pp, function(f) isTRUE(f$failed)))
      list(R = project(pp, TRUE), dec = dec_b)
    }, error = function(e) list(R = NA_real_, dec = NA_character_))
    sims[b] <- out$R; decs[b] <- out$dec
    if (progress) setTxtProgressBar(pb, b)
  }
  if (progress) close(pb)

  # ---- summaries
  ok <- is.finite(sims); x <- sims[ok]; Bok <- length(x)
  qs <- c(0.75, 0.95, 0.99, 0.995)
  Q  <- quantile(x, qs)
  set.seed(seed + 1)
  rq <- replicate(n_mcse, { xs <- sample(x, Bok, replace = TRUE); c(mean(xs), sd(xs), quantile(xs, qs)) })
  mcse <- apply(rq, 1, sd); names(mcse) <- c("mean", "se", paste0("q", qs * 100))
  steps <- if (Bok >= 1000) unique(c(seq(1000, Bok, by = 1000), Bok)) else Bok
  convergence <- data.frame(B = steps, mean = sapply(steps, function(s) mean(x[1:s])),
                            se = sapply(steps, function(s) sd(x[1:s])),
                            q995 = sapply(steps, function(s) quantile(x[1:s], 0.995)))

  selection <- decision_freq <- NULL
  if (mode == "full" && K > 0) {
    selection <- t(sapply(1:K, function(j) table(factor(chosen[ok, j], levels = SPECS)) / Bok))
    rownames(selection) <- paste("Age", 1:K)
    decision_freq <- table(factor(decs[ok], levels = c("LOCAL", "STRUCTURAL-MEAN",
                                                       "STRUCTURAL-CALENDAR", "INCONCLUSIVE"))) / Bok
  }

  list(settings = list(mode = mode, structural = structural, residuals = residuals,
                       process = process, B = B, seed = seed, alpha = alpha),
       diagnostic_zone = K, decision = dec0, specification = spec0, sigma2 = s2,
       reserve_det = R_det, boot_mean = mean(x), se = sd(x), cv = sd(x) / R_det,
       quantiles = Q, mcse = mcse, convergence = convergence,
       selection = selection, decision_freq = decision_freq,
       invalid = c(nonpositive_pseudo_obs = n_nonpos_obs, share = n_nonpos_obs / max(n_obs, 1),
                   power_not_considered = n_nonpos_age, failed_power_fits = n_failed,
                   discarded_replications = B - Bok),
       distribution = sims, decisions = decs)
}

############################################################
# UNCERTAINTY TABLE (replaces compare_uncertainty.r, Section 9)
############################################################
# Main runs with B = 5000; sensitivity runs (within-age residuals,
# lognormal process) with B_sens replications.
uncertainty_table_v2 <- function(tri, name, B = 5000, B_sens = 2000, seed = 123){
  tri <- as.triangle(unclass(tri))
  mack <- MackChainLadder(tri, est.sigma = "Mack"); tot <- summary(mack)$Totals
  R_cl <- tot["IBNR:", 1]; se_mack <- tot["Mack S.E.:", 1]
  set.seed(seed)
  odp <- as.numeric(BootChainLadder(tri, R = B, process.distr = "od.pois")$IBNR.Totals)

  run <- function(label, ...) {
    cat("\n", name, ":", label, "\n")
    r <- bootstrap_cl_dds_v2(unclass(tri), seed = seed, ...)
    list(label = label, r = r)
  }
  runs <- list(
    run("CL-DDS bootstrap, check (classical)", B = B, mode = "classical"),
    run("CL-DDS bootstrap, fixed",             B = B, mode = "fixed"),
    run("CL-DDS bootstrap, full procedure",    B = B, mode = "full"),
    run("  sensitivity: within-age residuals", B = B_sens, mode = "full", residuals = "age"),
    run("  sensitivity: lognormal process",    B = B_sens, mode = "full", process = "lognormal"))

  mk_row <- function(lab, R, m, se, q95, q995, mc995, b)
    data.frame(Method = lab, B = b, Reserve = R, Boot_mean = m, SE = se, CV = se / R,
               Q95 = q95, Q995 = q995, MCSE_Q995 = mc995)
  tab <- rbind(
    mk_row("Mack (analytical)", R_cl, NA, se_mack, NA, NA, NA, NA),
    mk_row("ODP GLM bootstrap (E&V)", R_cl, mean(odp), sd(odp), quantile(odp, 0.95),
        quantile(odp, 0.995), NA, B),
    do.call(rbind, lapply(runs, function(u) with(u$r,
      mk_row(u$label, reserve_det, boot_mean, se, quantiles[["95%"]], quantiles[["99.5%"]],
          mcse[["q99.5"]], settings$B)))))
  tab$Triangle <- name; rownames(tab) <- NULL

  full <- runs[[3]]$r
  cat("\n==============================", name, "==============================\n")
  cat("Decision on the data:", full$decision, "| specification:", paste(full$specification, collapse = " "), "\n")
  print(cbind(tab[, 1:2], round(tab[, 3:5]), CV = round(tab$CV, 3), round(tab[, 7:9])), row.names = FALSE)
  cat("\nFrequency of the specification selected at each tested age (full procedure):\n")
  print(round(full$selection, 3))
  cat("\nFrequency of the decision (full procedure):\n"); print(round(full$decision_freq, 3))
  cat("\nInvalid / failed (full procedure):\n"); print(full$invalid)
  cat("\nConvergence (full procedure):\n"); print(round(full$convergence))
  invisible(list(table = tab, runs = runs))
}

############################################################
# RUN (step 2)
############################################################
# source("CL_DDS_v2_3.R"); source("bootstrap_cl_dds_v2.R")
# data(RAA); data(GenIns); data(MW2014); data(USAApaid)
#
# # 1) quick checks (B = 1000)
#chk <- bootstrap_cl_dds_v2(RAA, B = 1000, mode = "classical")
#c(reserve = chk$reserve_det, se = chk$se)              # 52 135 ; ~ 26 909 (Mack)
#bootstrap_cl_dds_v2(RAA, B = 10, mode = "fixed")$reserve_det          # 61 920
#bootstrap_cl_dds_v2(USAApaid, B = 10, mode = "fixed")$reserve_det     # 1 564 076
#bootstrap_cl_dds_v2(USAApaid, B = 10, mode = "fixed",
#                   structural = "ignore")$reserve_det                # 1 656 830
#
# # 2) full tables (long: several minutes per triangle)
#u_RAA  <- uncertainty_table_v2(RAA,      "RAA")
#u_Gen  <- uncertainty_table_v2(GenIns,   "GenIns")
# u_MW   <- uncertainty_table_v2(MW2014,   "MW2014")
# u_USAA <- uncertainty_table_v2(USAApaid, "USAApaid")
# write.csv(rbind(u_RAA$table, u_Gen$table, u_MW$table, u_USAA$table),
#           "bootstrap_v2_results.csv", row.names = FALSE)
#sessionInfo()
