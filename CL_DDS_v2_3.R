############################################################
# CL-DDS v2 : Chain-Ladder Diagnostic Decision-Support scheme
# Revision for Risks (risks-4667799), step 1.

############################################################

library(ChainLadder)
library(lmtest)

############################################################
# DATA PREPARATION AND CHAIN-LADDER FACTORS (unchanged)
############################################################
prepare_dev_data <- function(triangle, j){
  tri  <- unclass(triangle)
  rows <- which(!is.na(tri[, j]) & !is.na(tri[, j + 1]))
  data.frame(AY = rows, Dev = j, Calendar = rows + j - 1,
             Ci_j = tri[cbind(rows, j)], Ci_j1 = tri[cbind(rows, j + 1)])
}

cl_factors <- function(triangle){
  tri <- unclass(triangle)
  sapply(1:(ncol(tri) - 1), function(j){
    d <- prepare_dev_data(tri, j); sum(d$Ci_j1) / sum(d$Ci_j)
  })
}

# Mack (1993) sigma_j^2 of the Chain-Ladder, with extrapolation of the last ones
mack_sigma2 <- function(triangle){
  tri <- unclass(triangle); A <- ncol(tri) - 1; f <- cl_factors(tri)
  s2 <- sapply(1:A, function(j){
    d <- prepare_dev_data(tri, j)
    if (nrow(d) < 2) NA else sum((d$Ci_j1 - f[j] * d$Ci_j)^2 / d$Ci_j) / (nrow(d) - 1)
  })
  for (j in 1:A) if (is.na(s2[j]) && j > 2)
    s2[j] <- min(s2[j - 1]^2 / s2[j - 2], s2[j - 2], s2[j - 1])
  s2
}

############################################################
# BUILDING BLOCKS
############################################################
wrss <- function(y, mu, w) sum(w * (y - mu)^2)          # weighted RSS

f_pvalue <- function(rss0, rss1, q, df1)
  if (df1 > 0 && rss1 > 0) pf(((rss0 - rss1) / q) / (rss1 / df1), q, df1, lower.tail = FALSE) else NA

# [V2-1] Power specification a * C^g (optionally * exp(lambda (t - tbar)))
fit_power <- function(d, calendar = FALSE, start = NULL){
  # [V2.2] Amounts are rescaled by their mean before fitting (better
  # conditioning for large amounts, e.g. USAApaid); a is converted back:
  # a = a_s * sc^(1 - g). Several starting points, then the "port" algorithm.
  sc  <- mean(d$Ci_j)
  dd  <- data.frame(x = d$Ci_j / sc, y = d$Ci_j1 / sc,
                    tc = d$Calendar - mean(d$Calendar))
  st  <- coef(lm(log(y) ~ log(x), data = dd))        # starting values only
  ctl <- nls.control(maxiter = 1000, minFactor = 1e-10, warnOnly = FALSE)
  s_pw <- if (!is.null(start)) list(a = start[["a"]] * sc^(start[["g"]] - 1), g = start[["g"]])
  starts <- if (!calendar) list(list(a = exp(st[[1]]), g = st[[2]])) else
    c(if (!is.null(s_pw)) list(c(s_pw, l = 0)), list(list(a = exp(st[[1]]), g = st[[2]], l = 0)))
  form <- if (!calendar) (y ~ a * x^g) else (y ~ a * x^g * exp(l * tc))
  fit <- NULL
  for (s0 in starts) for (alg in c("default", "port")) if (is.null(fit))
    fit <- tryCatch(nls(form, data = dd, weights = 1 / x, start = s0,
                        algorithm = alg, control = ctl), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  cf <- coef(fit)
  cf[["a"]] <- cf[["a"]] * sc^(1 - cf[["g"]])          # back to original scale
  mu <- cf[["a"]] * d$Ci_j^cf[["g"]] * (if (calendar) exp(cf[["l"]] * dd$tc) else 1)
  list(coef = cf, tbar = mean(d$Calendar), tmax = max(d$Calendar),
       mu = mu, rss = wrss(d$Ci_j1, mu, 1 / d$Ci_j))
}

# [V2-2] Nonlinear RESET (LM form): weighted residuals of the power model
# regressed on its gradient and on squares/cubes of the fitted values.
reset_power <- function(d, pw){
  k <- nrow(d); if (k - 4 <= 0) return(NA)
  a <- pw$coef[["a"]]; g <- pw$coef[["g"]]; sw <- sqrt(1 / d$Ci_j)
  e  <- (d$Ci_j1 - pw$mu) * sw
  G  <- cbind(d$Ci_j^g, a * d$Ci_j^g * log(d$Ci_j)) * sw
  zz <- pw$mu / mean(pw$mu)
  Z  <- cbind(zz^2, zz^3) * sw
  r0 <- sum(lm.fit(G, e)$residuals^2)
  r1 <- sum(lm.fit(cbind(G, Z), e)$residuals^2)
  f_pvalue(r0, r1, 2, k - 4)
}

############################################################
# MAIN DIAGNOSTIC FUNCTION
############################################################
diagnostic_global <- function(triangle,
                              diagnostic_prop     = 0.5,
                              alpha               = 0.05,
                              min_obs             = 5,
                              min_ages_structural = 4,
                              share_structural    = 0.5,
                              n_forward           = 5000,   # [V2-5] forward simulations
                              seed                = 123,
                              verbose             = TRUE){

  tri <- unclass(triangle); n <- nrow(tri); m <- ncol(tri); A <- m - 1
  K <- floor(diagnostic_prop * A)
  while (K > 0 && nrow(prepare_dev_data(tri, K)) < min_obs) K <- K - 1

  f_cl <- cl_factors(tri)
  summary_results <- data.frame(); fits <- vector("list", A)

  for (j in seq_len(K)) {
    d <- prepare_dev_data(tri, j); k <- nrow(d); w <- 1 / d$Ci_j

    # ---- H1 : RESET on the Chain-Ladder regression (unchanged)
    m_cl  <- lm(Ci_j1 ~ 0 + Ci_j, data = d, weights = w)
    d$z2  <- (d$Ci_j / mean(d$Ci_j))^2
    d$z3  <- (d$Ci_j / mean(d$Ci_j))^3
    m_re  <- lm(Ci_j1 ~ 0 + Ci_j + z2 + z3, data = d, weights = w)
    p_h1  <- anova(m_cl, m_re)$`Pr(>F)`[2]
    rss_cl <- wrss(d$Ci_j1, fitted(m_cl), w)

    spec <- "CL"; p_gain <- NA; p_rpow <- NA; pw <- NULL
    if (p_h1 < alpha) {
      positive <- all(d$Ci_j > 0 & d$Ci_j1 > 0)
      pw <- if (positive) fit_power(d) else NULL
      if (!is.null(pw)) {
        p_gain <- f_pvalue(rss_cl, pw$rss, 1, k - 2)        # g = 1 ?
        p_rpow <- reset_power(d, pw)                        # residual misspecification ?
        # [V2.1] The power specification is retained when it fits significantly
        # better than the Chain-Ladder; its own RESET is reported as an
        # indicator of remaining misspecification (ResetPow_p). H2 is then
        # tested on the best available mean, so that a trend term cannot
        # absorb the non-proportionality detected by H1 (USAApaid).
        spec <- if (isTRUE(p_gain < alpha)) "POW" else "CL_FLAG"
      } else spec <- "CL_FLAG"
    }

    # ---- H2 : age-specific trend across accident years, on retained spec
    if (spec == "POW") {
      pwc  <- fit_power(d, calendar = TRUE, start = pw$coef)
      if (!is.null(pwc)) {
        p_h2 <- f_pvalue(pw$rss, pwc$rss, 1, k - 3)
      } else {
        # [V2.3] If the power + trend model cannot be fitted, H2 is tested in
        # Lagrange multiplier form: the weighted residuals of the power model
        # are regressed on its gradient and on the derivative of the mean
        # with respect to the trend coefficient (mu * (t - tbar)), at l = 0.
        sw <- sqrt(w); a <- pw$coef[["a"]]; g <- pw$coef[["g"]]
        e  <- (d$Ci_j1 - pw$mu) * sw
        G  <- cbind(d$Ci_j^g, a * d$Ci_j^g * log(d$Ci_j)) * sw
        Zt <- pw$mu * (d$Calendar - mean(d$Calendar)) * sw
        p_h2 <- f_pvalue(sum(lm.fit(G, e)$residuals^2),
                         sum(lm.fit(cbind(G, Zt), e)$residuals^2), 1, k - 3)
        if (isTRUE(p_h2 < alpha))
          warning("Age ", j, ": H2 rejected (LM form) but the power + trend model could not be fitted; power model kept.")
      }
      if (isTRUE(p_h2 < alpha) && !is.null(pwc)) { spec <- "POWCAL"; fit <- pwc } else fit <- pw
    } else {
      m_cal <- lm(Ci_j1 ~ 0 + Ci_j + Ci_j:Calendar, data = d, weights = w)
      p_h2  <- anova(m_cl, m_cal)$`Pr(>F)`[2]
      if (isTRUE(p_h2 < alpha)) {
        spec <- paste0(spec, "+CAL")
        fit  <- list(coef = coef(m_cal), tmax = max(d$Calendar), mu = fitted(m_cal))
      } else fit <- list(coef = c(f = f_cl[j]), mu = f_cl[j] * d$Ci_j)
    }
    fit$spec <- spec; fits[[j]] <- fit

    # ---- standardized residuals of the retained specification
    dfr <- data.frame(r = (d$Ci_j1 - fit$mu) / sqrt(d$Ci_j), Ci_j = d$Ci_j)
    p_h3 <- bptest(r ~ 1, varformula = ~ Ci_j, data = dfr)$p.value   # H3
    p_h4 <- dwtest(r ~ 1, data = dfr)$p.value                         # H4 (exact)

    if (verbose) cat(sprintf("Age %d : %-8s H1 p=%.2e gain p=%s RESETpow p=%s H2 p=%.4f H3 p=%.4f H4 p=%.4f\n",
                             j, spec, p_h1, format(signif(p_gain, 3)), format(signif(p_rpow, 3)),
                             p_h2, p_h3, p_h4))
    summary_results <- rbind(summary_results, data.frame(
      Development = j, Spec = spec,
      H1_p = signif(p_h1, 4), Gain_p = signif(p_gain, 4), ResetPow_p = signif(p_rpow, 4),
      H2_p = signif(p_h2, 4), H3_p = signif(p_h3, 4), H4_p = signif(p_h4, 4),
      H1_rej = p_h1 < alpha, H2_rej = if (is.na(p_h2)) NA else p_h2 < alpha,
      H3_rej = p_h3 < alpha, H4_rej = p_h4 < alpha))
  }

  # ---- [V2-4] decision rule
  if (K > 0) rownames(summary_results) <- NULL
  R1 <-if (K > 0) sum(summary_results$H1_rej) else 0
  R2 <- if (K > 0) sum(summary_results$H2_rej, na.rm = TRUE) else 0
  if (K > 0 && any(is.na(summary_results$H2_rej)))
    warning("H2 could not be tested at age(s) ", paste(which(is.na(summary_results$H2_rej)), collapse = ", "))
  thr <- ceiling(share_structural * K)
  decision <- if (K < min_ages_structural) "INCONCLUSIVE" else
              if (R2 >= thr) "STRUCTURAL-CALENDAR" else
              if (R1 >= thr) "STRUCTURAL-MEAN" else "LOCAL"
  if (verbose) cat("K =", K, " R1 =", R1, " R2 =", R2, " Decision:", decision, "\n")

  # ---- [V2-5] projection
  s2 <- mack_sigma2(tri)
  mean_next <- function(j, c, t){
    if (j > K) return(f_cl[j] * c)
    ft <- fits[[j]]; s <- ft$spec
    if (s %in% c("CL", "CL_FLAG")) return(f_cl[j] * c)
    if (grepl("\\+CAL", s)) { tt <- min(t, ft$tmax); return((ft$coef[[1]] + ft$coef[[2]] * tt) * c) }
    if (s == "POW")    return(ft$coef[["a"]] * c^ft$coef[["g"]])
    if (s == "POWCAL") { tt <- min(t, ft$tmax)
                         return(ft$coef[["a"]] * c^ft$coef[["g"]] * exp(ft$coef[["l"]] * (tt - ft$tbar))) }
  }
  latest <- apply(tri, 1, function(x) tail(x[!is.na(x)], 1))
  lastj  <- apply(tri, 1, function(x) max(which(!is.na(x))))
  run <- function(process){
    ult <- numeric(n)
    for (i in 1:n) {
      cv <- latest[i]
      if (lastj[i] <= A) for (j in lastj[i]:A) {
        mv <- mean_next(j, cv, i + j - 1)
        if (!process) cv <- mv
        else { v <- s2[j] * cv
               cv <- if (v > 0 && mv > 0) rgamma(1, shape = mv^2 / v, scale = v / mv) else max(mv, 0) }
      }
      ult[i] <- cv
    }
    ult
  }
  ult_det <- run(FALSE)
  set.seed(seed)
  ult_fwd <- rowMeans(replicate(n_forward, run(TRUE)))

  list(diagnostic_zone = K, summary_tests = summary_results,
       R1 = R1, R2 = R2, final_decision = decision,
       fits = fits, f_cl = f_cl, sigma2 = s2, predict_next = mean_next,
       ultimates_det = ult_det, ultimates = ult_fwd,
       ibnr_det = ult_det - latest, ibnr = ult_fwd - latest,
       reserve_det = sum(ult_det - latest), reserve = sum(ult_fwd - latest))
}

############################################################
# ALTERNATIVE FOR STRUCTURAL-MEAN: power specification at every age
############################################################
# Ages with fewer than min_obs observations, or where the fit fails, keep
# the Chain-Ladder factor. Reserve by forward simulation, as above.
structural_mean_reserve <- function(triangle, min_obs = 4, n_forward = 5000, seed = 123){
  tri <- unclass(triangle); n <- nrow(tri); A <- ncol(tri) - 1
  f_cl <- cl_factors(tri); s2 <- mack_sigma2(tri)
  pw <- lapply(1:A, function(j){
    d <- prepare_dev_data(tri, j)
    if (nrow(d) < min_obs || any(d$Ci_j <= 0 | d$Ci_j1 <= 0)) NULL else fit_power(d)
  })
  latest <- apply(tri, 1, function(x) tail(x[!is.na(x)], 1))
  lastj  <- apply(tri, 1, function(x) max(which(!is.na(x))))
  mv_fun <- function(j, c) if (is.null(pw[[j]])) f_cl[j] * c else pw[[j]]$coef[["a"]] * c^pw[[j]]$coef[["g"]]
  run <- function(process){
    sum(sapply(1:n, function(i){
      cv <- latest[i]
      if (lastj[i] <= A) for (j in lastj[i]:A) {
        mv <- mv_fun(j, cv)
        if (!process) cv <- mv
        else { v <- s2[j] * cv
               cv <- if (v > 0 && mv > 0) rgamma(1, shape = mv^2 / v, scale = v / mv) else max(mv, 0) }
      }
      cv - latest[i]
    }))
  }
  set.seed(seed)
  list(reserve_det = run(FALSE), reserve = mean(replicate(n_forward, run(TRUE))),
       ages_power = which(!sapply(pw, is.null)))
}

############################################################
# RUN (step 1 check)
############################################################
#data(RAA)
#res <- diagnostic_global(RAA)
#res$summary_tests
#c(det = res$reserve_det, fwd = res$reserve, CL = sum(MackChainLadder(RAA)$FullTriangle[, 10]) - sum(getLatestCumulative(RAA)))
#data(USAApaid)
#r_us <- diagnostic_global(USAApaid); r_us$final_decision
#structural_mean_reserve(USAApaid)
