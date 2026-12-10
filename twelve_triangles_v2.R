############################################################
# CL-DDS v2 : TWELVE TRIANGLES, CASE DELETION, APC EFFECTS (step 5)
# Revision for Risks (risks-4667799).
# Requires, in this order:
#   source("CL_DDS_v2_3.R"); source("bootstrap_cl_dds_v2.R"); source("backtest_v2.R")
# (load_triangle, nonneg_tri and the clmplus settings come from backtest_v2.R)
############################################################

library(ChainLadder); library(clmplus); library(mgcv); library(lmtest)
for (f in c("diagnostic_global", "bootstrap_cl_dds_v2", "load_triangle", "nonneg_tri"))
  if (!exists(f)) stop("Missing ", f, ": source CL_DDS_v2_3.R, bootstrap_cl_dds_v2.R and backtest_v2.R first.")

safe <- function(expr, what, name) tryCatch(expr, error = function(e) {
  message("  [", name, "] ", what, " failed: ", conditionMessage(e)); NA })

latest_of <- function(tri) apply(tri, 1, function(x) tail(x[!is.na(x)], 1))

# ODP GLM by IRLS (valid with negative increments; = Chain-Ladder)
odp_reserve <- function(tri){
  n <- nrow(tri); m <- ncol(tri)
  inc <- tri; inc[, -1] <- tri[, -1] - tri[, -m]
  d <- data.frame(AY = factor(rep(1:n, m)), Dev = factor(rep(1:m, each = n)), y = as.vector(inc))
  X <- model.matrix(~ AY + Dev, d); obs <- !is.na(d$y); Xo <- X[obs, , drop = FALSE]; y <- d$y[obs]
  mu <- rep(mean(y), length(y)); eta <- log(mu)
  for (it in 1:200) {
    fit <- lm.wfit(Xo, eta + (y - mu) / mu, w = mu)
    eta_new <- drop(Xo %*% fit$coefficients); done <- max(abs(eta_new - eta)) < 1e-10
    eta <- eta_new; mu <- exp(eta); if (done) break
  }
  sum(exp(drop(X %*% fit$coefficients))[!obs])
}

# GAM: quasi-Poisson on increments, accident-year factor, smooth development
gam_reserve <- function(tri){
  n <- nrow(tri); m <- ncol(tri); inc <- tri; inc[, -1] <- tri[, -1] - tri[, -m]
  d <- data.frame(AY = factor(rep(1:n, m)), Dev = rep(1:m, each = n), Inc = as.vector(inc))
  fut <- d[is.na(d$Inc), ]; d <- d[!is.na(d$Inc), ]
  g <- gam(Inc ~ AY + s(Dev, k = min(8, m - 1)), family = quasipoisson(link = "log"),
           data = d, method = "REML")
  list(reserve = sum(predict(g, newdata = fut, type = "response")), edf = sum(g$edf[-(1:n)]))
}

# clmplus fits (AP: period effect forecast by ARIMA(0,1,0); APC: period
# ARIMA(0,1,0), cohort ARIMA(1,1,0); clmplus defaults otherwise)
clm_fit <- function(tri, model){
  pp  <- AggregateDataPP(cumulative.payments.triangle = tri, eta = 1/2)
  fit <- clmplus(pp, hazard.model = model)
  pr  <- if (model == "ap") predict(fit, ckj.fc.model = "a", ckj.order = c(0, 1, 0)) else
         predict(fit, gk.fc.model = "a", ckj.fc.model = "a", gk.order = c(1, 1, 0), ckj.order = c(0, 1, 0))
  list(fit = fit, reserve = sum(pr$reserve))
}

############################################################
# [F2-1, F2-2] ONE TRIANGLE
############################################################
one_triangle_v2 <- function(name, B = 1000, boot = TRUE){
  cat("\n######## ", name, " ########\n")
  tri <- load_triangle(name); n <- nrow(tri); m <- ncol(tri)
  inc <- tri; inc[, -1] <- tri[, -1] - tri[, -m]
  neg <- !is.na(inc) & inc < 0
  paid_total <- sum(latest_of(tri))
  tri0 <- nonneg_tri(tri)                               # common adjusted triangle

  dds <- safe(suppressWarnings(diagnostic_global(tri, n_forward = 1, verbose = FALSE)), "CL-DDS", name)
  ok  <- is.list(dds); st <- if (ok) dds$summary_tests else NULL; K <- if (ok) dds$diagnostic_zone else NA
  Rj  <- if (ok && K > 0) colSums(st[, c("H1_rej", "H2_rej", "H3_rej", "H4_rej")], na.rm = TRUE) else rep(NA, 4)
  if (ok) { cat("K =", K, " decision:", dds$final_decision, "\n"); print(st, row.names = FALSE) }

  reserves <- function(T, partial){
    # partial = TRUE: negative increments set to zero for clmplus and GAM only (as in v1)
    Tc <- if (partial) nonneg_tri(T) else T
    lat <- latest_of(T); lat_c <- latest_of(Tc)
    R_cl  <- safe(cl_reserve_tri(T), "CL", name)
    R_odp <- safe(odp_reserve(T), "ODP", name)
    R_dds <- safe(suppressWarnings(diagnostic_global(T, n_forward = 1, verbose = FALSE))$reserve_det, "CL-DDS", name)
    R_pow <- safe(suppressWarnings(structural_mean_reserve(T, n_forward = 1))$reserve_det, "power", name)
    R_ap  <- safe(clm_fit(Tc, "ap")$reserve,  "AP",  name)
    R_apc <- safe(clm_fit(Tc, "apc")$reserve, "APC", name)
    R_gam <- safe(gam_reserve(Tc)$reserve, "GAM", name)
    c(CL = R_cl, ODP = R_odp, CL_DDS = R_dds, Power = R_pow, AP = R_ap, APC = R_apc, GAM = R_gam)
  }
  R_main <- reserves(tri, partial = TRUE)
  R_comm <- if (any(neg)) reserves(tri0, partial = FALSE) else R_main

  R_sel <- if (!ok) NA else switch(dds$final_decision,
             "STRUCTURAL-CALENDAR" = R_main[["AP"]], "STRUCTURAL-MEAN" = R_main[["Power"]], R_main[["CL_DDS"]])

  mack <- safe(MackChainLadder(as.triangle(tri), est.sigma = "Mack"), "Mack", name)
  se_mack <- if (is.list(mack)) summary(mack)$Totals["Mack S.E.:", 1] else NA
  odpb <- if (boot) safe({ set.seed(123); as.numeric(BootChainLadder(as.triangle(tri), R = B,
                         process.distr = "od.pois")$IBNR.Totals) }, "ODP bootstrap", name) else NA
  ddsb <- if (boot && ok) safe(bootstrap_cl_dds_v2(tri, B = B, mode = "full", progress = FALSE),
                               "CL-DDS bootstrap", name) else NA

  pct <- function(x) round(100 * (x / R_main[["CL"]] - 1), 1)
  data.frame(
    Triangle = name, n = n, K = K, R1 = Rj[1], R2 = Rj[2], R3 = Rj[3], R4 = Rj[4],
    Decision = if (ok) dds$final_decision else NA,
    Specs = if (ok && K > 0) paste(st$Spec, collapse = " ") else NA,
    Neg_incr = sum(neg), Neg_amount_pct_paid = round(100 * sum(-inc[neg]) / paid_total, 2),
    Reserve_CL = round(R_main[["CL"]]),
    ODP_pct = pct(R_main[["ODP"]]), DDS_pct = pct(R_main[["CL_DDS"]]), Power_pct = pct(R_main[["Power"]]),
    AP_pct = pct(R_main[["AP"]]), APC_pct = pct(R_main[["APC"]]), GAM_pct = pct(R_main[["GAM"]]),
    Selected_pct = pct(R_sel),
    common_CL = round(R_comm[["CL"]]),
    common_DDS_pct = round(100 * (R_comm[["CL_DDS"]] / R_comm[["CL"]] - 1), 1),
    common_AP_pct  = round(100 * (R_comm[["AP"]]  / R_comm[["CL"]] - 1), 1),
    common_APC_pct = round(100 * (R_comm[["APC"]] / R_comm[["CL"]] - 1), 1),
    common_GAM_pct = round(100 * (R_comm[["GAM"]] / R_comm[["CL"]] - 1), 1),
    CV_Mack = round(100 * se_mack / R_main[["CL"]], 1),
    CV_ODPboot = if (is.numeric(odpb) && length(odpb) > 1) round(100 * sd(odpb) / R_main[["CL"]], 1) else NA,
    CV_DDSboot = if (is.list(ddsb)) round(100 * ddsb$cv, 1) else NA,
    DDSboot_structural_pct = if (is.list(ddsb) && !is.null(ddsb$decision_freq))
      round(100 * sum(ddsb$decision_freq[c("STRUCTURAL-MEAN", "STRUCTURAL-CALENDAR")]), 1) else NA)
}

cl_reserve_tri <- function(tri){
  f <- cl_factors(tri); m <- ncol(tri); lat <- latest_of(tri)
  lastj <- apply(tri, 1, function(x) max(which(!is.na(x))))
  sum(sapply(seq_along(lat), function(i) if (lastj[i] < m) lat[i] * prod(f[lastj[i]:(m - 1)]) else lat[i])) - sum(lat)
}

run_twelve_v2 <- function(names = TRI_NAMES, B = 1000, boot = TRUE, out = "twelve_v2_results.csv"){
  res <- do.call(rbind, lapply(names, function(nm) {
    r <- tryCatch(one_triangle_v2(nm, B = B, boot = boot), error = function(e) { message(nm, ": ", conditionMessage(e)); NULL })
    if (!is.null(r)) write.csv(r, paste0("twelve_v2_", nm, ".csv"), row.names = FALSE)
    r }))
  rownames(res) <- NULL
  write.csv(res, out, row.names = FALSE)
  cat("\n=== DIAGNOSTICS ===\n");   print(res[, c("Triangle", "n", "K", "R1", "R2", "R3", "R4", "Decision", "Specs")], row.names = FALSE)
  cat("\n=== RESERVES (% vs CL) ===\n"); print(res[, c("Triangle", "Reserve_CL", "ODP_pct", "DDS_pct", "Power_pct", "AP_pct", "APC_pct", "GAM_pct", "Selected_pct")], row.names = FALSE)
  cat("\n=== COMMON ADJUSTED DATA ===\n"); print(res[, c("Triangle", "Neg_incr", "Neg_amount_pct_paid", "common_CL", "common_DDS_pct", "common_AP_pct", "common_APC_pct", "common_GAM_pct")], row.names = FALSE)
  cat("\n=== CV (%) ===\n"); print(res[, c("Triangle", "CV_Mack", "CV_ODPboot", "CV_DDSboot", "DDSboot_structural_pct")], row.names = FALSE)
  invisible(res)
}

############################################################
# [F2-3] RAA CASE DELETION
############################################################
reset_p <- function(d){
  w <- 1 / d$Ci_j; z <- d$Ci_j / mean(d$Ci_j)
  m0 <- lm(Ci_j1 ~ 0 + Ci_j, data = d, weights = w)
  m1 <- lm(Ci_j1 ~ 0 + Ci_j + I(z^2) + I(z^3), data = d, weights = w)
  anova(m0, m1)$`Pr(>F)`[2]
}
gain_p <- function(d){
  pw <- fit_power(d); if (is.null(pw)) return(NA)
  f <- sum(d$Ci_j1) / sum(d$Ci_j)
  f_pvalue(wrss(d$Ci_j1, f * d$Ci_j, 1 / d$Ci_j), pw$rss, 1, nrow(d) - 2)
}
trend_p <- function(d){
  w <- 1 / d$Ci_j
  anova(lm(Ci_j1 ~ 0 + Ci_j, data = d, weights = w),
        lm(Ci_j1 ~ 0 + Ci_j + Ci_j:Calendar, data = d, weights = w))$`Pr(>F)`[2]
}

case_deletion_RAA <- function(prefix = "raa_casedel_"){
  tri <- load_triangle("RAA")
  d3 <- prepare_dev_data(tri, 3); d2 <- prepare_dev_data(tri, 2)
  m0 <- lm(Ci_j1 ~ 0 + Ci_j, data = d3, weights = 1 / d3$Ci_j)
  one3 <- data.frame(Age = 3, Deleted_AY = d3$AY, C_j = d3$Ci_j, C_j1 = d3$Ci_j1,
                     ratio = round(d3$Ci_j1 / d3$Ci_j, 3),
                     cook = round(cooks.distance(m0), 3),
                     RESET_p = sapply(seq_len(nrow(d3)), function(r) reset_p(d3[-r, ])),
                     gain_p  = sapply(seq_len(nrow(d3)), function(r) suppressWarnings(gain_p(d3[-r, ]))))
  pairs <- combn(nrow(d3), 2)
  two3 <- data.frame(Deleted_AY = apply(pairs, 2, function(p) paste(d3$AY[p], collapse = "+")),
                     RESET_p = apply(pairs, 2, function(p) reset_p(d3[-p, ])))
  one2 <- data.frame(Age = 2, Deleted_AY = d2$AY,
                     trend_p = sapply(seq_len(nrow(d2)), function(r) trend_p(d2[-r, ])))
  cat("RAA age 3, all observations: RESET p =", signif(reset_p(d3), 3),
      " gain p =", signif(suppressWarnings(gain_p(d3)), 3), "\n")
  cat("\nLeave-one-out, age 3:\n"); print(one3, digits = 3, row.names = FALSE)
  cat("\nLeave-two-out, age 3: RESET p from", signif(min(two3$RESET_p), 3), "to", signif(max(two3$RESET_p), 3),
      "|", sum(two3$RESET_p >= 0.05), "of", nrow(two3), "pairs make it non-significant\n")
  print(two3[order(-two3$RESET_p), ][1:5, ], row.names = FALSE)
  cat("\nRAA age 2, all observations: trend p =", signif(trend_p(d2), 3), "\nLeave-one-out, age 2:\n")
  print(one2, digits = 3, row.names = FALSE)
  write.csv(one3, paste0(prefix, "age3_loo.csv"), row.names = FALSE)
  write.csv(two3, paste0(prefix, "age3_l2o.csv"), row.names = FALSE)
  write.csv(one2, paste0(prefix, "age2_loo.csv"), row.names = FALSE)
  invisible(list(age3_loo = one3, age3_l2o = two3, age2_loo = one2))
}

############################################################
# [F2-4] APC PERIOD AND COHORT EFFECTS
############################################################
# first non-empty element with one of these names, searched recursively
find_el <- function(x, nms){
  if (!is.list(x)) return(NULL)
  for (nm in nms) if (!is.null(x[[nm]]) && length(x[[nm]]) > 0) return(x[[nm]])
  for (el in x) if (is.list(el)) { r <- find_el(el, nms); if (!is.null(r)) return(r) }
  NULL
}

apc_effects <- function(names = c("RAA", "GenIns", "USAApaid", "Mortgage", "MCLpaid"), prefix = "apc_effects_"){
  out <- list()
  for (nm in names) {
    tri <- nonneg_tri(load_triangle(nm))
    r <- tryCatch({
      a  <- clm_fit(tri, "ap"); b <- clm_fit(tri, "apc")
      # StMoMo fit inside the clmplus object: period effect kt, cohort effect gc
      ce <- find_el(b$fit, c("fitted_calendar_effect", "kt"))
      ae <- find_el(b$fit, c("fitted_accident_effect", "gc"))
      if (is.null(ce) || is.null(ae)) { cat("  components of the clmplus fit:", names(b$fit), "\n"); stop("effects not found") }
      cat("\n", nm, ": reserve CL =", round(cl_reserve_tri(load_triangle(nm))), " AP =", round(a$reserve),
          " APC =", round(b$reserve), "\n  period effect (APC):", round(as.numeric(ce), 3),
          "\n  cohort effect (APC):", round(as.numeric(ae), 3), "\n")
      data.frame(Triangle = nm, type = c(rep("period", length(ce)), rep("cohort", length(ae))),
                 index = c(seq_along(ce), seq_along(ae)), effect = c(as.numeric(ce), as.numeric(ae)),
                 reserve_AP = a$reserve, reserve_APC = b$reserve)
    }, error = function(e) { message(nm, ": ", conditionMessage(e)); NULL })
    out[[nm]] <- r
  }
  out <- do.call(rbind, out); write.csv(out, paste0(prefix, "all.csv"), row.names = FALSE)
  invisible(out)
}

############################################################
# [F2-5] PACKAGE VERSIONS
############################################################
save_versions <- function(file = "session_info_v2.txt"){
  pk <- c("ChainLadder", "clmplus", "StMoMo", "mgcv", "lmtest")
  v  <- sapply(pk, function(p) tryCatch(as.character(packageVersion(p)), error = function(e) NA))
  writeLines(c(paste(R.version.string), paste(pk, v), "", capture.output(sessionInfo())), file)
  print(v)
}


############################################################
# [F2-6] SENSITIVITY TO THE DIAGNOSTIC PROPORTION (Section 11, Table 15)
############################################################
sensitivity_prop_v2 <- function(names = TRI_NAMES, props = seq(0.3, 0.7, by = 0.1),
                                out = "sensitivity_prop_v2.csv"){
  res <- do.call(rbind, lapply(names, function(nm) {
    tri <- load_triangle(nm); R_cl <- cl_reserve_tri(tri)
    do.call(rbind, lapply(props, function(p) {
      d <- tryCatch(suppressWarnings(diagnostic_global(tri, diagnostic_prop = p, n_forward = 1, verbose = FALSE)),
                    error = function(e) NULL)
      if (is.null(d)) return(data.frame(Triangle = nm, prop = p, K = NA, R1 = NA, R2 = NA, Decision = NA, DDS_pct = NA))
      st <- d$summary_tests
      data.frame(Triangle = nm, prop = p, K = d$diagnostic_zone,
                 R1 = if (d$diagnostic_zone > 0) sum(st$H1_rej, na.rm = TRUE) else 0,
                 R2 = if (d$diagnostic_zone > 0) sum(st$H2_rej, na.rm = TRUE) else 0,
                 Decision = d$final_decision, DDS_pct = round(100 * (d$reserve_det / R_cl - 1), 1))
    }))
  }))
  write.csv(res, out, row.names = FALSE)
  print(reshape(res[, c("Triangle", "prop", "Decision")], idvar = "Triangle", timevar = "prop", direction = "wide"), row.names = FALSE)
  print(reshape(res[, c("Triangle", "prop", "DDS_pct")], idvar = "Triangle", timevar = "prop", direction = "wide"), row.names = FALSE)
  invisible(res)
}

############################################################
# RUN (step 5)
############################################################
# source("CL_DDS_v2_3.R"); source("bootstrap_cl_dds_v2.R"); source("backtest_v2.R")
# source("twelve_triangles_v2.R")
#
# # 1) fast parts (1-2 minutes)
# cd  <- case_deletion_RAA()
# apc <- apc_effects()
# save_versions()
#
# # 2) twelve triangles without bootstrap (a few minutes): check first
# res0 <- run_twelve_v2(boot = FALSE, out = "twelve_v2_noboot.csv")
#
# # 3) with bootstrap, B = 1000 (long: 20-40 minutes)
# res <- run_twelve_v2(B = 1000)
#
# # 4) sensitivity to the diagnostic proportion (Section 11)
# sp <- sensitivity_prop_v2()
