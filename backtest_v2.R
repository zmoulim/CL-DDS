############################################################
# CL-DDS v2 : ROLLING-ORIGIN BACKTEST OF ALL MODELS (step 4)
# Revision for Risks (risks-4667799).
# Requires CL_DDS_v2_3.R (diagnostic_global, fit_power, prepare_dev_data,
# cl_factors). This file only DEFINES functions; the commands to run are
# at the end (commented).

############################################################

library(ChainLadder)
library(clmplus)
library(mgcv)

if (!exists("diagnostic_global") || !exists("fit_power"))
  stop("Run CL_DDS_v2_3.R first.")

BT_MODELS <- c("CL", "CL_DDS", "POWER", "AP", "APC", "GAM", "SELECTED")

nonneg_tri <- function(tri){
  m <- ncol(tri); inc <- tri; inc[, -1] <- tri[, -1] - tri[, -m]
  inc[!is.na(inc) & inc < 0] <- 0
  out <- t(apply(inc, 1, function(x){ y <- cumsum(ifelse(is.na(x), 0, x)); y[is.na(x)] <- NA; y }))
  out
}

load_triangle <- function(name){
  e <- new.env(); data(list = name, package = "ChainLadder", envir = e)
  tri <- unclass(as.triangle(get(name, envir = e)))
  if (name == "M3IR5") tri <- unclass(incr2cum(as.triangle(tri)))
  tri <- matrix(as.numeric(tri), nrow(tri), ncol(tri))
  tri
}

############################################################
# ONE EVALUATION POINT: predictions of diagonal k + 1 by every model
############################################################
# Returns, for cells (i, j+1) with i + j = k + 1, i = 2..k, the predicted
# CUMULATIVE amount of each model (the observed C_{i,j} is common to all).
predict_next_diagonal <- function(tr){
  k <- nrow(tr); ii <- 2:k; jj <- k + 1 - ii          # C[ii, jj] on diagonal k
  C0 <- tr[cbind(ii, jj)]
  out <- matrix(NA_real_, length(ii), length(BT_MODELS), dimnames = list(NULL, BT_MODELS))

  # Chain-Ladder (and ODP GLM)
  f <- cl_factors(tr)
  out[, "CL"] <- f[jj] * C0

  # CL-DDS (local) and decision
  d <- tryCatch(suppressWarnings(diagnostic_global(tr, n_forward = 1, verbose = FALSE)),
                error = function(e) NULL)
  decision <- NA
  if (!is.null(d)) {
    decision <- d$final_decision
    out[, "CL_DDS"] <- mapply(function(j, c, i) d$predict_next(j, c, i + j - 1), jj, C0, ii)
  }

  # Power specification at every age (Chain-Ladder where it cannot be fitted)
  out[, "POWER"] <- mapply(function(j, c) {
    dj <- prepare_dev_data(tr, j)
    pw <- if (nrow(dj) >= 4 && all(dj$Ci_j > 0 & dj$Ci_j1 > 0)) fit_power(dj) else NULL
    if (is.null(pw) || c <= 0) f[j] * c else pw$coef[["a"]] * c^pw$coef[["g"]]
  }, jj, C0)

  # clmplus AP and APC, GAM: fitted on the triangle with non-negative increments;
  # the predicted INCREMENT is added to the observed C_{i,j}
  tp  <- nonneg_tri(tr)
  inc_from <- function(full) full[cbind(ii, jj + 1)] - tp[cbind(ii, jj)]
  pp  <- tryCatch(AggregateDataPP(cumulative.payments.triangle = tp, eta = 1/2), error = function(e) NULL)
  if (!is.null(pp)) {
    ap <- tryCatch(suppressWarnings(predict(clmplus(pp, hazard.model = "ap"),
                    ckj.fc.model = "a", ckj.order = c(0, 1, 0))$full_triangle), error = function(e) NULL)
    if (!is.null(ap)) out[, "AP"] <- C0 + inc_from(ap)
    apc <- tryCatch(suppressWarnings(predict(clmplus(pp, hazard.model = "apc"),
                    gk.fc.model = "a", ckj.fc.model = "a",
                    gk.order = c(1, 1, 0), ckj.order = c(0, 1, 0))$full_triangle), error = function(e) NULL)
    if (!is.null(apc)) out[, "APC"] <- C0 + inc_from(apc)
  }
  out[, "GAM"] <- tryCatch({
    m <- ncol(tp); inc <- tp; inc[, -1] <- tp[, -1] - tp[, -m]
    dd <- data.frame(AY = factor(rep(1:k, m)), Dev = rep(1:m, each = k), Inc = as.vector(inc))
    dd <- dd[!is.na(dd$Inc), ]
    g  <- gam(Inc ~ AY + s(Dev, k = min(8, m - 1)), family = quasipoisson(link = "log"),
              data = dd, method = "REML")
    nd <- data.frame(AY = factor(ii, levels = levels(dd$AY)), Dev = jj + 1)
    C0 + as.numeric(predict(g, newdata = nd, type = "response"))
  }, error = function(e) rep(NA_real_, length(ii)))

  # Complete procedure
  out[, "SELECTED"] <- if (identical(decision, "STRUCTURAL-CALENDAR") && !all(is.na(out[, "AP"]))) out[, "AP"] else
                       if (identical(decision, "STRUCTURAL-MEAN")) out[, "POWER"] else out[, "CL_DDS"]
  list(cells = data.frame(AY = ii, Dev = jj, C_obs = C0, out), decision = decision,
       K = if (is.null(d)) NA else d$diagnostic_zone)
}

############################################################
# BACKTEST OF ONE TRIANGLE
############################################################
backtest_v2 <- function(tri, name = "triangle", k0 = 6, common_nonneg = FALSE){
  tri <- unclass(tri); if (common_nonneg) tri <- nonneg_tri(tri)
  n <- min(nrow(tri), ncol(tri)); cells <- list()
  for (k in k0:(n - 1)) {
    tr <- tri[1:k, 1:k]
    for (i in 1:k) for (j in 1:k) if (i + j - 1 > k) tr[i, j] <- NA
    p <- predict_next_diagonal(tr)
    cc <- p$cells
    cc$Actual <- tri[cbind(cc$AY, cc$Dev + 1)]
    cc <- cc[!is.na(cc$Actual), ]
    cc$k <- k; cc$Decision <- p$decision; cc$K <- p$K
    cells[[length(cells) + 1]] <- cc
  }
  cells <- do.call(rbind, cells); cells$Triangle <- name
  cells
}

# Summary of the errors of every model for one triangle
summarise_backtest <- function(cells){
  act_inc <- cells$Actual - cells$C_obs
  do.call(rbind, lapply(BT_MODELS, function(m) {
    pred <- cells[[m]]; ok <- !is.na(pred)
    pin  <- pred - cells$C_obs
    diag <- sapply(split(seq_len(nrow(cells)), cells$k), function(r) {
      r <- r[ok[r]]; if (!length(r)) return(NA)
      (sum(pin[r]) - sum(act_inc[r])) / sum(act_inc[r]) })
    data.frame(Triangle = cells$Triangle[1], Model = m,
               cells = sum(ok), failed_cells = sum(!ok),
               cum_MARE  = 100 * mean(abs(pred[ok] - cells$Actual[ok]) / abs(cells$Actual[ok])),
               inc_WAPE  = 100 * sum(abs(pin[ok] - act_inc[ok])) / sum(abs(act_inc[ok])),
               diag_bias = 100 * mean(diag, na.rm = TRUE),
               diag_MAE  = 100 * mean(abs(diag), na.rm = TRUE),
               diag_RMSE = 100 * sqrt(mean(diag^2, na.rm = TRUE)),
               corrected_cells = if (m == "CL") NA else sum(ok & abs(pred - cells$CL) > 1e-8 * abs(cells$CL)))
  }))
}

############################################################
# ALL TRIANGLES
############################################################
TRI_NAMES <- c("RAA", "GenIns", "MW2014", "ABC", "M3IR5", "MCLpaid", "MCLincurred",
               "MW2008", "Mortgage", "UKMotor", "USAApaid", "USAAincurred")

run_backtest_v2 <- function(names = TRI_NAMES, k0 = 6, common_nonneg = FALSE, prefix = "backtest_v2_"){
  cells <- list(); summ <- list()
  for (nm in names) {
    t1 <- Sys.time()
    r <- tryCatch(backtest_v2(load_triangle(nm), nm, k0, common_nonneg),
                  error = function(e) { message(nm, ": ", conditionMessage(e)); NULL })
    if (is.null(r)) next
    cells[[nm]] <- r; summ[[nm]] <- summarise_backtest(r)
    cat(sprintf("%-13s %3d cells, %2d evaluation points, decisions: %s  (%.1f min)\n", nm, nrow(r),
                length(unique(r$k)), paste(names(table(r$Decision[!duplicated(r$k)])), collapse = "/"),
                as.numeric(difftime(Sys.time(), t1, units = "mins"))))
  }
  cells <- do.call(rbind, cells); summ <- do.call(rbind, summ); rownames(summ) <- NULL
  # [T2-5] robustness: cells of the latest accident year (Dev = 1, cohort observed
  # in one cell only) excluded; the APC cohort effect is then not extrapolated
  summ_x <- do.call(rbind, lapply(split(cells, cells$Triangle), function(cc)
    summarise_backtest(cc[cc$AY < cc$k, ])))
  rownames(summ_x) <- NULL
  write.csv(summ_x, paste0(prefix, "summary_excl_lastAY.csv"), row.names = FALSE)

  # pooled over triangles: share of triangles where each model beats the Chain-Ladder
  pooled <- do.call(rbind, lapply(BT_MODELS, function(m) {
    s <- summ[summ$Model == m, ]; c0 <- summ[summ$Model == "CL", ]
    c0 <- c0[match(s$Triangle, c0$Triangle), ]
    data.frame(Model = m, triangles = sum(!is.na(s$inc_WAPE)),
               median_inc_WAPE = median(s$inc_WAPE, na.rm = TRUE),
               median_diag_MAE = median(s$diag_MAE, na.rm = TRUE),
               better_than_CL_inc  = sum(s$inc_WAPE < c0$inc_WAPE, na.rm = TRUE),
               better_than_CL_diag = sum(s$diag_MAE < c0$diag_MAE, na.rm = TRUE))
  }))
  write.csv(cells,  paste0(prefix, "cells.csv"),   row.names = FALSE)
  write.csv(summ,   paste0(prefix, "summary.csv"), row.names = FALSE)
  write.csv(pooled, paste0(prefix, "pooled.csv"),  row.names = FALSE)
  cat("\n=== Pooled over triangles ===\n"); print(pooled, digits = 3, row.names = FALSE)
  invisible(list(cells = cells, summary = summ, summary_excl_lastAY = summ_x, pooled = pooled))
}

############################################################
# RUN (step 4)
############################################################
# source("CL_DDS_v2_3.R"); source("backtest_v2.R")
#
# # 1) quick test on RAA
#x <- backtest_v2(load_triangle("RAA"), "RAA")
#summarise_backtest(x)
#
# # 2) twelve triangles (a few minutes)
# bt <- run_backtest_v2()
# bt$summary
#
# # 3) preprocessing sensitivity: all models on the triangles with
# #    non-negative increments
# bt0 <- run_backtest_v2(common_nonneg = TRUE, prefix = "backtest_v2_nonneg_")
