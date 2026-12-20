############################################################
# Reviewer 4 (round 2): does forward simulation change the
# power-model reserves of Table 9 (and Table 14)?
# Run in the folder of the v2 code:
#   source("CL_DDS_v2_3.R"); source("simulation_v2.R")
#   source("forward_check_table9.R")
############################################################
library(ChainLadder)

tri_names <- c("RAA", "GenIns", "MW2014", "ABC", "M3IR5", "MCLpaid", "MCLincurred",
               "MW2008", "Mortgage", "UKMotor", "USAApaid", "USAAincurred")

get_tri <- function(nm){
  e <- new.env(); data(list = nm, package = "ChainLadder", envir = e)
  t <- e[[nm]]
  if (nm == "M3IR5") t <- incr2cum(t)
  unclass(as.matrix(t))
}

res <- do.call(rbind, lapply(tri_names, function(nm){
  tri <- get_tri(nm)
  cl  <- cl_reserve(tri)
  pw  <- structural_mean_reserve(tri, n_forward = 5000, seed = 123)
  data.frame(triangle      = nm,
             CL            = round(cl),
             POW_det       = round(pw$reserve_det),
             POW_forward   = round(pw$reserve),
             diff_det_pct  = round(100 * (pw$reserve_det / cl - 1), 1),
             diff_fwd_pct  = round(100 * (pw$reserve     / cl - 1), 1),
             gap_fwd_vs_det_pct = round(100 * (pw$reserve / pw$reserve_det - 1), 2))
}))
print(res, row.names = FALSE)
write.csv(res, "forward_check_table9.csv", row.names = FALSE)
cat("\nMaximum absolute gap forward vs deterministic (%):",
    max(abs(res$gap_fwd_vs_det_pct[res$triangle != "USAAincurred"])), "\n")
