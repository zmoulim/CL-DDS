# CL-DDS: Chain-Ladder Diagnostic Decision-Support

R code for the paper


The CL-DDS tests the Chain-Ladder assumptions age by age (H1: functional form of the mean, weighted RESET; H2: calendar trend; H3: heteroskedasticity, studentized Breusch–Pagan; H4: dependence across calendar years, Durbin–Watson), re-specifies the conditional mean where proportionality is rejected (power specification), and classifies a triangle as *local*, *structural (mean)*, *structural (trend)* or *inconclusive* with a decision rule calibrated by simulation.

**Release v2.0** reproduces all results of the revised version of the paper. Release v1.0 contains the code of the original submission.

## Files

CL_DDS_v2_3.R : Core functions: tests H1–H4, power specification, decision rule, CL-DDS reserve (diagnostic_global, structural_mean_reserve), Section 3; Tables 3, 4, 10, 20.

simulation_v2.R : Simulation study: scenarios, calibration and validation of the decision rule, multiplicity adjustments, reserve errors,  Section 4; Tables 5, 6, 8.

simulation_v2_inflation.R : Payment inflation, temporary shocks and development-rate inflation; inflation-adjusted Chain-Ladder (IACL),  Section 4 (inflation); Table 7. 

bootstrap_cl_dds_v2.R: Conditional residual bootstrap with full re-selection; fixed and classical variants; sensitivity (residuals, process distribution), Section 6; Tables 11, 12.

backtest_v2.R: Rolling-origin backtest, one calendar period ahead, Section 7.5; Tables 17, 18,

twelve_triangles_v2.R :  Twelve benchmark triangles (diagnostics, reserves of all methods, preprocessing, CVs), RAA case deletion, sensitivity to the proportion *p*,  Sections 5, 7, 8; Tables 9, 13–16, 19.

figure2.R, Cumulative claims by development age, Figure 2.
session_info_v2.txt, R and package versions used for the paper, Appendix A.

## Requirements

R 4.4.1 with ChainLadder 0.2.20, clmplus 1.1.1, StMoMo 0.4.1, mgcv 1.9.1 and lmtest 0.9.40 (see `session_info_v2.txt`). The simulation uses the `parallel` package. All triangles come from the ChainLadder package.

```r
install.packages(c("ChainLadder", "clmplus", "StMoMo", "mgcv", "lmtest"))
```

## How to run

Set the working directory to the folder containing the files. Each block starts from a fresh R session. Random seeds are fixed in the code, so the results are reproducible.

### 1. Diagnostics on one triangle (Section 3, a few seconds)

```r
source("CL_DDS_v2_3.R")
library(ChainLadder); data(RAA)
d <- diagnostic_global(RAA)
d                                     # tests, specifications, decision (Table 3)
# Expected: decision LOCAL, CL-DDS reserve 61,920
```

### 2. Simulation study (Section 4, long: several hours on 6 cores)

```r
source("CL_DDS_v2_3.R"); source("simulation_v2.R")
run_sim_v2(nsim = 1000, cores = 6)    # writes sim_v2_raw.csv; can be interrupted and resumed
res <- analyze_sim_v2()               # Tables 5, 6 and 8 (CSV files sim_v2_*.csv)
```

### 3. Inflation study (Section 4, long)

```r
source("CL_DDS_v2_3.R"); source("simulation_v2.R"); source("simulation_v2_inflation.R")
run_sim_v2(nsim = 1000, cores = 6, scen = sim_scenarios_infl(), out = "sim_v2_inflation_raw.csv",
           files = c("CL_DDS_v2_3.R", "simulation_v2.R", "simulation_v2_inflation.R"))
inf <- analyze_infl()                 # Table 7
```

### 4. Bootstrap (Section 6, several minutes per triangle)

```r
source("CL_DDS_v2_3.R"); source("bootstrap_cl_dds_v2.R")
library(ChainLadder); data(RAA); data(GenIns); data(MW2014); data(USAApaid)
u_RAA  <- uncertainty_table_v2(RAA,      "RAA")
u_Gen  <- uncertainty_table_v2(GenIns,   "GenIns")
u_MW   <- uncertainty_table_v2(MW2014,   "MW2014")
u_USAA <- uncertainty_table_v2(USAApaid, "USAApaid")
write.csv(rbind(u_RAA$table, u_Gen$table, u_MW$table, u_USAA$table),
          "bootstrap_v2_results.csv", row.names = FALSE)   # Tables 11 and 12

# Sensitivity: replications with a structural (trend) decision excluded (Section 6.5)
b <- bootstrap_cl_dds_v2(USAApaid, B = 5000, mode = "full")
keep <- !is.na(b$distribution) & b$decisions != "STRUCTURAL-CALENDAR"
c(share = mean(!keep), se = sd(b$distribution[keep]),
  q995 = quantile(b$distribution[keep], 0.995), mean = mean(b$distribution[keep]))
```

### 5. Backtest (Section 7.5, a few minutes)

```r
source("CL_DDS_v2_3.R"); source("backtest_v2.R")
run_backtest_v2()                     # Tables 17 and 18 (CSV files backtest_v2_*.csv)
```

### 6. Twelve triangles, case deletion, sensitivity to p (Sections 5, 7 and 8)

```r
source("CL_DDS_v2_3.R"); source("bootstrap_cl_dds_v2.R"); source("backtest_v2.R")
source("twelve_triangles_v2.R")
cd  <- case_deletion_RAA()            # Section 7 (RAA case deletion)
res <- run_twelve_v2(B = 1000)        # Tables 9, 13-16 (20-40 minutes)
sp  <- sensitivity_prop_v2()          # Table 19
save_versions()                       # writes session_info_v2.txt
```

## Reference values

## Version 2.1 (second revision, December 2026)

`safeguard_check.R` re-runs the power specification on the simulated triangles
of `simulation_v2.R` (same seeds) with a safeguard: the development factor implied
by the power specification is truncated to the range of the individual factors
observed at that age. It also applies the safeguard to the twelve ChainLadder triangles.

Usage (in the folder containing `sim_v2_raw.csv`):

    source("CL_DDS_v2_3.R"); source("simulation_v2.R"); source("safeguard_check.R")
    res <- run_safeguard_check(cores = 6)

Outputs: `safeguard_table8.csv`, `safeguard_extremes.csv`, `safeguard_twelve.csv`
(results reported in Section 4.6 of the paper).
| Triangle | Decision | Chain-Ladder reserve | CL-DDS reserve |
| RAA | Local | 52,135 | 61,920 |
| USAApaid | Structural (mean) | 1,964,890 | 1,564,076 (power specification) |

## Licence and contact

The code is provided for research and reproducibility purposes. Contact: Zakaria Moulim (zakariamoulim@gmail.com
