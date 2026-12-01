# Quantifying Omitted Variable Bias in Nonlinear Instrumental Variable Estimands

R code for the empirical application in

> Yu-Min Yen, *Quantifying Omitted Variable Bias in Nonlinear Instrumental Variable Estimands*, working paper, November 2026.

The paper develops a framework for quantifying omitted variable bias (OVB) in causal parameters identified by instrumental variables (IVs), including the local average treatment effect (LATE), the local average treatment effect on the treated (LATT) and the causal parameter of the partially linear IV model. It derives bias decompositions, partial-identification bounds and OVB-adjusted confidence intervals, with the bounds estimated by double/debiased machine learning (DML). This repository reproduces the paper's application to the U.S. Job Training Partnership Act (JTPA) experiment: OVB analysis of the **LATE** and the **LATT** of JTPA services, carried out separately for adult men and women. The nuisance functions are estimated with random forests, using 5-fold cross-fitting and the median method over 101 random sample splits. The code produces Tables 1 to 5 and Figures 1 to 8 of the paper.

## Repository structure

```
.
├── function_OVB.R                  # all estimation and inference functions
├── data_jtpa_abd_2002.csv          # JTPA data (Abadie, Angrist and Imbens, 2002)
├── LATE_male/                      # LATE, men
├── LATE_female/                    # LATE, women
├── LATT_male/                      # LATT, men
├── LATT_female/                    # LATT, women
└── Quantifying-...-Estimators.Rproj
```

Each of the four analysis folders has the same layout. Using `LATT_male/` as an example:

| File | What it does |
|---|---|
| `OVB_LATT_med_method_JTPA_male.R` | **Step 1, estimation.** Runs cross-fitted DML (5 folds) on M = 101 random sample splits, together with the benchmarking regressions that drop one covariate group at a time. It then takes medians across splits and saves three `.RData` files. |
| `LATT_med_JTPA_male_all.RData` | Split-level estimates of λ, γ, θ (LATT), ν², σ²_Y, σ²_D, their standard errors, the covariance matrices and the benchmarking fits. |
| `LATT_med_JTPA_male_cov.RData` | Median covariance matrix Ω^Med of (λ, γ, ν², σ²_Y, σ²_D) on the √n scale. |
| `LATT_med_JTPA_male_bm.RData` | Sensitivity parameters C_α, C_Y, C_D from the benchmarking analysis, with diagnostics. |
| `OVB_LATT_result_with_data_male.R` | **Step 2, OVB bounds.** Loads the saved results and computes the OVB bounds and one-sided (1 − τ) coverages for λ, γ and θ₀, the cut-off points of C_α·C_Y and C_α·C_D, the sensitivity contour plots and the plots of φ⁺ and φ⁻ against t. |
| `OVB_adj_CI_LATT_male.R` | **Step 3, OVB-adjusted CIs.** Computes the (1 − τ) OVB-adjusted confidence intervals for λ, γ and θ₀ using the minimum-length shrinkage interval of Stoye (2009), and plots their upper and lower bounds over t. |
| `*.html` | Rendered output (`knitr::spin`) of the Step 2 and Step 3 scripts, so you can see the results without running anything. |

### Main functions in `function_OVB.R`

| Function | Purpose |
|---|---|
| `ovb_late_rf`, `ovb_late_rf_trim` | Cross-fitted DML estimates of the LATE and its OVB nuisance parameters (λ, γ, ν², σ²_Y, σ²_D), with influence functions and standard errors. The `_trim` version drops observations whose estimated propensity score is outside `trim = c(0.01, 0.99)`. |
| `ovb_late_rf_bm` | Benchmarking fits for the LATE: re-estimates the short model with each covariate group left out, reusing the same folds. |
| `ovb_latt_rf`, `ovb_latt_rf_trim`, `ovb_latt_rf_bm` | The same three functions for the LATT. |
| `theta0_ovb` | OVB bound for θ₀ (Corollary 1), the min and max of the four corner ratios of λ± and γ±. |
| `temp_lam_sen`, `temp_gam_sen`, `temp_theta` | Helper functions for the cut-off points, the contour plots and φ_t. |
| `stoye_ci_min_length`, `refine` | Solve the Stoye (2009) minimum-length CI problem, then refine each endpoint between the two nearest grid points. |

## Data

`data_jtpa_abd_2002.csv` is the JTPA National Study sample used in Abadie, Angrist and Imbens (2002).
It has 11,204 adults.

| Variable | Description |
|---|---|
| `y` | Total earnings over the 30 months after random assignment |
| `d` | Enrolment in JTPA services (treatment) |
| `z` | Offer of JTPA services (instrument) |
| `sex` | 1 = male, 0 = female (used to split the sample, then dropped) |
| `hsorged`, `black`, `hispanic`, `married`, `wkless13`, `afdc`, `class_tr`, `ojt_jsa`, `f2sms` | Binary covariates |
| `age2225`, …, `age4554` | Age dummies, treated as one group in the benchmarking analysis |

`afdc` is dropped from the men's sample. Duplicated covariate columns are removed inside each script.

## Requirements

* R (version 4.x)
* R packages: [`ranger`](https://cran.r-project.org/package=ranger) for random forests and
  [`nloptr`](https://cran.r-project.org/package=nloptr) for the Stoye (2009) CI

```r
install.packages(c("ranger", "nloptr"))
```

## How to reproduce the results

The scripts use relative paths such as `source("../function_OVB.R")`, so **set the working directory
to the analysis folder** before running a script, for example:

```r
setwd("LATT_male")
source("OVB_LATT_med_method_JTPA_male.R")   # Step 1, slow
source("OVB_LATT_result_with_data_male.R")  # Step 2
source("OVB_adj_CI_LATT_male.R")            # Step 3
```

Opening the `.Rproj` file sets the working directory to the repository root, so you still need to run
`setwd()` into the subfolder first.

**Step 1 is slow.** It fits random forests for 101 sample splits × 5 folds, plus one benchmarking fit
per covariate group. The `.RData` outputs are already in the repository, so you can skip Step 1 and
run Steps 2 and 3 directly. Step 1 uses `set.seed(168)`.

The plots are drawn on the active graphics device. To save them as PNG files, uncomment the
`png(...)` and `dev.off()` lines in the scripts.

### Settings used in the paper

* |ρ_Y| = |ρ_D| = 1 (`rho_y`, `rho_d`).
* The sensitivity parameters C_α, C_Y, C_D are set to the maximum benchmarking estimates (Table 1),
  with k_{α,j} = k_{Y,j} = k_{D,j} = 1.
* τ = 0.025 for the OVB bounds, contours and φ plots (Step 2), and τ = 0.05 for the OVB-adjusted CIs
  (Step 3).
* The trimming threshold for the propensity score is [0.01, 0.99].

## Map from the paper to the code

| Paper | Folder | Script |
|---|---|---|
| Table 1 (benchmarking: C_α, C_Y, C_D) | all four | Step 1, saved as `table_bm` in `*_bm.RData` |
| Table 2 (OVB results, LATE) | `LATE_male`, `LATE_female` | Step 2 |
| Table 3 (OVB results, LATT) | `LATT_male`, `LATT_female` | Step 2 |
| Table 4 (OVB-adjusted CIs, LATE) | `LATE_male`, `LATE_female` | Step 3 |
| Table 5 (OVB-adjusted CIs, LATT) | `LATT_male`, `LATT_female` | Step 3 |
| Figure 1 / Figure 2 (contours of λ⁻ and γ⁻, LATE, men / women) | `LATE_male` / `LATE_female` | Step 2 |
| Figure 3 (φ plots, LATE, men left / women right) | `LATE_male`, `LATE_female` | Step 2 |
| Figure 4 / Figure 5 (contours, LATT, men / women) | `LATT_male` / `LATT_female` | Step 2 |
| Figure 6 (φ plots, LATT, men left / women right) | `LATT_male`, `LATT_female` | Step 2 |
| Figure 7 (bounds of the OVB-adjusted CI, LATE, men left / women right) | `LATE_male`, `LATE_female` | Step 3 |
| Figure 8 (bounds of the OVB-adjusted CI, LATT, men left / women right) | `LATT_male`, `LATT_female` | Step 3 |

## References

* Abadie, A., Angrist, J. and Imbens, G. (2002). Instrumental variables estimates of the effect of
  subsidized training on the quantiles of trainee earnings. *Econometrica*, 70(1), 91–117.
* Chernozhukov, V., Chetverikov, D., Demirer, M., Duflo, E., Hansen, C., Newey, W. and Robins, J.
  (2018). Double/debiased machine learning for treatment and structural parameters. *The Econometrics
  Journal*, 21(1), C1–C68.
* Chernozhukov, V., Cinelli, C., Newey, W., Sharma, A. and Syrgkanis, V. (2026). Long story short: Omitted
  variable bias in causal machine learning. *The Review of Economics and Statistics*, forthcoming.
* Stoye, J. (2009). More on confidence intervals for partially identified parameters. *Econometrica*,
  77(4), 1299–1315.

## Contact

Yu-Min Yen, Department of International Business, National Chengchi University
(yyu_min@nccu.edu.tw).
