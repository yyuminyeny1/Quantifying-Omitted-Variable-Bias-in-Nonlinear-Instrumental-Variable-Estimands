## OVB empirical application with the JTPA data
rm(list = ls(all = TRUE))
source("../function_OVB.R")

## Data JTPA, AAI (2002)
jtpa<-read.table("../data_jtpa_abd_2002.csv", sep=",", header = T)

## Subsample data
men<-jtpa[jtpa$sex==1,]           ## men's data
women<-jtpa[jtpa$sex==0,]         ## women's data

men<-men[,-c(1,5)]                     ## remove columns 'index' and 'sex'
men<-subset(men, select = -afdc)       ## remove "afdc"
women<-women[,-c(1,5)]                 ## remove column 'index' and 'sex'

## ---------------------------------------------------------------
datax<-men
z<-datax$z
y<-datax$y
d<-datax$d
x<-subset(datax, select = -c(y,d,z))
x<-as.matrix(x)    
dim(x)

## Remove duplicated columns
dupx<-duplicated(as.list(data.frame(x)))
x<-data.frame(x)[!dupx]
x<-as.matrix(x)
dim(x)

## Variable groups for benchmarking analysis
groups <- list(hsorged = "hsorged", black = "black", hispanic = "hispanic",
               married = "married", wkless13 = "wkless13",
               age = c("age2225", "age2629", "age3035", "age3644", "age4554"),
               class_tr = "class_tr", ojt_jsa = "ojt_jsa", f2sms = "f2sms")

## -------------------------------------------------------------------
## Run M times to obtain median estimates
## Result: LATE_med_JTPA_male_all.RData

M<-101          ## odd, so the median is a single split's value
set.seed(168)

est_names<-c("lambda", "gamma", "late", "nu2", "sig_y2", "sig_d2",
             "se_lambda", "se_gamma", "se_late")
result_main<-matrix(NA_real_, nrow = M, ncol = length(est_names),
                    dimnames = list(NULL, est_names))
result_cov<-vector("list", M)
result_bm<-vector("list", M)

for (m in seq_len(M)) {
  
  ## Short version estimations
  res<-ovb_late_rf_trim(y = y, d = d, z = z, x = x,
                        n_folds = 5, random = TRUE,
                        d_binary = TRUE)    
  result_main[m, ]<-c(res$lambda, res$gamma, res$late, res$nu2,
                        res$sig_y2, res$sig_d2,
                        res$se_lambda, res$se_gamma, res$se_late)
  ## Matrix Omega
  result_cov[[m]]<-res$omega
  
  ## Benchmarking analysis
  result_bm[[m]]<-ovb_late_rf_bm(y = y, d = d, z = z, x = x, 
                                 n_folds = 5, random = TRUE,
                                 d_binary = TRUE,
                                 groups = groups, folds = res$folds)
  
  if (m %% 10 == 0) message("split ", m, " of ", M)
}

n<-length(y)
save(result_main, result_cov, result_bm, n,
     file = "LATE_med_JTPA_male_all.RData")

## ------------------------------------------------------------
## Approximate covariance matrix estimation
## Result: LATE_med_JTPA_male_cov.RData
## Median estimates
dml<-new.env()
load("LATE_med_JTPA_male_all.RData", envir = dml)
result_main<-dml$result_main      # main result
result_cov<-dml$result_cov        # result of approximate covariance matrix estimate
result_bm<-dml$result_bm          # result of benchmarking analysis
n<-dml$n                          # sample size, saved with the splits

# Only if the saved matrix has no column names -- check the order first!
# colnames(result_main) <- c("lambda", "gamma", "late", "nu2",
#                            "sig_y2", "sig_d2", "se_lambda", "se_gamma", "se_late")

med<-apply(result_main, 2, median)      # full precision

lambda<-unname(med["lambda"])
gamma<-unname(med["gamma"])
late<-unname(med["late"])             # median of per-split LATEs
nu2<-unname(med["nu2"])
sig_y2<-unname(med["sig_y2"])
sig_d2<-unname(med["sig_d2"])

# Display only
round(c(lambda = lambda, gamma = gamma, late = late,
        late_ratio = lambda / gamma,     # compare with the median LATE
        nu2 = nu2, sig_y2 = sig_y2, sig_d2 = sig_d2), 3)

## Calculate operator norm of covariance matrix
pars<-c("lambda", "gamma", "nu2", "sig_y2", "sig_d2")   # same order as omega
M<-length(result_cov)
theta_med<-med[pars]              # full-precision medians from the previous step
V_split<-vector("list", M)
op_norm<-numeric(M)

for(m in seq_len(M)){
  dev<-result_main[m, pars] - theta_med
  V_split[[m]]<-result_cov[[m]] / n + tcrossprod(dev)     # estimator scale
  op_norm[m]<-eigen(V_split[[m]], symmetric = TRUE, only.values = TRUE)$values[1]
}

## Median covariance on the sqrt(n) scale: asymptotic variance of sqrt(n)(theta_hat - theta),
## same scale as sigma^2 in Chernozhukov et al. (2018, Thm 3.2) and omega in ovb_late_rf()
m_star<-which.min(abs(op_norm - median(op_norm)))
cov_main<-V_split[[m_star]]*n
dimnames(cov_main)<-list(pars, pars)
se_main<-sqrt(diag(cov_main)/n)       # already on the estimator scale
se_main

save(cov_main, file = "LATE_med_JTPA_male_cov.RData")

## Calculate se_late
dml<-new.env()
load("LATE_med_JTPA_male_all.RData", envir = dml)
result_main<-dml$result_main

var_late<-result_main[,'se_late']^2 + (result_main[,'late']-med['late'])^2
var_late<-median(var_late)
se_late<-sqrt(var_late)
se_late

### -----------------------------------------------------
## C_alpha, C_Y and C_D from the benchmarking analysis (paper Sec. 2.5)
## Result: LATE_med_JTPA_male_bm.RData

dml<-new.env()
load("LATE_med_JTPA_male_all.RData", envir = dml)
res_main<-dml$result_main
res_bm<-dml$result_bm
M<-length(res_bm)                       # number of sample splits
stopifnot(nrow(res_main) == M)

grp<-c("hsorged", "black", "hispanic", "married", "wkless13",
       "age", "class_tr", "ojt_jsa", "f2sms")

k_alpha <- 1; k_Y <- 1; k_D <- 1                 # relative strength of A to X_j

## Short version quantities, one per split
nu2_s<-res_main[, "nu2"]
sig_y2_s<-res_main[, "sig_y2"]
sig_d2_s<-res_main[, "sig_d2"]

## Short version quantities X_j dropped: M x groups, matched by group name
get_bm <- function(var) {
  t(sapply(res_bm, function(b) b[match(grp, b$group), var]))
}
nu2_j<-get_bm("nu2")
sig_y2_j<-get_bm("sig_y2")
sig_d2_j<-get_bm("sig_d2")
colnames(nu2_j)<-colnames(sig_y2_j)<-colnames(sig_d2_j)<-grp
stopifnot(!anyNA(nu2_j))                         # every group found in every split

## Gains G (within split), truncated at 0.001
G_alpha<-pmax(nu2_s / nu2_j - 1, 0.001)            # matrix first, so dimensions are kept
G_alpha[nu2_j<=0]<-NA
G_Y<-pmax(sig_y2_j/sig_y2_s - 1, 0.001)
G_D<-pmax(sig_d2_j/sig_d2_s - 1, 0.001)

## Sensitivity parameters per split, then median across splits
C_alpha_s<-ifelse(k_alpha*G_alpha >= 1, Inf, 
                  sqrt(k_alpha*G_alpha/(1-k_alpha*G_alpha)))
C_Y_s<-sqrt(k_Y*G_Y)
C_D_s<-sqrt(k_D*G_D)

med<-function(m) apply(m, 2, median, na.rm = TRUE)
res_bm2<-cbind(C_alpha = med(C_alpha_s), C_Y = med(C_Y_s), C_D = med(C_D_s))

## Diagnostics: how often truncation binds, invalid splits
diag_bm<-cbind(neg_alpha = colMeans(nu2_s / nu2_j - 1 < 0, na.rm = TRUE),
               neg_Y     = colMeans(sig_y2_j / sig_y2_s - 1 < 0),
               neg_D     = colMeans(sig_d2_j / sig_d2_s - 1 < 0),
               n_invalid = colSums(is.na(G_alpha)))

round(res_bm2, 3)
round(diag_bm, 2)

## Maximum over covariates (column by column) and which covariate attains it
table_bm<-data.frame(max = round(apply(res_bm2, 2, max), 3),
           which = rownames(res_bm2)[apply(res_bm2, 2, which.max)])

save(res_bm2, table_bm, diag_bm, 
     file = "LATE_med_JTPA_male_bm.RData")
