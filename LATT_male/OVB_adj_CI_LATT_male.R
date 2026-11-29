## (1-tau) OVB-adj CI
## OVB empirical application calculated with the resulting data
rm(list = ls(all = TRUE))

source("../function_OVB.R")

## Data JTPA, AAI (2002)
jtpa<-read.table("../data_jtpa_abd_2002.csv", sep=",", header = T)

## Subsample data
men<-jtpa[jtpa$sex==1,]                ## men's data
men<-men[,-c(1,5)]                     ## remove columns 'index' and 'sex'
men<-subset(men, select = -afdc)       ## remove "afdc"

## ---------------------------------------------------------------
datax<-men
nobs<-nrow(datax)

## load resulting data
load("../LATT_male/LATT_med_JTPA_male_all.RData")
load("../LATT_male/LATT_med_JTPA_male_cov.RData")
load("../LATT_male/LATT_med_JTPA_male_bm.RData")

## Setting abs(rho_y), abs(rho_d) and tau
rho_y<-1
rho_d<-1
taux<-0.05           ## One-sided OVB bound (1 - tau) significant level
tx<-qnorm(1-taux) 

## Parameter values using benchmarking analysis
C_alpha<-table_bm[1,1]
C_Y<-table_bm[2,1]
C_D<-table_bm[3,1]

## Median estimates of lambda, gamma and LATT
result_med<-round(apply(result_main, 2, median),3)
lambda<-result_med['lambda']
gamma<-result_med['gamma']
LATT<-result_med['latt']

## se_lambda and se_gamma
se_lam<-sqrt(diag(cov_main)[1])/sqrt(nobs)
se_gam<-sqrt(diag(cov_main)[2])/sqrt(nobs)

## se_LATT
var_LATT<-(result_main[,'se_latt']^2) + (result_main[,'latt']-result_med['latt'])^2
var_LATT<-median(var_LATT)
se_LATT<-sqrt(var_LATT)

## Estimates of v2, sigma_y2 and sigma_d2
v2m<-result_med['nu2']
sig_y2m<-result_med['sig_y2']
sig_d2m<-result_med['sig_d2']

## Estimates of SY and SD
S_Y<-sqrt(v2m*sig_y2m)
S_D<-sqrt(v2m*sig_d2m)

## ----------------------------------------------
## Estimates of OVB bounds of lambda and gamma
B_Y<-C_Y*C_alpha*S_Y
B_D<-C_D*C_alpha*S_D
lam_plus<-lambda + abs(rho_y) * B_Y
lam_minus<-lambda - abs(rho_y) * B_Y
gam_plus<-gamma + abs(rho_d) * B_D
gam_minus<-gamma - abs(rho_d) * B_D

## Some parameters
cx<-abs(rho_y)*C_Y*C_alpha/(2*S_Y)*sig_y2m
dx<-abs(rho_d)*C_D*C_alpha/(2*S_D)*sig_d2m
ex<-abs(rho_y)*C_Y*C_alpha/(2*S_Y)*v2m
fx<-abs(rho_d)*C_D*C_alpha/(2*S_D)*v2m 

## SEs of lam_plus and lam_minus
c_lam_plus<-c(1, 0, cx, ex,0)
c_lam_minus<-c(1, 0, -cx, -ex,0)
se_lam_plus<-sqrt(t(c_lam_plus)%*%cov_main%*%c_lam_plus)/sqrt(nobs)
se_lam_minus<-sqrt(t(c_lam_minus)%*%cov_main%*%c_lam_minus)/sqrt(nobs)

## SEs of gam_plus and gam_minus
c_gam_plus<-c(0, 1, dx, 0, fx)
c_gam_minus<-c(0, 1, -dx, 0, -fx)
se_gam_plus<-sqrt(t(c_gam_plus)%*%cov_main%*%c_gam_plus)/sqrt(nobs)
se_gam_minus<-sqrt(t(c_gam_minus)%*%cov_main%*%c_gam_minus)/sqrt(nobs)

## CI's of the short version lambda and 
## one-sided coverages of lam_plus and lam_minus
lam_up<-lambda + se_lam*tx
lam_low<-lambda - se_lam*tx
lam_ovb_up<-lam_plus + se_lam_plus*tx
lam_ovb_low<-lam_minus - se_lam_minus*tx

## CIs of the short version gamma and 
## one-sided coverages of gam_plus and gam_minus
gam_up<-gamma + se_gam*tx
gam_low<-gamma - se_gam*tx
gam_ovb_up<-gam_plus + se_gam_plus*tx
gam_ovb_low<-gam_minus - se_gam_minus*tx

## theta0
## Theorem 3: (1- tau) level one-sided coverage for theta_0 
## First check the condition in Proposition 2 in Appendix A.3.2:
## min(gam_tau_minus, gam_tau_plus)>0 or max(gam_1-tau_minus, gam_1-tau_plus)<0
t_max<-4500; t_min<--4500
gam_ovb_up1<-gam_plus - se_gam_plus*tx          ## gam_tau_plus
gam_ovb_low1<-gam_minus + se_gam_minus*tx       ## gam_1-tau_minus

ind_min<-min(gam_ovb_up1, gam_ovb_low)>0
ind_max<-max(gam_ovb_up, gam_ovb_low1)<0

if(ind_min||ind_max){
  
  theta0_ovb_up<-uniroot(temp_theta, c(t_min, t_max), 
                         lams = lambda, zeta_y = abs(rho_y)*B_Y, 
                         gams = -gamma, zeta_d = abs(rho_d)*B_D, 
                         cx = cx, dx = dx, ex = ex, fx = fx, 
                         covx = cov_main, tx = tx, nx = nobs)$root
  theta0_ovb_low<-uniroot(temp_theta, c(t_min, t_max), 
                          lams = lambda, zeta_y = -abs(rho_y)*B_Y, 
                          gams = -gamma, zeta_d = -abs(rho_d)*B_D, 
                          cx = -cx, dx = -dx, ex = -ex, fx = -fx, 
                          covx = cov_main, tx = -tx, nx = nobs)$root
  
  theta0_ovb_one_side<-sort(c(theta0_ovb_low, theta0_ovb_up))
  
}else{
  
  c("The one-sided coverage sets for theta0 may not be unbounded")
  
  theta0_ovb_up<-uniroot(temp_theta, c(t_min, t_max), 
                         lams = lambda, zeta_y = abs(rho_y)*B_Y, 
                         gams = -gamma, zeta_d = abs(rho_d)*B_D, 
                         cx = cx, dx = dx, ex = ex, fx = fx, 
                         covx = cov_main, tx = tx, nx = nobs)$root
  theta0_ovb_low<-uniroot(temp_theta, c(t_min, t_max), 
                          lams = lambda, zeta_y = -abs(rho_y)*B_Y, 
                          gams = -gamma, zeta_d = -abs(rho_d)*B_D, 
                          cx = -cx, dx = -dx, ex = -ex, fx = -fx, 
                          covx = cov_main, tx = -tx, nx = nobs)$root
  
  theta0_ovb_one_side<-sort(c(theta0_ovb_low, theta0_ovb_up))
  
}

## ----------------------------------------------------------
## Shrinkage method of Stoye (2009) 
if(!require(nloptr)) install.packages("nloptr")
library(nloptr)

## (1 - tau) OVB-adj CI for lambda
## Estimates of cov and rho of lam_plus and lam_minus
c_lam_plus<-c(1, 0, cx, ex,0)
c_lam_minus<-c(1, 0, -cx, -ex,0)
cov_lam_plus<-as.numeric(t(c_lam_plus)%*%cov_main%*%(c_lam_minus)/nobs)
rho_lam_ovb<-as.numeric(cov_lam_plus/(se_lam_plus*se_lam_minus))

## Obtain the results
lam_out<-stoye_ci_min_length(theta_l = lam_minus, theta_u = lam_plus, 
                             sigma_l = se_lam_minus*sqrt(nobs), 
                             sigma_u = se_lam_plus*sqrt(nobs), 
                             rho = rho_lam_ovb, N = nobs, 
                             tau = taux)
result_lam<-unlist(lam_out)
#result_lam

## ---------------------------------------------------
## (1 - tau) OVB-adj CI for gamma
## Estimates of cov and rho of gam_plus and gam_minus
c_gam_plus<-c(0, 1, dx, 0, fx)
c_gam_minus<-c(0, 1, -dx, 0, -fx)
cov_gam_plus<-t(c_gam_plus)%*%cov_main%*%(c_gam_minus)/nobs
rho_gam_ovb<-as.numeric(cov_gam_plus/(se_gam_plus*se_gam_minus))

## Obtain the results
gam_out<-stoye_ci_min_length(theta_l = gam_minus, theta_u = gam_plus, 
                             sigma_l = se_gam_minus*sqrt(nobs), 
                             sigma_u = se_gam_plus*sqrt(nobs), 
                             rho = rho_gam_ovb, N = nobs, 
                             tau = taux)
result_gam<-unlist(gam_out)
#result_gam

## -------------------------------------------------------
## (1 - tau) one-sided coverages
## lambda and gamma
#lam_ovb_up2<-lam_plus + se_lam_plus*tx1
#lam_ovb_low2<-lam_minus - se_lam_minus*tx1
#gam_ovb_up2<-gam_plus + se_gam_plus*tx1        ## gam_1_tau_plus
#gam_ovb_low2<-gam_minus - se_gam_minus*tx1     ## gam_tau_minus

## Collect results
result_lam1<-c(result_lam[1:2], lam_ovb_low,  lam_ovb_up,
               result_lam[3:4], result_lam[6])
result_gam1<-c(result_gam[1:2], gam_ovb_low,  gam_ovb_up,
               result_gam[3:4], result_gam[6])

## --------------------------------------------
## (1 - tau) OVB-adj CI for theta0
t_max<-4500; t_min<--4500
xt<-seq(t_min, t_max, by = 10)       
result<-NULL

for(i in 1:length(xt)){
  
  x<-xt[i]
  phi_theta_plus<-lam_plus - gam_minus*x*(x>=0) - gam_plus*x*(x<0)
  phi_theta_minus<-lam_minus - gam_plus*x*(x>=0) - gam_minus*x*(x<0)
  c_phi_theta_plus<-c(1, -x, cx+dx*abs(x), ex, fx*abs(x))
  c_phi_theta_minus<-c(1, -x, -cx-dx*abs(x), -ex, -fx*abs(x))
  se_phi_theta_plus<-sqrt(t(c_phi_theta_plus)%*%cov_main%*%c_phi_theta_plus)/sqrt(nobs)
  se_phi_theta_minus<-sqrt(t(c_phi_theta_minus)%*%cov_main%*%c_phi_theta_minus)/sqrt(nobs)
  se_phi_theta_plus<-as.numeric(se_phi_theta_plus)
  se_phi_theta_minus<-as.numeric(se_phi_theta_minus)
  cov_phi_theta_ovb<-t(c_phi_theta_plus)%*%cov_main%*%c_phi_theta_minus/nobs
  rho_phi_theta_ovb<-as.numeric(cov_phi_theta_ovb/(se_phi_theta_plus*se_phi_theta_minus))
  
  theta0_out<-stoye_ci_min_length(theta_l = phi_theta_minus, 
                                  theta_u = phi_theta_plus, 
                                  sigma_l = se_phi_theta_minus*sqrt(nobs), 
                                  sigma_u = se_phi_theta_plus*sqrt(nobs), 
                                  rho = rho_phi_theta_ovb,  N = nobs, 
                                  tau = taux)
  
  result<-rbind(result, c(x, unlist(theta0_out)))
  
  #print(i)
  
}

colnames(result)<-c("x", "ci_lower", "ci_upper", "c_l", "c_u", 
                    "min_length", "delta_star")
result<-as.data.frame(result)

## Check some conditions:
## When a warning fires, don’t report theta0_OVBadj as a bounded interval. 
## In that case the CI is unbounded or not a single interval.
ok <- with(result, !is.na(ci_lower) & ci_lower <= 0 & 0 <= ci_upper)
if (!any(ok)) stop("No t on the grid has 0 in its CI")
if (ok[1] || ok[nrow(result)]) warning("theta0 CI hits the grid edge: unbounded or widen the grid")
if (sum(diff(c(0, ok)) == 1) > 1) warning("theta0 CI is not an interval")

#plot(result$x, result$ci_upper, type = "l", 
#     ylim = range(c(result$ci_lower, result$ci_upper)))
#lines(result$x, result$ci_lower, type = "l")
#abline(h = 0)

## Solve the root by 
## using linear approximation of the function at t = 0
## Refine each endpoint with the two grid points around it using function <refine>
i_lo <- min(which(ok)); i_hi <- max(which(ok))
theta0_OVBadj <- c(refine(i_lo, i_lo - 1), refine(i_hi, i_hi + 1))

## No refinement
#theta0_OVBadj_up<-approx(x = result$ci_upper, y = result$x, xout = 0)
#theta0_OVBadj_low<-approx(x = result$ci_lower, y = result$x, xout = 0)
#theta0_OVBadj<-sort(c(theta0_OVBadj_up$y, theta0_OVBadj_low$y))

## Collect the results
result_theta0<-c(theta0_OVBadj[1], theta0_OVBadj[2], 
                 theta0_ovb_one_side[1], theta0_ovb_one_side[2],
                 mean(result$c_l), mean(result$c_u),
                 mean(result$delta_star))

## Results of Table 5 (male)
result1<-rbind(result_theta0, result_lam1, result_gam1)
colnames(result1)<-c("OVB_adj_CI_low","OVB_adj_CI_up",
                     "Low_tau","Up_tau","c_l","c_u","l_hat*")

round(result1, 4)

## --------------------------------------------------
## Plot upper and lower bounds of (1 - tau) OVB-adj CI of phi_t over t 
## Figure 8 left panel (male)
#png(file="men_LATT_adj_005.png",type="cairo", 
#    width=6, height=6, units="in", res=300)
    
rangey<-range(c(result$ci_lower,result$ci_upper))
rangex<-range(result$x)
rangex[2]<-rangex[2]+200

plot(x = result$x[result$x>=0], y = result$ci_upper[result$x>=0], 
     type = "l",
     ylim = rangey, xlim = rangex, 
     lwd = 3, lty = 1,
     xlab = "t", ylab = "", col = 4,
     cex.lab = 1.4, cex.axis = 1.2) 

lines(x = result$x[result$x>=0], y = result$ci_lower[result$x>=0], 
      type = "l", lty = 1,
      lwd = 3, col = 2)
lines(x = result$x[result$x<0], y = result$ci_upper[result$x<0], 
      type = "l", lty = 3,
      lwd = 3, col = 4)
lines(x = result$x[result$x<0], y = result$ci_lower[result$x<0], 
      type = "l", lty = 3,
      lwd = 3, col = 2)

abline(h = 0, col = 1, lty = 1)
abline(v = 0, col = 1, lty = 1)
points(x = theta0_OVBadj[1], y = 0, pch = 18, col = 1)
points(x = theta0_OVBadj[2], y = 0, pch = 18, col = 1)
text(x = theta0_OVBadj[1], y = 0, labels = round(theta0_OVBadj[1], 2), 
     pos =1, cex = 1.2)
text(x = theta0_OVBadj[2], y = 0, labels = round(theta0_OVBadj[2], 2), 
     pos =1, cex = 1.2)
legend("topright", legend = c(expression(paste(CI[list(0.95,u)]^list(phi[t],"*"))),
                              expression(paste(CI[list(0.95,l)]^list(phi[t],"*")))),
       lty = c(1,1), col = c(4,2), lwd = c(3,3))

#dev.off()