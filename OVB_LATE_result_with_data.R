## OVB empirical application calculated with the resulting data
rm(list = ls(all = TRUE))

setwd("C:/Users/yyu_m/Desktop/OVB_git_hub/")
source("function_OVB.R")

## Data JTPA, AAI (2002)
jtpa<-read.table("data_jtpa_abd_2002.csv", sep=",", header = T)

## Subsample data
men<-jtpa[jtpa$sex==1,]           ## men's data
women<-jtpa[jtpa$sex==0,]         ## women's data

men<-men[,-c(1,5)]                     ## remove column 'index' and 'sex'
men<-subset(men, select = -afdc)       ## remove "afdc"
women<-women[,-c(1,5)]                 ## remove column 'index' and 'sex'

### ---------------------------------------------------------------
datax<-men
nobs<-nrow(datax)

## load resulting data
load("med_main_JTPA_men_no_interaction_all.RData")
load("med_cov_JTPA_men_no_interaction.RData")
load("med_bm_JTPA_men_no_interaction.RData")

## Par values using benchmarking analysis
C_alpha<-table_bm[1,1]
C_Y<-table_bm[2,1]
C_D<-table_bm[3,1]
rho_y<-1
rho_d<-1
taux<-0.025           ## One-sided OVB bound (1 - alpha) significant level
tx<-qnorm(1-taux) 

## Median estimates
result_med<-round(apply(result_main, 2, median),3)
lambda<-result_med['lambda']
gamma<-result_med['gamma']
LATE<-result_med['late']

## se_lambda and se_gamma
se_lam<-sqrt(diag(cov_main)[1])/sqrt(nobs)
se_gam<-sqrt(diag(cov_main)[2])/sqrt(nobs)

## se_LATE
var_LATE<-(result_main[,'se_late']^2) + (result_main[,'late']-result_med['late'])^2
var_LATE<-median(var_LATE)
se_LATE<-sqrt(var_LATE)
lambda; gamma; LATE
se_lam; se_gam; se_LATE

v2m<-result_med['nu2']
sig_y2m<-result_med['sig_y2']
sig_d2m<-result_med['sig_d2']

## Calculate SY and SD
S_Y<-sqrt(v2m*sig_y2m)
S_D<-sqrt(v2m*sig_d2m)

### ----------------------------------------------
## Deterministic OVB bounds
B_Y<-C_Y*C_alpha*S_Y
B_D<-C_D*C_alpha*S_D
lam_plus<-lambda + rho_y * B_Y
lam_minus<-lambda - rho_y * B_Y
gam_plus<-gamma + rho_d * B_D
gam_minus<-gamma - rho_d * B_D

## Some parameters
cx<-rho_y*C_Y*C_alpha/(2*S_Y)*sig_y2m
dx<-rho_d*C_D*C_alpha/(2*S_D)*sig_d2m
ex<-rho_y*C_Y*C_alpha/(2*S_Y)*v2m
fx<-rho_d*C_D*C_alpha/(2*S_D)*v2m 

## SEs of lam_plus and lam_minus
c_lam_plus<-c(1, 0, cx, ex,0)
c_lam_minus<-c(1, 0, -cx, -ex,0)
se_lam_plus<-sqrt(t(c_lam_plus)%*%cov_main%*%c_lam_plus)/sqrt(nobs)[1]
se_lam_minus<-sqrt(t(c_lam_minus)%*%cov_main%*%c_lam_minus)/sqrt(nobs)[1]

## SEs of gam_plus and gam_minus
c_gam_plus<-c(0, 1, dx, 0, fx)
c_gam_minus<-c(0, 1, -dx, 0, -fx)
se_gam_plus<-sqrt(t(c_gam_plus)%*%cov_main%*%c_gam_plus)/sqrt(nobs)[1]
se_gam_minus<-sqrt(t(c_gam_minus)%*%cov_main%*%c_gam_minus)/sqrt(nobs)[1]

## CI's of lambda, One-sided coverages of lam_plus and lam_minus
lam_up<-lambda + se_lam*tx
lam_low<-lambda - se_lam*tx
lam_ovb_up<-lam_plus + se_lam_plus*tx
lam_ovb_low<-lam_minus - se_lam_minus*tx
OVB_b_lam<-c(lambda, lam_low, lam_up, lam_minus, lam_plus, 
             lam_ovb_low, lam_ovb_up)

## CI's of gamma, One-sided coverages of gam_plus and gam_minus
gam_up<-gamma + se_gam*tx
gam_low<-gamma - se_gam*tx
gam_ovb_up<-gam_plus + se_gam_plus*tx
gam_ovb_low<-gam_minus - se_gam_minus*tx
OVB_b_gam<-c(gamma, gam_low, gam_up, gam_minus, gam_plus, 
             gam_ovb_low, gam_ovb_up)

## Cut-off points of the lower bounds of OVB CI's
## C_alpha*C_Y and C_alpha*C_D
lam_cut<-uniroot(temp_lam_sen, c(-0.5, 0.5), 
                 ax = lambda, bx = -S_Y*rho_y, 
                 cx = -rho_y*sig_y2m/(2*S_Y), 
                 dx = -rho_y*v2m/(2*S_Y), 
                 covx = cov_main, tx = -tx, nx = nobs,
                 extendInt = "downX")$root

gam_cut<-uniroot(temp_gam_sen, c(0, 0.8), 
                 ax = gamma, bx = -S_D*rho_d, 
                 cx = -rho_d*sig_d2m/(2*S_D), 
                 dx = -rho_d*v2m/(2*S_D),
                 covx = cov_main, tx = -tx, nx = nobs,
                 extendInt = "downX")$root

## OVB_b_lam and OVB_b_gam  
OVB_b_lam<-c(OVB_b_lam, lam_cut)
OVB_b_gam<-c(OVB_b_gam, gam_cut)
OVB_b_lam
OVB_b_gam

## Short version and OVB bound estimates of theta0
theta0<-LATE
theta0_up<-LATE + se_LATE*tx
theta0_low<-LATE - se_LATE*tx
ovb_theta0<-theta0_ovb(lam_m = lam_minus, lam_p = lam_plus, 
                       gam_m = gam_minus, gam_p = gam_plus)
theta0_minus<-ovb_theta0[1]
theta0_plus<-ovb_theta0[2]
OVB_b_theta0<-c(theta0, theta0_low, theta0_up, theta0_minus, theta0_plus)
OVB_b_theta0

### --------------------------------------------------------
## One-sided coverage of theta0
## Theorem 3: (1-alpha) level one-sided coverage for theta_0 
## First check the condition in Proposition 2 in Appendix A.3.2:
## min(gam_tau_minus, gam_tau_plus)>0 or max(gam_1-tau_minus, gam_1-tau_plus)<0
gam_ovb_up1<-gam_plus - se_gam_plus*tx          ## gam_tau_plus
gam_ovb_low1<-gam_minus + se_gam_minus*tx       ## gam_1-tau_minus

ind_min<-min(gam_ovb_up1, gam_ovb_low)>0
ind_max<-max(gam_ovb_up, gam_ovb_low1)<0

if(ind_min||ind_max){
  
  theta0_ovb_up<-uniroot(temp_theta, c(-5000, 5000), 
                        lams = lambda, zeta_y = rho_y*B_Y, 
                        gams = -gamma, zeta_d = rho_d*B_D, 
                        cx = cx, dx = dx, ex = ex, fx = fx, 
                        covx = cov_main, tx = tx, nx = nobs)$root
  theta0_ovb_low<-uniroot(temp_theta, c(-5000, 5000), 
                         lams = lambda, zeta_y = -rho_y*B_Y, 
                         gams = -gamma, zeta_d = -rho_d*B_D, 
                         cx = -cx, dx = -dx, ex = -ex, fx = -fx, 
                         covx = cov_main, tx = -tx, nx = nobs)$root
  
  c(theta0_ovb_low, theta0_ovb_up)
  
}else{
  
  c("The one-sided coverage sets for theta0 may not be unbounded")
  
  theta0_ovb_up<-uniroot(temp_theta, c(-5000, 5000), 
                         lams = lambda, zeta_y = rho_y*B_Y, 
                         gams = -gamma, zeta_d = rho_d*B_D, 
                         cx = cx, dx = dx, ex = ex, fx = fx, 
                         covx = cov_main, tx = tx, nx = nobs)$root
  theta0_ovb_low<-uniroot(temp_theta, c(-5000, 5000), 
                          lams = lambda, zeta_y = -rho_y*B_Y, 
                          gams = -gamma, zeta_d = -rho_d*B_D, 
                          cx = -cx, dx = -dx, ex = -ex, fx = -fx, 
                          covx = cov_main, tx = -tx, nx = nobs)$root
  
  c(theta0_ovb_low, theta0_ovb_up)
  
}

## theta0>=0
upx<-uniroot(temp_theta, c(-5000, 5000), 
             ax = lam_plus, bx = gam_minus, 
             cx = cx, dx = dx, ex = ex, fx = fx, 
             covx = cov_main, tx = tx, nx = nobs)$root
lowx<-uniroot(temp_theta, c(-5000, 5000), 
              ax = lam_minus, bx = gam_plus, 
              cx = -cx, dx = -dx, ex = -ex, fx = -fx,
              covx = cov_main, tx = -tx, nx = nobs)$root
ovb_b_raw<-c(theta_minus, theta_plus)
ovb_b<-c(max(theta_minus, 0), max(theta_plus, 0))
ovb_ci_raw<-c(lowx, upx)
ovb_ci<-c(max(lowx, 0), max(upx, 0))

## theta0<0
upx1<-uniroot(temp_theta, c(-5000, 5000), ax = lam_plus, bx = gam_plus, 
              cx = cx, dx = -dx, ex = ex, fx = -fx, 
              covx = cov_main, tx = tx, nx = nobs)$root
lowx1<-uniroot(temp_theta, c(-5000, 5000), ax = lam_minus, bx = gam_minus, 
               cx = -cx, dx = dx, ex = -ex, fx = fx, 
               covx = cov_main, tx = -tx, n = nobs)$root
ovb_b_raw1<-c(theta_minus, theta_plus)
ovb_b1<-c(min(theta_minus, 0), min(theta_plus, 0))
ovb_ci_raw1<-c(lowx1, upx1)
ovb_ci1<-c(min(lowx1, 0), min(upx1, 0))

if(all(ovb_ci>0)){
  
  late_ovb_low<-ovb_ci[1]
  late_ovb_up<-ovb_ci[2]
  
}else if(all(ovb_ci1<0)){
  
  late_ovb_low<-ovb_ci1[1]
  late_ovb_up<-ovb_ci1[2]
  
}else if((ovb_ci[1]==0)&&(ovb_ci1[2]==0)){
  
  late_ovb_low<-ovb_ci1[1]
  late_ovb_up<-ovb_ci[2]
  
}

## Show results (include OVB C.I.) 
OVB_b_theta0<-c(theta0, theta0_low, theta0_up, theta0_minus, theta0_plus, 
              theta0_ovb_low, theta0_ovb_up, NA)
OVB_b_theta0

## ---------------------------------------------------------------
## Results of Table 2 (Male) and the cut-off points
res_OVB_b<-rbind(OVB_b_theta0, OVB_b_lam, OVB_b_gam)
colnames(res_OVB_b)<-c("Short Est.", "CI_tau_low","CI_tau_up",
                       "OVB_est_low","OVB_est_up",
                       "Low_tau","Up_tau","Cut-off")
rownames(res_OVB_b)<-c("LATE","lambda","gamma")
round(res_OVB_b, 3)

### -----------------------------------------------------
## Contour plot
## Men
## Contour of the lower bound of 1-tau CI for lambda-   (Figure 1, left panel)
## Needs: lambda, sig_y2m, v2m (median estimates, eq. 42),
##        cov_main (Omega^Med, sqrt(n) scale, eq. 43, order lambda, gamma, nu2, sig_y2, sig_d2),
##        nobs (the n used to build cov_main), rho_y
if(!is.null(rownames(cov_main))) stopifnot(identical(rownames(cov_main), c("lambda", "gamma", "nu2", "sig_y2", "sig_d2")))

taux<-0.025                              ## One sided (1 - tau) significant level
tx<-qnorm(1-taux)
n_cov<-nobs[1]                           ## n used to scale cov_main
S_Y<-sqrt(v2m*sig_y2m)                   ## S_Y = sigma_Ys * v_s

C_alpha2<-seq(0, 0.2, by = 0.0005)
C_Y2<-seq(0, 0.2, by = 0.0005)

res_lam_ovb_up<-matrix(0,length(C_Y2), length(C_alpha2))
res_lam_ovb_low<-matrix(0,length(C_Y2), length(C_alpha2))

for(i in 1:length(C_Y2)){
  
  for(j in 1:length(C_alpha2)){
    
    zeta<-abs(rho_y)*C_Y2[i]*C_alpha2[j]   ## zeta_{Y,alpha} = |rho_Y| C_Y C_alpha
    B_Y2<-zeta*S_Y
    lam_plus2<-lambda + B_Y2
    lam_minus2<-lambda - B_Y2
    
    ## Gradient of lambda +/- zeta*S_Y wrt (lambda, gamma, nu2, sig_y2, sig_d2)
    cx<-zeta/(2*S_Y)*sig_y2m              ## d/d nu2
    ex<-zeta/(2*S_Y)*v2m                  ## d/d sig_y2
    c_lam_plus<-c(1, 0, cx, ex,0)
    c_lam_minus<-c(1, 0, -cx, -ex,0)
    se_lam_plus<-sqrt(drop(t(c_lam_plus)%*%cov_main%*%c_lam_plus)/n_cov)
    se_lam_minus<-sqrt(drop(t(c_lam_minus)%*%cov_main%*%c_lam_minus)/n_cov)
    
    res_lam_ovb_up[i,j]<-lam_plus2 + se_lam_plus*tx
    res_lam_ovb_low[i,j]<-lam_minus2 - se_lam_minus*tx
    
  }
  
}

lam_low<-res_lam_ovb_low[1,1]            ## usual lower CI bound of lambda (zeta = 0)

## Plot
png(file="men_LATE_med_ITT.png", type="cairo",
    width = 6, height = 6,
    units = "in", res = 300)
#par(mar = c(4.2, 4.7, 2.8, 1),   # bottom, left, top, right (default 5.1, 4.1, 4.1, 2.1)
#    mgp = c(3.2, 0.8, 0))        # axis title, tick labels, axis line
#    #)                     # horizontal y tick labels

contour(x = C_Y2, y = C_alpha2, z = res_lam_ovb_low,
        col = 2,
        levels = seq(-1500, -200, by = 100),
        lty = 1,
        lwd = 2, main = expression(lambda^"-"),
        labcex = 1.2,
        xlim = c(-0.01, 0.2), ylim = c(-0.01, 0.2),
        xlab = expression(C[Y]),
        ylab = expression(C[alpha]),
        cex.lab = 1.2,
        cex.main = 1.8, cex.axis = 1.2)
points(x = 0, y = 0, pch = 17)
text(x = 0, y = 0, labels = round(lam_low,2),
     pos =1, cex = 1.2)
abline(h = 0, lty = 3, col = 4)
abline(v = 0, lty = 3, col = 4)

dev.off()


## Contour plot
## Men
## Contour of the lower bound of 1-tau CI for lambda-
taux<-0.025                              ## One sided (1 - tau) significant level
tx<-qnorm(1-taux)
taux1<-0.025                             ## Short est (1 - tau) significant level
tx1<-qnorm(1-taux1)
lam_low<-lambda - se_lam*tx1

C_alpha2<-seq(0, 0.2, by = 0.0005)
C_Y2<-seq(0, 0.2, by = 0.0005)
#ry_2<-C_Y2^2
#ralpha_2<-(C_alpha2^2)/(1+C_alpha2^2)   ## (1-r_alpha^2)

res_lam_ovb_up<-matrix(0,length(C_Y2), length(C_alpha2))
res_lam_ovb_low<-matrix(0,length(C_Y2), length(C_alpha2))


for(i in 1:length(C_Y2)){
  
  for(j in 1:length(C_alpha2)){
    
    B_Y2<-rho_y*C_Y2[i]*C_alpha2[j]*S_Y
    lam_plus2<-lambda + B_Y2
    lam_minus2<-lambda - B_Y2
    
    ## Variances of lam_plus and lam_minus
    cx<-rho_y*C_Y2[i]*C_alpha2[j]/(2*S_Y)*sig_y2m
    ex<-rho_y*C_Y2[i]*C_alpha2[j]/(2*S_Y)*v2m
    c_lam_plus<-c(1, 0, cx, ex,0)
    c_lam_minus<-c(1, 0, -cx, -ex,0)
    se_lam_plus<-sqrt(t(c_lam_plus)%*%cov_main%*%c_lam_plus)/sqrt(nobs)[1]
    se_lam_minus<-sqrt(t(c_lam_minus)%*%cov_main%*%c_lam_minus)/sqrt(nobs)[1]
    
    res_lam_ovb_up[i,j]<-lam_plus2 + se_lam_plus*tx
    res_lam_ovb_low[i,j]<-lam_minus2 - se_lam_minus*tx
    
  }
  
}

## Plot
windows()
#par(mfrow = c(1,2))
png(file="men_LATE_med_ITT.png")
#par(mai = c(0.8, 1, 0.5, 0.25))

contour(x = C_Y2, y = C_alpha2, z = res_lam_ovb_low,
        col = c(2,2,2,2,2,2,2,2,2,2,2,2,2,2), 
        levels = seq(-1500, -200, by = 100),
        lty = c(1,1,1,1,1,1,1,1,1,1,1,1,1,1),
        lwd = 2, main = expression(lambda^"-"), 
        labcex = 1.2, 
        xlim = c(-0.01, 0.2), ylim = c(-0.01, 0.2),
        xlab = expression(C[Y]), 
        ylab = expression(C[alpha]), 
        #xlab = expression(1 - R[alpha %~% alpha[s]]^2), 
        #ylab = expression(R[Y - g[Ys] %~% g - g[Ys]]^2), 
        cex.lab = 1.2,
        cex.main = 1.8, cex.axis = 1.2)
points(x = 0, y = 0, pch = 17)
text(x = 0, y = 0, labels = round(lam_low,2), 
     pos =1, cex = 1.2)
abline(h = 0, lty = 3, col = 4)
abline(v = 0, lty = 3, col = 4)

dev.off()
### ------------------------------------------------------
## Contour plot
## Men
## Contour of the lower bound of 1-tau CI for gamma-   (Figure 1, right panel)
## Needs: gamma, sig_d2m, v2m (median estimates, eq. 42),
##        cov_main (Omega^Med, sqrt(n) scale, eq. 43, order lambda, gamma, nu2, sig_y2, sig_d2),
##        nobs (the n used to build cov_main), rho_d
if(!is.null(rownames(cov_main))) stopifnot(identical(rownames(cov_main), c("lambda", "gamma", "nu2", "sig_y2", "sig_d2")))

taux<-0.025                              ## One sided (1 - tau) significant level
tx<-qnorm(1-taux)
n_cov<-nobs[1]                           ## n used to scale cov_main
S_D<-sqrt(v2m*sig_d2m)                   ## S_D = sigma_Ds * v_s

## A 0.0025 step gives a 401 x 401 grid, as in the left panel; a 0.0005 step on [0, 1]
## would mean 2001 x 2001 = 4 million loop iterations without visibly smoother contours.
C_alpha2<-seq(0, 1, by = 0.005)
C_D2<-seq(0, 1, by = 0.005)

res_gam_ovb_up<-matrix(0,length(C_D2), length(C_alpha2))
res_gam_ovb_low<-matrix(0,length(C_D2), length(C_alpha2))

for(i in 1:length(C_D2)){
  
  for(j in 1:length(C_alpha2)){
    
    zeta<-abs(rho_d)*C_D2[i]*C_alpha2[j]   ## zeta_{D,alpha} = |rho_D| C_D C_alpha
    B_D2<-zeta*S_D
    gam_plus2<-gamma + B_D2
    gam_minus2<-gamma - B_D2
    
    ## Gradient of gamma +/- zeta*S_D wrt (lambda, gamma, nu2, sig_y2, sig_d2)
    dx<-zeta/(2*S_D)*sig_d2m              ## d/d nu2
    fx<-zeta/(2*S_D)*v2m                  ## d/d sig_d2
    c_gam_plus<-c(0, 1, dx, 0, fx)
    c_gam_minus<-c(0, 1, -dx, 0, -fx)
    se_gam_plus<-sqrt(drop(t(c_gam_plus)%*%cov_main%*%c_gam_plus)/n_cov)
    se_gam_minus<-sqrt(drop(t(c_gam_minus)%*%cov_main%*%c_gam_minus)/n_cov)
    
    res_gam_ovb_up[i,j]<-gam_plus2 + se_gam_plus*tx
    res_gam_ovb_low[i,j]<-gam_minus2 - se_gam_minus*tx
    
  }
  
}

gam_low<-res_gam_ovb_low[1,1]            ## usual lower CI bound of gamma (zeta = 0)

## Contour levels: the zero contour (cut-off of C_alpha C_D) is drawn as a black dash-dot line,
## the others in red; levels every 0.1 over the range of the surface
lev<-seq(floor(10*min(res_gam_ovb_low))/10, ceiling(10*max(res_gam_ovb_low))/10, 
         by = 0.1)
is_zero<-abs(lev) < 1e-10
lev[is_zero]<-0

## Plot
## For the paper, pdf(file = "fig1_right_gamma_men.pdf", width = 6, height = 6) is vector output.
png(file="men_LATE_med_PC.png", type="cairo", 
    width=6, height=6, units="in", res=300)
#par(mar = c(4.2, 5.2, 2.8, 1),           ## bottom, left, top, right (default c(5.1, 4.1, 4.1, 2.1))
#    mgp = c(3.2, 0.8, 0),                ## axis title, tick labels, axis line
#    las = 1)                             ## horizontal tick labels

contour(x = C_D2, y = C_alpha2, z = res_gam_ovb_low,
        levels = lev,
        col = ifelse(is_zero, 1, 2),
        lty = ifelse(is_zero, 4, 1),
        lwd = 2, main = expression(gamma^"-"),
        labcex = 1.2,
        xlim = c(-0.05, 1), ylim = c(-0.05, 1),
        xlab = expression(C[D]),
        ylab = expression(C[alpha]),
        cex.lab = 1.2,
        cex.main = 1.8, cex.axis = 1.2)
points(x = 0, y = 0, pch = 17)
text(x = 0, y = 0, labels = round(gam_low, 2),
     pos =1, cex = 1.2)
abline(h = 0, lty = 3, col = 4)
abline(v = 0, lty = 3, col = 4)

dev.off()


## Men
## Contour of the lower bound of 1-tau CI for lambda-   (Figure 1, right panel)
taux<-0.025                              ## (1 - alpha) significant level
tx<-qnorm(1-taux)
taux1<-0.025                             ## Short est (1 - alpha) significant level
tx1<-qnorm(1-taux1)
gam_low<-gamma- se_gam*tx1

C_alpha2<-seq(0, 1, by = 0.0005)
C_D2<-seq(0, 1, by = 0.0005)
#rd_2<-C_D2^2
#ralpha_2<-(C_alpha2^2)/(1+C_alpha2^2)   ## (1-r_alpha^2)

res_gam_ovb_up<-matrix(0,length(C_D2), length(C_alpha2))
res_gam_ovb_low<-matrix(0,length(C_D2), length(C_alpha2))

for(i in 1:length(C_D2)){
  
  for(j in 1:length(C_alpha2)){
    
    B_D2<-rho_d*C_D2[i]*C_alpha2[j]*S_D
    gam_plus2<-gamma + B_D2
    gam_minus2<-gamma - B_D2
    
    ## OVB bound C.I.
    dx<-rho_d*C_D2[i]*C_alpha2[j]/(2*S_D)*sig_d2m
    fx<-rho_d*C_D2[i]*C_alpha2[j]/(2*S_D)*v2m 
    
    ## Variances of gam_plus and gam_minus
    c_gam_plus<-c(0, 1, dx, 0, fx)
    c_gam_minus<-c(0, 1, -dx, 0, -fx)
    se_gam_plus<-sqrt(t(c_gam_plus)%*%cov_main%*%c_gam_plus)/sqrt(nobs)[1]
    se_gam_minus<-sqrt(t(c_gam_minus)%*%cov_main%*%c_gam_minus)/sqrt(nobs)[1]
    
    res_gam_ovb_up[i,j]<-gam_plus2 + se_gam_plus*tx
    res_gam_ovb_low[i,j]<-gam_minus2 - se_gam_minus*tx
    
  }
  
}

## Plot
png(file="men_LATE_med_PC.png", type="cairo",
    width = 6, height = 6,
    units = "in", res = 300)

contour(x = C_D2, y = C_alpha2, z = res_gam_ovb_low,
        lwd = 2, main = expression(gamma^"-"),
        col = c(2,2,2,2,1,2,2,2,2),
        lty = c(1,1,1,1,4,1,1,1,1),
        labcex = 1.2, xlim = c(-0.05, 1), ylim = c(-0.05, 1),
        xlab = expression(C[D]), 
        ylab = expression(C[alpha]),
        #xlab = expression(1 - R[alpha %~% alpha[s]]^2), 
        #ylab = expression(R[D - g[Ds] %~% g - g[Ds]]^2),  
        cex.lab = 1.2, cex.main = 1.8,
        cex.axis = 1.2)
points(x = 0, y = 0, pch = 17)
text(x = 0, y = 0, labels = round(gam_low, 2), 
     pos =1, cex = 1.2)
abline(h = 0, lty = 3, col = 4)
abline(v = 0, lty = 3, col = 4)

dev.off()

### --------------------------------------------------
## Plot of phi^+_{t,1-tau} and phi^-_{t,tau} against t   (Figure 3, left panel: men)
## Needs (men's sample): lambda, gamma, v2m, sig_y2m, sig_d2m (median estimates, eq. 42),
##        cov_main (Omega^Med, sqrt(n) scale, eq. 43, order lambda, gamma, nu2, sig_y2, sig_d2),
##        nobs (the n used to build cov_main), rho_y, rho_d,
##        C_alpha, C_Y, C_D (calibrated sensitivity parameters, maximum estimates in Table 1)
if(!is.null(rownames(cov_main))) stopifnot(identical(rownames(cov_main), c("lambda", "gamma", "nu2", "sig_y2", "sig_d2")))

taux<-0.025                              ## One sided (1 - tau) significant level
tx<-qnorm(1-taux)

## OVB terms at the calibrated sensitivity parameters
## (set here, so cx, dx, ex, fx are not left over from the Figure 1 grid loops)
S_Y<-sqrt(v2m*sig_y2m)
S_D<-sqrt(v2m*sig_d2m)
zeta_y<-abs(rho_y)*C_Y*C_alpha           ## zeta_{Y,alpha}
zeta_d<-abs(rho_d)*C_D*C_alpha           ## zeta_{D,alpha}
B_Y<-zeta_y*S_Y                          ## |rho_Y| B_Y
B_D<-zeta_d*S_D                          ## |rho_D| B_D

## Coefficients of C^+_t and C^-_t (Theorem 2)
cx<-zeta_y/(2*S_Y)*sig_y2m               ## d S_Y / d nu2,    times zeta_y
ex<-zeta_y/(2*S_Y)*v2m                   ## d S_Y / d sig_y2, times zeta_y
dx<-zeta_d/(2*S_D)*sig_d2m               ## d S_D / d nu2,    times zeta_d (multiplied by |t|)
fx<-zeta_d/(2*S_D)*v2m                   ## d S_D / d sig_d2, times zeta_d (multiplied by |t|)

t_max<-4500; t_min<--4500
seq_theta<-seq(t_min, t_max, by = 10)
phi_plus<-numeric(length(seq_theta))
phi_minus<-numeric(length(seq_theta))

for(i in 1:length(seq_theta)){
  
  phi_plus[i]<-temp_theta(seq_theta[i], lams = lambda, zeta_y = rho_y*B_Y, 
                          gams = -gamma, zeta_d = rho_d*B_D, 
                          cx = cx, dx = dx, ex = ex, fx = fx, 
                          covx = cov_main, tx = tx, nx = nobs)
  
  phi_minus[i]<-temp_theta(seq_theta[i], lams = lambda, zeta_y = -rho_y*B_Y, 
                           gams = -gamma, zeta_d = -rho_d*B_D, 
                           cx = -cx, dx = -dx, ex = -ex, fx = -fx, 
                           covx = cov_main, tx = -tx, nx = nobs)
  
}

## End points of the coverage set for theta0 (Theorem 3): roots of phi^-_{t,tau} and phi^+_{t,1-tau}
png(file="men_LATE_med_theta.png",type="cairo",
    width=6, height=6, units="in", res=300)
#par(mar = c(4.2, 5.2, 1, 1),             ## bottom, left, top, right (no title)
#    mgp = c(3.2, 0.8, 0), las = 1)
rangey<-range(c(phi_plus, phi_minus))
rangex<-range(c(t_min, t_max))
ind_tx<-seq_theta>=0                     ## t >= 0: solid; t <= 0: dotted
ind_neg<-seq_theta<=0                    ## includes t = 0 so the two pieces join

plot(x = seq_theta[ind_tx], y = phi_plus[ind_tx], type = "l",
     ylim = rangey, xlim = rangex,
     lwd = 3, lty = 1,
     xlab = "t", ylab = "", col = 4,
     cex.lab = 1.4, cex.axis = 1.2)

lines(x = seq_theta[ind_tx], y = phi_minus[ind_tx],
      type = "l", lty = 1,
      lwd = 3, col = 2)
lines(x = seq_theta[ind_neg], y = phi_plus[ind_neg],
      type = "l", lty = 3,
      lwd = 3, col = 4)
lines(x = seq_theta[ind_neg], y = phi_minus[ind_neg],
      type = "l", lty = 3,
      lwd = 3, col = 2)

abline(h = 0, col = 1, lty = 1)
abline(v = 0, col = 1, lty = 1)
points(x = theta0_ovb_low, y = 0, pch = 18, col = 1)
points(x = theta0_ovb_up, y = 0, pch = 18, col = 1)
text(x = theta0_ovb_low, y = 0, labels = round(theta0_ovb_low,2),
     pos =1, cex = 1.2)
text(x = theta0_ovb_up, y = 0, labels = round(theta0_ovb_up,2),
     pos =1, cex = 1.2)

legend("topright", legend = c(expression(paste(hat(phi)[list(t,0.975)]^"+")),
                              expression(paste(hat(phi)[list(t,0.025)]^"-"))),
       lty = c(1,1), col = c(4,2), lwd = c(3,3))

dev.off()

## Compare important results when t=0
## The intersection at y axis constitute OVB-adj CI of lambda 
ind_phi_plus<-which(abs(phi_plus)==min(abs(phi_plus)))
ind_phi_minus<-which(abs(phi_minus)==min(abs(phi_minus)))
c(seq_theta[ind_phi_minus], seq_theta[ind_phi_plus])     ## theta0_ovb_low, theta0_ovb_up

ind_lamx<-which(abs(seq_theta)==0)
c(phi_minus[ind_lamx], phi_plus[ind_lamx])            ## lamb_ovb_low, lam_ovb_up

round(res_OVB_b, 3)

## ----------------------------------------------------------------
## Plot function of t
## Men
t_max<-4500; t_min<--4500
seq_theta<-seq(t_min, t_max, by = 10)
phi_plus<-numeric(length(seq_theta))
phi_minus<-numeric(length(seq_theta))

for(i in 1:length(seq_theta)){
  
  phi_plus[i]<-temp_theta(seq_theta[i], lams = lambda, zeta_y = rho_y*B_Y, 
                          gams = -gamma, zeta_d = rho_d*B_D, 
                          cx = cx, dx = dx, ex = ex, fx = fx, 
                          covx = cov_main, tx = tx, nx = nobs)
  
  phi_minus[i]<-temp_theta(seq_theta[i], lams = lambda, zeta_y = -rho_y*B_Y, 
                           gams = -gamma, zeta_d = -rho_d*B_D, 
                           cx = -cx, dx = -dx, ex = -ex, fx = -fx, 
                           covx = cov_main, tx = -tx, nx = nobs)
  
}

png(file="men_LATE_med_theta.png",type="cairo", 
    width=6, height=6, units="in", res=300)
rangey<-range(c(phi_plus, phi_minus))
rangex<-range(c(t_min, t_max))
ind_tx<-seq_theta>=0

plot(x = seq_theta[ind_tx], y = phi_plus[ind_tx], type = "l", 
     ylim = rangey, xlim = rangex, 
     lwd = 3, lty = 1,
     xlab = "t", ylab = "", col = 4,
     cex.lab = 1.4, cex.axis = 1.2) 

lines(x = seq_theta[ind_tx], y = phi_minus[ind_tx], 
      type = "l", lty = 1,
      lwd = 3, col = 2)
lines(x = seq_theta[!ind_tx], y = phi_plus[!ind_tx], 
      type = "l", lty = 3,
      lwd = 3, col = 4)
lines(x = seq_theta[!ind_tx], y = phi_minus[!ind_tx], 
      type = "l", lty = 3,
      lwd = 3, col = 2)

abline(h = 0, col = 1, lty = 1)
abline(v = 0, col = 1, lty = 1)
points(x = theta0_ovb_low, y = 0, pch = 18, col = 1)
points(x = theta0_ovb_up, y = 0, pch = 18, col = 1)
text(x = theta0_ovb_low, y = 0, labels = round(theta0_ovb_low,2), 
     pos =1, cex = 1.2)
text(x = theta0_ovb_up, y = 0, labels = round(theta0_ovb_up,2), 
     pos =1, cex = 1.2)

legend("topright", legend = c(expression(paste(hat(phi)[list(t,0.975)]^"+")),
                              expression(paste(hat(phi)[list(t,0.025)]^"-"))),
       lty = c(1,1), col = c(4,2), lwd = c(3,3))

dev.off()

## -----------------------------------------------------
## Plot function of t
## Men
t_max<-4500; t_min<--4500
seq_theta<-seq(t_min, t_max, by = 10)
phi_plus<-numeric(length(seq_theta))
phi_minus<-numeric(length(seq_theta))

for(i in 1:length(seq_theta)){
 
  phi_plus[i]<-temp_theta(seq_theta[i], lams = lambda, zeta_y = rho_y*B_Y, 
                          gams = -gamma, zeta_d = rho_d*B_D, 
                          cx = cx, dx = dx, ex = ex, fx = fx, 
                          covx = cov_main, tx = tx, nx = nobs)
  
  phi_minus[i]<-temp_theta(seq_theta[i], lams = lambda, zeta_y = -rho_y*B_Y, 
                           gams = -gamma, zeta_d = -rho_d*B_D, 
                           cx = -cx, dx = -dx, ex = -ex, fx = -fx, 
                           covx = cov_main, tx = -tx, nx = nobs)
  
}

## theta<0
seq_theta1<-seq(-5200, 0, by = 10)
up_plot1<-numeric(length(seq_theta))
low_plot1<-numeric(length(seq_theta))

for(i in 1:length(seq_theta)){
  
  up_plot1[i]<-temp_theta(seq_theta1[i], ax = lam_plus, bx = gam_plus, 
                          cx = cx, dx = -dx, ex = ex, fx = -fx, 
                          covx = cov_main, tx = tx, nx = nobs)
  low_plot1[i]<-temp_theta(seq_theta1[i], ax = lam_minus, bx = gam_minus, 
                           cx = -cx, dx = dx, ex = -ex, fx = fx, 
                           covx = cov_main, tx = -tx, nx = nobs)
  
}

#windows()
png(file="men_LATE_med_theta.png",type="cairo", 
    width=6, height=6, units="in", res=300)
rangey<-range(c(phi_plus, phi_minus))
rangex<-range(c(t_min, t_max))
#rangey<-range(c(up_plot, low_plot))
#rangex<-range(c(0, 4000))

ind_tx<-seq_theta>=0

plot(x = seq_theta[ind_tx], y = phi_plus[ind_tx], type = "l", 
     ylim = rangey, xlim = rangex, 
     lwd = 3, lty = 1,
     xlab = "t", ylab = "", col = 4,
     cex.lab = 1.4, cex.axis = 1.2) 
# cex.main = 1.5,
# main = expression(paste(theta>=0)))
lines(x = seq_theta[ind_tx], y = phi_minus[ind_tx], 
      type = "l", lty = 1,
      lwd = 3, col = 2)
lines(x = seq_theta[-ind_tx], y = phi_plus[-ind_tx], 
      type = "l", lty = 3,
      lwd = 3, col = 4)
lines(x = seq_theta[-ind_tx], y = phi_minus[-ind_tx], 
      type = "l", lty = 3,
      lwd = 3, col = 2)

abline(h = 0, col = 1, lty = 1)
abline(v = 0, col = 1, lty = 1)
points(x = theta0_ovb_low, y = 0, pch = 18, col = 1)
points(x = theta0_ovb_up, y = 0, pch = 18, col = 1)
text(x = theta0_ovb_low, y = 0, labels = round(theta0_ovb_low,2), 
     pos =1, cex = 1.2)
text(x = theta0_ovb_up, y = 0, labels = round(theta0_ovb_up,2), 
     pos =1, cex = 1.2)

legend("topright", legend = c(expression(paste(hat(phi)[list(t,0.975)]^"+")),
                              expression(paste(hat(phi)[list(t,0.025)]^"-"))),
       lty = c(1,1), col = c(4,2), lwd = c(3,3))

#legend("topright", legend = c(expression(paste(hat(phi)[list(t,0.975)]^"+"," ", t >= 0)),
#                              expression(paste(hat(phi)[list(t,0.025)]^"-"," ", t >= 0)),
#                              expression(paste(hat(phi)[list(t,0.975)]^"+"," ", t < 0)),
#                              expression(paste(hat(phi)[list(t,0.025)]^"-"," ", t < 0))),
#       lty = c(1,1,3,3), col = c(4,2,4,2), lwd = c(3,3,3,3))

#legend("topright", legend = c("OVB_CI_95%_UP+","OVB_CI_95%_LOW+",
#                              "OVB_CI_95%_UP-","OVB_CI_95%_LOW-"),
#       lty = c(1,1,3,3), col = c(4,2,4,2), lwd = c(2,2,1,1))
dev.off()

### ---------------------------------------------------


### --------------------------------------------------
## Contour plot
## women
## Contour of lower confidence bounds of lambda
taux<-0.025                               ## (1 - alpha) significant level
tx<-qnorm(1-taux)
lam_low<-lambda - se_lam*tx

C_alpha2<-seq(0, 0.2, by = 0.0005)
C_Y2<-seq(0, 0.2, by = 0.0005)
res_lam_ovb_up<-matrix(0,length(C_Y2), length(C_alpha2))
res_lam_ovb_low<-matrix(0,length(C_Y2), length(C_alpha2))


for(i in 1:length(C_Y2)){
  
  for(j in 1:length(C_alpha2)){
    
    B_Y2<-rho_y*C_Y2[i]*C_alpha2[j]*S_Y
    lam_plus2<-lambda + B_Y2
    lam_minus2<-lambda - B_Y2
    
    ## Variances of lam_plus and lam_minus
    cx<-rho_y*C_Y2[i]*C_alpha2[j]/(2*S_Y)*sig_y2m
    ex<-rho_y*C_Y2[i]*C_alpha2[j]/(2*S_Y)*v2m
    c_lam_plus<-c(1, 0, cx, ex,0)
    c_lam_minus<-c(1, 0, -cx, -ex,0)
    se_lam_plus<-sqrt(t(c_lam_plus)%*%cov_main%*%c_lam_plus)/sqrt(nobs)[1]
    se_lam_minus<-sqrt(t(c_lam_minus)%*%cov_main%*%c_lam_minus)/sqrt(nobs)[1]
    
    res_lam_ovb_up[i,j]<-lam_plus2 + se_lam_plus*tx
    res_lam_ovb_low[i,j]<-lam_minus2 - se_lam_minus*tx
    
  }
  
}

## Plot
windows()
png(file="women_LATE_med_ITT.png")

contour(x = C_Y2, y = C_alpha2, z = res_lam_ovb_low,
        col = c(2,2,2,2,2,1,2,2,2,2,2,2,1,2), 
        levels = seq(-500, 500, by = 100),
        lty = c(1,1,1,1,1,2,1,1,1,1,1,1,2,1),
        lwd = 2, main = expression(lambda^"-"),
        labcex = 1.2, xlim = c(-0.01, 0.2), ylim = c(-0.01, 0.2),
        xlab = expression(C[Y]), ylab = expression(C[alpha]), cex.lab = 1.2,
        cex.main = 1.8, cex.axis = 1.2)
points(x = 0, y = 0, pch = 17)
text(x = 0, y = 0, labels = round(lam_low,2), 
     pos =1, cex = 1.2)
abline(h = 0, lty = 3, col = 4)
abline(v = 0, lty = 3, col = 4)

dev.off()

### ------------------------------------------------
## Contour of lower confidence bounds of gamma
## women
taux<-0.025                               ## (1 - alpha) significant level
tx<-qnorm(1-taux)
gam_low<-gamma - se_gam*tx

C_alpha2<-seq(0, 1, by = 0.0005)
C_D2<-seq(0, 1, by = 0.0005)
res_gam_ovb_up<-matrix(0,length(C_D2), length(C_alpha2))
res_gam_ovb_low<-matrix(0,length(C_D2), length(C_alpha2))

for(i in 1:length(C_D2)){
  
  for(j in 1:length(C_alpha2)){
    
    B_D2<-rho_d*C_D2[i]*C_alpha2[j]*S_D
    gam_plus2<-gamma + B_D2
    gam_minus2<-gamma - B_D2
    
    ## OVB bound C.I.
    dx<-rho_d*C_D2[i]*C_alpha2[j]/(2*S_D)*sig_d2m
    fx<-rho_d*C_D2[i]*C_alpha2[j]/(2*S_D)*v2m 
    
    ## Variances of gam_plus and gam_minus
    c_gam_plus<-c(0, 1, dx, 0, fx)
    c_gam_minus<-c(0, 1, -dx, 0, -fx)
    se_gam_plus<-sqrt(t(c_gam_plus)%*%cov_main%*%c_gam_plus)/sqrt(nobs)[1]
    se_gam_minus<-sqrt(t(c_gam_minus)%*%cov_main%*%c_gam_minus)/sqrt(nobs)[1]
    
    res_gam_ovb_up[i,j]<-gam_plus2 + se_gam_plus*tx
    res_gam_ovb_low[i,j]<-gam_minus2 - se_gam_minus*tx
    
  }
  
}

## plot
windows()
## Plot
png(file="women_LATE_med_PC.png")

contour(x = C_D2, y = C_alpha2, z = res_gam_ovb_low,
        lwd = 2, main = expression(gamma^"-"),
        col = c(2,2,2,1,2,2,2,2,2),
        lty = c(1,1,1,4,1,1,1,1,1), cex.main = 1.5,
        labcex = 1.2, xlim = c(-0.05, 1), ylim = c(-0.05, 1),
        xlab = expression(C[D]), ylab = expression(C[alpha]), 
        cex.lab = 1.2, cex.main = 1.8,
        cex.axis = 1.2)
points(x = 0, y = 0, pch = 17)
text(x = 0, y = 0, labels = round(gam_low, 2), 
     pos =1, cex = 1.2)
abline(h = 0, lty = 3, col = 4)
abline(v = 0, lty = 3, col = 4)

dev.off()

### ---------------------------------------------------
## plot function of t 
## Women
## t>=0
seq_theta<-seq(0, 4000, by = 10)
up_plot<-numeric(length(seq_theta))
low_plot<-numeric(length(seq_theta))

for(i in 1:length(seq_theta)){
  
  up_plot[i]<-temp_theta(seq_theta[i], ax = lam_plus, bx = gam_minus, 
                         cx = cx, dx = dx, ex = ex, fx = fx, 
                         covx = cov_main, tx = tx, nx = nobs)
  low_plot[i]<-temp_theta(seq_theta[i], ax = lam_minus, bx = gam_plus, 
                          cx = -cx, dx = -dx, ex = -ex, fx = -fx, 
                          covx = cov_main, tx = -tx, nx = nobs)
  
}

## theta<0
seq_theta1<-seq(-4000, 0, by = 10)
up_plot1<-numeric(length(seq_theta))
low_plot1<-numeric(length(seq_theta))

for(i in 1:length(seq_theta)){
  
  up_plot1[i]<-temp_theta(seq_theta1[i], ax = lam_plus, bx = gam_plus, 
                          cx = cx, dx = -dx, ex = ex, fx = -fx, 
                          covx = cov_main, tx = tx, nx = nobs)
  low_plot1[i]<-temp_theta(seq_theta1[i], ax = lam_minus, bx = gam_minus, 
                           cx = -cx, dx = dx, ex = -ex, fx = fx, 
                           covx = cov_main, tx = -tx, nx = nobs)
  
}

windows()
png(file="women_med_theta.png")
rangey<-range(c(up_plot, up_plot1, low_plot, low_plot1))
rangex<-range(c(-4000, 4000))
#rangey<-range(c(up_plot, low_plot))
#rangex<-range(c(0, 4000))


plot(x = seq_theta, y = up_plot, type = "l", 
     ylim = rangey, xlim = rangex, 
     lwd = 3, lty = 1,
     xlab = "t", ylab = "", col = 4,
     cex.lab = 1.4, cex.axis = 1.2) 
    # cex.main = 1.5,
    # main = expression(paste(theta>=0)))
lines(x = seq_theta, y = low_plot, type = "l", lty = 1,
      lwd = 3, col = 2)
lines(x = seq_theta1, y = up_plot1, type = "l", lty = 3,
      lwd = 3, col = 4)
lines(x = seq_theta1, y = low_plot1, type = "l", lty = 3,
     lwd = 3, col = 2)

abline(h = 0, col = 1, lty = 1)
abline(v = 0, col = 1, lty = 1)
points(x = late_ovb_low, y = 0, pch = 18, col = 1)
points(x = late_ovb_up, y = 0, pch = 18, col = 1)
text(x = late_ovb_low, y = 0, labels = round(late_ovb_low,2), 
     pos =1, cex = 1.2)
text(x = late_ovb_up, y = 0, labels = round(late_ovb_up,2), 
     pos =1, cex = 1.2)
legend("topright", legend = c(expression(paste(hat(phi)[list(t,0.975)]^"+",", ", t >= 0)),
                              expression(paste(hat(phi)[list(t,0.025)]^"-",", ", t >= 0)),
                              expression(paste(hat(phi)[list(t,0.975)]^"+",", ", t < 0)),
                              expression(paste(hat(phi)[list(t,0.025)]^"-",", ", t < 0))),
       lty = c(1,1,3,3), col = c(4,2,4,2), lwd = c(3,3,3,3))
#legend("topright", legend = c("OVB_CI_95%_UP+","OVB_CI_95%_LOW+",
#                              "OVB_CI_95%_UP-","OVB_CI_95%_LOW-"),
#       lty = c(1,1,3,3), col = c(4,2,4,2), lwd = c(2,2,1,1))
dev.off()

### --------------------------------------------------------
## theta<0
seq_theta1<-seq(-4000, 0, by = 10)
up_plot1<-numeric(length(seq_theta))
low_plot1<-numeric(length(seq_theta))

for(i in 1:length(seq_theta)){
  
  up_plot1[i]<-temp_theta(seq_theta1[i], ax = lam_plus, bx = gam_plus, 
                          cx = cx, dx = -dx, ex = ex, fx = -fx, 
                          covx = cov_main, tx = tx, nx = nobs)
  low_plot1[i]<-temp_theta(seq_theta1[i], ax = lam_minus, bx = gam_minus, 
                           cx = -cx, dx = dx, ex = -ex, fx = fx, 
                           covx = cov_main, tx = -tx, nx = nobs)
  
}

windows()
#png(file="women_med_theta_negative.png")

rangey1<-range(c(up_plot1, low_plot1, 0))
rangex1<-range(c(-4000, 0))
plot(x = seq_theta1, y = up_plot1, type = "l", 
     ylim = rangey1, xlim = rangex1, 
     lwd = 2, lty = 1,
     xlab = "t", ylab = "", col = 4,
     cex.lab = 1.4, cex.axis = 1.2, cex.main = 1.5,
     main = expression(paste(theta<0)))
lines(x = seq_theta1, y = low_plot1, type = "l", lty = 1,
      lwd = 2, col = 2)
abline(h = 0, col = 1, lty = 3)
abline(v = 0, col = 1, lty = 3)
#points(x = late_ovb_low, y = 0, pch = 18, col = 1)
#points(x = late_ovb_up, y = 0, pch = 18, col = 1)
#text(x = late_ovb_low, y = 0, labels = round(late_ovb_low,2), 
#     pos =1, cex = 1.2)
#text(x = late_ovb_up, y = 0, labels = round(late_ovb_up,2), 
#     pos =1, cex = 1.2)
legend("topright", legend = c("OVB_CI_95%_UP","OVB_CI_95%_LOW"),
       lty = c(2,2), col = c(4,2), lwd = 2)

dev.off()