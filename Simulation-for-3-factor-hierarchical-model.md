## Simulation for 3-factor hierarchical model estimation function `hiera_3factor()`

<div align="center"> <img src="https://latex.codecogs.com/svg.latex?\inline&space;\dpi{300}&space;\huge&space;Y_{jit}^*&space;=&space;\boldsymbol{x}_i^\top\boldsymbol{\beta}&space;&plus;&space;\boldsymbol{v}_j&plus;\boldsymbol{u}_{ji}&space;&plus;&space;\boldsymbol{w}_{jt}&space;&plus;&space;\boldsymbol{e}_{jit}" title="\huge Y_{jit}^* = \boldsymbol{x}_i^\top\boldsymbol{\beta} + \boldsymbol{v}_j+\boldsymbol{u}_{ji} + \boldsymbol{w}_{jt} + \boldsymbol{e}_{jit}" />
</div>

```
library(truncnorm)
library(mvtnorm)
library(hmstem)

K <- 4
# group number
J <- 20000
# 2 individuals in each group
N <- 40000
# 2 time points for each individual
NN <- 80000
# p coefficients
p <- 5

## set true parameters
# mu <- runif(K, -1, 1)
coeffs <- matrix(rnorm(K*p),p,K)
x_covs <- cbind(rep(1,NN),matrix(rnorm(NN*(p-1)),NN,(p-1)))

Sigma_e <- matrix(0.1, K, K)
diag(Sigma_e) <- 1
B_e <- t(chol(Sigma_e))
# diag(B_e) <- 1
Sigma_e <- B_e %*% t(B_e)
Sigma_u <- matrix(0.2, K,K)
diag(Sigma_u) <- runif(K, 1,2)
B_u <- t(chol(Sigma_u))
Sigma_v <- matrix(0.15, K,K)
diag(Sigma_v) <- runif(K, 1,2)
B_v <- t(chol(Sigma_v))
Sigma_w <- matrix(0.1, K, K)
diag(Sigma_w) <- runif(K, 1,2)
B_w <- t(chol(Sigma_w))

j_ind <- rep(1:J, each=4)
i_ind <- rep(1:N, each=2)
t_ind <- rep(1:2, N)
jt_ind <- as.numeric(as.factor(paste(j_ind,t_ind)))
# View(cbind(j_ind,t_ind,jt_ind))
Y <- matrix(0, NN, K)

## generate random variables
U_all <- rmvnorm(N, sigma = B_u %*% t(B_u))
V_all <- rmvnorm(J, sigma = B_v %*% t(B_v))
W_all <- rmvnorm(max(jt_ind), sigma = B_w %*% t(B_w))
# Y_star <- outer(rep(1,NN), mu) + U_all[i_ind,] + V_all[j_ind,] + rmvnorm(NN, sigma = B_e %*% t(B_e))
Y_star <- x_covs %*% coeffs + U_all[i_ind,] + V_all[j_ind,] + W_all[jt_ind,] + rmvnorm(NN, sigma = B_e %*% t(B_e))
Y <- 1 * (Y_star>0)

system.time(res1 <- hiera_3factor(Y, x_covs, j_ind, i_ind, jt_ind, max_steps = 500))

## check results
coeffs
B_e %*% t(B_e)
round(B_u %*% t(B_u),2)
round(B_v %*% t(B_v),2)
round(B_w %*% t(B_w),2)
res_summary(res1, burnin = 250, p, K)

Results after 500 iterations of stochastic EM method (first half as burn-in; starts from 0)
Time spent: 15 min

coefficients:
True:
            [,1]       [,2]        [,3]       [,4]
[1,] -0.88863791 -0.2023598 -1.20421256 -0.3434361
[2,]  0.01850442  1.8493629  0.04589785  1.7821242
Estimated:
            [,1]       [,2]       [,3]      [,4]
[1,] -0.94251367 -0.2003941 -1.0617900 -0.349927
[2,]  0.02376149  1.9747963  0.0366352  1.703601

Sigma.e (covariance matrix for e_ijt, diagnal one for identifiability)
True:
     [,1] [,2] [,3] [,4]
[1,]  1.0  0.1  0.1  0.1
[2,]  0.1  1.0  0.1  0.1
[3,]  0.1  0.1  1.0  0.1
[4,]  0.1  0.1  0.1  1.0
Estimated:
     [,1] [,2] [,3] [,4]
[1,] 1.00 0.09 0.09 0.10
[2,] 0.09 1.00 0.04 0.09
[3,] 0.09 0.04 1.00 0.09
[4,] 0.10 0.09 0.09 1.00

Sigma.u (covariance matrix for u_ij, individual level random effect)
True:
     [,1] [,2] [,3] [,4]
[1,] 1.87 0.20  0.2 0.20
[2,] 0.20 1.93  0.2 0.20
[3,] 0.20 0.20  1.1 0.20
[4,] 0.20 0.20  0.2 1.61
Estimated:
     [,1] [,2] [,3] [,4]
[1,] 2.02 0.20 0.19 0.23
[2,] 0.20 2.18 0.19 0.24
[3,] 0.19 0.19 0.92 0.17
[4,] 0.23 0.24 0.17 1.46

Sigma.v (covariance matrix for v_j, (super) group level random effect)
True:
     [,1] [,2] [,3] [,4]
[1,] 1.50 0.15 0.15 0.15
[2,] 0.15 1.23 0.15 0.15
[3,] 0.15 0.15 1.88 0.15
[4,] 0.15 0.15 0.15 1.54
Estimated:
     [,1] [,2] [,3] [,4]
[1,] 1.94 0.20 0.18 0.22
[2,] 0.20 1.97 0.18 0.21
[3,] 0.18 0.18 1.01 0.16
[4,] 0.22 0.21 0.16 1.46

Sigma.w (covariance matrix for w_jt, group-wave random effect)
True:
     [,1] [,2] [,3] [,4]
[1,] 1.48 0.15 0.15 0.15
[2,] 0.15 1.21 0.15 0.15
[3,] 0.15 0.15 1.63 0.15
[4,] 0.15 0.15 0.15 1.71
Estimated:
     [,1] [,2] [,3] [,4]
[1,] 1.82 0.19 0.17 0.20
[2,] 0.22 1.64 0.15 0.18
[3,] 0.17 0.21 1.18 0.19
[4,] 0.15 0.19 0.08 1.50
```