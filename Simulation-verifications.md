## Install the `hmstem' package from github
```
## install required packages
required_packages <- c("remotes", "truncnorm", "mvtnorm")
new_packages <- required_packages[!(required_packages %in% installed.packages()[,"Package"])]
if(length(new_packages)) install.packages(new_packages)

remotes::install_github("slzhang-fd/hmstem")
```

## Simulation for 2-factor hierarchical model estimation function `hiera_2factor()`
<div align="center">
<img src="https://latex.codecogs.com/svg.latex?\inline&space;\dpi{300}&space;\huge&space;Y_{jit}^*&space;=&space;\boldsymbol{x}_i^\top\boldsymbol{\beta}&space;&plus;&space;\boldsymbol{v}_j&plus;\boldsymbol{u}_{ji}&space;&plus;&space;\boldsymbol{e}_{jit}" title="\huge Y_{jit}^* = \boldsymbol{x}_i^\top\boldsymbol{\beta} + \boldsymbol{v}_j+\boldsymbol{u}_{ji} + \boldsymbol{e}_{jit}" />
</div>

```
library(truncnorm)
library(mvtnorm)
library(hmstem)

## simulate data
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

Sigma_e <- matrix(0.2, K, K)
diag(Sigma_e) <- 1
B_e <- t(chol(Sigma_e))
# diag(B_e) <- 1
Sigma_e <- B_e %*% t(B_e)
Sigma_u <- matrix(0.3, K,K)
diag(Sigma_u) <- runif(K, 1,2)
B_u <- t(chol(Sigma_u))
Sigma_v <- matrix(0.2, K,K)
diag(Sigma_v) <- runif(K, 1,2)
B_v <- t(chol(Sigma_v))

j_ind <- rep(1:J, each=4)
i_ind <- rep(1:N, each=2)
Y <- matrix(0, NN, K)

## generate random variables
U_all <- rmvnorm(N, sigma = B_u %*% t(B_u))
V_all <- rmvnorm(J, sigma = B_v %*% t(B_v))
# Y_star <- outer(rep(1,NN), mu) + U_all[i_ind,] + V_all[j_ind,] + rmvnorm(NN, sigma = B_e %*% t(B_e))
Y_star <- x_covs %*% coeffs + U_all[i_ind,] + V_all[j_ind,] + rmvnorm(NN, sigma = B_e %*% t(B_e))
Y <- 1 * (Y_star>0)

system.time(res1 <- hiera_2factor(Y, x_covs, j_ind, i_ind, max_steps = 500))

coeffs
matrix(colMeans(res1[[1]][-(1:250),]),p,4)
B_e %*% t(B_e)
round(matrix(colMeans(res1[[2]][-(1:250),]),4,4) %*% t(matrix(colMeans(res1[[2]][-(1:250),]),4,4)),2)
round(B_u %*% t(B_u),2)
round(matrix(colMeans(res1[[3]][-(1:250),]),4,4) %*% t(matrix(colMeans(res1[[3]][-(1:250),]),4,4)),2)
round(B_v %*% t(B_v),2)
round(matrix(colMeans(res1[[4]][-(1:250),]),4,4) %*% t(matrix(colMeans(res1[[4]][-(1:250),]),4,4)),2)
```
## Simulation for 3-factor hierarchical model estimation function `hiera_3factor()`

<div align="center"> <img src="https://latex.codecogs.com/svg.latex?\inline&space;\dpi{300}&space;\huge&space;Y_{jit}^*&space;=&space;\boldsymbol{x}_i^\top\boldsymbol{\beta}&space;&plus;&space;\boldsymbol{v}_j&plus;\boldsymbol{u}_{ji}&space;&plus;&space;\boldsymbol{w}_{jt}&space;&plus;&space;\boldsymbol{e}_{jit}" title="\huge Y_{jit}^* = \boldsymbol{x}_i^\top\boldsymbol{\beta} + \boldsymbol{v}_j+\boldsymbol{u}_{ji} + \boldsymbol{w}_{jt} + \boldsymbol{e}_{jit}" />
</div>

```
library(truncnorm)
library(mvtnorm)
library(hmstem)

K <- 4
# group number
J <- 10000
# 2 individuals in each group
N <- 30000
# 2 time points for each individual
NN <- 90000
# p coefficients
p <- 2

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
Sigma_w <- matrix(0.15, K, K)
diag(Sigma_w) <- runif(K, 1,2)
B_w <- t(chol(Sigma_w))

j_ind <- rep(1:J, each=9)
i_ind <- rep(1:N, each=3)
t_ind <- rep(1:3, N)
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
burnin <- 250
coeffs
matrix(colMeans(res1[[1]][-(1:burnin),]),p,4)
B_e %*% t(B_e)
round(matrix(colMeans(res1[[2]][-(1:burnin),]),4,4) %*% t(matrix(colMeans(res1[[2]][-(1:burnin),]),4,4)),2)
round(B_u %*% t(B_u),2)
round(matrix(colMeans(res1[[3]][-(1:burnin),]),4,4) %*% t(matrix(colMeans(res1[[3]][-(1:burnin),]),4,4)),2)
round(B_v %*% t(B_v),2)
round(matrix(colMeans(res1[[4]][-(1:burnin),]),4,4) %*% t(matrix(colMeans(res1[[4]][-(1:burnin),]),4,4)),2)
round(B_w %*% t(B_w),2)
round(matrix(colMeans(res1[[5]][-(1:burnin),]),4,4) %*% t(matrix(colMeans(res1[[4]][-(1:burnin),]),4,4)),2)
```
