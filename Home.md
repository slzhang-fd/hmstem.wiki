`hmstem` is an R package for estimating a group of hierarchical models using the stochastic EM algorithm.

## Why `hmstem`?
- fast speed. Due to the existence of many latent variables, `hmstem` is much quicker than commonly implemented numerical integration methods. 
- general algorithm which is able to handle a group of models.
- written concisely in pure R.  


## Install the `hmstem` package from github
```
## install required packages
required_packages <- c("remotes", "truncnorm", "mvtnorm", "Matrix", "MCMCpack", "matrixcalc")
new_packages <- required_packages[!(required_packages %in% installed.packages()[,"Package"])]
if(length(new_packages)) install.packages(new_packages)

remotes::install_github("slzhang-fd/hmstem")
```

## Usage 
Check two examples in 
- [Two-factor-hierarchical-model!](https://github.com/slzhang-fd/hmstem/wiki/1.-Two-factor-hierarchical-model)
- [Three-factor-hierarchical-model!](https://github.com/slzhang-fd/hmstem/wiki/2.-Three-factor-hierarchical-model)

