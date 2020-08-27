## Install the `hmstem` package from github
```
## install required packages
required_packages <- c("remotes", "truncnorm", "mvtnorm")
new_packages <- required_packages[!(required_packages %in% installed.packages()[,"Package"])]
if(length(new_packages)) install.packages(new_packages)

remotes::install_github("slzhang-fd/hmstem")
```