# Configuration for the empirical null rejection and finite sample
# power simulations with sample size 200.
#
# All other settings, including the grid of c = T * (1 - alpha),
# coincide with the designs for sample size 500.

source("code/config/enr_config.R")
source("code/config/fsp_config.R")

enr_T200_config <- enr_config
enr_T200_config$simulation$lgth <- 200L
enr_T200_config$computation$output_dir <- "output/rds/enr_T200"

fsp_T200_config <- fsp_config
fsp_T200_config$simulation$lgth <- 200L
fsp_T200_config$computation$output_dir <- "output/rds/fsp_T200"
