# Execute the ENR and FSP simulations with sample size 200 jointly.
#
# Run from the repository root.
#
# Completed blocks are validated and skipped. An interrupted
# simulation can be resumed by running this script again.


source("code/config/enr_fsp_T200_config.R")

source("code/R/kernel_matrix.R")
source("code/R/long_run_variance.R")
source("code/R/po_statistics.R")
source("code/R/asymptotic_dgp.R")
source("code/R/finite_sample_dgp.R")
source("code/R/simulation_utils.R")
source("code/R/finite_sample_simulation.R")


finite_sample_simulation_joint(
    conf_enr = enr_T200_config,
    conf_fsp = fsp_T200_config,
    compress = FALSE,
    verbose = TRUE
)
