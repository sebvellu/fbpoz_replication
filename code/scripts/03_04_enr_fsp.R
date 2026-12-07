# Execute the ENR and FSP simulations jointly.
#
# Run from the repository root.
#
# Completed blocks are validated and skipped
# independently for both simulations.


source("code/config/enr_config.R")
source("code/config/fsp_config.R")

source("code/R/kernel_matrix.R")
source("code/R/long_run_variance.R")
source("code/R/po_statistics.R")
source("code/R/asymptotic_dgp.R")
source("code/R/finite_sample_dgp.R")
source("code/R/simulation_utils.R")
source("code/R/finite_sample_simulation.R")


finite_sample_simulation_joint(
    conf_enr = enr_config,
    conf_fsp = fsp_config,
    compress = FALSE,
    verbose = TRUE
)
