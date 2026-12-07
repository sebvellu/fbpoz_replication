# Execute the empirical null rejection simulation.
#
# Run from the repository root.


source("code/config/enr_config.R")

source("code/R/kernel_matrix.R")
source("code/R/long_run_variance.R")
source("code/R/po_statistics.R")
source("code/R/asymptotic_dgp.R")
source("code/R/finite_sample_dgp.R")
source("code/R/simulation_utils.R")
source("code/R/finite_sample_simulation.R")


finite_sample_simulation(
    conf = enr_config,
    compress = FALSE,
    verbose = TRUE
)
