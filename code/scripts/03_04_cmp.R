# Execute the comparison simulations with sample sizes 200 and 500.
#
# Run from the repository root.
#
# Completed blocks are validated and skipped. An interrupted
# simulation can be resumed by running this script again.


source("code/config/cmp_config.R")

source("code/R/kernel_matrix.R")
source("code/R/long_run_variance.R")
source("code/R/po_statistics.R")
source("code/R/comparison_statistics.R")
source("code/R/asymptotic_dgp.R")
source("code/R/finite_sample_dgp.R")
source("code/R/simulation_utils.R")
source("code/R/finite_sample_simulation.R")


for (conf in list(cmp_T200_config, cmp_config)) {

    finite_sample_simulation(
        conf = conf,
        compress = FALSE,
        verbose = TRUE
    )
}
