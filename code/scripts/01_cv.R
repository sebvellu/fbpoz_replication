# Execute the critical value simulation.
#
# Run from the repository root.
#
# Existing completed blocks are validated and skipped.
# An interrupted simulation can be resumed by running
# this script again.


source("code/config/cv_config.R")

source("code/R/kernel_matrix.R")
source("code/R/long_run_variance.R")
source("code/R/po_statistics.R")
source("code/R/asymptotic_dgp.R")
source("code/R/simulation_utils.R")
source("code/R/cv_simulation.R")


cv_simulation(
    conf = cv_config,
    compress = FALSE,
    verbose = TRUE
)
