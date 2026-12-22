# Configuration for the comparison of Z_t and Z_t^m with Z_t based on
# data-dependent bandwidths and the residual-based ADF t-test.
#
# Seed, replications and data generating process coincide with the ENR
# and FSP simulations. Z_t and Z_t^m therefore reproduce the
# corresponding results of these simulations.

cmp_config <- list(

    simulation = list(
        name = "cmp",
        size = 5000L,
        lgth = 500L,
        seed = 42L
    ),

    design = list(
        xnum = 2L,
        dnum = 1:2,
        psi = c(0, 0.9),
        arcf = c(0, 0.4),
        macf = 0,
        macv = 0.5,
        cval = seq(0, 100, 2.5),
        krnl = "ba",
        bfrc = 0.02,
        type = "both",
        df = FALSE,
        # Lag length selection of the ADF regression.
        adf = "aic"
    ),

    computation = list(
        block_size = 250L,
        output_dir = "output/rds/cmp"
    )
)

cmp_T200_config <- cmp_config
cmp_T200_config$simulation$lgth <- 200L
cmp_T200_config$computation$output_dir <- "output/rds/cmp_T200"
