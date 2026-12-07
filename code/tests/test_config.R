# Numerical and structural verification of simulation
# configurations and auxiliary simulation functions.
#
# Run from the repository root.


source("code/config/cv_config.R")
source("code/config/lap_config.R")
source("code/config/enr_config.R")
source("code/config/fsp_config.R")

source("code/R/asymptotic_dgp.R")
source("code/R/finite_sample_dgp.R")
source("code/R/kernel_matrix.R")
source("code/R/long_run_variance.R")
source("code/R/po_statistics.R")
source("code/R/simulation_utils.R")


# -----------------------------------------------------------------------------
# 1. Auxiliary functions
# -----------------------------------------------------------------------------

check_error <- function(expr, label) {

    res <- tryCatch(
        {
            force(expr)
            FALSE
        },
        error = function(e) TRUE
    )

    if (!res) {

        stop(
            paste0(label, ": expected an error."),
            call. = FALSE
        )
    }

    invisible(TRUE)
}


# -----------------------------------------------------------------------------
# 2. Validate simulation configurations
# -----------------------------------------------------------------------------

conf <- list(
    cv = cv_config,
    lap = lap_config,
    enr = enr_config,
    fsp = fsp_config
)

for (item in conf) {

    stopifnot(validate_config(item))
}

cat("Configuration validation tests passed.\n")


# -----------------------------------------------------------------------------
# 3. Test the DGP and statistic parameter grids
# -----------------------------------------------------------------------------

# Expected numbers of DGP configurations.

ndsg <- c(
    cv = 18L,
    lap = 656L,
    enr = 36L,
    fsp = 1476L
)

# Expected numbers of statistics per residual sequence.

nsta <- c(
    cv = 502L,
    lap = 18L,
    enr = 400L,
    fsp = 32L
)

# Expected numbers of statistics per replication.

ntot <- c(
    cv = 9036L,
    lap = 11808L,
    enr = 14400L,
    fsp = 47232L
)

for (item in names(conf)) {

    dsgn <- simulation_dgp_grid(conf[[item]])

    stat <- simulation_stat_grid(conf[[item]])

    grid <- simulation_grid(conf[[item]])

    stopifnot(
        nrow(dsgn) == ndsg[item],
        nrow(stat) == nsta[item],
        nrow(grid) == ntot[item],
        identical(
            dsgn$scenario,
            seq_len(nrow(dsgn))
        ),
        identical(
            stat$statistic,
            seq_len(nrow(stat))
        ),
        identical(
            grid$column,
            seq_len(nrow(grid))
        )
    )

    # Check that all parameter configurations are unique.

    stopifnot(
        !anyDuplicated(
            dsgn[
                , names(dsgn) != "scenario",
                drop = FALSE
            ]
        ),
        !anyDuplicated(
            stat[
                , names(stat) != "statistic",
                drop = FALSE
            ]
        ),
        !anyDuplicated(
            grid[
                , !names(grid) %in%
                    c("column", "scenario", "statistic"),
                drop = FALSE
            ]
        )
    )

    # Check the ordering of the complete grid.

    stopifnot(
        identical(
            grid$scenario,
            rep(
                seq_len(nrow(dsgn)),
                each = nrow(stat)
            )
        ),
        identical(
            grid$statistic,
            rep(
                seq_len(nrow(stat)),
                times = nrow(dsgn)
            )
        )
    )
}

cat("Simulation parameter grid tests passed.\n")


# -----------------------------------------------------------------------------
# 4. Test replication blocks
# -----------------------------------------------------------------------------

for (size in c(1L, 10L, 100L, 101L)) {

    for (bsiz in c(1L, 3L, 10L, 25L, 200L)) {

        blck <- simulation_blocks(
            size = size,
            block_size = bsiz
        )

        indx <- unlist(
            lapply(
                seq_len(nrow(blck)),
                function(j) {

                    seq(
                        blck$first[j],
                        blck$last[j]
                    )
                }
            ),
            use.names = FALSE
        )

        stopifnot(
            length(indx) == size,
            all(indx == seq_len(size)),
            !anyDuplicated(indx),
            sum(blck$size) == size,
            all(blck$size <= bsiz),
            all(blck$size >= 1L),
            nrow(blck) == ceiling(size / bsiz),
            identical(
                blck$block,
                seq_len(nrow(blck))
            )
        )
    }
}

# Check the actual simulation configurations.

for (item in conf) {

    blck <- simulation_blocks(
        size = item$simulation$size,
        block_size = item$computation$block_size
    )

    stopifnot(
        sum(blck$size) == item$simulation$size
    )
}

cat("Replication block tests passed.\n")


# -----------------------------------------------------------------------------
# 5. Test the ENR and FSP configuration compatibility
# -----------------------------------------------------------------------------

pars <- c(
    "size", "lgth", "seed"
)

stopifnot(
    identical(
        enr_config$simulation[pars],
        fsp_config$simulation[pars]
    )
)

pars <- c(
    "xnum", "dnum", "psi",
    "arcf", "macf", "macv",
    "krnl", "type", "df"
)

stopifnot(
    identical(
        enr_config$design[pars],
        fsp_config$design[pars]
    ),
    all(
        fsp_config$design$bfrc %in%
            enr_config$design$bfrc
    ),
    identical(
        enr_config$design$cval,
        0
    ),
    0 %in% fsp_config$design$cval
)

cat("ENR and FSP compatibility tests passed.\n")


# -----------------------------------------------------------------------------
# 6. Test statistic ordering
# -----------------------------------------------------------------------------

set.seed(42)

for (item in conf) {

    T <- item$simulation$lgth

    dsgn <- item$design

    # Generate a nondegenerate regression residual sequence.

    rsds <- cumsum(rnorm(T))

    kern <- kernel_matrix(
        lgth = T - 1L,
        bwdh = T * dsgn$bfrc,
        krnl = dsgn$krnl
    )

    grid <- simulation_stat_grid(item)

    res <- simulation_statistics(
        rsds = rsds,
        wght = kern$wght,
        type = dsgn$type,
        df = dsgn$df
    )

    ref <- po_statistics(
        rsds = rsds,
        wght = kern$wght,
        type = dsgn$type
    )

    stopifnot(
        length(res) == nrow(grid),
        all(is.finite(res))
    )

    # Check every statistic against its corresponding
    # entry in the output of po_statistics().

    for (j in seq_len(nrow(grid))) {

        type <- grid$type[j]

        stat <- grid$stat[j]

        if (type == "df") {

            temp <- unname(ref$df[stat])

        } else {

            indx <- which(
                kern$grid$krnl == grid$krnl[j] &
                    kern$grid$bwdh == T * grid$bfrc[j]
            )

            stopifnot(length(indx) == 1L)

            temp <- unname(
                ref[[type]][indx, stat]
            )
        }

        stopifnot(
            identical(
                res[j],
                temp
            )
        )
    }
}

cat("Statistic ordering tests passed.\n")


# -----------------------------------------------------------------------------
# 7. Test output matrix initialization
# -----------------------------------------------------------------------------

for (size in c(1L, 10L, 100L)) {

    for (nsta in c(1L, 10L, 100L)) {

        res <- initialize_block(
            size = size,
            nsta = nsta
        )

        stopifnot(
            is.matrix(res),
            is.double(res),
            nrow(res) == size,
            ncol(res) == nsta,
            all(is.na(res))
        )
    }
}

cat("Output matrix initialization tests passed.\n")


# -----------------------------------------------------------------------------
# 8. Test RNG preservation
# -----------------------------------------------------------------------------

set.seed(42)

seed_before <- .Random.seed

for (item in conf) {

    validate_config(item)

    simulation_dgp_grid(item)

    simulation_stat_grid(item)

    grid <- simulation_grid(item)

    simulation_blocks(
        size = item$simulation$size,
        block_size = item$computation$block_size
    )

    initialize_block(
        size = 1L,
        nsta = nrow(grid)
    )
}

stopifnot(
    identical(
        .Random.seed,
        seed_before
    )
)

cat("RNG preservation tests passed.\n")


# -----------------------------------------------------------------------------
# 9. Test invalid inputs
# -----------------------------------------------------------------------------

# Invalid replication count.

temp <- cv_config
temp$simulation$size <- 0L

check_error(
    validate_config(temp),
    "Invalid replication count"
)

# Invalid sample size.

temp <- cv_config
temp$simulation$lgth <- 2L

check_error(
    validate_config(temp),
    "Invalid sample size"
)

# Invalid simulation identifier.

temp <- cv_config
temp$simulation$name <- "unknown"

check_error(
    validate_config(temp),
    "Invalid simulation identifier"
)

# Duplicated regression specifications.

temp <- cv_config
temp$design$xnum <- c(0L, 1L, 1L)

check_error(
    validate_config(temp),
    "Duplicated regression specifications"
)

# Insufficient residual degrees of freedom.

temp <- cv_config
temp$design$xnum <- temp$simulation$lgth

check_error(
    validate_config(temp),
    "Insufficient residual degrees of freedom"
)

# Invalid bandwidth fraction.

temp <- cv_config
temp$design$bfrc <- c(0, 0.1)

check_error(
    validate_config(temp),
    "Invalid bandwidth fraction"
)

# Invalid kernel specification.

temp <- cv_config
temp$design$krnl <- "unknown"

check_error(
    validate_config(temp),
    "Invalid kernel specification"
)

# Invalid statistic specification.

temp <- cv_config
temp$design$type <- "unknown"

check_error(
    validate_config(temp),
    "Invalid statistic specification"
)

# Invalid squared multiple correlation.

temp <- lap_config
temp$design$rho2 <- c(0, 1)

check_error(
    validate_config(temp),
    "Invalid squared multiple correlation"
)

# Nonzero squared multiple correlation without
# integrated regressors.

temp <- cv_config
temp$design$rho2 <- 0.9

check_error(
    validate_config(temp),
    "Nonzero correlation without integrated regressors"
)

# Invalid stationary AR coefficient.

temp <- enr_config
temp$design$arcf <- 1

check_error(
    validate_config(temp),
    "Invalid stationary AR coefficient"
)

# Degenerate long-run variance of regressor innovations.

temp <- enr_config
temp$design$macv <- -1

check_error(
    validate_config(temp),
    "Degenerate regressor innovation process"
)

# Nonzero local-to-unity parameter in a null simulation.

temp <- enr_config
temp$design$cval <- 10

check_error(
    validate_config(temp),
    "Nonzero local-to-unity parameter in null simulation"
)

# Invalid block size.

temp <- cv_config
temp$computation$block_size <- 0L

check_error(
    validate_config(temp),
    "Invalid computational block size"
)

check_error(
    simulation_blocks(100L, 0L),
    "Invalid replication block size"
)

check_error(
    simulation_blocks(0L, 10L),
    "Invalid total replication count"
)

check_error(
    initialize_block(0L, 10L),
    "Invalid output matrix row count"
)

check_error(
    initialize_block(10L, 0L),
    "Invalid output matrix column count"
)

cat("Invalid input tests passed.\n")


# -----------------------------------------------------------------------------
# 10. Summary
# -----------------------------------------------------------------------------

summ <- do.call(
    rbind,
    lapply(
        conf,
        function(item) {

            ndsg <- nrow(
                simulation_dgp_grid(item)
            )

            nsta <- nrow(
                simulation_stat_grid(item)
            )

            blck <- simulation_blocks(
                size = item$simulation$size,
                block_size = item$computation$block_size
            )

            data.frame(
                simulation = item$simulation$name,
                replications = item$simulation$size,
                dgp_configurations = ndsg,
                statistics_per_dgp = nsta,
                statistics_per_replication = ndsg * nsta,
                blocks = nrow(blck),
                total_statistics =
                    as.double(item$simulation$size) *
                    ndsg * nsta
            )
        }
    )
)

rownames(summ) <- NULL

cat("\n--- Simulation configuration summary ---\n")

print(summ, row.names = FALSE)

cat("\nAll configuration tests passed.\n")
