# Critical value simulation engine.
#
# The simulation uses Gaussian random walks to approximate
# the limiting distributions of the conventional and
# modified fixed-b Phillips-Ouliaris statistics.
#
# Common random numbers are used across all regression
# specifications within each Monte Carlo replication.


# -----------------------------------------------------------------------------
# 1. Prepare the critical value simulation
# -----------------------------------------------------------------------------

# Prepare all quantities that remain unchanged across
# Monte Carlo replications.

prepare_cv <- function(conf) {

    validate_config(conf)

    simu <- conf$simulation

    dsgn <- conf$design

    stopifnot(
        simu$name == "cv",
        identical(dsgn$rho2, 0),
        identical(dsgn$cval, 0)
    )

    # Deterministic QR decompositions.

    qrdv <- prepare_deterministics(
        lgth = simu$lgth,
        dnum = dsgn$dnum
    )

    # Kernel weights.
    #
    # The residual innovation sequences have length T - 1,
    # whereas the bandwidth fractions refer to T.

    kern <- kernel_matrix(
        lgth = simu$lgth - 1L,
        bwdh = simu$lgth * dsgn$bfrc,
        krnl = dsgn$krnl
    )

    # DGP and statistic parameter grids.

    dgrid <- simulation_dgp_grid(conf)

    sgrid <- simulation_stat_grid(conf)

    ndsg <- nrow(dgrid)

    nsta <- nrow(sgrid)

    # Output column indices for each DGP configuration.

    cols <- matrix(
        seq_len(ndsg * nsta),
        nrow = nsta,
        ncol = ndsg
    )

    return(list(

        lgth = simu$lgth,

        xmax = max(dsgn$xnum),

        qrdv = qrdv,

        wght = kern$wght,

        dgrid = dgrid,

        sgrid = sgrid,

        type = dsgn$type,

        df = dsgn$df,

        ndsg = ndsg,

        nsta = nsta,

        ntot = ndsg * nsta,

        cols = cols
    ))
}


# -----------------------------------------------------------------------------
# 2. Calculate one Monte Carlo replication
# -----------------------------------------------------------------------------

# Generate the Gaussian innovations once and calculate
# the statistics for all regression specifications.

cv_replication <- function(prep) {

    # Generate independent Gaussian innovations and
    # integrated regressors.

    objt <- asymptotic_innovations(
        lgth = prep$lgth,
        xmax = prep$xmax
    )

    # Under the null hypothesis, the dependent variable
    # is an independent Gaussian random walk.

    yvls <- local_to_unity_response(
        wvls = objt$init[, 1L],
        cval = 0
    )

    # Allocate the output vector.

    res <- rep(
        NA_real_,
        prep$ntot
    )

    # Iterate over regression specifications.

    for (j in seq_len(prep$ndsg)) {

        xnum <- prep$dgrid$xnum[j]

        dnum <- prep$dgrid$dnum[j]

        # Select the integrated regressors.

        xvls <- if (xnum > 0L) {

            objt$xvls[
                , seq_len(xnum),
                drop = FALSE
            ]

        } else {

            NULL
        }

        # Prepare the regression.

        regr <- prepare_regression(
            lgth = prep$lgth,
            xvls = xvls,
            qrdv = prep$qrdv[[as.character(dnum)]]
        )

        # Calculate the regression residuals.

        rsds <- regression_residuals(
            yvls = yvls,
            regr = regr
        )

        # Calculate and store the statistics.

        res[prep$cols[, j]] <- simulation_statistics(
            rsds = rsds,
            wght = prep$wght,
            type = prep$type,
            df = prep$df
        )
    }

    return(res)
}


# -----------------------------------------------------------------------------
# 3. Calculate one simulation block
# -----------------------------------------------------------------------------

# Restore the initial RNG state of the block, calculate
# all replications and construct a validated block object.
#
# The block is returned without writing it to disk.

cv_block <- function(meta, block, prep) {

    stopifnot(
        identical(meta$config$simulation$name, "cv"),
        is.numeric(block),
        length(block) == 1L,
        is.finite(block),
        block == floor(block),
        block >= 1L,
        block <= nrow(meta$blocks),
        prep$ntot == nrow(meta$grid)
    )

    block <- as.integer(block)

    rngs <- meta$rng$states[[block]]

    # Restore the initial RNG state.

    restore_rng_state(
        rngs$rng_start
    )

    rng_start <- .Random.seed

    # Allocate the block output matrix.

    res <- initialize_block(
        size = meta$blocks$size[block],
        nsta = prep$ntot
    )

    # Calculate the Monte Carlo replications.

    for (i in seq_len(nrow(res))) {

        res[i, ] <- cv_replication(prep)
    }

    rng_end <- .Random.seed

    # Construct and validate the completed block.

    return(
        make_block(
            meta = meta,
            block = block,
            statistics = res,
            rng_start = rng_start,
            rng_end = rng_end
        )
    )
}


# -----------------------------------------------------------------------------
# 4. Execute the critical value simulation
# -----------------------------------------------------------------------------

# Initialize or resume the critical value simulation.
#
# Completed blocks are validated and skipped.
# Newly completed blocks are saved immediately.
#
# Arguments:
#   conf: Critical value simulation configuration.
#   compress: RDS compression method.
#   verbose: Report simulation progress.
#
# Returns:
#   Simulation metadata, invisibly.

cv_simulation <- function(
    conf,
    compress = FALSE,
    verbose = TRUE
) {

    validate_config(conf)

    stopifnot(
        identical(conf$simulation$name, "cv"),
        is.logical(verbose),
        length(verbose) == 1L,
        !is.na(verbose)
    )

    # Prepare the computational quantities before
    # initializing the output directory.

    prep <- prepare_cv(conf)

    if (verbose) {

        cat("\n--- Critical value simulation ---\n")

        cat(
            "Monte Carlo replications:",
            conf$simulation$size,
            "\n"
        )

        cat(
            "Approximation sample size:",
            conf$simulation$lgth,
            "\n"
        )

        cat(
            "Statistics per replication:",
            prep$ntot,
            "\n"
        )

        cat(
            "Output directory:",
            conf$computation$output_dir,
            "\n"
        )

        cat("\nInitializing simulation metadata ...\n")
    }

    # Initialize or retrieve the simulation metadata.

    time_init <- unname(
        system.time({

            meta <- initialize_simulation(conf)

        })["elapsed"]
    )

    # Verify compatibility with the prepared quantities.

    stopifnot(
        identical(
            meta$grid,
            simulation_grid(conf)
        ),
        prep$ntot == nrow(meta$grid)
    )

    # Identify completed and pending blocks.

    done <- completed_blocks(
        meta = meta,
        validate = TRUE
    )

    todo <- setdiff(
        meta$blocks$block,
        done
    )

    nblck <- nrow(meta$blocks)

    if (verbose) {

        cat(
            "Metadata initialization time:",
            round(time_init, 3),
            "seconds\n"
        )

        cat("Total blocks:", nblck, "\n")

        cat("Completed blocks:", length(done), "\n")

        cat("Pending blocks:", length(todo), "\n")
    }

    # Return immediately if the simulation is complete.

    if (length(todo) == 0L) {

        if (verbose) {

            cat("\nSimulation already completed.\n")
        }

        return(invisible(meta))
    }

    # Track the progress of the current execution.

    time_start <- proc.time()[["elapsed"]]

    ncomp <- 0L

    ntodo <- sum(
        meta$blocks$size[todo]
    )

    # Calculate and save the pending blocks.

    for (j in todo) {

        time_block <- proc.time()[["elapsed"]]

        objt <- cv_block(
            meta = meta,
            block = j,
            prep = prep
        )

        save_block(
            objt = objt,
            meta = meta,
            compress = compress
        )

        ncomp <- ncomp + meta$blocks$size[j]

        elapsed_block <-
            proc.time()[["elapsed"]] - time_block

        elapsed_total <-
            proc.time()[["elapsed"]] - time_start

        # Estimate the remaining runtime using the
        # average time per newly completed replication.

        remaining <-
            elapsed_total / ncomp * (ntodo - ncomp)

        if (verbose) {

            cat(
                sprintf(
                    paste0(
                        "Block %d/%d | ",
                        "Replications %d-%d | ",
                        "%.3f s | ",
                        "Elapsed: %.2f min | ",
                        "Remaining: %.2f min\n"
                    ),
                    j,
                    nblck,
                    meta$blocks$first[j],
                    meta$blocks$last[j],
                    elapsed_block,
                    elapsed_total / 60,
                    remaining / 60
                )
            )

            flush.console()
        }

        # Release the completed block before
        # allocating the next block.

        rm(objt)
    }

    if (verbose) {

        cat("\nCritical value simulation completed.\n")

        cat(
            "Execution time:",
            round(
                (proc.time()[["elapsed"]] - time_start) / 60,
                3
            ),
            "minutes\n"
        )
    }

    invisible(meta)
}
