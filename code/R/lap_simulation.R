# Local asymptotic power simulation engine.
#
# Gaussian near-integrated processes are used to
# approximate the local asymptotic distributions.
#
# Common random numbers are used across all parameter
# configurations within each Monte Carlo replication.
#
# Regression QR decompositions are reused across
# endogeneity and local-to-unity parameters.


# -----------------------------------------------------------------------------
# 1. Prepare the local asymptotic power simulation
# -----------------------------------------------------------------------------

prepare_lap <- function(conf) {

    validate_config(conf)

    simu <- conf$simulation

    dsgn <- conf$design

    stopifnot(
        identical(simu$name, "lap")
    )

    # Deterministic QR decompositions.

    qrdv <- prepare_deterministics(
        lgth = simu$lgth,
        dnum = dsgn$dnum
    )

    # Kernel weights.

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

    # Numbers of parameter configurations.

    nxnm <- length(dsgn$xnum)

    ndnm <- length(dsgn$dnum)

    nrho <- length(dsgn$rho2)

    ncvl <- length(dsgn$cval)

    # Output column indices.
    #
    # Dimensions:
    #   statistic
    #   integrated regressors
    #   deterministic regressors
    #   endogeneity parameter
    #   local-to-unity parameter

    cols <- array(
        NA_integer_,
        dim = c(
            nsta,
            nxnm,
            ndnm,
            nrho,
            ncvl
        )
    )

    for (j in seq_len(ndsg)) {

        xidx <- match(
            dgrid$xnum[j],
            dsgn$xnum
        )

        didx <- match(
            dgrid$dnum[j],
            dsgn$dnum
        )

        ridx <- match(
            dgrid$rho2[j],
            dsgn$rho2
        )

        cidx <- match(
            dgrid$cval[j],
            dsgn$cval
        )

        cols[, xidx, didx, ridx, cidx] <-
            (j - 1L) * nsta + seq_len(nsta)
    }

    stopifnot(
        !anyNA(cols),
        identical(
            sort(as.vector(cols)),
            seq_len(ndsg * nsta)
        )
    )

    return(list(

        lgth = simu$lgth,

        xmax = max(dsgn$xnum),

        xnum = dsgn$xnum,

        dnum = dsgn$dnum,

        rho2 = dsgn$rho2,

        cval = dsgn$cval,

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

lap_replication <- function(prep) {

    # Generate the Gaussian innovations once.

    objt <- asymptotic_innovations(
        lgth = prep$lgth,
        xmax = prep$xmax
    )

    # Allocate the output vector.

    res <- rep(
        NA_real_,
        prep$ntot
    )

    nrho <- length(prep$rho2)

    ncvl <- length(prep$cval)

    # Iterate over integrated regressor specifications.

    for (xidx in seq_along(prep$xnum)) {

        xnum <- prep$xnum[xidx]

        xvls <- if (xnum > 0L) {

            objt$xvls[
                , seq_len(xnum),
                drop = FALSE
            ]

        } else {

            NULL
        }

        # Construct all dependent variable sequences.
        #
        # Columns are grouped by endogeneity parameter,
        # with the local-to-unity parameter varying
        # fastest within each group.

        yvls <- matrix(
            NA_real_,
            nrow = prep$lgth,
            ncol = nrho * ncvl
        )

        for (ridx in seq_len(nrho)) {

            wvls <- asymptotic_errors(
                objt = objt,
                xnum = xnum,
                rho2 = prep$rho2[ridx]
            )

            for (cidx in seq_len(ncvl)) {

                j <- (ridx - 1L) * ncvl + cidx

                yvls[, j] <- local_to_unity_response(
                    wvls = wvls,
                    cval = prep$cval[cidx]
                )
            }
        }

        # Iterate over deterministic specifications.

        for (didx in seq_along(prep$dnum)) {

            dnum <- prep$dnum[didx]

            # The regression QR decompositions do not
            # depend on rho2 or cval.

            regr <- prepare_regression(
                lgth = prep$lgth,
                xvls = xvls,
                qrdv = prep$qrdv[[as.character(dnum)]]
            )

            # Residualize all dependent variable
            # sequences simultaneously.

            rsds <- regression_residuals(
                yvls = yvls,
                regr = regr
            )

            # Calculate the statistics separately for
            # each residual sequence.

            for (ridx in seq_len(nrho)) {

                for (cidx in seq_len(ncvl)) {

                    j <- (ridx - 1L) * ncvl + cidx

                    indx <- prep$cols[
                        , xidx, didx, ridx, cidx
                    ]

                    res[indx] <- simulation_statistics(
                        rsds = rsds[, j],
                        wght = prep$wght,
                        type = prep$type,
                        df = prep$df
                    )
                }
            }
        }
    }

    return(res)
}


# -----------------------------------------------------------------------------
# 3. Calculate one simulation block
# -----------------------------------------------------------------------------

lap_block <- function(meta, block, prep) {

    stopifnot(
        identical(meta$config$simulation$name, "lap"),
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

        res[i, ] <- lap_replication(prep)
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
# 4. Execute the local asymptotic power simulation
# -----------------------------------------------------------------------------

lap_simulation <- function(
    conf,
    compress = FALSE,
    verbose = TRUE
) {

    validate_config(conf)

    stopifnot(
        identical(conf$simulation$name, "lap"),
        is.logical(verbose),
        length(verbose) == 1L,
        !is.na(verbose)
    )

    prep <- prepare_lap(conf)

    if (verbose) {

        cat("\n--- Local asymptotic power simulation ---\n")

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

        objt <- lap_block(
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

        rm(objt)
    }

    if (verbose) {

        cat("\nLocal asymptotic power simulation completed.\n")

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
