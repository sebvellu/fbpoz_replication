# Finite sample simulation engine.
#
# Supports empirical null rejection (ENR) and finite
# sample power (FSP) simulations, separately or jointly,
# and the comparison (CMP) simulation, which considers the
# null hypothesis and local alternatives simultaneously.
#
# Common random numbers are used across parameter
# configurations within each Monte Carlo replication.
#
# Regression QR decompositions are reused across
# endogeneity, ARMA and local-to-unity parameters.


# -----------------------------------------------------------------------------
# 1. Prepare a finite sample simulation
# -----------------------------------------------------------------------------

prepare_finite_sample <- function(conf) {

    validate_config(conf)

    simu <- conf$simulation

    dsgn <- conf$design

    stopifnot(
        simu$name %in% c("enr", "fsp", "cmp"),
        length(dsgn$xnum) == 1L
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

    # Output column indices.
    #
    # Dimensions:
    #   statistic
    #   deterministic specification
    #   endogeneity parameter
    #   autoregressive coefficient
    #   moving average coefficient
    #   local-to-unity parameter

    cols <- array(
        NA_integer_,
        dim = c(
            nsta,
            length(dsgn$dnum),
            length(dsgn$psi),
            length(dsgn$arcf),
            length(dsgn$macf),
            length(dsgn$cval)
        )
    )

    for (j in seq_len(ndsg)) {

        didx <- match(
            dgrid$dnum[j],
            dsgn$dnum
        )

        pidx <- match(
            dgrid$psi[j],
            dsgn$psi
        )

        aidx <- match(
            dgrid$arcf[j],
            dsgn$arcf
        )

        midx <- match(
            dgrid$macf[j],
            dsgn$macf
        )

        cidx <- match(
            dgrid$cval[j],
            dsgn$cval
        )

        cols[, didx, pidx, aidx, midx, cidx] <-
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

        name = simu$name,

        lgth = simu$lgth,

        xnum = dsgn$xnum,

        dnum = dsgn$dnum,

        psi = dsgn$psi,

        arcf = dsgn$arcf,

        macf = dsgn$macf,

        macv = dsgn$macv,

        cval = dsgn$cval,

        krnl = dsgn$krnl,

        bfrc = dsgn$bfrc,

        type = dsgn$type,

        df = dsgn$df,

        # Maximum lag length of the ADF regression.
        kmax = if (simu$name == "cmp") adf_max_lag(simu$lgth),

        qrdv = qrdv,

        wght = kern$wght,

        dgrid = dgrid,

        sgrid = sgrid,

        ndsg = ndsg,

        nsta = nsta,

        ntot = ndsg * nsta,

        cols = cols
    ))
}


# -----------------------------------------------------------------------------
# 2. Prepare joint ENR and FSP calculations
# -----------------------------------------------------------------------------

prepare_finite_sample_joint <- function(
    conf_enr,
    conf_fsp
) {

    validate_config(conf_enr)

    validate_config(conf_fsp)

    stopifnot(
        identical(
            conf_enr$simulation$name,
            "enr"
        ),
        identical(
            conf_fsp$simulation$name,
            "fsp"
        )
    )

    # Verify common simulation parameters.

    for (name in c("size", "lgth", "seed")) {

        if (!identical(
            conf_enr$simulation[[name]],
            conf_fsp$simulation[[name]]
        )) {

            stop(
                paste(
                    "Incompatible simulation parameter:",
                    name
                )
            )
        }
    }

    # Verify common DGP parameters.

    for (name in c(
        "xnum",
        "dnum",
        "psi",
        "arcf",
        "macf",
        "macv",
        "type",
        "df"
    )) {

        if (!identical(
            conf_enr$design[[name]],
            conf_fsp$design[[name]]
        )) {

            stop(
                paste(
                    "Incompatible design parameter:",
                    name
                )
            )
        }
    }

    # Verify compatible replication partitions.

    stopifnot(
        identical(
            conf_enr$computation$block_size,
            conf_fsp$computation$block_size
        ),
        !identical(
            conf_enr$computation$output_dir,
            conf_fsp$computation$output_dir
        ),
        length(conf_enr$design$cval) == 1L,
        conf_enr$design$cval == 0,
        0 %in% conf_fsp$design$cval
    )

    # Prepare the individual simulation designs.

    enr <- prepare_finite_sample(conf_enr)

    fsp <- prepare_finite_sample(conf_fsp)

    # Match the FSP statistics to the corresponding
    # ENR statistics.
    #
    # Matching is based on statistic type, statistic
    # name, kernel and bandwidth fraction.

    indx <- integer(fsp$nsta)

    for (j in seq_len(fsp$nsta)) {

        temp <- which(

            enr$sgrid$type ==
                fsp$sgrid$type[j] &

            enr$sgrid$stat ==
                fsp$sgrid$stat[j]
        )

        if (fsp$sgrid$type[j] != "df") {

            temp <- temp[
                which(

                    enr$sgrid$krnl[temp] ==
                        fsp$sgrid$krnl[j] &

                    enr$sgrid$bfrc[temp] ==
                        fsp$sgrid$bfrc[j]
                )
            ]
        }

        if (length(temp) != 1L) {

            stop(
                paste0(
                    "FSP statistic does not have a ",
                    "unique corresponding ENR statistic."
                )
            )
        }

        indx[j] <- temp
    }

    stopifnot(
        !anyDuplicated(indx)
    )

    return(list(
        enr = enr,
        fsp = fsp,
        indx = indx
    ))
}


# -----------------------------------------------------------------------------
# 3. Calculate one Monte Carlo replication
# -----------------------------------------------------------------------------

# Arguments:
#   prep: Prepared single or joint simulation design.
#   mode: ENR, FSP, CMP or joint calculation.
#
# Returns:
#   Named list containing the requested statistic
#   vectors.

finite_sample_replication <- function(
    prep,
    mode = c("enr", "fsp", "cmp", "both")
) {

    mode <- match.arg(mode)

    joint <- mode == "both"

    # Select the main computational design.
    #
    # In joint mode, the FSP design determines the
    # local-to-unity parameter grid.

    if (joint) {

        main <- prep$fsp

        enr <- prep$enr

        res_enr <- rep(
            NA_real_,
            enr$ntot
        )

    } else {

        main <- prep

        stopifnot(
            identical(main$name, mode)
        )
    }

    res_main <- rep(
        NA_real_,
        main$ntot
    )

    # Generate the Gaussian innovations once.

    objt <- finite_sample_innovations(
        lgth = main$lgth,
        xnum = main$xnum,
        macv = main$macv
    )

    # Prepare the regressions once for each
    # deterministic specification.
    #
    # The regressors do not depend on psi, arcf,
    # macf or cval.

    regr <- lapply(
        main$dnum,
        function(dnum) {

            prepare_regression(
                lgth = main$lgth,
                xvls = objt$xvls,
                qrdv = main$qrdv[[as.character(dnum)]]
            )
        }
    )

    ncvl <- length(main$cval)

    # Iterate over endogeneity configurations.

    for (pidx in seq_along(main$psi)) {

        evls <- finite_sample_errors(
            objt = objt,
            psi = main$psi[pidx]
        )

        # Iterate over ARMA configurations.

        for (aidx in seq_along(main$arcf)) {

            for (midx in seq_along(main$macf)) {

                wvls <- finite_sample_arma(
                    evls = evls,
                    arcf = main$arcf[aidx],
                    macf = main$macf[midx]
                )

                # Construct all dependent variable
                # sequences for the current ARMA
                # and endogeneity configuration.

                yvls <- matrix(
                    NA_real_,
                    nrow = main$lgth,
                    ncol = ncvl
                )

                for (cidx in seq_len(ncvl)) {

                    yvls[, cidx] <-
                        local_to_unity_response(
                            wvls = wvls,
                            cval = main$cval[cidx]
                        )
                }

                # Iterate over deterministic
                # specifications.

                for (didx in seq_along(main$dnum)) {

                    # Residualize all dependent
                    # variable sequences simultaneously.

                    rsds <- regression_residuals(
                        yvls = yvls,
                        regr = regr[[didx]]
                    )

                    for (cidx in seq_len(ncvl)) {

                        indx <- main$cols[
                            , didx,
                            pidx,
                            aidx,
                            midx,
                            cidx
                        ]

                        if (
                            joint &&
                            main$cval[cidx] == 0
                        ) {

                            # Calculate the complete
                            # ENR statistic vector.

                            stat <- simulation_statistics(
                                rsds = rsds[, cidx],
                                wght = enr$wght,
                                type = enr$type,
                                df = enr$df
                            )

                            jndx <- enr$cols[
                                , didx,
                                pidx,
                                aidx,
                                midx,
                                1L
                            ]

                            res_enr[jndx] <- stat

                            # Extract the corresponding
                            # FSP statistics.

                            res_main[indx] <-
                                stat[prep$indx]

                        } else if (mode == "cmp") {

                            res_main[indx] <-
                                comparison_statistics(
                                    rsds = rsds[, cidx],
                                    wght = main$wght,
                                    krnl = main$krnl,
                                    kmax = main$kmax
                                )

                        } else {

                            # Calculate only the
                            # requested statistics.

                            res_main[indx] <-
                                simulation_statistics(
                                    rsds = rsds[, cidx],
                                    wght = main$wght,
                                    type = main$type,
                                    df = main$df
                                )
                        }
                    }
                }
            }
        }
    }

    if (joint) {

        return(list(
            enr = res_enr,
            fsp = res_main
        ))
    }

    res <- list(res_main)

    names(res) <- mode

    return(res)
}


# -----------------------------------------------------------------------------
# 4. Calculate one simulation block
# -----------------------------------------------------------------------------

# In single mode, meta is the corresponding simulation
# metadata object.
#
# In joint mode, meta is a named list containing the
# ENR and FSP metadata objects.

finite_sample_block <- function(
    meta,
    block,
    prep,
    mode = c("enr", "fsp", "cmp", "both")
) {

    mode <- match.arg(mode)

    joint <- mode == "both"

    if (joint) {

        metas <- meta

        preps <- list(
            enr = prep$enr,
            fsp = prep$fsp
        )

        validate_joint_metadata(
            metas$enr,
            metas$fsp
        )

    } else {

        metas <- list(meta)

        names(metas) <- mode

        preps <- list(prep)

        names(preps) <- mode
    }

    main <- metas[[1L]]

    stopifnot(
        is.numeric(block),
        length(block) == 1L,
        is.finite(block),
        block == floor(block),
        block >= 1L,
        block <= nrow(main$blocks)
    )

    block <- as.integer(block)

    for (name in names(metas)) {

        stopifnot(
            identical(
                metas[[name]]$config$simulation$name,
                name
            ),
            preps[[name]]$ntot ==
                nrow(metas[[name]]$grid)
        )
    }

    # Restore the initial RNG state.

    rngs <- main$rng$states[[block]]

    restore_rng_state(
        rngs$rng_start
    )

    rng_start <- .Random.seed

    # Allocate the output matrices.

    size <- main$blocks$size[block]

    res <- lapply(
        preps,
        function(temp) {

            initialize_block(
                size = size,
                nsta = temp$ntot
            )
        }
    )

    # Calculate the Monte Carlo replications.

    for (i in seq_len(size)) {

        stat <- finite_sample_replication(
            prep = prep,
            mode = mode
        )

        for (name in names(res)) {

            res[[name]][i, ] <- stat[[name]]
        }
    }

    rng_end <- .Random.seed

    # Construct and validate the completed blocks.

    for (name in names(res)) {

        res[[name]] <- make_block(
            meta = metas[[name]],
            block = block,
            statistics = res[[name]],
            rng_start = rng_start,
            rng_end = rng_end
        )
    }

    return(res)
}


# -----------------------------------------------------------------------------
# 5. Verify compatibility of joint simulation metadata
# -----------------------------------------------------------------------------

validate_joint_metadata <- function(
    meta_enr,
    meta_fsp
) {

    stopifnot(
        identical(
            meta_enr$config$simulation$name,
            "enr"
        ),
        identical(
            meta_fsp$config$simulation$name,
            "fsp"
        ),
        identical(
            meta_enr$blocks,
            meta_fsp$blocks
        ),
        identical(
            meta_enr$rng,
            meta_fsp$rng
        ),
        identical(
            meta_enr$software,
            meta_fsp$software
        )
    )

    invisible(TRUE)
}


# -----------------------------------------------------------------------------
# 6. Execute a single finite sample simulation
# -----------------------------------------------------------------------------

finite_sample_simulation <- function(
    conf,
    compress = FALSE,
    verbose = TRUE
) {

    validate_config(conf)

    mode <- conf$simulation$name

    stopifnot(
        mode %in% c("enr", "fsp", "cmp"),
        is.logical(verbose),
        length(verbose) == 1L,
        !is.na(verbose)
    )

    prep <- prepare_finite_sample(conf)

    if (verbose) {

        cat(
            "\n---",
            toupper(mode),
            "simulation ---\n"
        )

        cat(
            "Monte Carlo replications:",
            conf$simulation$size,
            "\n"
        )

        cat(
            "Sample size:",
            prep$lgth,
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

    time_init <- unname(
        system.time({

            meta <- initialize_simulation(conf)

        })["elapsed"]
    )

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

    time_start <- proc.time()[["elapsed"]]

    ncomp <- 0L

    ntodo <- sum(
        meta$blocks$size[todo]
    )

    for (j in todo) {

        time_block <- proc.time()[["elapsed"]]

        objt <- finite_sample_block(
            meta = meta,
            block = j,
            prep = prep,
            mode = mode
        )

        save_block(
            objt = objt[[mode]],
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

        cat(
            "\n",
            toupper(mode),
            " simulation completed.\n",
            sep = ""
        )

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


# -----------------------------------------------------------------------------
# 7. Execute joint ENR and FSP simulations
# -----------------------------------------------------------------------------

finite_sample_simulation_joint <- function(
    conf_enr,
    conf_fsp,
    compress = FALSE,
    verbose = TRUE
) {

    stopifnot(
        is.logical(verbose),
        length(verbose) == 1L,
        !is.na(verbose)
    )

    prep <- prepare_finite_sample_joint(
        conf_enr = conf_enr,
        conf_fsp = conf_fsp
    )

    if (verbose) {

        cat("\n--- Joint ENR and FSP simulation ---\n")

        cat(
            "Monte Carlo replications:",
            conf_enr$simulation$size,
            "\n"
        )

        cat(
            "Sample size:",
            prep$enr$lgth,
            "\n"
        )

        cat(
            "ENR statistics per replication:",
            prep$enr$ntot,
            "\n"
        )

        cat(
            "FSP statistics per replication:",
            prep$fsp$ntot,
            "\n"
        )

        cat("\nInitializing simulation metadata ...\n")
    }

    time_init <- unname(
        system.time({

            meta <- list(

                enr = initialize_simulation(
                    conf_enr
                ),

                fsp = initialize_simulation(
                    conf_fsp
                )
            )

        })["elapsed"]
    )

    validate_joint_metadata(
        meta$enr,
        meta$fsp
    )

    # Identify completed blocks separately.

    done_enr <- completed_blocks(
        meta$enr,
        validate = TRUE
    )

    done_fsp <- completed_blocks(
        meta$fsp,
        validate = TRUE
    )

    blck <- meta$enr$blocks

    nblck <- nrow(blck)

    todo <- setdiff(
        blck$block,
        intersect(
            done_enr,
            done_fsp
        )
    )

    if (verbose) {

        cat(
            "Metadata initialization time:",
            round(time_init, 3),
            "seconds\n"
        )

        cat("Total blocks:", nblck, "\n")

        cat(
            "Completed ENR blocks:",
            length(done_enr),
            "\n"
        )

        cat(
            "Completed FSP blocks:",
            length(done_fsp),
            "\n"
        )

        cat(
            "Blocks requiring calculation:",
            length(todo),
            "\n"
        )
    }

    if (length(todo) == 0L) {

        if (verbose) {

            cat("\nBoth simulations already completed.\n")
        }

        return(invisible(meta))
    }

    time_start <- proc.time()[["elapsed"]]

    # Calculate only the missing output blocks.

    for (j in todo) {

        time_block <- proc.time()[["elapsed"]]

        need_enr <- !(j %in% done_enr)

        need_fsp <- !(j %in% done_fsp)

        if (need_enr && need_fsp) {

            mode <- "both"

            objt <- finite_sample_block(
                meta = meta,
                block = j,
                prep = prep,
                mode = mode
            )

        } else if (need_enr) {

            mode <- "enr"

            objt <- finite_sample_block(
                meta = meta$enr,
                block = j,
                prep = prep$enr,
                mode = mode
            )

        } else {

            mode <- "fsp"

            objt <- finite_sample_block(
                meta = meta$fsp,
                block = j,
                prep = prep$fsp,
                mode = mode
            )
        }

        # Save the missing blocks independently.
        #
        # If execution is interrupted between these
        # operations, the completed block is retained.

        for (name in names(objt)) {

            save_block(
                objt = objt[[name]],
                meta = meta[[name]],
                compress = compress
            )
        }

        elapsed_block <-
            proc.time()[["elapsed"]] - time_block

        elapsed_total <-
            proc.time()[["elapsed"]] - time_start

        if (verbose) {

            cat(
                sprintf(
                    paste0(
                        "Block %d/%d | ",
                        "Mode: %s | ",
                        "Replications %d-%d | ",
                        "%.3f s | ",
                        "Elapsed: %.2f min\n"
                    ),
                    j,
                    nblck,
                    mode,
                    blck$first[j],
                    blck$last[j],
                    elapsed_block,
                    elapsed_total / 60
                )
            )

            flush.console()
        }

        rm(objt)
    }

    if (verbose) {

        cat("\nJoint ENR and FSP simulation completed.\n")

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
