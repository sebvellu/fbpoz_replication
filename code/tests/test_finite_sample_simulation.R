# Numerical and structural verification of the
# finite sample simulation engine.
#
# Run from the repository root.


source("code/config/enr_config.R")
source("code/config/fsp_config.R")

source("code/R/kernel_matrix.R")
source("code/R/long_run_variance.R")
source("code/R/po_statistics.R")
source("code/R/asymptotic_dgp.R")
source("code/R/finite_sample_dgp.R")
source("code/R/simulation_utils.R")
source("code/R/finite_sample_simulation.R")


# -----------------------------------------------------------------------------
# 1. Auxiliary functions
# -----------------------------------------------------------------------------

check_equal <- function(
    x, y, label, tol = 1e-10, atol = tol
) {

    stopifnot(
        length(x) == length(y),
        identical(dim(x), dim(y)),
        all(is.finite(x)),
        all(is.finite(y))
    )

    diff <- abs(x - y)

    limt <- atol + tol * abs(y)

    if (any(diff > limt)) {

        stop(
            sprintf(
                paste0(
                    "%s: maximum absolute difference = %.6e; ",
                    "maximum tolerance ratio = %.6e"
                ),
                label,
                max(diff),
                max(diff / limt)
            ),
            call. = FALSE
        )
    }

    return(max(diff))
}


check_error <- function(expr, label) {

    objt <- tryCatch(
        {
            force(expr)
            NULL
        },
        error = function(e) e
    )

    if (!inherits(objt, "error")) {

        stop(
            paste0(
                label,
                ": expected an error."
            ),
            call. = FALSE
        )
    }

    invisible(TRUE)
}


collect_test_results <- function(meta) {

    stopifnot(
        length(pending_blocks(meta)) == 0L
    )

    return(
        do.call(
            rbind,
            lapply(
                meta$blocks$block,
                function(j) {

                    read_block(
                        meta = meta,
                        block = j
                    )$statistics
                }
            )
        )
    )
}


# -----------------------------------------------------------------------------
# 2. Reference PO statistic calculations
# -----------------------------------------------------------------------------

# Calculate the original and modified statistics using
# direct autocovariance sums and the original formulas.

finite_sample_statistics_reference <- function(
    rsds,
    sgrid
) {

    lgth <- length(rsds)

    regd <- rsds[-1L]

    regr <- rsds[-lgth]

    ssrr <- sum(regr^2)

    coef <- sum(regr * regd) / ssrr

    rsdo <- regd - coef * regr

    svro <- sum(rsdo^2) / lgth

    tsta <- (coef - 1) /
        sqrt(svro / ssrr)

    cffm <- coef +
        svro / (2 * ssrr / lgth)

    rsdm <- regd - cffm * regr

    svrm <- sum(rsdm^2) / lgth

    fnsh <- lgth - 1L

    acvo <- numeric(fnsh - 1L)

    acvm <- numeric(fnsh - 1L)

    for (h in seq_len(fnsh - 1L)) {

        acvo[h] <- sum(
            rsdo[seq_len(fnsh - h)] *
                rsdo[(h + 1L):fnsh]
        )

        acvm[h] <- sum(
            rsdm[seq_len(fnsh - h)] *
                rsdm[(h + 1L):fnsh]
        )
    }

    acvo <- acvo / lgth

    acvm <- acvm / lgth

    res <- rep(
        NA_real_,
        nrow(sgrid)
    )

    # Conventional DF-type statistics, if requested.

    indx <- which(
        sgrid$type == "df"
    )

    if (length(indx) > 0L) {

        res[indx] <- ifelse(
            sgrid$stat[indx] == "zcf",
            lgth * (coef - 1),
            tsta
        )
    }

    # Identify the distinct kernel-bandwidth pairs.

    kern <- unique(
        sgrid[
            sgrid$type != "df",
            c("krnl", "bfrc"),
            drop = FALSE
        ]
    )

    for (j in seq_len(nrow(kern))) {

        krnl <- kern$krnl[j]

        bfrc <- kern$bfrc[j]

        wght <- lrvar::lrwghts(
            lgth = fnsh,
            bwdh = bfrc * lgth,
            krnl = krnl
        )

        hvro <- sum(
            wght * acvo[seq_along(wght)]
        )

        hvrm <- sum(
            wght * acvm[seq_along(wght)]
        )

        lvro <- svro + 2 * hvro

        lvrm <- svrm + 2 * hvrm

        adjo <- (lvro - svro) / 2

        adjm <- (lvrm - svro) / 2

        stat <- c(

            zcf = lgth * (coef - 1) -
                adjo / (ssrr / lgth^2),

            zts = sqrt(svro / lvro) * tsta -
                adjo / sqrt(
                    lvro * ssrr / lgth^2
                ),

            zcfm = lgth * (coef - 1) -
                adjm / (ssrr / lgth^2),

            ztsm = sqrt(svro / lvrm) * tsta -
                adjm / sqrt(
                    lvrm * ssrr / lgth^2
                )
        )

        indx <- which(
            sgrid$krnl == krnl &
                sgrid$bfrc == bfrc
        )

        res[indx] <- stat[
            sgrid$stat[indx]
        ]
    }

    stopifnot(
        all(is.finite(res))
    )

    return(res)
}


# -----------------------------------------------------------------------------
# 3. Reference finite sample replication
# -----------------------------------------------------------------------------

finite_sample_replication_reference <- function(
    conf
) {

    lgth <- conf$simulation$lgth

    mode <- conf$simulation$name

    dsgn <- conf$design

    xnum <- dsgn$xnum

    dmax <- max(dsgn$dnum)

    grid <- simulation_grid(conf)

    sgrid <- simulation_stat_grid(conf)

    # Original deterministic regressors.

    dvls <- matrix(
        rep(seq_len(lgth), dmax)^
            rep(
                seq_len(dmax) - 1L,
                each = lgth
            ),
        nrow = lgth
    )

    # Original innovation and regressor construction.

    init <- matrix(
        rnorm(lgth * (xnum + 1L)),
        lgth,
        xnum + 1L
    )

    vvls <- init[, -1L, drop = FALSE]

    csmx <- rowSums(vvls)

    vvls <- vvls +
        dsgn$macv *
        rbind(
            0,
            vvls[-lgth, , drop = FALSE]
        )

    xvls <- apply(
        vvls,
        2L,
        cumsum
    )

    res <- rep(
        NA_real_,
        nrow(grid)
    )

    # Retain the original loop ordering.

    for (arcf in dsgn$arcf) {

        for (macf in dsgn$macf) {

            for (psi in dsgn$psi) {

                # Original explicit ARMA recursion.

                wvls <- numeric(lgth)

                wvls[1L] <-
                    init[1L, 1L] +
                    psi * csmx[1L]

                for (r in seq_len(lgth - 1L)) {

                    temp <- init[r + 1L, 1L] +
                        psi * csmx[r + 1L]

                    temp <- temp +
                        macf * (
                            init[r, 1L] +
                                psi * csmx[r]
                        )

                    wvls[r + 1L] <-
                        arcf * wvls[r] + temp
                }

                for (cval in dsgn$cval) {

                    # Retain the original distinction
                    # between ENR and FSP.

                    if (mode == "enr") {

                        yvls <- cumsum(wvls)

                    } else {

                        yvls <- wvls

                        for (r in seq_len(lgth - 1L)) {

                            yvls[r + 1L] <-
                                (1 - cval / lgth) *
                                yvls[r] +
                                wvls[r + 1L]
                        }
                    }

                    for (dnum in dsgn$dnum) {

                        # Original separate
                        # regression residualization.

                        if (dnum > 0L) {

                            qrdv <- qr(
                                dvls[
                                    , seq_len(dnum),
                                    drop = FALSE
                                ]
                            )

                            ydet <- qr.resid(
                                qrdv,
                                yvls
                            )

                            xdet <- qr.resid(
                                qrdv,
                                xvls
                            )

                        } else {

                            ydet <- yvls

                            xdet <- xvls
                        }

                        rsds <- qr.resid(
                            qr(xdet),
                            ydet
                        )

                        stat <-
                            finite_sample_statistics_reference(
                                rsds = rsds,
                                sgrid = sgrid
                            )

                        # Identify the corresponding
                        # output columns.

                        indx <- which(

                            grid$xnum == xnum &

                            grid$dnum == dnum &

                            grid$psi == psi &

                            grid$arcf == arcf &

                            grid$macf == macf &

                            grid$cval == cval
                        )

                        stopifnot(
                            length(indx) ==
                                length(stat),
                            identical(
                                grid$statistic[indx],
                                sgrid$statistic
                            )
                        )

                        res[indx] <- stat
                    }
                }
            }
        }
    }

    stopifnot(
        all(is.finite(res))
    )

    return(res)
}


# -----------------------------------------------------------------------------
# 4. Test simulation preparation
# -----------------------------------------------------------------------------

prep <- prepare_finite_sample_joint(
    conf_enr = enr_config,
    conf_fsp = fsp_config
)

stopifnot(

    prep$enr$ndsg == 36L,

    prep$enr$nsta == 400L,

    prep$enr$ntot == 14400L,

    prep$fsp$ndsg == 1476L,

    prep$fsp$nsta == 32L,

    prep$fsp$ntot == 47232L,

    identical(
        dim(prep$enr$cols),
        c(400L, 2L, 2L, 3L, 3L, 1L)
    ),

    identical(
        dim(prep$fsp$cols),
        c(32L, 2L, 2L, 3L, 3L, 41L)
    ),

    length(prep$indx) == 32L,

    !anyDuplicated(prep$indx)
)

# Verify the matched statistic labels.

vars <- c(
    "type",
    "stat",
    "krnl",
    "bfrc"
)

temp <- prep$enr$sgrid[
    prep$indx,
    vars,
    drop = FALSE
]

rownames(temp) <- NULL

stopifnot(
    identical(
        temp,
        prep$fsp$sgrid[, vars, drop = FALSE]
    )
)

cat("Finite sample preparation tests passed.\n")


# -----------------------------------------------------------------------------
# 5. Test output column ordering
# -----------------------------------------------------------------------------

for (name in c("enr", "fsp")) {

    temp <- prep[[name]]

    conf <- if (name == "enr") {

        enr_config

    } else {

        fsp_config
    }

    grid <- simulation_grid(conf)

    for (didx in seq_along(temp$dnum)) {

        for (pidx in seq_along(temp$psi)) {

            for (aidx in seq_along(temp$arcf)) {

                for (midx in seq_along(temp$macf)) {

                    for (cidx in seq_along(temp$cval)) {

                        indx <- temp$cols[
                            , didx,
                            pidx,
                            aidx,
                            midx,
                            cidx
                        ]

                        stopifnot(

                            all(
                                grid$dnum[indx] ==
                                    temp$dnum[didx]
                            ),

                            all(
                                grid$psi[indx] ==
                                    temp$psi[pidx]
                            ),

                            all(
                                grid$arcf[indx] ==
                                    temp$arcf[aidx]
                            ),

                            all(
                                grid$macf[indx] ==
                                    temp$macf[midx]
                            ),

                            all(
                                grid$cval[indx] ==
                                    temp$cval[cidx]
                            ),

                            identical(
                                grid$statistic[indx],
                                temp$sgrid$statistic
                            )
                        )
                    }
                }
            }
        }
    }
}

cat("Finite sample column ordering tests passed.\n")


# -----------------------------------------------------------------------------
# 6. Compare with the original calculations
# -----------------------------------------------------------------------------

RNGkind(
    kind = "Mersenne-Twister",
    normal.kind = "Inversion",
    sample.kind = "Rejection"
)

set.seed(42)

size <- 3L

maxdiff <- matrix(
    0,
    nrow = 2L,
    ncol = 2L,
    dimnames = list(
        c("enr", "fsp"),
        c("original", "modified")
    )
)

for (i in seq_len(size)) {

    seed_before <- .Random.seed

    res <- finite_sample_replication(
        prep = prep,
        mode = "both"
    )

    seed_after <- .Random.seed

    for (name in c("enr", "fsp")) {

        conf <- if (name == "enr") {

            enr_config

        } else {

            fsp_config
        }

        restore_rng_state(seed_before)

        ref <- finite_sample_replication_reference(
            conf = conf
        )

        stopifnot(
            identical(
                .Random.seed,
                seed_after
            )
        )

        grid <- simulation_grid(conf)

        for (type in colnames(maxdiff)) {

            indx <- which(
                grid$type == type
            )

            maxdiff[name, type] <- max(

                maxdiff[name, type],

                check_equal(
                    res[[name]][indx],
                    ref[indx],
                    paste(
                        "Original finite sample calculation",
                        name,
                        i,
                        type
                    )
                )
            )
        }
    }
}

cat("Original finite sample calculation tests passed.\n")

cat("\nMaximum absolute numerical differences:\n")

print(maxdiff)


# -----------------------------------------------------------------------------
# 7. Compare joint and separate execution
# -----------------------------------------------------------------------------

set.seed(42)

maxdiff <- c(
    enr = 0,
    fsp = 0
)

for (i in seq_len(10L)) {

    seed_before <- .Random.seed

    res <- finite_sample_replication(
        prep = prep,
        mode = "both"
    )

    seed_after <- .Random.seed

    for (name in names(maxdiff)) {

        restore_rng_state(seed_before)

        ref <- finite_sample_replication(
            prep = prep[[name]],
            mode = name
        )

        stopifnot(
            identical(
                .Random.seed,
                seed_after
            )
        )

        maxdiff[name] <- max(

            maxdiff[name],

            check_equal(
                res[[name]],
                ref[[name]],
                paste(
                    "Joint versus separate execution",
                    name,
                    i
                )
            )
        )
    }
}

cat("Joint and separate execution tests passed.\n")

cat("Maximum absolute numerical differences:\n")

print(maxdiff)


# -----------------------------------------------------------------------------
# 8. Test exact joint ENR and FSP null equivalence
# -----------------------------------------------------------------------------

set.seed(42)

cidx <- match(
    0,
    prep$fsp$cval
)

for (i in seq_len(10L)) {

    res <- finite_sample_replication(
        prep = prep,
        mode = "both"
    )

    for (didx in seq_along(prep$enr$dnum)) {

        for (pidx in seq_along(prep$enr$psi)) {

            for (aidx in seq_along(prep$enr$arcf)) {

                for (midx in seq_along(prep$enr$macf)) {

                    indx <- prep$enr$cols[
                        prep$indx,
                        didx,
                        pidx,
                        aidx,
                        midx,
                        1L
                    ]

                    jndx <- prep$fsp$cols[
                        , didx,
                        pidx,
                        aidx,
                        midx,
                        cidx
                    ]

                    stopifnot(
                        identical(
                            res$enr[indx],
                            res$fsp[jndx]
                        )
                    )
                }
            }
        }
    }
}

cat("Exact joint ENR and FSP null equivalence tests passed.\n")


# -----------------------------------------------------------------------------
# 9. Prepare reduced configurations
# -----------------------------------------------------------------------------

conf_enr <- enr_config

conf_fsp <- fsp_config

conf_enr$simulation$size <- 11L

conf_fsp$simulation$size <- 11L

conf_enr$simulation$lgth <- 100L

conf_fsp$simulation$lgth <- 100L

conf_fsp$design$cval <- c(
    0, 2.5, 10, 25, 50, 100
)

conf_enr$computation$block_size <- 3L

conf_fsp$computation$block_size <- 3L

conf_enr$computation$output_dir <- tempfile(
    pattern = "enr_test_"
)

conf_fsp$computation$output_dir <- tempfile(
    pattern = "fsp_test_"
)

prep <- prepare_finite_sample_joint(
    conf_enr,
    conf_fsp
)

meta <- list(

    enr = initialize_simulation(
        conf_enr
    ),

    fsp = initialize_simulation(
        conf_fsp
    )
)

stopifnot(
    validate_joint_metadata(
        meta$enr,
        meta$fsp
    )
)


# -----------------------------------------------------------------------------
# 10. Test individual joint blocks
# -----------------------------------------------------------------------------

objt <- finite_sample_block(
    meta = meta,
    block = 1L,
    prep = prep,
    mode = "both"
)

temp <- finite_sample_block(
    meta = meta,
    block = 1L,
    prep = prep,
    mode = "both"
)

stopifnot(
    identical(
        objt,
        temp
    )
)

for (name in names(objt)) {

    stopifnot(
        validate_block(
            objt = objt[[name]],
            meta = meta[[name]],
            block = 1L
        )
    )
}

cat("Individual joint block tests passed.\n")


# -----------------------------------------------------------------------------
# 11. Test interrupted joint execution
# -----------------------------------------------------------------------------

# Construct all four possible checkpointing cases:
#
# Block 1: ENR completed, FSP missing.
# Block 2: FSP completed, ENR missing.
# Block 3: Both completed.
# Block 4: Both missing.

save_block(
    objt = objt$enr,
    meta = meta$enr
)

temp <- finite_sample_block(
    meta = meta$fsp,
    block = 2L,
    prep = prep$fsp,
    mode = "fsp"
)

save_block(
    objt = temp$fsp,
    meta = meta$fsp
)

temp <- finite_sample_block(
    meta = meta,
    block = 3L,
    prep = prep,
    mode = "both"
)

save_block(
    objt = temp$enr,
    meta = meta$enr
)

save_block(
    objt = temp$fsp,
    meta = meta$fsp
)

stopifnot(
    identical(
        completed_blocks(meta$enr),
        c(1L, 3L)
    ),
    identical(
        completed_blocks(meta$fsp),
        c(2L, 3L)
    )
)

# Record existing blocks to verify that they
# are not overwritten during resumption.

saved <- list(

    enr1 = read_block(meta$enr, 1L),

    fsp2 = read_block(meta$fsp, 2L),

    enr3 = read_block(meta$enr, 3L),

    fsp3 = read_block(meta$fsp, 3L)
)

meta <- finite_sample_simulation_joint(
    conf_enr = conf_enr,
    conf_fsp = conf_fsp,
    compress = FALSE,
    verbose = FALSE
)

stopifnot(

    length(pending_blocks(meta$enr)) == 0L,

    length(pending_blocks(meta$fsp)) == 0L,

    identical(
        read_block(meta$enr, 1L),
        saved$enr1
    ),

    identical(
        read_block(meta$fsp, 2L),
        saved$fsp2
    ),

    identical(
        read_block(meta$enr, 3L),
        saved$enr3
    ),

    identical(
        read_block(meta$fsp, 3L),
        saved$fsp3
    )
)

res <- lapply(
    meta,
    collect_test_results
)

# Calculate uninterrupted joint reference results.

set.seed(conf_enr$simulation$seed)

ref <- list(

    enr = initialize_block(
        size = conf_enr$simulation$size,
        nsta = prep$enr$ntot
    ),

    fsp = initialize_block(
        size = conf_fsp$simulation$size,
        nsta = prep$fsp$ntot
    )
)

for (i in seq_len(nrow(ref$enr))) {

    temp <- finite_sample_replication(
        prep = prep,
        mode = "both"
    )

    ref$enr[i, ] <- temp$enr

    ref$fsp[i, ] <- temp$fsp
}

maxdiff <- c(

    enr = check_equal(
        res$enr,
        ref$enr,
        "Resumed ENR simulation"
    ),

    fsp = check_equal(
        res$fsp,
        ref$fsp,
        "Resumed FSP simulation"
    )
)

cat("Joint checkpointing and resumption tests passed.\n")

cat("Maximum absolute numerical differences:\n")

print(maxdiff)


# -----------------------------------------------------------------------------
# 12. Test block-size invariance
# -----------------------------------------------------------------------------

temp_enr <- conf_enr

temp_fsp <- conf_fsp

temp_enr$computation$block_size <- 5L

temp_fsp$computation$block_size <- 5L

temp_enr$computation$output_dir <- tempfile(
    pattern = "enr_block_test_"
)

temp_fsp$computation$output_dir <- tempfile(
    pattern = "fsp_block_test_"
)

meta_temp <- finite_sample_simulation_joint(
    conf_enr = temp_enr,
    conf_fsp = temp_fsp,
    compress = FALSE,
    verbose = FALSE
)

res_temp <- lapply(
    meta_temp,
    collect_test_results
)

stopifnot(
    identical(
        res_temp,
        ref
    )
)

cat("Joint block-size invariance tests passed.\n")


# -----------------------------------------------------------------------------
# 13. Test independent block execution
# -----------------------------------------------------------------------------

res_temp <- list(

    enr = initialize_block(
        size = conf_enr$simulation$size,
        nsta = prep$enr$ntot
    ),

    fsp = initialize_block(
        size = conf_fsp$simulation$size,
        nsta = prep$fsp$ntot
    )
)

for (j in rev(meta$enr$blocks$block)) {

    objt <- finite_sample_block(
        meta = meta,
        block = j,
        prep = prep,
        mode = "both"
    )

    for (name in names(objt)) {

        indx <- seq(
            objt[[name]]$first,
            objt[[name]]$last
        )

        res_temp[[name]][indx, ] <-
            objt[[name]]$statistics
    }
}

stopifnot(
    identical(
        res_temp,
        ref
    )
)

cat("Independent joint block execution tests passed.\n")


# -----------------------------------------------------------------------------
# 14. Test separate production execution
# -----------------------------------------------------------------------------

single_enr <- conf_enr

single_fsp <- conf_fsp

single_enr$computation$output_dir <- tempfile(
    pattern = "enr_single_test_"
)

single_fsp$computation$output_dir <- tempfile(
    pattern = "fsp_single_test_"
)

meta_enr <- finite_sample_simulation(
    conf = single_enr,
    compress = FALSE,
    verbose = FALSE
)

meta_fsp <- finite_sample_simulation(
    conf = single_fsp,
    compress = FALSE,
    verbose = FALSE
)

maxdiff <- c(

    enr = check_equal(
        collect_test_results(meta_enr),
        ref$enr,
        "Separate ENR simulation"
    ),

    fsp = check_equal(
        collect_test_results(meta_fsp),
        ref$fsp,
        "Separate FSP simulation"
    )
)

cat("Separate production execution tests passed.\n")

cat("Maximum absolute numerical differences:\n")

print(maxdiff)


# -----------------------------------------------------------------------------
# 15. Test repeated execution of completed simulations
# -----------------------------------------------------------------------------

flst <- c(

    list.files(
        conf_enr$computation$output_dir,
        full.names = TRUE
    ),

    list.files(
        conf_fsp$computation$output_dir,
        full.names = TRUE
    )
)

info_before <- file.info(flst)

seed_before <- .Random.seed

meta_temp <- finite_sample_simulation_joint(
    conf_enr = conf_enr,
    conf_fsp = conf_fsp,
    compress = FALSE,
    verbose = FALSE
)

info_after <- file.info(flst)

stopifnot(

    identical(
        meta_temp,
        meta
    ),

    identical(
        info_before$mtime,
        info_after$mtime
    ),

    identical(
        info_before$size,
        info_after$size
    ),

    identical(
        .Random.seed,
        seed_before
    )
)

cat("Completed joint simulation tests passed.\n")


# -----------------------------------------------------------------------------
# 16. Test incompatible joint configurations
# -----------------------------------------------------------------------------

temp <- conf_fsp

temp$simulation$seed <- 43L

check_error(
    prepare_finite_sample_joint(
        conf_enr,
        temp
    ),
    "Different RNG seeds"
)

temp <- conf_fsp

temp$computation$block_size <- 5L

check_error(
    prepare_finite_sample_joint(
        conf_enr,
        temp
    ),
    "Different block sizes"
)

temp <- conf_fsp

temp$design$psi <- c(0, 0.5)

check_error(
    prepare_finite_sample_joint(
        conf_enr,
        temp
    ),
    "Different endogeneity parameters"
)

temp <- conf_fsp

temp$design$macv <- 0.25

check_error(
    prepare_finite_sample_joint(
        conf_enr,
        temp
    ),
    "Different regressor MA coefficients"
)

temp <- conf_fsp

temp$design$bfrc <- c(0.03, 0.1)

check_error(
    prepare_finite_sample_joint(
        conf_enr,
        temp
    ),
    "Unmatched bandwidth fraction"
)

temp <- conf_fsp

temp$design$cval <- c(2.5, 10)

check_error(
    prepare_finite_sample_joint(
        conf_enr,
        temp
    ),
    "Missing FSP null configuration"
)

temp <- conf_fsp

temp$computation$output_dir <-
    conf_enr$computation$output_dir

check_error(
    prepare_finite_sample_joint(
        conf_enr,
        temp
    ),
    "Identical output directories"
)

temp <- meta$fsp

temp$rng$states[[1L]]$rng_start[10L] <-
    temp$rng$states[[1L]]$rng_start[10L] + 1L

check_error(
    validate_joint_metadata(
        meta$enr,
        temp
    ),
    "Incompatible stored RNG states"
)

cat("Incompatible joint configuration tests passed.\n")


# -----------------------------------------------------------------------------
# 17. Clean up
# -----------------------------------------------------------------------------

unlink(
    c(
        conf_enr$computation$output_dir,
        conf_fsp$computation$output_dir,
        temp_enr$computation$output_dir,
        temp_fsp$computation$output_dir,
        single_enr$computation$output_dir,
        single_fsp$computation$output_dir
    ),
    recursive = TRUE
)

cat("\nAll finite sample simulation tests passed.\n")
