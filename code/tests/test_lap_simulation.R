# Numerical and structural verification of the
# local asymptotic power simulation engine.
#
# Run from the repository root.


source("code/config/lap_config.R")
source("code/config/cv_config.R")

source("code/R/kernel_matrix.R")
source("code/R/long_run_variance.R")
source("code/R/po_statistics.R")
source("code/R/asymptotic_dgp.R")
source("code/R/simulation_utils.R")
source("code/R/cv_simulation.R")
source("code/R/lap_simulation.R")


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


# Read and combine the numerical results of a
# completed simulation.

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
# 2. Reference implementation
# -----------------------------------------------------------------------------

# Reproduce the original lap_simu.R calculations.
#
# Retain the original loop ordering, explicit
# local-to-unity recursion, separate residualization
# and direct autocovariance calculations.

lap_replication_reference <- function(conf, grid) {

    lgth <- conf$simulation$lgth

    dsgn <- conf$design

    xmax <- max(dsgn$xnum)

    dmax <- max(dsgn$dnum)

    # Original deterministic regressors.

    idxa <- rep(
        seq_len(lgth),
        dmax
    )

    idxb <- rep(
        seq_len(dmax) - 1L,
        each = lgth
    )

    dvls <- matrix(
        idxa^idxb,
        lgth
    )

    # Original Gaussian innovations.

    init <- matrix(
        rnorm(lgth * (xmax + 1L)),
        lgth,
        xmax + 1L
    )

    xcsm <- apply(
        init[, -1L, drop = FALSE],
        2L,
        cumsum
    )

    csmx <- matrix(
        apply(
            init[, -1L, drop = FALSE],
            1L,
            cumsum
        ),
        nrow = xmax,
        ncol = lgth
    )

    res <- rep(
        NA_real_,
        nrow(grid)
    )

    # Retain the original loop ordering.

    for (rho2 in dsgn$rho2) {

        for (xnum in dsgn$xnum) {

            corr <- sqrt(
                rho2 / (1 - rho2)
            ) / sqrt(xnum)

            wvls <- init[, 1L] +
                corr * csmx[xnum, ]

            xvls <- xcsm[
                , seq_len(xnum),
                drop = FALSE
            ]

            for (cval in dsgn$cval) {

                # Original explicit recursion.

                yvls <- wvls

                for (r in seq_len(lgth - 1L)) {

                    yvls[r + 1L] <-
                        (1 - cval / lgth) * yvls[r] +
                        wvls[r + 1L]
                }

                for (dnum in dsgn$dnum) {

                    # Original regression residualization.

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

                    rsds <- qr.resid(
                        qr(xdet),
                        ydet
                    )

                    # Original autoregressive coefficient
                    # and residual calculations.

                    regd <- rsds[-1L]

                    regr <- rsds[-lgth]

                    ssrr <- sum(regr^2)

                    coef <- sum(regr * regd) / ssrr

                    rsdo <- regd - coef * regr

                    svro <- sum(rsdo^2) / lgth

                    tsta <- (coef - 1) /
                        sqrt(svro / ssrr)

                    # Modified residual construction.

                    cffm <- coef +
                        svro / (2 * ssrr / lgth)

                    rsdm <- regd - cffm * regr

                    svrm <- sum(rsdm^2) / lgth

                    # Direct autocovariance calculations.

                    fnsh <- lgth - 1L

                    acvm <- numeric(fnsh - 1L)

                    for (h in seq_len(fnsh - 1L)) {

                        acvm[h] <- sum(
                            rsdm[seq_len(fnsh - h)] *
                                rsdm[(h + 1L):fnsh]
                        )
                    }

                    acvm <- acvm / lgth

                    # Identify the corresponding DGP
                    # configuration independently of
                    # the computational loop ordering.

                    indx <- which(
                        grid$xnum == xnum &
                            grid$dnum == dnum &
                            grid$rho2 == rho2 &
                            grid$cval == cval
                    )

                    # Modified fixed-b statistics.

                    for (krnl in dsgn$krnl) {

                        for (bfrc in dsgn$bfrc) {

                            band <- bfrc * lgth

                            wght <- lrvar::lrwghts(
                                lgth = fnsh,
                                bwdh = band,
                                krnl = krnl
                            )

                            hvrm <- sum(
                                wght *
                                    acvm[seq_along(wght)]
                            )

                            lvrm <- svrm + 2 * hvrm

                            adjm <- (lvrm - svro) / 2

                            zcfm <-
                                lgth * (coef - 1) -
                                adjm / (ssrr / lgth^2)

                            ztsm <-
                                sqrt(svro / lvrm) * tsta -
                                adjm / sqrt(
                                    lvrm * ssrr / lgth^2
                                )

                            jndx <- indx[
                                which(
                                    grid$type[indx] ==
                                        "modified" &
                                    grid$stat[indx] ==
                                        "zcfm" &
                                    grid$krnl[indx] ==
                                        krnl &
                                    grid$bfrc[indx] ==
                                        bfrc
                                )
                            ]

                            stopifnot(
                                length(jndx) == 1L
                            )

                            res[jndx] <- zcfm

                            jndx <- indx[
                                which(
                                    grid$type[indx] ==
                                        "modified" &
                                    grid$stat[indx] ==
                                        "ztsm" &
                                    grid$krnl[indx] ==
                                        krnl &
                                    grid$bfrc[indx] ==
                                        bfrc
                                )
                            ]

                            stopifnot(
                                length(jndx) == 1L
                            )

                            res[jndx] <- ztsm
                        }
                    }

                    # Conventional DF-type statistics.

                    if (dsgn$df) {

                        jndx <- indx[
                            which(
                                grid$type[indx] == "df" &
                                    grid$stat[indx] == "zcf"
                            )
                        ]

                        stopifnot(
                            length(jndx) == 1L
                        )

                        res[jndx] <- lgth * (coef - 1)

                        jndx <- indx[
                            which(
                                grid$type[indx] == "df" &
                                    grid$stat[indx] == "zts"
                            )
                        ]

                        stopifnot(
                            length(jndx) == 1L
                        )

                        res[jndx] <- tsta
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
# 3. Test preparation of the LAP simulation
# -----------------------------------------------------------------------------

prep <- prepare_lap(lap_config)

grid <- simulation_grid(lap_config)

stopifnot(
    prep$lgth == 1000L,
    prep$xmax == 4L,
    prep$ndsg == 656L,
    prep$nsta == 18L,
    prep$ntot == 11808L,
    nrow(prep$wght) == 999L,
    ncol(prep$wght) == 8L,
    identical(
        dim(prep$cols),
        c(18L, 4L, 2L, 2L, 41L)
    ),
    identical(
        sort(as.vector(prep$cols)),
        seq_len(nrow(grid))
    )
)

# Verify the parameter labels associated with every
# set of output column indices.

for (xidx in seq_along(prep$xnum)) {

    for (didx in seq_along(prep$dnum)) {

        for (ridx in seq_along(prep$rho2)) {

            for (cidx in seq_along(prep$cval)) {

                indx <- prep$cols[
                    , xidx, didx, ridx, cidx
                ]

                stopifnot(
                    all(
                        grid$xnum[indx] ==
                            prep$xnum[xidx]
                    ),
                    all(
                        grid$dnum[indx] ==
                            prep$dnum[didx]
                    ),
                    all(
                        grid$rho2[indx] ==
                            prep$rho2[ridx]
                    ),
                    all(
                        grid$cval[indx] ==
                            prep$cval[cidx]
                    ),
                    identical(
                        grid$statistic[indx],
                        prep$sgrid$statistic
                    )
                )
            }
        }
    }
}

cat("LAP preparation and column ordering tests passed.\n")


# -----------------------------------------------------------------------------
# 4. Compare with the original LAP calculations
# -----------------------------------------------------------------------------

# Retain the complete original design and
# approximation sample size.

RNGkind(
    kind = "Mersenne-Twister",
    normal.kind = "Inversion",
    sample.kind = "Rejection"
)

set.seed(42)

size <- 3L

maxdiff <- c(
    df = 0,
    modified = 0
)

for (i in seq_len(size)) {

    seed_before <- .Random.seed

    res <- lap_replication(prep)

    seed_after <- .Random.seed

    restore_rng_state(seed_before)

    ref <- lap_replication_reference(
        conf = lap_config,
        grid = grid
    )

    stopifnot(
        identical(
            .Random.seed,
            seed_after
        ),
        length(res) == nrow(grid),
        all(is.finite(res))
    )

    for (type in names(maxdiff)) {

        indx <- which(
            grid$type == type
        )

        maxdiff[type] <- max(
            maxdiff[type],
            check_equal(
                res[indx],
                ref[indx],
                paste(
                    "LAP replication",
                    i,
                    type
                )
            )
        )
    }
}

cat("Original LAP calculation tests passed.\n")

cat("\nMaximum absolute numerical differences:\n")

print(maxdiff)


# -----------------------------------------------------------------------------
# 5. Compare matrix and separate residualization
# -----------------------------------------------------------------------------

set.seed(42)

objt <- asymptotic_innovations(
    lgth = prep$lgth,
    xmax = prep$xmax
)

maxdiff <- 0

for (xnum in prep$xnum) {

    xvls <- objt$xvls[
        , seq_len(xnum),
        drop = FALSE
    ]

    yvls <- matrix(
        NA_real_,
        nrow = prep$lgth,
        ncol = length(prep$rho2) *
            length(prep$cval)
    )

    j <- 0L

    for (rho2 in prep$rho2) {

        wvls <- asymptotic_errors(
            objt = objt,
            xnum = xnum,
            rho2 = rho2
        )

        for (cval in prep$cval) {

            j <- j + 1L

            yvls[, j] <- local_to_unity_response(
                wvls = wvls,
                cval = cval
            )
        }
    }

    for (dnum in prep$dnum) {

        regr <- prepare_regression(
            lgth = prep$lgth,
            xvls = xvls,
            qrdv = prep$qrdv[[as.character(dnum)]]
        )

        res <- regression_residuals(
            yvls = yvls,
            regr = regr
        )

        ref <- vapply(
            seq_len(ncol(yvls)),
            function(j) {

                regression_residuals(
                    yvls = yvls[, j],
                    regr = regr
                )
            },
            numeric(prep$lgth)
        )

        maxdiff <- max(
            maxdiff,
            check_equal(
                res,
                ref,
                paste(
                    "Matrix residualization",
                    xnum,
                    dnum
                )
            )
        )
    }
}

cat("LAP matrix residualization tests passed.\n")

cat("Maximum absolute residual difference:\n")

print(maxdiff)


# -----------------------------------------------------------------------------
# 6. Test CV and LAP null equivalence
# -----------------------------------------------------------------------------

# Conditional on identical Gaussian innovations,
# the CV and LAP statistics must agree when
# rho2 = 0 and cval = 0.
#
# Align the number of generated Gaussian innovations
# and the common regression and kernel configurations.

conf_cv <- cv_config

conf_cv$simulation$lgth <-
    lap_config$simulation$lgth

conf_cv$design$xnum <-
    lap_config$design$xnum

conf_cv$design$dnum <-
    lap_config$design$dnum

conf_cv$design$krnl <-
    lap_config$design$krnl

conf_cv$design$bfrc <-
    lap_config$design$bfrc

conf_lap <- lap_config

conf_lap$design$rho2 <- 0

conf_lap$design$cval <- 0

prep_cv <- prepare_cv(conf_cv)

prep_lap <- prepare_lap(conf_lap)

grid_cv <- simulation_grid(conf_cv)

grid_lap <- simulation_grid(conf_lap)

stopifnot(
    identical(
        grid_cv,
        grid_lap
    )
)

set.seed(42)

maxdiff <- c(
    df = 0,
    modified = 0
)

for (i in seq_len(10L)) {

    seed_before <- .Random.seed

    res_cv <- cv_replication(prep_cv)

    seed_after <- .Random.seed

    restore_rng_state(seed_before)

    res_lap <- lap_replication(prep_lap)

    stopifnot(
        identical(
            .Random.seed,
            seed_after
        )
    )

    for (type in names(maxdiff)) {

        indx <- which(
            grid_cv$type == type
        )

        maxdiff[type] <- max(
            maxdiff[type],
            check_equal(
                res_lap[indx],
                res_cv[indx],
                paste(
                    "CV and LAP null equivalence",
                    i,
                    type
                )
            )
        )
    }
}

cat("CV and LAP null equivalence tests passed.\n")

cat("Maximum absolute numerical differences:\n")

print(maxdiff)


# -----------------------------------------------------------------------------
# 7. Prepare a reduced configuration
# -----------------------------------------------------------------------------

conf <- lap_config

conf$simulation$size <- 11L

conf$simulation$lgth <- 100L

conf$design$xnum <- 1:3

conf$design$cval <- c(
    0, 2.5, 10, 25, 50, 100
)

conf$computation$block_size <- 3L

conf$computation$output_dir <- tempfile(
    pattern = "lap_test_"
)

prep <- prepare_lap(conf)

meta <- initialize_simulation(conf)


# -----------------------------------------------------------------------------
# 8. Test calculation of individual blocks
# -----------------------------------------------------------------------------

objt <- lap_block(
    meta = meta,
    block = 1L,
    prep = prep
)

stopifnot(
    validate_block(
        objt = objt,
        meta = meta,
        block = 1L
    ),
    nrow(objt$statistics) == 3L,
    ncol(objt$statistics) == prep$ntot
)

temp <- lap_block(
    meta = meta,
    block = 1L,
    prep = prep
)

stopifnot(
    identical(
        objt,
        temp
    )
)

cat("Individual LAP block tests passed.\n")


# -----------------------------------------------------------------------------
# 9. Test interrupted simulation resumption
# -----------------------------------------------------------------------------

save_block(
    objt = objt,
    meta = meta
)

stopifnot(
    identical(
        completed_blocks(meta),
        1L
    )
)

meta <- lap_simulation(
    conf = conf,
    compress = FALSE,
    verbose = FALSE
)

stopifnot(
    length(pending_blocks(meta)) == 0L,
    identical(
        read_block(meta, 1L),
        objt
    )
)

res <- collect_test_results(meta)

# Uninterrupted sequential reference execution.

set.seed(conf$simulation$seed)

ref <- initialize_block(
    size = conf$simulation$size,
    nsta = prep$ntot
)

for (i in seq_len(nrow(ref))) {

    ref[i, ] <- lap_replication(prep)
}

stopifnot(
    identical(
        res,
        ref
    )
)

cat("LAP checkpointing and resumption tests passed.\n")


# -----------------------------------------------------------------------------
# 10. Test block-size invariance
# -----------------------------------------------------------------------------

temp <- conf

temp$computation$block_size <- 5L

temp$computation$output_dir <- tempfile(
    pattern = "lap_block_test_"
)

meta_temp <- lap_simulation(
    conf = temp,
    compress = FALSE,
    verbose = FALSE
)

res_temp <- collect_test_results(
    meta_temp
)

stopifnot(
    identical(
        res_temp,
        ref
    )
)

cat("LAP block-size invariance tests passed.\n")


# -----------------------------------------------------------------------------
# 11. Test independent block execution
# -----------------------------------------------------------------------------

res_temp <- initialize_block(
    size = conf$simulation$size,
    nsta = prep$ntot
)

for (j in rev(meta$blocks$block)) {

    objt <- lap_block(
        meta = meta,
        block = j,
        prep = prep
    )

    indx <- seq(
        objt$first,
        objt$last
    )

    res_temp[indx, ] <- objt$statistics
}

stopifnot(
    identical(
        res_temp,
        ref
    )
)

cat("Independent LAP block execution tests passed.\n")


# -----------------------------------------------------------------------------
# 12. Test repeated execution of a completed simulation
# -----------------------------------------------------------------------------

flst <- list.files(
    conf$computation$output_dir,
    full.names = TRUE
)

info_before <- file.info(flst)

seed_before <- .Random.seed

meta_temp <- lap_simulation(
    conf = conf,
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

cat("Completed LAP simulation tests passed.\n")


# -----------------------------------------------------------------------------
# 13. Clean up
# -----------------------------------------------------------------------------

unlink(
    conf$computation$output_dir,
    recursive = TRUE
)

unlink(
    temp$computation$output_dir,
    recursive = TRUE
)

cat("\nAll local asymptotic power simulation tests passed.\n")
