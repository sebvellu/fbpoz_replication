# Numerical and structural verification of the
# critical value simulation engine.
#
# Run from the repository root.


source("code/config/cv_config.R")

source("code/R/kernel_matrix.R")
source("code/R/long_run_variance.R")
source("code/R/po_statistics.R")
source("code/R/asymptotic_dgp.R")
source("code/R/simulation_utils.R")
source("code/R/cv_simulation.R")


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


# -----------------------------------------------------------------------------
# 2. Reference implementation
# -----------------------------------------------------------------------------

# Reproduce the calculations of the original cv_simu.R.
#
# The original loop ordering and direct autocovariance
# calculations are retained.
#
# Instead of writing individual statistics to text files,
# insert them into the corresponding output columns.

cv_replication_reference <- function(conf, grid) {

    lgth <- conf$simulation$lgth

    dsgn <- conf$design

    xmax <- max(dsgn$xnum)

    dmax <- max(dsgn$dnum)

    # Original deterministic regressors.

    dvls <- NULL

    if (dmax > 0L) {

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
    }

    # Original Gaussian random walk construction.

    init <- matrix(
        rnorm(lgth * (xmax + 1L)),
        lgth,
        xmax + 1L
    )

    init <- apply(
        init,
        2L,
        cumsum
    )

    yvls <- init[, 1L]

    res <- rep(
        NA_real_,
        nrow(grid)
    )

    for (xnum in dsgn$xnum) {

        if (xnum > 0L) {

            xvls <- init[
                , 2L:(xnum + 1L),
                drop = FALSE
            ]
        }

        for (dnum in dsgn$dnum) {

            # Original regression residualization.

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

                if (xnum > 0L) {

                    xdet <- qr.resid(
                        qrdv,
                        xvls
                    )

                    rsds <- qr.resid(
                        qr(xdet),
                        ydet
                    )

                } else {

                    rsds <- ydet
                }

            } else {

                if (xnum > 0L) {

                    rsds <- qr.resid(
                        qr(xvls),
                        yvls
                    )

                } else {

                    rsds <- yvls
                }
            }

            # Original autoregressive coefficient
            # and residual calculations.

            regd <- rsds[-1L]

            regr <- rsds[-lgth]

            ssrr <- sum(regr^2)

            coef <- sum(regr * regd) / ssrr

            rsdo <- regd - coef * regr

            svro <- sum(rsdo^2) / lgth

            tsta <- (coef - 1) / sqrt(svro / ssrr)

            # Modified autoregressive coefficient
            # and residuals.

            cffm <- coef + svro / (2 * ssrr / lgth)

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

            # Identify the output columns corresponding
            # to the current regression specification.

            indx <- which(
                grid$xnum == xnum &
                    grid$dnum == dnum
            )

            # Calculate the modified fixed-b statistics.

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
                            grid$type[indx] == "modified" &
                                grid$stat[indx] == "zcfm" &
                                grid$krnl[indx] == krnl &
                                grid$bfrc[indx] == bfrc
                        )
                    ]

                    stopifnot(length(jndx) == 1L)

                    res[jndx] <- zcfm

                    jndx <- indx[
                        which(
                            grid$type[indx] == "modified" &
                                grid$stat[indx] == "ztsm" &
                                grid$krnl[indx] == krnl &
                                grid$bfrc[indx] == bfrc
                        )
                    ]

                    stopifnot(length(jndx) == 1L)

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

                stopifnot(length(jndx) == 1L)

                res[jndx] <- lgth * (coef - 1)

                jndx <- indx[
                    which(
                        grid$type[indx] == "df" &
                            grid$stat[indx] == "zts"
                    )
                ]

                stopifnot(length(jndx) == 1L)

                res[jndx] <- tsta
            }
        }
    }

    stopifnot(
        all(is.finite(res))
    )

    return(res)
}


# -----------------------------------------------------------------------------
# 3. Test preparation of the CV simulation
# -----------------------------------------------------------------------------

prep <- prepare_cv(cv_config)

grid <- simulation_grid(cv_config)

stopifnot(
    prep$lgth == 1000L,
    prep$xmax == 5L,
    prep$ndsg == 18L,
    prep$nsta == 502L,
    prep$ntot == 9036L,
    nrow(prep$wght) == 999L,
    ncol(prep$wght) == 250L,
    nrow(prep$cols) == 502L,
    ncol(prep$cols) == 18L,
    identical(
        as.vector(prep$cols),
        seq_len(nrow(grid))
    )
)

cat("CV preparation tests passed.\n")


# -----------------------------------------------------------------------------
# 4. Compare with the original CV calculations
# -----------------------------------------------------------------------------

# Use the complete original parameter grid and
# approximation sample size.

RNGkind(
    kind = "Mersenne-Twister",
    normal.kind = "Inversion",
    sample.kind = "Rejection"
)

set.seed(42)

size <- 5L

maxdiff <- c(
    df = 0,
    modified = 0
)

for (i in seq_len(size)) {

    seed_before <- .Random.seed

    res <- cv_replication(prep)

    seed_after <- .Random.seed

    # Restore the initial RNG state and calculate
    # the reference statistics.

    restore_rng_state(seed_before)

    ref <- cv_replication_reference(
        conf = cv_config,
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
                    "CV replication",
                    i,
                    type
                )
            )
        )
    }
}

cat("Original CV calculation tests passed.\n")

cat("\nMaximum absolute numerical differences:\n")

print(maxdiff)


# -----------------------------------------------------------------------------
# 5. Prepare a reduced configuration
# -----------------------------------------------------------------------------

# Use a reduced configuration for testing the
# blockwise execution and storage infrastructure.

conf <- cv_config

conf$simulation$size <- 11L

conf$simulation$lgth <- 100L

conf$design$xnum <- 0:3

conf$design$dnum <- 0:2

conf$design$krnl <- c("ba", "pa", "qs")

conf$design$bfrc <- c(0.02, 0.1, 0.5, 1)

conf$computation$block_size <- 3L

conf$computation$output_dir <- tempfile(
    pattern = "cv_test_"
)

prep <- prepare_cv(conf)

meta <- initialize_simulation(conf)


# -----------------------------------------------------------------------------
# 6. Test calculation of individual blocks
# -----------------------------------------------------------------------------

objt <- cv_block(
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

# Calculate the same block again.

temp <- cv_block(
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

cat("Individual CV block tests passed.\n")


# -----------------------------------------------------------------------------
# 7. Test interrupted simulation resumption
# -----------------------------------------------------------------------------

# Save only the first block.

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

# Resume the simulation.

meta <- cv_simulation(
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

# Combine the completed blocks.

res <- do.call(
    rbind,
    lapply(
        meta$blocks$block,
        function(j) {

            read_block(meta, j)$statistics
        }
    )
)

# Calculate the reference results using uninterrupted
# sequential execution.

set.seed(conf$simulation$seed)

ref <- initialize_block(
    size = conf$simulation$size,
    nsta = prep$ntot
)

for (i in seq_len(nrow(ref))) {

    ref[i, ] <- cv_replication(prep)
}

stopifnot(
    identical(
        res,
        ref
    )
)

cat("CV checkpointing and resumption tests passed.\n")


# -----------------------------------------------------------------------------
# 8. Test block-size invariance
# -----------------------------------------------------------------------------

# Use the same statistical design but a different
# replication partition and output directory.

temp <- conf

temp$computation$block_size <- 5L

temp$computation$output_dir <- tempfile(
    pattern = "cv_block_test_"
)

meta_temp <- cv_simulation(
    conf = temp,
    compress = FALSE,
    verbose = FALSE
)

res_temp <- do.call(
    rbind,
    lapply(
        meta_temp$blocks$block,
        function(j) {

            read_block(
                meta_temp,
                j
            )$statistics
        }
    )
)

stopifnot(
    identical(
        res_temp,
        ref
    )
)

cat("CV block-size invariance tests passed.\n")


# -----------------------------------------------------------------------------
# 9. Test independent block execution
# -----------------------------------------------------------------------------

# Calculate the blocks in reverse order.

res_temp <- initialize_block(
    size = conf$simulation$size,
    nsta = prep$ntot
)

for (j in rev(meta$blocks$block)) {

    objt <- cv_block(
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

cat("Independent CV block execution tests passed.\n")


# -----------------------------------------------------------------------------
# 10. Test repeated execution of a completed simulation
# -----------------------------------------------------------------------------

flst <- list.files(
    conf$computation$output_dir,
    full.names = TRUE
)

info_before <- file.info(flst)

seed_before <- .Random.seed

meta_temp <- cv_simulation(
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

cat("Completed CV simulation tests passed.\n")


# -----------------------------------------------------------------------------
# 11. Clean up
# -----------------------------------------------------------------------------

unlink(
    conf$computation$output_dir,
    recursive = TRUE
)

unlink(
    temp$computation$output_dir,
    recursive = TRUE
)

cat("\nAll critical value simulation tests passed.\n")
