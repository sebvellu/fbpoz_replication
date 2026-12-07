# Numerical verification of the data-generating processes
# for the empirical null rejection and finite sample
# power simulations.
#
# Run from the repository root.

source("code/R/kernel_matrix.R")
source("code/R/long_run_variance.R")
source("code/R/po_statistics.R")
source("code/R/asymptotic_dgp.R")
source("code/R/finite_sample_dgp.R")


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

    invisible(TRUE)
}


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
# 2. Reference implementations
# -----------------------------------------------------------------------------

# Gaussian innovations and integrated regressors from
# the original ENR and FSP simulation scripts.

finite_sample_innovations_reference <- function(
    lgth, xnum = 2L
) {

    init <- matrix(
        rnorm(lgth * (xnum + 1L)),
        lgth,
        xnum + 1L
    )

    vvls <- init[, -1L, drop = FALSE]

    csmx <- rowSums(vvls)

    vvls <- vvls + 0.5 * rbind(
        0,
        vvls[-lgth, , drop = FALSE]
    )

    xvls <- apply(vvls, 2L, cumsum)

    return(list(
        init = init,
        csmx = csmx,
        vvls = vvls,
        xvls = xvls
    ))
}


# ARMA process from the original simulation scripts.

finite_sample_arma_reference <- function(
    objt, psi, arcf, macf
) {

    init <- objt$init

    csmx <- objt$csmx

    lgth <- nrow(init)

    wvls <- numeric(lgth)

    wvls[1L] <- init[1L, 1L] + psi * csmx[1L]

    for (r in seq_len(lgth - 1L)) {

        temp <- init[r + 1L, 1L] +
            psi * csmx[r + 1L]

        temp <- temp +
            macf * (init[r, 1L] + psi * csmx[r])

        wvls[r + 1L] <- arcf * wvls[r] + temp
    }

    return(wvls)
}


# Explicit recursion from the original FSP simulation.

finite_sample_response_reference <- function(
    wvls, cval
) {

    lgth <- length(wvls)

    yvls <- wvls

    for (r in seq_len(lgth - 1L)) {

        yvls[r + 1L] <-
            (1 - cval / lgth) * yvls[r] +
            wvls[r + 1L]
    }

    return(yvls)
}


# Deterministic regressors from the original scripts.

deterministic_regressors_reference <- function(
    lgth, dmax
) {

    idxa <- rep(seq_len(lgth), dmax)

    idxb <- rep(
        seq_len(dmax) - 1L,
        each = lgth
    )

    return(matrix(idxa^idxb, lgth))
}


# OLS residualization from the original scripts.

po_residuals_reference <- function(
    yvls, xvls, dvls
) {

    qrdv <- qr(dvls)

    ydet <- qr.resid(qrdv, yvls)

    xdet <- qr.resid(qrdv, xvls)

    rsds <- qr.resid(qr(xdet), ydet)

    return(rsds)
}


# Original and modified PO statistics from the
# original ENR and FSP simulation scripts.

po_statistics_reference <- function(rsds, grid) {

    lgth <- length(rsds)

    regd <- rsds[-1L]

    regr <- rsds[-lgth]

    ssrr <- sum(regr^2)

    coef <- sum(regr * regd) / ssrr

    # Original autoregressive residuals.

    rsdo <- regd - coef * regr

    svro <- sum(rsdo^2) / lgth

    tsta <- (coef - 1) / sqrt(svro / ssrr)

    # Modified autoregressive residuals.

    cffm <- coef + svro / (2 * ssrr / lgth)

    rsdm <- regd - cffm * regr

    svrm <- sum(rsdm^2) / lgth

    # Direct calculation of autocovariances.

    fnsh <- lgth - 1L

    acvm <- numeric(fnsh - 1L)

    acvo <- numeric(fnsh - 1L)

    for (h in seq_len(fnsh - 1L)) {

        acvm[h] <- sum(
            rsdm[seq_len(fnsh - h)] *
            rsdm[(h + 1L):fnsh]
        )

        acvo[h] <- sum(
            rsdo[seq_len(fnsh - h)] *
            rsdo[(h + 1L):fnsh]
        )
    }

    acvm <- acvm / lgth

    acvo <- acvo / lgth

    # Allocate result matrices.

    original <- matrix(
        NA_real_,
        nrow = nrow(grid),
        ncol = 2L,
        dimnames = list(NULL, c("zcf", "zts"))
    )

    modified <- matrix(
        NA_real_,
        nrow = nrow(grid),
        ncol = 2L,
        dimnames = list(NULL, c("zcfm", "ztsm"))
    )

    # Calculate statistics for each kernel and bandwidth.

    for (j in seq_len(nrow(grid))) {

        wght <- lrvar::lrwghts(
            lgth = fnsh,
            bwdh = grid$bwdh[j],
            krnl = grid$krnl[j]
        )

        hvrm <- sum(wght * acvm[seq_along(wght)])

        hvro <- sum(wght * acvo[seq_along(wght)])

        lvrm <- svrm + 2 * hvrm

        lvro <- svro + 2 * hvro

        adjm <- (lvrm - svro) / 2

        adjo <- (lvro - svro) / 2

        # Original PO statistics.

        original[j, "zcf"] <-
            lgth * (coef - 1) -
            adjo / (ssrr / lgth^2)

        original[j, "zts"] <-
            sqrt(svro / lvro) * tsta -
            adjo / sqrt(lvro * ssrr / lgth^2)

        # Modified PO statistics.

        modified[j, "zcfm"] <-
            lgth * (coef - 1) -
            adjm / (ssrr / lgth^2)

        modified[j, "ztsm"] <-
            sqrt(svro / lvrm) * tsta -
            adjm / sqrt(lvrm * ssrr / lgth^2)
    }

    return(list(
        df = c(
            zcf = lgth * (coef - 1),
            zts = tsta
        ),
        original = original,
        modified = modified
    ))
}


# -----------------------------------------------------------------------------
# 3. Test settings
# -----------------------------------------------------------------------------

tol <- 1e-10

lgth <- c(50L, 100L, 500L, 1000L)

xnum <- c(1L, 2L, 4L, 5L)

psi <- c(0, 0.9)

arcf <- c(-0.4, 0, 0.4)

macf <- c(-0.4, 0, 0.4)

cval <- c(0, 2.5, 10, 25, 50, 100)


# -----------------------------------------------------------------------------
# 4. Test Gaussian innovations and integrated regressors
# -----------------------------------------------------------------------------

for (T in lgth) {

    for (n in xnum) {

        # New implementation.

        set.seed(42)

        objt <- finite_sample_innovations(
            lgth = T,
            xnum = n,
            macv = 0.5
        )

        seed_new <- .Random.seed

        # Original implementation.

        set.seed(42)

        ref <- finite_sample_innovations_reference(
            lgth = T,
            xnum = n
        )

        seed_ref <- .Random.seed

        # Exact equality of Gaussian innovations
        # and random number generator states.

        stopifnot(
            identical(objt$init, ref$init),
            identical(seed_new, seed_ref)
        )

        # Compare remaining quantities.

        for (item in c("csmx", "vvls", "xvls")) {

            check_equal(
                objt[[item]],
                ref[[item]],
                sprintf(
                    "Innovations: T=%d, n=%d, item=%s",
                    T, n, item
                ),
                tol
            )
        }

        # Verify the zero initial condition.

        check_equal(
            objt$vvls[1L, ],
            objt$init[1L, -1L],
            "Initial regressor innovations",
            tol
        )

        # Verify the defining MA(1) recursion.

        check_equal(
            objt$vvls[-1L, , drop = FALSE],
            objt$init[-1L, -1L, drop = FALSE] +
                0.5 * objt$init[-T, -1L, drop = FALSE],
            "MA(1) regressor innovations",
            tol
        )

        # Verify the defining integrated recursion.

        check_equal(
            objt$xvls[-1L, , drop = FALSE] -
                objt$xvls[-T, , drop = FALSE],
            objt$vvls[-1L, , drop = FALSE],
            "Integrated regressor recursion",
            tol
        )
    }
}

cat("Gaussian innovation and integrated regressor tests passed.\n")


# -----------------------------------------------------------------------------
# 5. Test configurable regressor MA coefficient
# -----------------------------------------------------------------------------

set.seed(42)

T <- 500L

n <- 2L

for (m in c(-0.5, 0, 0.5, 1)) {

    objt <- finite_sample_innovations(
        lgth = T,
        xnum = n,
        macv = m
    )

    vref <- objt$init[, -1L, drop = FALSE]

    for (t in 2:T) {

        vref[t, ] <- objt$init[t, -1L] +
            m * objt$init[t - 1L, -1L]
    }

    xref <- apply(vref, 2L, cumsum)

    check_equal(
        objt$vvls,
        vref,
        sprintf("Regressor MA coefficient: macv=%g", m),
        tol
    )

    check_equal(
        objt$xvls,
        xref,
        sprintf("Integrated regressors: macv=%g", m),
        tol
    )
}

cat("Configurable regressor MA coefficient tests passed.\n")


# -----------------------------------------------------------------------------
# 6. Test innovations of the ARMA process
# -----------------------------------------------------------------------------

set.seed(42)

for (T in lgth) {

    for (n in xnum) {

        objt <- finite_sample_innovations(T, n)

        for (p in c(-0.9, 0, 0.5, 0.9)) {

            res <- finite_sample_errors(
                objt = objt,
                psi = p
            )

            ref <- objt$init[, 1L] +
                p * rowSums(
                    objt$init[, -1L, drop = FALSE]
                )

            check_equal(
                res,
                ref,
                sprintf(
                    "ARMA innovations: T=%d, n=%d, psi=%g",
                    T, n, p
                ),
                tol
            )

            if (p == 0) {

                stopifnot(
                    identical(res, objt$init[, 1L])
                )
            }
        }
    }
}

cat("ARMA innovation tests passed.\n")


# -----------------------------------------------------------------------------
# 7. Test ARMA processes
# -----------------------------------------------------------------------------

set.seed(42)

maxdiff_arma <- 0

for (T in lgth) {

    objt <- finite_sample_innovations(T, 2L)

    for (p in psi) {

        evls <- finite_sample_errors(objt, p)

        for (a in arcf) {

            for (m in macf) {

                res <- finite_sample_arma(
                    evls = evls,
                    arcf = a,
                    macf = m
                )

                ref <- finite_sample_arma_reference(
                    objt = objt,
                    psi = p,
                    arcf = a,
                    macf = m
                )

                label <- sprintf(
                    paste0(
                        "ARMA process: T=%d, psi=%g, ",
                        "arcf=%g, macf=%g"
                    ),
                    T, p, a, m
                )

                check_equal(res, ref, label, tol)

                maxdiff_arma <- max(
                    maxdiff_arma,
                    max(abs(res - ref))
                )

                # Verify the initial condition.

                check_equal(
                    res[1L],
                    evls[1L],
                    paste(label, "initial condition"),
                    tol
                )

                # Verify the defining recursion.

                check_equal(
                    res[-1L] - a * res[-T],
                    evls[-1L] + m * evls[-T],
                    paste(label, "defining recursion"),
                    tol
                )
            }
        }
    }
}

cat("ARMA process tests passed.\n")


# -----------------------------------------------------------------------------
# 8. Test integrated and near-integrated responses
# -----------------------------------------------------------------------------

set.seed(42)

maxdiff_response <- 0

for (T in lgth) {

    objt <- finite_sample_innovations(T, 2L)

    for (p in psi) {

        evls <- finite_sample_errors(objt, p)

        for (a in arcf) {

            for (m in macf) {

                wvls <- finite_sample_arma(
                    evls,
                    arcf = a,
                    macf = m
                )

                wref <- finite_sample_arma_reference(
                    objt,
                    psi = p,
                    arcf = a,
                    macf = m
                )

                for (c in cval) {

                    res <- local_to_unity_response(
                        wvls,
                        cval = c
                    )

                    ref <- finite_sample_response_reference(
                        wref,
                        cval = c
                    )

                    label <- sprintf(
                        paste0(
                            "Response: T=%d, psi=%g, ",
                            "arcf=%g, macf=%g, c=%g"
                        ),
                        T, p, a, m, c
                    )

                    check_equal(res, ref, label, tol)

                    maxdiff_response <- max(
                        maxdiff_response,
                        max(abs(res - ref))
                    )

                    # Verify the initial condition.

                    check_equal(
                        res[1L],
                        wvls[1L],
                        paste(label, "initial condition"),
                        tol
                    )

                    # Verify the defining recursion.

                    alfa <- 1 - c / T

                    check_equal(
                        res[-1L] - alfa * res[-T],
                        wvls[-1L],
                        paste(label, "defining recursion"),
                        tol
                    )

                    # Original ENR construction.

                    if (c == 0) {

                        check_equal(
                            res,
                            cumsum(wref),
                            paste(label, "ENR response"),
                            tol
                        )
                    }
                }
            }
        }
    }
}

cat("Integrated and near-integrated response tests passed.\n")


# -----------------------------------------------------------------------------
# 9. Test common random numbers
# -----------------------------------------------------------------------------

set.seed(42)

T <- 500L

objt <- finite_sample_innovations(T, 2L)

seed_before <- .Random.seed

for (p in psi) {

    evls <- finite_sample_errors(objt, p)

    for (a in arcf) {

        for (m in macf) {

            wvls <- finite_sample_arma(evls, a, m)

            for (c in cval) {

                yvls <- local_to_unity_response(wvls, c)
            }
        }
    }
}

seed_after <- .Random.seed

stopifnot(identical(seed_before, seed_after))

cat("Common random number tests passed.\n")


# -----------------------------------------------------------------------------
# 10. End-to-end ENR and FSP simulation tests
# -----------------------------------------------------------------------------

T <- 500L

xnum <- 2L

dmax <- 2L

size <- 3L

# Selected local-to-unity parameters.

cgrid <- c(0, 2.5, 10, 25, 50, 100)

# Original ENR kernel-bandwidth grid.

kern_enr <- kernel_matrix(
    lgth = T - 1L,
    bwdh = seq(2, 100, 2) / 100 * T,
    krnl = c("ba", "qs")
)

# Original FSP kernel-bandwidth grid.

kern_fsp <- kernel_matrix(
    lgth = T - 1L,
    bwdh = c(2, 10, 50, 100) / 100 * T,
    krnl = c("ba", "qs")
)

# Identify the FSP kernel-bandwidth combinations
# within the larger ENR grid.

idx <- vapply(
    seq_len(nrow(kern_fsp$grid)),
    function(j) {

        mtch <- which(
            kern_enr$grid$krnl ==
                kern_fsp$grid$krnl[j] &
            kern_enr$grid$bwdh ==
                kern_fsp$grid$bwdh[j]
        )

        stopifnot(length(mtch) == 1L)

        return(mtch)
    },
    integer(1L)
)

stopifnot(
    identical(
        kern_enr$wght[, idx, drop = FALSE],
        kern_fsp$wght
    )
)

# Deterministic regressors.

dvls <- deterministic_regressors(T, dmax)

dref <- deterministic_regressors_reference(T, dmax)

# Maximum numerical differences.

maxdiff_enr <- c(
    innovations = 0,
    arma = 0,
    response = 0,
    residuals = 0,
    df = 0,
    original = 0,
    modified = 0
)

maxdiff_fsp <- maxdiff_enr

maxdiff_null <- c(
    response = 0,
    residuals = 0,
    df = 0,
    original = 0,
    modified = 0
)

set.seed(42)

for (i in seq_len(size)) {

    # Save the RNG state.

    seed_before <- .Random.seed

    # New implementation.

    objt <- finite_sample_innovations(
        lgth = T,
        xnum = xnum,
        macv = 0.5
    )

    seed_new <- .Random.seed

    # Original implementation.

    .Random.seed <- seed_before

    oref <- finite_sample_innovations_reference(
        lgth = T,
        xnum = xnum
    )

    seed_ref <- .Random.seed

    stopifnot(
        identical(seed_new, seed_ref),
        identical(objt$init, oref$init)
    )

    for (p in psi) {

        # New ARMA innovations.

        evls <- finite_sample_errors(objt, p)

        # Original ARMA innovations.

        eref <- oref$init[, 1L] + p * oref$csmx

        check_equal(
            evls,
            eref,
            "End-to-end ARMA innovations",
            tol
        )

        temp <- max(abs(evls - eref))

        maxdiff_enr["innovations"] <- max(
            maxdiff_enr["innovations"],
            temp
        )

        maxdiff_fsp["innovations"] <- max(
            maxdiff_fsp["innovations"],
            temp
        )

        for (a in arcf) {

            for (m in macf) {

                # New ARMA process.

                wvls <- finite_sample_arma(
                    evls,
                    arcf = a,
                    macf = m
                )

                # Original ARMA process.

                wref <- finite_sample_arma_reference(
                    oref,
                    psi = p,
                    arcf = a,
                    macf = m
                )

                label <- sprintf(
                    paste0(
                        "Replication=%d, psi=%g, ",
                        "arcf=%g, macf=%g"
                    ),
                    i, p, a, m
                )

                check_equal(
                    wvls,
                    wref,
                    paste(label, "ARMA"),
                    tol
                )

                temp <- max(abs(wvls - wref))

                maxdiff_enr["arma"] <- max(
                    maxdiff_enr["arma"],
                    temp
                )

                maxdiff_fsp["arma"] <- max(
                    maxdiff_fsp["arma"],
                    temp
                )

                # -------------------------------------------------------------
                # 10.1 ENR simulation
                # -------------------------------------------------------------

                yvls_enr <- local_to_unity_response(
                    wvls,
                    cval = 0
                )

                yref_enr <- cumsum(wref)

                check_equal(
                    yvls_enr,
                    yref_enr,
                    paste(label, "ENR response"),
                    tol
                )

                maxdiff_enr["response"] <- max(
                    maxdiff_enr["response"],
                    max(abs(yvls_enr - yref_enr))
                )

                # Store ENR results for the subsequent
                # comparison with FSP at c = 0.

                enr_new <- vector("list", dmax)

                enr_ref <- vector("list", dmax)

                enr_rsds <- vector("list", dmax)

                enr_rref <- vector("list", dmax)

                for (q in seq_len(dmax)) {

                    dmat <- dvls[
                        , seq_len(q), drop = FALSE
                    ]

                    dtmp <- dref[
                        , seq_len(q), drop = FALSE
                    ]

                    rsds <- po_residuals(
                        yvls_enr,
                        objt$xvls,
                        dmat
                    )

                    rref <- po_residuals_reference(
                        yref_enr,
                        oref$xvls,
                        dtmp
                    )

                    labq <- paste0(label, ", ENR, q=", q)

                    check_equal(rsds, rref, labq, tol)

                    maxdiff_enr["residuals"] <- max(
                        maxdiff_enr["residuals"],
                        max(abs(rsds - rref))
                    )

                    res <- po_statistics(
                        rsds = rsds,
                        wght = kern_enr$wght,
                        type = "both"
                    )

                    ref <- po_statistics_reference(
                        rsds = rref,
                        grid = kern_enr$grid
                    )

                    for (item in c(
                        "df", "original", "modified"
                    )) {

                        check_equal(
                            res[[item]],
                            ref[[item]],
                            paste(labq, item),
                            tol
                        )

                        maxdiff_enr[item] <- max(
                            maxdiff_enr[item],
                            max(abs(res[[item]] - ref[[item]]))
                        )
                    }

                    enr_new[[q]] <- res

                    enr_ref[[q]] <- ref

                    enr_rsds[[q]] <- rsds

                    enr_rref[[q]] <- rref
                }

                # -------------------------------------------------------------
                # 10.2 FSP simulation
                # -------------------------------------------------------------

                for (c in cgrid) {

                    yvls_fsp <- local_to_unity_response(
                        wvls,
                        cval = c
                    )

                    yref_fsp <- finite_sample_response_reference(
                        wref,
                        cval = c
                    )

                    labc <- paste0(label, ", FSP, c=", c)

                    check_equal(
                        yvls_fsp,
                        yref_fsp,
                        labc,
                        tol
                    )

                    maxdiff_fsp["response"] <- max(
                        maxdiff_fsp["response"],
                        max(abs(yvls_fsp - yref_fsp))
                    )

                    # Compare original ENR and FSP responses
                    # under the null hypothesis.

                    if (c == 0) {

                        check_equal(
                            yref_enr,
                            yref_fsp,
                            paste(labc, "null response"),
                            tol
                        )

                        maxdiff_null["response"] <- max(
                            maxdiff_null["response"],
                            max(abs(yref_enr - yref_fsp))
                        )

                        # New implementations use the
                        # identical response function.

                        stopifnot(
                            identical(yvls_enr, yvls_fsp)
                        )
                    }

                    for (q in seq_len(dmax)) {

                        dmat <- dvls[
                            , seq_len(q), drop = FALSE
                        ]

                        dtmp <- dref[
                            , seq_len(q), drop = FALSE
                        ]

                        rsds <- po_residuals(
                            yvls_fsp,
                            objt$xvls,
                            dmat
                        )

                        rref <- po_residuals_reference(
                            yref_fsp,
                            oref$xvls,
                            dtmp
                        )

                        labq <- paste0(labc, ", q=", q)

                        check_equal(rsds, rref, labq, tol)

                        maxdiff_fsp["residuals"] <- max(
                            maxdiff_fsp["residuals"],
                            max(abs(rsds - rref))
                        )

                        res <- po_statistics(
                            rsds = rsds,
                            wght = kern_fsp$wght,
                            type = "both"
                        )

                        ref <- po_statistics_reference(
                            rsds = rref,
                            grid = kern_fsp$grid
                        )

                        for (item in c(
                            "df", "original", "modified"
                        )) {

                            check_equal(
                                res[[item]],
                                ref[[item]],
                                paste(labq, item),
                                tol
                            )

                            maxdiff_fsp[item] <- max(
                                maxdiff_fsp[item],
                                max(abs(
                                    res[[item]] - ref[[item]]
                                ))
                            )
                        }

                        # -----------------------------------------------------
                        # 10.3 ENR-FSP null equivalence
                        # -----------------------------------------------------

                        if (c == 0) {

                            # New regression residuals.

                            stopifnot(
                                identical(
                                    rsds,
                                    enr_rsds[[q]]
                                )
                            )

                            # Original regression residuals.

                            check_equal(
                                rref,
                                enr_rref[[q]],
                                paste(labq, "null residuals"),
                                tol
                            )

                            maxdiff_null["residuals"] <- max(
                                maxdiff_null["residuals"],
                                max(abs(
                                    rref - enr_rref[[q]]
                                ))
                            )

                            # Uncorrected DF-type statistics.

                            check_equal(
                                res$df,
                                enr_new[[q]]$df,
                                paste(labq, "new null DF"),
                                tol
                            )

                            check_equal(
                                ref$df,
                                enr_ref[[q]]$df,
                                paste(labq, "original null DF"),
                                tol
                            )

                            maxdiff_null["df"] <- max(
                                maxdiff_null["df"],
                                max(abs(
                                    ref$df -
                                        enr_ref[[q]]$df
                                ))
                            )

                            # Original and modified PO
                            # statistics at common bandwidths.

                            for (item in c(
                                "original", "modified"
                            )) {

                                enew <- enr_new[[q]][[item]][
                                    idx, , drop = FALSE
                                ]

                                eref <- enr_ref[[q]][[item]][
                                    idx, , drop = FALSE
                                ]

                                check_equal(
                                    res[[item]],
                                    enew,
                                    paste(
                                        labq,
                                        "new null",
                                        item
                                    ),
                                    tol
                                )

                                check_equal(
                                    ref[[item]],
                                    eref,
                                    paste(
                                        labq,
                                        "original null",
                                        item
                                    ),
                                    tol
                                )

                                maxdiff_null[item] <- max(
                                    maxdiff_null[item],
                                    max(abs(
                                        ref[[item]] - eref
                                    ))
                                )
                            }
                        }
                    }
                }
            }
        }
    }

    # Verify that no additional random numbers
    # were generated within the replication.

    stopifnot(identical(.Random.seed, seed_new))
}

cat("End-to-end ENR simulation tests passed.\n")

cat("End-to-end FSP simulation tests passed.\n")

cat("ENR-FSP null equivalence tests passed.\n")


# -----------------------------------------------------------------------------
# 11. Test invalid inputs
# -----------------------------------------------------------------------------

check_error(
    finite_sample_innovations(2L, 2L),
    "Insufficient observations"
)

check_error(
    finite_sample_innovations(100L, 0L),
    "No integrated regressors"
)

check_error(
    finite_sample_innovations(100L, -1L),
    "Negative number of integrated regressors"
)

check_error(
    finite_sample_innovations(100L, 1.5),
    "Noninteger number of integrated regressors"
)

check_error(
    finite_sample_innovations(100L, 2L, NA_real_),
    "Nonfinite regressor MA coefficient"
)

objt <- finite_sample_innovations(100L, 2L)

check_error(
    finite_sample_errors(objt, NA_real_),
    "Nonfinite endogeneity parameter"
)

check_error(
    finite_sample_errors(objt, c(0, 0.9)),
    "Nonscalar endogeneity parameter"
)

evls <- finite_sample_errors(objt, 0.9)

check_error(
    finite_sample_arma(evls, arcf = 1),
    "Unit autoregressive coefficient"
)

check_error(
    finite_sample_arma(evls, arcf = -1),
    "Negative unit autoregressive coefficient"
)

check_error(
    finite_sample_arma(evls, arcf = 1.1),
    "Explosive autoregressive coefficient"
)

check_error(
    finite_sample_arma(evls, macf = NA_real_),
    "Nonfinite MA coefficient"
)

check_error(
    finite_sample_arma(c(1, 2)),
    "Insufficient ARMA innovations"
)

check_error(
    finite_sample_arma(c(1, 2, NA_real_)),
    "Nonfinite ARMA innovations"
)

cat("Invalid input tests passed.\n")


# -----------------------------------------------------------------------------
# 12. Summary
# -----------------------------------------------------------------------------

cat("\nMaximum absolute numerical difference: ARMA processes\n")

print(maxdiff_arma)

cat("\nMaximum absolute numerical difference: responses\n")

print(maxdiff_response)

cat("\nMaximum absolute numerical differences: ENR\n")

print(maxdiff_enr)

cat("\nMaximum absolute numerical differences: FSP\n")

print(maxdiff_fsp)

cat("\nMaximum absolute numerical differences: ENR-FSP null\n")

print(maxdiff_null)

cat("\nAll numerical tests passed.\n")
