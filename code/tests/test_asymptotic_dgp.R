# Numerical verification of the data-generating processes
# for the critical value and local asymptotic power simulations.
#
# Run from the repository root.

source("code/R/kernel_matrix.R")
source("code/R/long_run_variance.R")
source("code/R/po_statistics.R")
source("code/R/asymptotic_dgp.R")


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

# Deterministic regressors from the original simulation scripts.

deterministic_regressors_reference <- function(lgth, dmax) {

    if (dmax == 0L) {
        return(NULL)
    }

    idxa <- rep(seq_len(lgth), dmax)
    idxb <- rep(seq_len(dmax) - 1L, each = lgth)

    return(matrix(idxa^idxb, lgth))
}


# Explicit recursion from the original LAP simulation.

asymptotic_response_reference <- function(wvls, cval) {

    lgth <- length(wvls)

    yvls <- wvls

    for (r in seq_len(lgth - 1L)) {

        yvls[r + 1L] <-
            (1 - cval / lgth) * yvls[r] +
            wvls[r + 1L]
    }

    return(yvls)
}


# OLS residualization from the original simulation scripts.

po_residuals_reference <- function(
    yvls, xvls = NULL, dvls = NULL
) {

    if (!is.null(dvls)) {

        qrdv <- qr(dvls)

        ydet <- qr.resid(qrdv, yvls)

        if (!is.null(xvls)) {

            xdet <- qr.resid(qrdv, xvls)

            rsds <- qr.resid(qr(xdet), ydet)

        } else {

            rsds <- ydet
        }

    } else {

        if (!is.null(xvls)) {

            rsds <- qr.resid(qr(xvls), yvls)

        } else {

            rsds <- yvls
        }
    }

    return(rsds)
}


# Modified PO statistics and uncorrected DF-type statistics
# from the original CV and LAP simulations.

po_statistics_reference <- function(rsds, grid) {

    lgth <- length(rsds)

    regd <- rsds[-1L]
    regr <- rsds[-lgth]

    ssrr <- sum(regr^2)

    coef <- sum(regr * regd) / ssrr

    rsdo <- regd - coef * regr

    svro <- sum(rsdo^2) / lgth

    tsta <- (coef - 1) / sqrt(svro / ssrr)

    cffm <- coef + svro / (2 * ssrr / lgth)

    rsdm <- regd - cffm * regr

    svrm <- sum(rsdm^2) / lgth

    # Direct calculation of autocovariances.

    fnsh <- lgth - 1L

    acvm <- numeric(fnsh - 1L)

    for (h in seq_len(fnsh - 1L)) {

        acvm[h] <- sum(
            rsdm[seq_len(fnsh - h)] *
            rsdm[(h + 1L):fnsh]
        )
    }

    acvm <- acvm / lgth

    # Modified PO statistics.

    modified <- matrix(
        NA_real_,
        nrow = nrow(grid),
        ncol = 2L,
        dimnames = list(NULL, c("zcfm", "ztsm"))
    )

    for (j in seq_len(nrow(grid))) {

        wght <- lrvar::lrwghts(
            lgth = fnsh,
            bwdh = grid$bwdh[j],
            krnl = grid$krnl[j]
        )

        hvrm <- sum(wght * acvm[seq_along(wght)])

        lvrm <- svrm + 2 * hvrm

        adjm <- (lvrm - svro) / 2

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
        modified = modified
    ))
}


# -----------------------------------------------------------------------------
# 3. Test settings
# -----------------------------------------------------------------------------

tol <- 1e-10

lgth <- c(50L, 100L, 500L, 1000L)

xmax <- c(0L, 1L, 2L, 4L, 5L)

dmax <- 0:2

cval <- c(0, 2.5, 10, 25, 50, 100)

rho2 <- c(0, 0.1, 0.5, 0.9)


# -----------------------------------------------------------------------------
# 4. Test deterministic regressors
# -----------------------------------------------------------------------------

for (T in lgth) {

    for (q in dmax) {

        res <- deterministic_regressors(T, q)

        ref <- deterministic_regressors_reference(T, q)

        if (q == 0L) {

            stopifnot(is.null(res), is.null(ref))

        } else {

            check_equal(
                res,
                ref,
                sprintf(
                    "Deterministic regressors: T=%d, q=%d",
                    T, q
                ),
                tol
            )
        }
    }
}

cat("Deterministic regressor tests passed.\n")


# -----------------------------------------------------------------------------
# 5. Test Gaussian innovations and integrated regressors
# -----------------------------------------------------------------------------

for (T in lgth) {

    for (n in xmax) {

        # New implementation.

        set.seed(42)

        objt <- asymptotic_innovations(T, n)

        seed_new <- .Random.seed

        # Original implementation.

        set.seed(42)

        init <- matrix(
            rnorm(T * (n + 1L)),
            nrow = T,
            ncol = n + 1L
        )

        seed_ref <- .Random.seed

        # Exact equality of Gaussian innovations.

        stopifnot(
            identical(objt$init, init),
            identical(seed_new, seed_ref)
        )

        if (n == 0L) {

            stopifnot(
                is.null(objt$xvls),
                is.null(objt$csmx)
            )

        } else {

            # Original integrated regressors.

            xcsm <- apply(
                init[, -1L, drop = FALSE],
                2L,
                cumsum
            )

            # Original cumulative sums across innovations.
            #
            # Explicit dimensions are required for n = 1.

            csmx <- matrix(
                apply(
                    init[, -1L, drop = FALSE],
                    1L,
                    cumsum
                ),
                nrow = n,
                ncol = T
            )

            check_equal(
                objt$xvls,
                xcsm,
                sprintf(
                    "Integrated regressors: T=%d, n=%d",
                    T, n
                ),
                tol
            )

            check_equal(
                objt$csmx,
                t(csmx),
                sprintf(
                    "Cumulative innovations: T=%d, n=%d",
                    T, n
                ),
                tol
            )
        }
    }
}

cat("Gaussian innovation and integrated regressor tests passed.\n")


# -----------------------------------------------------------------------------
# 6. Test innovations of the dependent variable
# -----------------------------------------------------------------------------

set.seed(42)

for (T in lgth) {

    objt <- asymptotic_innovations(T, 5L)

    csmx <- apply(
        objt$init[, -1L, drop = FALSE],
        1L,
        cumsum
    )

    # No integrated regressors.

    stopifnot(
        identical(
            asymptotic_errors(objt, 0L, 0),
            objt$init[, 1L]
        )
    )

    # With integrated regressors.

    for (n in 1:5) {

        for (r in rho2) {

            res <- asymptotic_errors(
                objt = objt,
                xnum = n,
                rho2 = r
            )

            corr <- sqrt(r / (1 - r)) / sqrt(n)

            ref <- objt$init[, 1L] +
                corr * csmx[n, ]

            check_equal(
                res,
                ref,
                sprintf(
                    "Dependent variable innovations: T=%d, n=%d, rho2=%g",
                    T, n, r
                ),
                tol
            )
        }
    }
}

cat("Dependent variable innovation tests passed.\n")


# -----------------------------------------------------------------------------
# 7. Test integrated and near-integrated responses
# -----------------------------------------------------------------------------

set.seed(42)

for (T in lgth) {

    objt <- asymptotic_innovations(T, 4L)

    for (n in 1:4) {

        for (r in rho2) {

            wvls <- asymptotic_errors(
                objt = objt,
                xnum = n,
                rho2 = r
            )

            for (c in cval) {

                res <- asymptotic_response(
                    wvls = wvls,
                    cval = c
                )

                ref <- asymptotic_response_reference(
                    wvls = wvls,
                    cval = c
                )

                check_equal(
                    res,
                    ref,
                    sprintf(
                        paste0(
                            "Response: T=%d, n=%d, ",
                            "rho2=%g, c=%g"
                        ),
                        T, n, r, c
                    ),
                    tol
                )

                # Verify the initial condition.

                check_equal(
                    res[1L],
                    wvls[1L],
                    "Initial condition",
                    tol
                )

                # Verify the defining recursion.

                alfa <- 1 - c / T

                check_equal(
                    res[-1L] - alfa * res[-T],
                    wvls[-1L],
                    "Defining recursion",
                    tol
                )
            }
        }
    }
}

cat("Integrated and near-integrated response tests passed.\n")


# -----------------------------------------------------------------------------
# 8. Test common random numbers
# -----------------------------------------------------------------------------

set.seed(42)

T <- 1000L

objt <- asymptotic_innovations(T, 5L)

seed_before <- .Random.seed

for (n in 1:5) {

    for (r in rho2) {

        wvls <- asymptotic_errors(objt, n, r)

        for (c in cval) {

            yvls <- asymptotic_response(wvls, c)
        }
    }
}

seed_after <- .Random.seed

# No additional random numbers should have been generated.

stopifnot(identical(seed_before, seed_after))

# Independent innovations must be identical across n.

for (n in 0:5) {

    stopifnot(
        identical(
            asymptotic_errors(objt, n, 0),
            objt$init[, 1L]
        )
    )
}

cat("Common random number tests passed.\n")


# -----------------------------------------------------------------------------
# 9. Test CV and LAP equivalence under the null
# -----------------------------------------------------------------------------

set.seed(42)

T <- 1000L

objt <- asymptotic_innovations(T, 4L)

# Original CV construction.

init <- apply(objt$init, 2L, cumsum)

yvls_cv <- init[, 1L]

xvls_cv <- init[, -1L, drop = FALSE]

# LAP construction at c = 0 and rho2 = 0.

for (n in 1:4) {

    wvls <- asymptotic_errors(objt, n, 0)

    yvls_lap <- asymptotic_response(wvls, 0)

    check_equal(
        yvls_lap,
        yvls_cv,
        sprintf("CV and LAP responses: n=%d", n),
        tol
    )

    check_equal(
        objt$xvls[, seq_len(n), drop = FALSE],
        xvls_cv[, seq_len(n), drop = FALSE],
        sprintf("CV and LAP regressors: n=%d", n),
        tol
    )
}

cat("CV and LAP null equivalence tests passed.\n")


# -----------------------------------------------------------------------------
# 10. End-to-end CV simulation tests
# -----------------------------------------------------------------------------

T <- 1000L
xmax_cv <- 5L
dmax_cv <- 2L
size <- 3L

# Original CV kernel-bandwidth grid.

kern <- kernel_matrix(
    lgth = T - 1L,
    bwdh = seq(2, 100, 2) / 100 * T,
    krnl = c("ba", "pa", "bo", "da", "qs")
)

dvls <- deterministic_regressors(T, dmax_cv)

dref <- deterministic_regressors_reference(T, dmax_cv)

maxdiff_cv <- c(
    residuals = 0,
    df = 0,
    modified = 0
)

set.seed(42)

for (i in seq_len(size)) {

    # Save the RNG state before generating innovations.

    seed_before <- .Random.seed

    # New implementation.

    objt <- asymptotic_innovations(T, xmax_cv)

    seed_new <- .Random.seed

    yvls <- asymptotic_response(
        asymptotic_errors(objt, 0L, 0),
        cval = 0
    )

    # Original implementation.

    .Random.seed <- seed_before

    init <- matrix(
        rnorm(T * (xmax_cv + 1L)),
        nrow = T,
        ncol = xmax_cv + 1L
    )

    seed_ref <- .Random.seed

    stopifnot(identical(seed_new, seed_ref))

    init <- apply(init, 2L, cumsum)

    yref <- init[, 1L]

    for (n in 0:xmax_cv) {

        xmat <- if (n == 0L) {
            NULL
        } else {
            objt$xvls[, seq_len(n), drop = FALSE]
        }

        xref <- if (n == 0L) {
            NULL
        } else {
            init[, 2:(n + 1L), drop = FALSE]
        }

        for (q in 0:dmax_cv) {

            dmat <- if (q == 0L) {
                NULL
            } else {
                dvls[, seq_len(q), drop = FALSE]
            }

            dtmp <- if (q == 0L) {
                NULL
            } else {
                dref[, seq_len(q), drop = FALSE]
            }

            rsds <- po_residuals(
                yvls,
                xmat,
                dmat
            )

            rref <- po_residuals_reference(
                yref,
                xref,
                dtmp
            )

            label <- sprintf(
                "CV: replication=%d, n=%d, q=%d",
                i, n, q
            )

            check_equal(rsds, rref, label, tol)

            res <- po_statistics(
                rsds = rsds,
                wght = kern$wght,
                type = "modified"
            )

            ref <- po_statistics_reference(
                rsds = rref,
                grid = kern$grid
            )

            maxdiff_cv["residuals"] <- max(
                maxdiff_cv["residuals"],
                max(abs(rsds - rref))
            )

            for (item in c("df", "modified")) {

                check_equal(
                    res[[item]],
                    ref[[item]],
                    paste(label, item),
                    tol
                )

                maxdiff_cv[item] <- max(
                    maxdiff_cv[item],
                    max(abs(res[[item]] - ref[[item]]))
                )
            }
        }
    }

    # Verify that no additional random numbers were used.

    stopifnot(identical(.Random.seed, seed_new))
}

cat("End-to-end CV simulation tests passed.\n")


# -----------------------------------------------------------------------------
# 11. End-to-end LAP simulation tests
# -----------------------------------------------------------------------------

T <- 1000L
xmax_lap <- 4L
dmax_lap <- 2L
size <- 3L

# Selected local-to-unity parameters.

cgrid <- c(0, 2.5, 10, 25, 50, 100)

# Original LAP kernel-bandwidth grid.

kern <- kernel_matrix(
    lgth = T - 1L,
    bwdh = c(2, 10, 50, 100) / 100 * T,
    krnl = c("ba", "qs")
)

dvls <- deterministic_regressors(T, dmax_lap)

dref <- deterministic_regressors_reference(T, dmax_lap)

maxdiff_lap <- c(
    innovations = 0,
    response = 0,
    residuals = 0,
    df = 0,
    modified = 0
)

set.seed(42)

for (i in seq_len(size)) {

    seed_before <- .Random.seed

    # New implementation.

    objt <- asymptotic_innovations(T, xmax_lap)

    seed_new <- .Random.seed

    # Original implementation.

    .Random.seed <- seed_before

    init <- matrix(
        rnorm(T * (xmax_lap + 1L)),
        nrow = T,
        ncol = xmax_lap + 1L
    )

    seed_ref <- .Random.seed

    stopifnot(identical(seed_new, seed_ref))

    xcsm <- apply(
        init[, -1L, drop = FALSE],
        2L,
        cumsum
    )

    csmx <- apply(
        init[, -1L, drop = FALSE],
        1L,
        cumsum
    )

    for (r in c(0, 0.9)) {

        for (n in seq_len(xmax_lap)) {

            # New dependent variable innovations.

            wvls <- asymptotic_errors(
                objt,
                xnum = n,
                rho2 = r
            )

            # Original dependent variable innovations.

            corr <- sqrt(r / (1 - r)) / sqrt(n)

            wref <- init[, 1L] +
                corr * csmx[n, ]

            check_equal(
                wvls,
                wref,
                "LAP innovations",
                tol
            )

            maxdiff_lap["innovations"] <- max(
                maxdiff_lap["innovations"],
                max(abs(wvls - wref))
            )

            xmat <- objt$xvls[
                , seq_len(n), drop = FALSE
            ]

            xref <- xcsm[
                , seq_len(n), drop = FALSE
            ]

            for (c in cgrid) {

                # New response.

                yvls <- asymptotic_response(
                    wvls,
                    cval = c
                )

                # Original response.

                yref <- asymptotic_response_reference(
                    wref,
                    cval = c
                )

                label <- sprintf(
                    paste0(
                        "LAP: replication=%d, ",
                        "rho2=%g, n=%d, c=%g"
                    ),
                    i, r, n, c
                )

                check_equal(yvls, yref, label, tol)

                maxdiff_lap["response"] <- max(
                    maxdiff_lap["response"],
                    max(abs(yvls - yref))
                )

                for (q in seq_len(dmax_lap)) {

                    dmat <- dvls[
                        , seq_len(q), drop = FALSE
                    ]

                    dtmp <- dref[
                        , seq_len(q), drop = FALSE
                    ]

                    rsds <- po_residuals(
                        yvls,
                        xmat,
                        dmat
                    )

                    rref <- po_residuals_reference(
                        yref,
                        xref,
                        dtmp
                    )

                    labq <- paste0(label, ", q=", q)

                    check_equal(rsds, rref, labq, tol)

                    maxdiff_lap["residuals"] <- max(
                        maxdiff_lap["residuals"],
                        max(abs(rsds - rref))
                    )

                    res <- po_statistics(
                        rsds = rsds,
                        wght = kern$wght,
                        type = "modified"
                    )

                    ref <- po_statistics_reference(
                        rsds = rref,
                        grid = kern$grid
                    )

                    for (item in c("df", "modified")) {

                        check_equal(
                            res[[item]],
                            ref[[item]],
                            paste(labq, item),
                            tol
                        )

                        maxdiff_lap[item] <- max(
                            maxdiff_lap[item],
                            max(abs(res[[item]] - ref[[item]]))
                        )
                    }
                }
            }
        }
    }

    stopifnot(identical(.Random.seed, seed_new))
}

cat("End-to-end LAP simulation tests passed.\n")


# -----------------------------------------------------------------------------
# 12. Test invalid inputs
# -----------------------------------------------------------------------------

check_error(
    deterministic_regressors(0, 2),
    "Invalid sample size"
)

check_error(
    deterministic_regressors(100, -1),
    "Negative number of deterministic regressors"
)

check_error(
    asymptotic_innovations(2, 4),
    "Insufficient observations"
)

check_error(
    asymptotic_innovations(100, -1),
    "Negative number of integrated regressors"
)

objt <- asymptotic_innovations(100L, 4L)

check_error(
    asymptotic_errors(objt, 5L, 0),
    "Too many integrated regressors"
)

check_error(
    asymptotic_errors(objt, 0L, 0.9),
    "Positive correlation without integrated regressors"
)

check_error(
    asymptotic_errors(objt, 2L, 1),
    "Unit squared multiple correlation"
)

check_error(
    asymptotic_errors(objt, 2L, -0.1),
    "Negative squared multiple correlation"
)

check_error(
    asymptotic_response(rnorm(100), -1),
    "Negative local-to-unity parameter"
)

check_error(
    asymptotic_response(c(1, 2, NA_real_), 0),
    "Nonfinite innovations"
)

cat("Invalid input tests passed.\n")


# -----------------------------------------------------------------------------
# 13. Summary
# -----------------------------------------------------------------------------

cat("\nMaximum absolute numerical differences: CV\n")

print(maxdiff_cv)

cat("\nMaximum absolute numerical differences: LAP\n")

print(maxdiff_lap)

cat("\nAll numerical tests passed.\n")
