# Numerical verification of auxiliary simulation functions.
#
# Run from the repository root.

source("code/R/asymptotic_dgp.R")
source("code/R/finite_sample_dgp.R")
source("code/R/kernel_matrix.R")
source("code/R/long_run_variance.R")
source("code/R/po_statistics.R")
source("code/R/simulation_utils.R")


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
# 2. Test settings
# -----------------------------------------------------------------------------

tol <- 1e-10

lgth <- c(50L, 100L, 500L, 1000L)

xnum <- 0:5

dnum <- 0:2

cgrid <- c(0, 2.5, 10, 25, 50, 100)


# -----------------------------------------------------------------------------
# 3. Test deterministic QR decompositions
# -----------------------------------------------------------------------------

for (T in lgth) {

    dvls <- deterministic_regressors(
        lgth = T,
        dmax = max(dnum)
    )

    qrdv <- prepare_deterministics(
        lgth = T,
        dnum = dnum
    )

    stopifnot(
        identical(names(qrdv), as.character(dnum)),
        is.null(qrdv[["0"]])
    )

    for (q in 1:2) {

        ref <- qr(
            dvls[, seq_len(q), drop = FALSE]
        )

        stopifnot(
            identical(qrdv[[as.character(q)]], ref)
        )
    }
}

# Test nonconsecutive and unordered specifications.

qrdv <- prepare_deterministics(
    lgth = 100L,
    dnum = c(2L, 0L)
)

stopifnot(
    identical(names(qrdv), c("2", "0")),
    is.null(qrdv[["0"]]),
    inherits(qrdv[["2"]], "qr")
)

# Test the case without deterministic regressors.

qrdv <- prepare_deterministics(
    lgth = 100L,
    dnum = 0L
)

stopifnot(
    length(qrdv) == 1L,
    is.null(qrdv[["0"]])
)

cat("Deterministic QR decomposition tests passed.\n")


# -----------------------------------------------------------------------------
# 4. Test vector residualization
# -----------------------------------------------------------------------------

set.seed(42)

maxdiff_vector <- 0

for (T in lgth) {

    dvls <- deterministic_regressors(T, 2L)

    qrdv <- prepare_deterministics(T, dnum)

    objt <- asymptotic_innovations(T, 5L)

    wvls <- objt$init[, 1L]

    for (n in xnum) {

        xmat <- if (n == 0L) {

            NULL

        } else {

            objt$xvls[, seq_len(n), drop = FALSE]
        }

        for (q in dnum) {

            dmat <- if (q == 0L) {

                NULL

            } else {

                dvls[, seq_len(q), drop = FALSE]
            }

            regr <- prepare_regression(
                lgth = T,
                xvls = xmat,
                qrdv = qrdv[[as.character(q)]]
            )

            stopifnot(
                regr$lgth == T,
                regr$xnum == n,
                regr$dnum == q
            )

            for (cval in cgrid) {

                yvls <- local_to_unity_response(
                    wvls,
                    cval
                )

                res <- regression_residuals(
                    yvls,
                    regr
                )

                ref <- po_residuals(
                    yvls,
                    xmat,
                    dmat
                )

                label <- sprintf(
                    "Vector: T=%d, n=%d, q=%d, c=%g",
                    T, n, q, cval
                )

                check_equal(res, ref, label, tol)

                maxdiff_vector <- max(
                    maxdiff_vector,
                    max(abs(res - ref))
                )

                stopifnot(
                    is.numeric(res),
                    is.null(dim(res)),
                    length(res) == T
                )
            }
        }
    }
}

cat("Vector residualization tests passed.\n")


# -----------------------------------------------------------------------------
# 5. Test matrix residualization
# -----------------------------------------------------------------------------

set.seed(42)

maxdiff_matrix <- 0

for (T in lgth) {

    dvls <- deterministic_regressors(T, 2L)

    qrdv <- prepare_deterministics(T, dnum)

    objt <- asymptotic_innovations(T, 5L)

    wvls <- objt$init[, 1L]

    # Generate all dependent variables at once.

    yvls <- vapply(
        cgrid,
        function(cval) {

            local_to_unity_response(
                wvls,
                cval
            )
        },
        numeric(T)
    )

    for (n in xnum) {

        xmat <- if (n == 0L) {

            NULL

        } else {

            objt$xvls[, seq_len(n), drop = FALSE]
        }

        for (q in dnum) {

            dmat <- if (q == 0L) {

                NULL

            } else {

                dvls[, seq_len(q), drop = FALSE]
            }

            regr <- prepare_regression(
                lgth = T,
                xvls = xmat,
                qrdv = qrdv[[as.character(q)]]
            )

            # Simultaneous residualization.

            res <- regression_residuals(
                yvls,
                regr
            )

            # Separate reference regressions.

            ref <- vapply(
                seq_len(ncol(yvls)),
                function(j) {

                    po_residuals(
                        yvls[, j],
                        xmat,
                        dmat
                    )
                },
                numeric(T)
            )

            label <- sprintf(
                "Matrix: T=%d, n=%d, q=%d",
                T, n, q
            )

            check_equal(res, ref, label, tol)

            maxdiff_matrix <- max(
                maxdiff_matrix,
                max(abs(res - ref))
            )

            stopifnot(
                is.matrix(res),
                identical(dim(res), dim(yvls))
            )

            # A single-column matrix should remain a matrix.

            temp <- regression_residuals(
                yvls[, 1L, drop = FALSE],
                regr
            )

            stopifnot(
                is.matrix(temp),
                nrow(temp) == T,
                ncol(temp) == 1L
            )

            check_equal(
                temp[, 1L],
                ref[, 1L],
                paste(label, "single column"),
                tol
            )
        }
    }
}

cat("Matrix residualization tests passed.\n")


# -----------------------------------------------------------------------------
# 6. Test residual orthogonality
# -----------------------------------------------------------------------------

set.seed(42)

T <- 1000L

dvls <- deterministic_regressors(T, 2L)

qrdv <- prepare_deterministics(T, 0:2)

objt <- asymptotic_innovations(T, 5L)

yvls <- cumsum(objt$init[, 1L])

maxdiff_orth <- 0

for (n in xnum) {

    xmat <- if (n == 0L) {

        NULL

    } else {

        objt$xvls[, seq_len(n), drop = FALSE]
    }

    for (q in dnum) {

        dmat <- if (q == 0L) {

            NULL

        } else {

            dvls[, seq_len(q), drop = FALSE]
        }

        regr <- prepare_regression(
            lgth = T,
            xvls = xmat,
            qrdv = qrdv[[as.character(q)]]
        )

        rsds <- regression_residuals(
            yvls,
            regr
        )

        # Combined regressor matrix.

        rmat <- cbind(dmat, xmat)

        if (!is.null(rmat) && ncol(rmat) > 0L) {

            # Normalize columns and residuals to avoid
            # dependence on their numerical scales.

            rmat <- sweep(
                rmat,
                2L,
                sqrt(colSums(rmat^2)),
                "/"
            )

            rtmp <- rsds / sqrt(sum(rsds^2))

            orth <- drop(crossprod(rmat, rtmp))

            check_equal(
                orth,
                numeric(length(orth)),
                sprintf(
                    "Residual orthogonality: n=%d, q=%d",
                    n, q
                ),
                tol
            )

            maxdiff_orth <- max(
                maxdiff_orth,
                max(abs(orth))
            )
        }
    }
}

cat("Residual orthogonality tests passed.\n")


# -----------------------------------------------------------------------------
# 7. End-to-end finite sample simulation tests
# -----------------------------------------------------------------------------

set.seed(42)

T <- 500L

size <- 3L

dnum <- 1:2

cgrid <- seq(0, 100, 2.5)

dvls <- deterministic_regressors(T, 2L)

qrdv <- prepare_deterministics(T, dnum)

kern <- kernel_matrix(
    lgth = T - 1L,
    bwdh = T * c(0.02, 0.1, 0.5, 1),
    krnl = c("ba", "qs")
)

maxdiff_stats <- c(
    residuals = 0,
    df = 0,
    original = 0,
    modified = 0
)

for (i in seq_len(size)) {

    objt <- finite_sample_innovations(T, 2L)

    seed_before <- .Random.seed

    # Prepare regression objects once per replication.

    regr <- lapply(
        qrdv,
        function(qrd) {

            prepare_regression(
                lgth = T,
                xvls = objt$xvls,
                qrdv = qrd
            )
        }
    )

    for (p in c(0, 0.9)) {

        evls <- finite_sample_errors(objt, p)

        for (a in c(-0.4, 0, 0.4)) {

            for (m in c(-0.4, 0, 0.4)) {

                wvls <- finite_sample_arma(
                    evls,
                    arcf = a,
                    macf = m
                )

                yvls <- vapply(
                    cgrid,
                    function(cval) {

                        local_to_unity_response(
                            wvls,
                            cval
                        )
                    },
                    numeric(T)
                )

                for (q in dnum) {

                    dmat <- dvls[
                        , seq_len(q), drop = FALSE
                    ]

                    # Simultaneous residualization.

                    rsds <- regression_residuals(
                        yvls,
                        regr[[as.character(q)]]
                    )

                    for (j in seq_along(cgrid)) {

                        # Reference residuals.

                        rref <- po_residuals(
                            yvls[, j],
                            objt$xvls,
                            dmat
                        )

                        label <- sprintf(
                            paste0(
                                "Replication=%d, psi=%g, ",
                                "arcf=%g, macf=%g, ",
                                "q=%d, c=%g"
                            ),
                            i, p, a, m, q, cgrid[j]
                        )

                        check_equal(
                            rsds[, j],
                            rref,
                            paste(label, "residuals"),
                            tol
                        )

                        maxdiff_stats["residuals"] <- max(
                            maxdiff_stats["residuals"],
                            max(abs(rsds[, j] - rref))
                        )

                        # Statistics based on the
                        # precomputed QR decompositions.

                        res <- po_statistics(
                            rsds = rsds[, j],
                            wght = kern$wght,
                            type = "both"
                        )

                        # Statistics based on the
                        # standalone residual function.

                        ref <- po_statistics(
                            rsds = rref,
                            wght = kern$wght,
                            type = "both"
                        )

                        for (item in c(
                            "df", "original", "modified"
                        )) {

                            check_equal(
                                res[[item]],
                                ref[[item]],
                                paste(label, item),
                                tol
                            )

                            maxdiff_stats[item] <- max(
                                maxdiff_stats[item],
                                max(abs(
                                    res[[item]] - ref[[item]]
                                ))
                            )
                        }
                    }
                }
            }
        }
    }

    # No additional random numbers should be generated
    # after constructing the Gaussian innovations.

    stopifnot(
        identical(.Random.seed, seed_before)
    )
}

cat("End-to-end simulation residualization tests passed.\n")


# -----------------------------------------------------------------------------
# 8. Test invalid inputs
# -----------------------------------------------------------------------------

check_error(
    prepare_deterministics(2L, 0:2),
    "Insufficient observations"
)

check_error(
    prepare_deterministics(100L, c(-1L, 2L)),
    "Negative deterministic specification"
)

check_error(
    prepare_deterministics(100L, c(1L, 1L)),
    "Duplicated deterministic specification"
)

check_error(
    prepare_deterministics(100L, 1.5),
    "Noninteger deterministic specification"
)

check_error(
    prepare_deterministics(100L, 100L),
    "Too many deterministic regressors"
)

check_error(
    prepare_regression(
        lgth = 100L,
        xvls = matrix(1, 99L, 2L)
    ),
    "Incorrect regressor dimensions"
)

check_error(
    prepare_regression(
        lgth = 100L,
        xvls = matrix(1, 100L, 2L)
    ),
    "Rank-deficient integrated regressors"
)

check_error(
    prepare_regression(
        lgth = 100L,
        qrdv = qr(matrix(1, 99L, 1L))
    ),
    "Incorrect deterministic dimensions"
)

check_error(
    prepare_regression(
        lgth = 100L,
        qrdv = qr(matrix(1, 100L, 2L))
    ),
    "Rank-deficient deterministic regressors"
)

check_error(
    prepare_regression(
        lgth = 100L,
        xvls = matrix(1, 100L, 1L),
        qrdv = qr(matrix(1, 100L, 1L))
    ),
    "Integrated regressor in deterministic span"
)

regr <- prepare_regression(100L)

check_error(
    regression_residuals(
        numeric(99L),
        regr
    ),
    "Incorrect response length"
)

check_error(
    regression_residuals(
        rep(NA_real_, 100L),
        regr
    ),
    "Nonfinite response"
)

check_error(
    regression_residuals(
        matrix(1, 99L, 2L),
        regr
    ),
    "Incorrect response matrix dimensions"
)

cat("Invalid input tests passed.\n")


# -----------------------------------------------------------------------------
# 9. Summary
# -----------------------------------------------------------------------------

cat("\nMaximum absolute numerical difference: vector\n")

print(maxdiff_vector)

cat("\nMaximum absolute numerical difference: matrix\n")

print(maxdiff_matrix)

cat("\nMaximum normalized orthogonality error\n")

print(maxdiff_orth)

cat("\nMaximum absolute numerical differences: statistics\n")

print(maxdiff_stats)

cat("\nAll numerical tests passed.\n")
