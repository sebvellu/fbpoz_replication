# Numerical verification of the Phillips-Ouliaris statistics.
#
# Run from the repository root.

source("code/R/kernel_matrix.R")
source("code/R/long_run_variance.R")
source("code/R/po_statistics.R")


# -----------------------------------------------------------------------------
# 1. Auxiliary functions
# -----------------------------------------------------------------------------

# Check numerical equality up to a specified tolerance.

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


# Check whether an expression produces an error.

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

# Calculate residuals by jointly regressing y on D and X.

po_residuals_reference <- function(
    yvls, xvls = NULL, dvls = NULL
) {

    regr <- cbind(dvls, xvls)

    if (is.null(regr) || ncol(regr) == 0L) {
        return(yvls)
    }

    return(drop(stats::lm.fit(
        x = regr,
        y = yvls
    )$residuals))
}


# Calculate the original and modified autoregressive
# coefficients and residual sequences.

po_components_reference <- function(rsds) {

    lgth <- length(rsds)

    regd <- rsds[-1L]
    regr <- rsds[-lgth]

    ssrr <- sum(regr^2)

    coef <- sum(regd * regr) / ssrr

    rsdo <- regd - coef * regr

    svro <- sum(rsdo^2) / lgth

    tsta <- (coef - 1) / sqrt(svro / ssrr)

    cffm <- coef + svro / (2 * ssrr / lgth)

    rsdm <- regd - cffm * regr

    svrm <- sum(rsdm^2) / lgth

    return(list(
        lgth = lgth,
        ssrr = ssrr,
        coef = coef,
        cffm = cffm,
        rsdo = rsdo,
        rsdm = rsdm,
        svro = svro,
        svrm = svrm,
        tsta = tsta
    ))
}


# Calculate uncentered sample autocovariances directly.

autocovariances_reference <- function(tsrs, norm) {

    lgth <- length(tsrs)

    acvm <- vapply(
        seq_len(lgth) - 1L,
        function(h) {

            idx <- seq_len(lgth - h)

            sum(tsrs[idx] * tsrs[idx + h])

        },
        numeric(1L)
    )

    return(acvm / norm)
}


# Calculate PO statistics using the formulas from the
# original simulation scripts.

po_statistics_reference <- function(rsds, grid) {

    comp <- po_components_reference(rsds)

    lgth <- comp$lgth
    ssrr <- comp$ssrr
    coef <- comp$coef
    svro <- comp$svro
    svrm <- comp$svrm
    tsta <- comp$tsta

    # Direct autocovariance calculations.

    acvo <- autocovariances_reference(
        comp$rsdo,
        norm = lgth
    )

    acvm <- autocovariances_reference(
        comp$rsdm,
        norm = lgth
    )

    # Preallocate output matrices.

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

    # Calculate statistics separately for each
    # kernel-bandwidth combination.

    for (j in seq_len(nrow(grid))) {

        wght <- lrvar::lrwghts(
            lgth = lgth - 1L,
            bwdh = grid$bwdh[j],
            krnl = grid$krnl[j]
        )

        idx <- seq_along(wght) + 1L

        # One-sided weighted autocovariance sums.

        hvro <- sum(wght * acvo[idx])
        hvrm <- sum(wght * acvm[idx])

        # Long-run variance estimates.

        lvro <- svro + 2 * hvro
        lvrm <- svrm + 2 * hvrm

        # Correction terms.

        adjo <- (lvro - svro) / 2
        adjm <- (lvrm - svro) / 2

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

set.seed(42)

tol <- 1e-10

lgth <- c(50L, 100L, 500L, 1000L)

xnum <- 0:5

dnum <- 0:2

krnl <- c("ba", "pa", "bo", "da", "qs")

bfrc <- c(0.02, 0.1, 0.25, 0.5, 1)


# -----------------------------------------------------------------------------
# 4. Test OLS residuals
# -----------------------------------------------------------------------------

for (T in lgth) {

    init <- matrix(
        rnorm(T * (max(xnum) + 1L)),
        nrow = T
    )

    yvls <- cumsum(init[, 1L])

    xvls <- apply(
        init[, -1L, drop = FALSE],
        2L,
        cumsum
    )

    dvls <- cbind(
        1,
        seq_len(T) / T
    )

    for (n in xnum) {

        for (q in dnum) {

            xmat <- if (n == 0L) {
                NULL
            } else {
                xvls[, seq_len(n), drop = FALSE]
            }

            dmat <- if (q == 0L) {
                NULL
            } else {
                dvls[, seq_len(q), drop = FALSE]
            }

            rsds <- po_residuals(
                yvls = yvls,
                xvls = xmat,
                dvls = dmat
            )

            ref <- po_residuals_reference(
                yvls = yvls,
                xvls = xmat,
                dvls = dmat
            )

            check_equal(
                rsds,
                ref,
                sprintf(
                    "OLS residuals: T=%d, n=%d, q=%d",
                    T, n, q
                ),
                tol
            )
        }
    }
}

cat("OLS residual tests passed.\n")


# -----------------------------------------------------------------------------
# 5. Test components of the PO statistics
# -----------------------------------------------------------------------------

for (T in lgth) {

    series <- list(
        stationary = rnorm(T),
        integrated = cumsum(rnorm(T)),
        near_integrated = as.numeric(stats::filter(
            rnorm(T),
            filter = 1 - 10 / T,
            method = "recursive"
        )),
        shifted = cumsum(rnorm(T)) + 10
    )

    for (nm in names(series)) {

        rsds <- series[[nm]]

        comp <- po_components(rsds)

        ref <- po_components_reference(rsds)

        for (item in c(
            "lgth", "ssrr", "coef", "cffm",
            "rsdo", "rsdm", "svro"
        )) {

            check_equal(
                comp[[item]],
                ref[[item]],
                sprintf(
                    "PO components: T=%d, series=%s, item=%s",
                    T, nm, item
                ),
                tol
            )
        }

        # Check the scaled sum of squared residuals.

        check_equal(
            comp$qval,
            ref$ssrr / T^2,
            "Scaled sum of squared lagged residuals",
            tol
        )

        # Check the uncorrected DF-type statistics.

        check_equal(
            comp$zcf,
            T * (ref$coef - 1),
            "DF coefficient statistic",
            tol
        )

        check_equal(
            comp$zts,
            ref$tsta,
            "DF t-statistic",
            tol
        )

        # Check the endpoint representation of alpha^m - 1.

        refm <- (
            rsds[T]^2 - rsds[1L]^2
        ) / (2 * comp$ssrr) -
            comp$dlta^2 / 2

        check_equal(
            comp$dltm,
            refm,
            "Modified coefficient endpoint identity",
            tol
        )

        # Check autoregressive OLS orthogonality.

        regr <- rsds[-T]

        orth <- sum(regr * comp$rsdo) /
            sqrt(sum(regr^2) * sum(comp$rsdo^2))

        check_equal(
            orth,
            0,
            "Autoregressive OLS orthogonality",
            tol
        )
    }
}

cat("PO component tests passed.\n")


# -----------------------------------------------------------------------------
# 6. Test original and modified PO statistics
# -----------------------------------------------------------------------------

maxdiff <- c(
    df = 0,
    original = 0,
    modified = 0
)

for (T in lgth) {

    objt <- kernel_matrix(
        lgth = T - 1L,
        bwdh = T * bfrc,
        krnl = krnl
    )

    init <- matrix(
        rnorm(T * (max(xnum) + 1L)),
        nrow = T
    )

    xvls <- apply(
        init[, -1L, drop = FALSE],
        2L,
        cumsum
    )

    dvls <- cbind(
        1,
        seq_len(T) / T
    )

    # Stationary, integrated and near-integrated processes.

    for (alfa in c(0, 0.5, 1 - 10 / T, 1)) {

        yvls <- as.numeric(stats::filter(
            init[, 1L],
            filter = alfa,
            method = "recursive"
        ))

        for (n in xnum) {

            for (q in dnum) {

                xmat <- if (n == 0L) {
                    NULL
                } else {
                    xvls[, seq_len(n), drop = FALSE]
                }

                dmat <- if (q == 0L) {
                    NULL
                } else {
                    dvls[, seq_len(q), drop = FALSE]
                }

                rsds <- po_residuals(
                    yvls = yvls,
                    xvls = xmat,
                    dvls = dmat
                )

                # Optimized implementation.

                res <- po_statistics(
                    rsds = rsds,
                    wght = objt$wght,
                    type = "both"
                )

                # Reference implementation.

                ref <- po_statistics_reference(
                    rsds = rsds,
                    grid = objt$grid
                )

                for (item in names(maxdiff)) {

                    stopifnot(
                        identical(
                            dim(res[[item]]),
                            dim(ref[[item]])
                        )
                    )

                    check_equal(
                        res[[item]],
                        ref[[item]],
                        sprintf(
                            paste0(
                                "PO statistics: T=%d, ",
                                "alpha=%g, n=%d, q=%d, ",
                                "type=%s"
                            ),
                            T, alfa, n, q, item
                        ),
                        tol
                    )

                    maxdiff[item] <- max(
                        maxdiff[item],
                        max(abs(res[[item]] - ref[[item]]))
                    )
                }
            }
        }
    }
}

cat("Original and modified PO statistic tests passed.\n")


# -----------------------------------------------------------------------------
# 7. Test scale invariance
# -----------------------------------------------------------------------------

for (T in lgth) {

    rsds <- cumsum(rnorm(T))

    objt <- kernel_matrix(
        lgth = T - 1L,
        bwdh = T * bfrc,
        krnl = krnl
    )

    ref <- po_statistics(
        rsds = rsds,
        wght = objt$wght
    )

    for (scal in c(-100, -1, 0.01, 0.5, 2, 100)) {

        res <- po_statistics(
            rsds = scal * rsds,
            wght = objt$wght
        )

        for (item in names(ref)) {

            check_equal(
                res[[item]],
                ref[[item]],
                sprintf(
                    "Scale invariance: T=%d, scale=%g, type=%s",
                    T, scal, item
                ),
                tol
            )
        }
    }
}

cat("Scale invariance tests passed.\n")


# -----------------------------------------------------------------------------
# 8. Test selective calculation
# -----------------------------------------------------------------------------

for (T in lgth) {

    rsds <- cumsum(rnorm(T))

    objt <- kernel_matrix(
        lgth = T - 1L,
        bwdh = T * bfrc,
        krnl = krnl
    )

    both <- po_statistics(
        rsds = rsds,
        wght = objt$wght,
        type = "both"
    )

    original <- po_statistics(
        rsds = rsds,
        wght = objt$wght,
        type = "original"
    )

    modified <- po_statistics(
        rsds = rsds,
        wght = objt$wght,
        type = "modified"
    )

    stopifnot(
        identical(names(original), c("df", "original")),
        identical(names(modified), c("df", "modified"))
    )

    check_equal(
        original$original,
        both$original,
        "Selective calculation: original",
        tol
    )

    check_equal(
        modified$modified,
        both$modified,
        "Selective calculation: modified",
        tol
    )

    check_equal(
        original$df,
        both$df,
        "Selective calculation: original DF",
        tol
    )

    check_equal(
        modified$df,
        both$df,
        "Selective calculation: modified DF",
        tol
    )
}

cat("Selective calculation tests passed.\n")


# -----------------------------------------------------------------------------
# 9. Test invalid inputs
# -----------------------------------------------------------------------------

T <- 100L

yvls <- cumsum(rnorm(T))

objt <- kernel_matrix(
    lgth = T - 1L,
    bwdh = T * bfrc,
    krnl = krnl
)

# Zero residual sequence.

check_error(
    po_components(numeric(T)),
    "Zero residual sequence"
)

# Constant nonzero residual sequence.

check_error(
    po_components(rep(1, T)),
    "Constant residual sequence"
)

# Nonfinite residual sequence.

check_error(
    po_components(c(1, 2, NA_real_)),
    "Nonfinite residual sequence"
)

# Insufficient observations.

check_error(
    po_components(c(1, 2)),
    "Insufficient observations"
)

# Rank-deficient deterministic regressors.

check_error(
    po_residuals(
        yvls = yvls,
        dvls = cbind(rep(1, T), rep(1, T))
    ),
    "Rank-deficient deterministic regressors"
)

# Rank-deficient integrated regressors.

check_error(
    po_residuals(
        yvls = yvls,
        xvls = cbind(yvls, yvls)
    ),
    "Rank-deficient integrated regressors"
)

# Incorrect kernel weight matrix dimensions.

check_error(
    po_statistics(
        rsds = yvls,
        wght = objt$wght[-1L, , drop = FALSE]
    ),
    "Incorrect kernel weight matrix dimensions"
)

# Invalid long-run variance estimates.

check_error(
    po_statistics(
        rsds = yvls,
        wght = matrix(0, nrow = T - 1L, ncol = 1L)
    ),
    "Zero long-run variance estimate"
)

# Invalid statistic type.

check_error(
    po_statistics(
        rsds = yvls,
        wght = objt$wght,
        type = "invalid"
    ),
    "Invalid statistic type"
)

# Test rank deficiency due to an integrated regressor in the deterministic span.

check_error(
    po_residuals(
        yvls = seq_len(100L),
        xvls = matrix(1, 100L, 1L),
        dvls = matrix(1, 100L, 1L)
    ),
    "Integrated regressor in deterministic span"
)

cat("Invalid input tests passed.\n")


# -----------------------------------------------------------------------------
# 10. Summary
# -----------------------------------------------------------------------------

cat("\nMaximum absolute numerical differences:\n")

print(maxdiff)

cat("\nAll numerical tests passed.\n")
