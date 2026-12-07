# Numerical verification of the long-run variance implementation.
#
# Run from the repository root.

source("code/R/kernel_matrix.R")
source("code/R/long_run_variance.R")


# -----------------------------------------------------------------------------
# 1. Auxiliary functions
# -----------------------------------------------------------------------------

# Check numerical equality up to a specified tolerance.

check_equal <- function(x, y, label, tol = 1e-10) {

    res <- all.equal(
        x,
        y,
        tolerance = tol,
        check.attributes = FALSE
    )

    if (!isTRUE(res)) {
        stop(
            paste0(label, ": ", paste(res, collapse = "; ")),
            call. = FALSE
        )
    }

    invisible(TRUE)
}


# Direct calculation of uncentered sample autocovariances.

autocovariances_direct <- function(
    tsrs, norm = length(tsrs)
) {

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


# Direct calculation of a scalar long-run variance estimate.

long_run_variance_direct <- function(
    tsrs, bwdh, krnl = "ba", norm = length(tsrs)
) {

    acvm <- autocovariances_direct(tsrs, norm)

    wght <- lrvar::lrwghts(
        lgth = length(tsrs),
        bwdh = bwdh,
        krnl = krnl
    )

    return(
        acvm[1L] +
        2 * sum(wght * acvm[seq_along(wght) + 1L])
    )
}


# -----------------------------------------------------------------------------
# 2. Simulation settings
# -----------------------------------------------------------------------------

set.seed(42)

krnl <- c("tr", "ba", "pa", "bo", "da", "qs", "th")

lgth <- c(2L, 5L, 20L, 100L, 499L, 999L)

tol <- 1e-10


# -----------------------------------------------------------------------------
# 3. Test FFT-based autocovariances
# -----------------------------------------------------------------------------

# Deterministic example.

check_equal(
    autocovariances(c(1, 2, 3, 4, 5)),
    c(11, 8, 5.2, 2.8, 1),
    "Deterministic autocovariance example",
    tol
)

# Single observation.

check_equal(
    autocovariances(3),
    9,
    "Single observation",
    tol
)

# Random and deterministic time series.

for (n in lgth) {

    series <- list(
        normal = rnorm(n),
        shifted = rnorm(n) + 5,
        integrated = cumsum(rnorm(n)),
        constant = rep(2, n),
        alternating = rep(c(-1, 1), length.out = n),
        zero = numeric(n)
    )

    for (nm in names(series)) {

        tsrs <- series[[nm]]

        for (norm in c(n, n + 1L)) {

            check_equal(
                autocovariances(tsrs, norm),
                autocovariances_direct(tsrs, norm),
                sprintf(
                    "Autocovariances: n=%d, series=%s, norm=%d",
                    n, nm, norm
                ),
                tol
            )
        }
    }
}

cat("Autocovariance tests passed.\n")


# -----------------------------------------------------------------------------
# 4. Test kernel weight matrices
# -----------------------------------------------------------------------------

for (n in lgth) {

    bwdh <- unique(c(
        0.5,
        1,
        1.5,
        2,
        2.5,
        n / 2,
        n,
        n + 1L
    ))

    objt <- kernel_matrix(
        lgth = n,
        bwdh = bwdh,
        krnl = krnl
    )

    stopifnot(
        nrow(objt$wght) == n,
        ncol(objt$wght) == length(bwdh) * length(krnl),
        nrow(objt$grid) == ncol(objt$wght)
    )

    for (j in seq_len(nrow(objt$grid))) {

        temp <- lrvar::lrwghts(
            lgth = n,
            bwdh = objt$grid$bwdh[j],
            krnl = objt$grid$krnl[j]
        )

        ref <- c(
            1,
            2 * temp,
            numeric(n - 1L - length(temp))
        )

        check_equal(
            objt$wght[, j],
            ref,
            sprintf(
                "Kernel weights: n=%d, M=%g, kernel=%s",
                n,
                objt$grid$bwdh[j],
                objt$grid$krnl[j]
            ),
            tol
        )
    }
}

cat("Kernel weight matrix tests passed.\n")


# -----------------------------------------------------------------------------
# 5. Test long-run variance estimates
# -----------------------------------------------------------------------------

for (n in lgth) {

    tsrs <- rnorm(n) + 1

    bwdh <- unique(c(
        0.5,
        1,
        1.5,
        2,
        2.5,
        n / 2,
        n,
        n + 1L
    ))

    objt <- kernel_matrix(
        lgth = n,
        bwdh = bwdh,
        krnl = krnl
    )

    # Optimized calculation.

    lvar <- long_run_variance(
        tsrs = tsrs,
        wght = objt$wght
    )

    for (j in seq_len(nrow(objt$grid))) {

        # Direct calculation.

        ref1 <- long_run_variance_direct(
            tsrs = tsrs,
            bwdh = objt$grid$bwdh[j],
            krnl = objt$grid$krnl[j]
        )

        # Calculation using the lrvar package.

        ref2 <- lrvar::lrvar(
            tsrs = tsrs,
            band = objt$grid$bwdh[j],
            krnl = objt$grid$krnl[j]
        )$longvar

        label <- sprintf(
            "LRV: n=%d, M=%g, kernel=%s",
            n,
            objt$grid$bwdh[j],
            objt$grid$krnl[j]
        )

        check_equal(lvar[j], ref1, label, tol)
        check_equal(lvar[j], ref2, label, tol)
    }
}

cat("Long-run variance tests passed.\n")


# -----------------------------------------------------------------------------
# 6. Test Phillips-Ouliaris normalization
# -----------------------------------------------------------------------------

# The residual sequence contains T - 1 observations,
# whereas both the normalization and the bandwidth
# are based on T.

for (T in c(20L, 100L, 500L, 1000L)) {

    tsrs <- rnorm(T - 1L)

    bfrc <- c(0.02, 0.1, 0.5, 1)

    objt <- kernel_matrix(
        lgth = T - 1L,
        bwdh = T * bfrc,
        krnl = krnl
    )

    lvar <- long_run_variance(
        tsrs = tsrs,
        wght = objt$wght,
        norm = T
    )

    for (j in seq_len(nrow(objt$grid))) {

        # Direct calculation with normalization T.

        ref1 <- long_run_variance_direct(
            tsrs = tsrs,
            bwdh = objt$grid$bwdh[j],
            krnl = objt$grid$krnl[j],
            norm = T
        )

        # Package calculation with adjusted normalization.

        ref2 <- lrvar::lrvar(
            tsrs = tsrs,
            band = objt$grid$bwdh[j],
            krnl = objt$grid$krnl[j]
        )$longvar * (T - 1L) / T

        # Package calculation with a zero prepended.

        ref3 <- lrvar::lrvar(
            tsrs = c(0, tsrs),
            band = objt$grid$bwdh[j],
            krnl = objt$grid$krnl[j]
        )$longvar

        label <- sprintf(
            "PO normalization: T=%d, M=%g, kernel=%s",
            T,
            objt$grid$bwdh[j],
            objt$grid$krnl[j]
        )

        check_equal(lvar[j], ref1, label, tol)
        check_equal(lvar[j], ref2, label, tol)
        check_equal(lvar[j], ref3, label, tol)
    }
}

cat("Phillips-Ouliaris normalization tests passed.\n")


# -----------------------------------------------------------------------------
# 7. Summary
# -----------------------------------------------------------------------------

cat("\nAll numerical tests passed.\n")
