# Auxiliary functions for the Monte Carlo simulations.


# -----------------------------------------------------------------------------
# 1. Prepare deterministic regressors
# -----------------------------------------------------------------------------

# Precompute the QR decompositions of the deterministic
# regressors for all requested deterministic specifications.
#
# Arguments:
#   lgth: Sample size.
#   dnum: Numbers of deterministic regressors.
#
# Returns:
#   Named list containing the QR decompositions.
#   The element corresponding to dnum = 0 is NULL.

prepare_deterministics <- function(lgth, dnum = 0:2) {

    stopifnot(
        is.numeric(lgth),
        length(lgth) == 1L,
        is.finite(lgth),
        lgth >= 3L,
        lgth == floor(lgth),
        is.numeric(dnum),
        length(dnum) >= 1L,
        all(is.finite(dnum)),
        all(dnum >= 0L),
        all(dnum == floor(dnum)),
        all(dnum < lgth),
        !anyDuplicated(dnum)
    )

    dvls <- deterministic_regressors(
        lgth = lgth,
        dmax = max(dnum)
    )

    qrdv <- vector("list", length(dnum))

    names(qrdv) <- as.character(dnum)

    for (j in seq_along(dnum)) {

        q <- dnum[j]

        if (q > 0L) {

            temp <- qr(
                dvls[, seq_len(q), drop = FALSE]
            )

            if (temp$rank < q) {

                stop(
                    "Deterministic regressors are rank deficient."
                )
            }

            qrdv[[j]] <- temp
        }
    }

    return(qrdv)
}


# -----------------------------------------------------------------------------
# 2. Prepare regression
# -----------------------------------------------------------------------------

# Precompute the QR decomposition of the integrated
# regressors after removing the deterministic components.
#
# Arguments:
#   lgth: Sample size.
#   xvls: Matrix of integrated regressors, or NULL.
#   qrdv: QR decomposition of the deterministic
#         regressors, or NULL.
#
# Returns:
#   List containing the sample size and the two
#   QR decompositions.

prepare_regression <- function(
    lgth, xvls = NULL, qrdv = NULL
) {

    stopifnot(
        is.numeric(lgth),
        length(lgth) == 1L,
        is.finite(lgth),
        lgth >= 3L,
        lgth == floor(lgth)
    )

    # Number of deterministic regressors.

    dnum <- 0L

    if (!is.null(qrdv)) {

        stopifnot(
            inherits(qrdv, "qr"),
            nrow(qrdv$qr) == lgth,
            qrdv$rank == ncol(qrdv$qr)
        )

        dnum <- ncol(qrdv$qr)
    }

    # Number of integrated regressors.

    xnum <- 0L

    if (!is.null(xvls)) {

        xvls <- as.matrix(xvls)

        stopifnot(
            is.numeric(xvls),
            nrow(xvls) == lgth,
            all(is.finite(xvls))
        )

        xnum <- ncol(xvls)
    }

    # Require positive residual degrees of freedom.

    stopifnot(dnum + xnum < lgth)

    # QR decomposition of the detrended
    # integrated regressors.

    qrxv <- NULL

    if (xnum > 0L) {

        if (!is.null(qrdv)) {

            # Column norms before detrending.

            nrmo <- sqrt(colSums(xvls^2))

            # Remove deterministic components.

            xvls <- qr.resid(qrdv, xvls)

            # Column norms after detrending.

            nrmd <- sqrt(colSums(xvls^2))

            # Detect integrated regressors numerically
            # contained in the deterministic span.

            if (any(nrmd <= 1e-7 * nrmo)) {

                stop(
                    paste0(
                        "Integrated regressors are numerically ",
                        "contained in the deterministic span."
                    )
                )
            }
        }

        qrxv <- qr(xvls)

        if (qrxv$rank < xnum) {

            stop(
                paste0(
                    "Detrended integrated regressors ",
                    "are rank deficient."
                )
            )
        }
    }

    return(list(
        lgth = lgth,
        dnum = dnum,
        xnum = xnum,
        qrdv = qrdv,
        qrxv = qrxv
    ))
}


# -----------------------------------------------------------------------------
# 3. Regression residuals
# -----------------------------------------------------------------------------

# Calculate regression residuals using previously
# constructed QR decompositions.
#
# Arguments:
#   yvls: Numeric vector or matrix of dependent variables.
#   regr: Output of prepare_regression().
#
# Returns:
#   Numeric vector or matrix of regression residuals,
#   depending on the dimensions of yvls.

regression_residuals <- function(yvls, regr) {

    stopifnot(
        is.numeric(yvls),
        is.null(dim(yvls)) || is.matrix(yvls),
        NROW(yvls) == regr$lgth,
        all(is.finite(yvls))
    )

    # Remove deterministic components.

    if (!is.null(regr$qrdv)) {

        yvls <- qr.resid(regr$qrdv, yvls)
    }

    # Remove integrated regressor components.

    if (!is.null(regr$qrxv)) {

        yvls <- qr.resid(regr$qrxv, yvls)
    }

    return(yvls)
}
