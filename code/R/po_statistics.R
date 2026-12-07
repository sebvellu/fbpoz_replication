# Calculation of the original and modified
# Phillips-Ouliaris non-cointegration Z-tests.


# -----------------------------------------------------------------------------
# 1. OLS residuals
# -----------------------------------------------------------------------------

# Calculate OLS residuals from the cointegrating regression.
#
# Arguments:
#   yvls: Numeric vector of dependent variable observations.
#   xvls: Matrix of integrated regressors, or NULL.
#   dvls: Matrix of deterministic regressors, or NULL.
#
# Returns:
#   Numeric vector of OLS residuals.

po_residuals <- function(
    yvls, xvls = NULL, dvls = NULL
) {

    stopifnot(
        is.numeric(yvls),
        is.null(dim(yvls)),
        length(yvls) >= 3L,
        all(is.finite(yvls))
    )

    lgth <- length(yvls)

    if (!is.null(xvls)) {

        xvls <- as.matrix(xvls)

        stopifnot(
            is.numeric(xvls),
            nrow(xvls) == lgth,
            all(is.finite(xvls))
        )
    }

    if (!is.null(dvls)) {

        dvls <- as.matrix(dvls)

        stopifnot(
            is.numeric(dvls),
            nrow(dvls) == lgth,
            all(is.finite(dvls))
        )
    }

    if (is.null(dvls) && is.null(xvls)) {

        return(yvls)
    }

    # Remove deterministic components.

    if (!is.null(dvls) && ncol(dvls) > 0L) {

        qrd <- qr(dvls)

        if (qrd$rank < ncol(dvls)) {

            stop(
                "Deterministic regressors are rank deficient."
            )
        }

        yvls <- qr.resid(qrd, yvls)

        if (!is.null(xvls) && ncol(xvls) > 0L) {

            # Column norms before detrending.

            nrmo <- sqrt(colSums(xvls^2))

            # Remove deterministic components.

            xvls <- qr.resid(qrd, xvls)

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
    }

    # Remove integrated regressor components.

    if (!is.null(xvls) && ncol(xvls) > 0L) {

        qrx <- qr(xvls)

        if (qrx$rank < ncol(xvls)) {

            stop(
                paste0(
                    "Detrended integrated regressors ",
                    "are rank deficient."
                )
            )
        }

        yvls <- qr.resid(qrx, yvls)
    }

    return(drop(yvls))
}


# -----------------------------------------------------------------------------
# 2. Components of the PO statistics
# -----------------------------------------------------------------------------

# Calculate quantities shared across kernels and bandwidths.
#
# Arguments:
#   rsds: Numeric vector of OLS residuals.
#
# Returns:
#   A list containing the autoregressive coefficient
#   estimates, residual sequences, short-run variance,
#   DF-type statistics and endpoint quantities.

po_components <- function(rsds) {

    stopifnot(
        is.numeric(rsds),
        is.null(dim(rsds)),
        length(rsds) >= 3L,
        all(is.finite(rsds))
    )

    lgth <- length(rsds)

    # Dependent variable and lagged regressor.

    regd <- rsds[-1L]
    regr <- rsds[-lgth]

    # Sum of squared lagged residuals.

    ssrr <- sum(regr^2)

    if (!is.finite(ssrr) || ssrr <= 0) {
        stop("Invalid sum of squared lagged residuals.")
    }

    # Scaled sum of squared lagged residuals.

    qval <- ssrr / lgth^2

    # Estimate alpha - 1 directly.

    dlta <- sum(regr * (regd - regr)) / ssrr

    coef <- 1 + dlta

    # Original autoregressive residuals.

    rsdo <- (regd - regr) - dlta * regr

    # Short-run variance of the original residuals.

    svro <- sum(rsdo^2) / lgth

    if (!is.finite(svro) || svro <= 0) {
        stop("Invalid short-run variance estimate.")
    }

    # Modified autoregressive coefficient.

    dltm <- dlta + lgth * svro / (2 * ssrr)

    cffm <- 1 + dltm

    # Modified autoregressive residuals.

    rsdm <- (regd - regr) - dltm * regr

    # Uncorrected Dickey-Fuller-type statistics.

    zcf <- lgth * dlta

    zts <- dlta / sqrt(svro / ssrr)

    # Scaled endpoint difference.

    endp <- (rsds[lgth]^2 - rsds[1L]^2) / lgth

    return(list(
        lgth = lgth,
        ssrr = ssrr,
        qval = qval,
        coef = coef,
        cffm = cffm,
        dlta = dlta,
        dltm = dltm,
        rsdo = rsdo,
        rsdm = rsdm,
        svro = svro,
        endp = endp,
        zcf = zcf,
        zts = zts
    ))
}


# -----------------------------------------------------------------------------
# 3. Original and modified PO statistics
# -----------------------------------------------------------------------------

# Calculate PO statistics simultaneously for multiple
# kernel-bandwidth combinations.
#
# Arguments:
#   rsds: Numeric vector of OLS residuals.
#   wght: Precomputed kernel weight matrix.
#   type: Statistics to calculate: "original", "modified",
#         or "both".
#
# Returns:
#   A list containing the original and/or modified PO
#   statistics and the uncorrected DF-type statistics.

po_statistics <- function(
    rsds, wght, type = c("both", "original", "modified")
) {

    type <- match.arg(type)

    comp <- po_components(rsds)

    stopifnot(
        is.matrix(wght),
        is.numeric(wght),
        nrow(wght) == comp$lgth - 1L
    )

    # Common finite sample correction.

    corr <- comp$lgth * comp$dlta^2 / 2

    # Uncorrected Dickey-Fuller-type statistics.

    res <- list(
        df = c(
            zcf = comp$zcf,
            zts = comp$zts
        )
    )

    # Original PO statistics.

    if (type %in% c("both", "original")) {

        lvro <- long_run_variance(
            tsrs = comp$rsdo,
            wght = wght,
            norm = comp$lgth
        )

        if (any(!is.finite(lvro) | lvro <= 0)) {
            stop("Invalid original long-run variance estimate.")
        }

        zcf <- (comp$endp - lvro) /
            (2 * comp$qval) - corr

        zts <- sqrt(comp$qval / lvro) * zcf

        res$original <- cbind(
            zcf = zcf,
            zts = zts
        )
    }

    # Modified PO statistics.

    if (type %in% c("both", "modified")) {

        lvrm <- long_run_variance(
            tsrs = comp$rsdm,
            wght = wght,
            norm = comp$lgth
        )

        if (any(!is.finite(lvrm) | lvrm <= 0)) {
            stop("Invalid modified long-run variance estimate.")
        }

        zcfm <- (comp$endp - lvrm) /
            (2 * comp$qval) - corr

        ztsm <- sqrt(comp$qval / lvrm) * zcfm

        res$modified <- cbind(
            zcfm = zcfm,
            ztsm = ztsm
        )
    }

    return(res)
}
