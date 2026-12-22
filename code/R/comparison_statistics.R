# Statistics of the comparison simulation.
#
# The comparison considers five t-type tests, calculated from the same
# OLS residuals of the cointegrating regression:
#
#   original  Z_t with the kernel and bandwidth fraction of the design.
#   modified  Z_t^m with the kernel and bandwidth fraction of the design.
#   nw        Z_t with the Newey and West (1994) bandwidth (PO-NW).
#   and       Z_t with the Andrews (1991) bandwidth (PO-AND).
#   adf       Residual-based ADF t-test, lag length from the modified AIC
#             of Ng and Perron (2001).


# -----------------------------------------------------------------------------
# 1. Z_t with a data-dependent bandwidth
# -----------------------------------------------------------------------------

# The bandwidth is calculated by lrvar::lrvar() from the residuals of the
# first-order autoregression of the OLS residuals, i.e. from the series
# entering the long-run variance estimator of the original PO statistics.
#
# With N = T - 1 observations, autocovariances g[j] and the Bartlett kernel
# (weights 1 - j / M for lags j < M):
#
#   "nw":  M = 1.1447 * ((s1 / s0)^2 * N)^(1/3), with
#          s1 = 2 * sum(j * g[j]), s0 = g[0] + 2 * sum(g[j]) and
#          pilot lags j = 1, ..., floor(4 * (N / 100)^(2/9)).
#   "and": M = 1.1447 * (a * N)^(1/3), with
#          a = 4 * r^2 / ((1 - r)^2 * (1 + r)^2) and the AR(1)
#          coefficient r estimated by OLS.
#
# M is not rounded and not bounded, and there is no prewhitening.
#
# Arguments:
#   comp: Output of po_components().
#   krnl: Kernel identifier.
#   band: Bandwidth rule, "nw" or "and".
#
# Returns:
#   Named vector with the statistic and the bandwidth.

data_dependent_zts <- function(comp, krnl = "ba", band = c("nw", "and")) {

    band <- match.arg(band)

    temp <- lrvar::lrvar(
        tsrs = comp$rsdo,
        krnl = krnl,
        band = band
    )

    # Normalize by T, consistent with po_statistics().

    lvar <- temp$longvar * length(comp$rsdo) / comp$lgth

    if (!is.finite(lvar) || lvar <= 0) {
        stop("Invalid long-run variance estimate.")
    }

    zcf <- (comp$endp - lvar) / (2 * comp$qval) -
        comp$lgth * comp$dlta^2 / 2

    return(c(
        zts = sqrt(comp$qval / lvar) * zcf,
        bwdh = temp$bwdh
    ))
}


# -----------------------------------------------------------------------------
# 2. Residual-based ADF t-test
# -----------------------------------------------------------------------------

# Maximum lag length int(12 * (T / 100)^(1/4)) of Ng and Perron (2001).

adf_max_lag <- function(lgth) {

    return(as.integer(floor(12 * (lgth / 100)^(1 / 4))))
}


# Residual-based ADF t-statistic with the lag length minimizing the
# modified AIC of Ng and Perron (2001).
#
# The regressions for k = 0, ..., kmax are
#
#   diff(u)[t] = a * u[t - 1] + sum(d[j] * diff(u)[t - j]) + error,
#
# without deterministic components, since these have been removed by the
# cointegrating regression. The criterion is
#
#   log(s2[k]) + 2 * (tau[k] + k) / N,
#   tau[k] = a[k]^2 * sum(u[t - 1]^2) / s2[k],
#
# where s2[k] is the residual sum of squares divided by N, and all
# regressions use the same N = T - 1 - kmax observations. The t-statistic
# is calculated from the regression with the selected lag length, using
# all T - 1 - k available observations and the usual OLS standard error.
#
# Arguments:
#   rsds: Numeric vector of OLS residuals.
#   kmax: Maximum lag length.
#
# Returns:
#   Named vector with the t-statistic and the selected lag length.

adf_statistic <- function(rsds, kmax = adf_max_lag(length(rsds))) {

    lgth <- length(rsds)

    stopifnot(
        is.numeric(rsds),
        is.null(dim(rsds)),
        all(is.finite(rsds)),
        kmax >= 0L,
        kmax == floor(kmax),
        lgth - 1L - kmax > kmax + 1L
    )

    rsds <- as.numeric(rsds)

    # Column 1 contains diff(u)[t], column j + 1 contains diff(u)[t - j].

    lags <- stats::embed(diff(rsds), kmax + 1L)

    nobs <- nrow(lags)

    ulag <- rsds[(kmax + 1L):(lgth - 1L)]

    # The regressions are nested. With the lagged level in the first
    # column, all of them follow from a single QR decomposition.

    qrd <- qr(cbind(ulag, lags[, -1L]), tol = 1e-12)

    if (qrd$rank < kmax + 1L) {
        stop("ADF regressors are rank deficient.")
    }

    effc <- qr.qty(qrd, lags[, 1L])

    indx <- seq_len(kmax + 1L)

    # Residual variances for k = 0, ..., kmax.

    svar <- (sum(effc[-indx]^2) + rev(cumsum(rev(c(effc[indx][-1L]^2, 0))))) /
        nobs

    # Coefficients of the lagged level for k = 0, ..., kmax. The first row
    # of the inverse of a leading block of an upper triangular matrix is
    # the leading part of the first row of the inverse.

    rinv <- backsolve(
        qr.R(qrd),
        diag(kmax + 1L)
    )[1L, ]

    coef <- cumsum(rinv * effc[indx])

    maic <- log(svar) +
        2 * (coef^2 * sum(ulag^2) / svar + indx - 1L) / nobs

    klag <- which.min(maic) - 1L

    # Re-estimate with all available observations.

    lags <- stats::embed(diff(rsds), klag + 1L)

    # The lagged level is placed last, so that its coefficient and
    # standard error follow from the last diagonal element of R.

    qrd <- qr(
        cbind(lags[, -1L], rsds[(klag + 1L):(lgth - 1L)]),
        tol = 1e-12
    )

    if (qrd$rank < klag + 1L) {
        stop("ADF regressors are rank deficient.")
    }

    effc <- qr.qty(qrd, lags[, 1L])

    indx <- seq_len(klag + 1L)

    serr <- sqrt(sum(effc[-indx]^2) / (nrow(lags) - klag - 1L))

    sgns <- sign(qrd$qr[klag + 1L, klag + 1L])

    return(c(
        adf = sgns * effc[klag + 1L] / serr,
        klag = klag
    ))
}


# -----------------------------------------------------------------------------
# 3. Collect the statistics of the comparison simulation
# -----------------------------------------------------------------------------

# Calculate the statistics for one residual sequence, ordered according
# to simulation_stat_grid().
#
# Arguments:
#   rsds: Numeric vector of OLS residuals.
#   wght: Precomputed kernel weights of the fixed bandwidth.
#   krnl: Kernel identifier.
#   kmax: Maximum lag length of the ADF regression.

comparison_statistics <- function(rsds, wght, krnl, kmax) {

    stat <- po_statistics(
        rsds = rsds,
        wght = wght,
        type = "both"
    )

    comp <- po_components(rsds)

    return(c(
        stat$original[[1L, "zts"]],
        stat$modified[[1L, "ztsm"]],
        data_dependent_zts(comp, krnl, "nw")[["zts"]],
        data_dependent_zts(comp, krnl, "and")[["zts"]],
        adf_statistic(rsds, kmax)[["adf"]]
    ))
}
