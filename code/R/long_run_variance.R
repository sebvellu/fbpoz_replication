# Calculate uncentered sample autocovariances using the
# fast Fourier transform.
#
# Arguments:
#   tsrs: Numeric vector of time series observations.
#   norm: Normalization factor.
#
# Returns:
#   Numeric vector of autocovariances for lags
#   0, ..., length(tsrs) - 1.

autocovariances <- function(tsrs, norm = length(tsrs)) {

    stopifnot(
        is.numeric(tsrs),
        is.null(dim(tsrs)),
        length(tsrs) >= 1L,
        all(is.finite(tsrs)),
        is.numeric(norm),
        length(norm) == 1L,
        is.finite(norm),
        norm > 0
    )

    lgth <- length(tsrs)

    # Zero padding to avoid circular autocovariances.
    nfft <- stats::nextn(2 * lgth - 1L)

    # Fourier transform of the zero-padded time series.
    ft <- stats::fft(c(
        tsrs,
        numeric(nfft - lgth)
    ))

    # Inverse Fourier transform of the squared modulus.
    acvm <- Re(stats::fft(
        Mod(ft)^2,
        inverse = TRUE
    ))

    # Retain nonnegative lags and normalize.
    return(acvm[seq_len(lgth)] / (nfft * norm))
}


# Calculate long-run variance estimates simultaneously
# for multiple kernel-bandwidth combinations.
#
# Arguments:
#   tsrs: Numeric vector of time series observations.
#   wght: Precomputed kernel weight matrix.
#   norm: Normalization factor.
#
# Returns:
#   Numeric vector of long-run variance estimates,
#   ordered according to the columns of wght.

long_run_variance <- function(
    tsrs, wght, norm = length(tsrs)
) {

    stopifnot(
        is.matrix(wght),
        is.numeric(wght),
        nrow(wght) == length(tsrs)
    )

    acvm <- autocovariances(tsrs, norm)

    return(drop(crossprod(wght, acvm)))
}
