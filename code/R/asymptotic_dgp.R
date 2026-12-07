# Data-generating processes for the critical value
# and local asymptotic power simulations.
#
# The limiting distributions are approximated using
# Gaussian integrated and near-integrated processes.


# -----------------------------------------------------------------------------
# 1. Deterministic regressors
# -----------------------------------------------------------------------------

# Construct polynomial deterministic regressors.
#
# Arguments:
#   lgth: Sample size.
#   dmax: Maximum number of deterministic regressors.
#
# Returns:
#   Matrix with columns 1, t, t^2, ...,
#   or NULL if dmax = 0.

deterministic_regressors <- function(lgth, dmax = 2L) {

    stopifnot(
        is.numeric(lgth),
        length(lgth) == 1L,
        is.finite(lgth),
        lgth >= 1L,
        lgth == floor(lgth),
        is.numeric(dmax),
        length(dmax) == 1L,
        is.finite(dmax),
        dmax >= 0L,
        dmax == floor(dmax)
    )

    if (dmax == 0L) {
        return(NULL)
    }

    dvls <- outer(
        seq_len(lgth),
        seq_len(dmax) - 1L,
        "^"
    )

    return(dvls)
}


# -----------------------------------------------------------------------------
# 2. Gaussian innovations and integrated regressors
# -----------------------------------------------------------------------------

# Generate innovations once per Monte Carlo replication.
#
# Arguments:
#   lgth: Sample size.
#   xmax: Maximum number of integrated regressors.
#
# Returns:
#   init: Matrix of independent Gaussian innovations.
#   xvls: Matrix of integrated regressors.
#   csmx: Matrix of cumulative sums across regressor
#         innovations.

asymptotic_innovations <- function(lgth, xmax) {

    stopifnot(
        is.numeric(lgth),
        length(lgth) == 1L,
        is.finite(lgth),
        lgth >= 3L,
        lgth == floor(lgth),
        is.numeric(xmax),
        length(xmax) == 1L,
        is.finite(xmax),
        xmax >= 0L,
        xmax == floor(xmax)
    )

    # Independent Gaussian innovations.
    #
    # The first column corresponds to the innovation
    # of the dependent variable.

    init <- matrix(
        rnorm(lgth * (xmax + 1L)),
        nrow = lgth,
        ncol = xmax + 1L
    )

    # No integrated regressors.

    if (xmax == 0L) {

        return(list(
            init = init,
            xvls = NULL,
            csmx = NULL
        ))
    }

    # Innovations of the integrated regressors.

    vvls <- init[, -1L, drop = FALSE]

    # Cumulative sums over time.

    xvls <- apply(vvls, 2L, cumsum)

    # Cumulative sums across regressor innovations.
    #
    # Column n contains the sum of the innovations
    # of the first n integrated regressors.

    csmx <- vvls

    if (xmax > 1L) {

        for (j in 2:xmax) {

            csmx[, j] <- csmx[, j - 1L] + vvls[, j]
        }
    }

    return(list(
        init = init,
        xvls = xvls,
        csmx = csmx
    ))
}


# -----------------------------------------------------------------------------
# 3. Innovations of the dependent variable
# -----------------------------------------------------------------------------

# Construct innovations with the desired squared
# multiple correlation coefficient.
#
# Arguments:
#   objt: Output of asymptotic_innovations().
#   xnum: Number of integrated regressors.
#   rho2: Squared multiple correlation coefficient.
#
# Returns:
#   Numeric vector of innovations.

asymptotic_errors <- function(objt, xnum, rho2 = 0) {

    stopifnot(
        is.numeric(xnum),
        length(xnum) == 1L,
        is.finite(xnum),
        xnum >= 0L,
        xnum == floor(xnum),
        xnum <= ncol(objt$init) - 1L,
        is.numeric(rho2),
        length(rho2) == 1L,
        is.finite(rho2),
        rho2 >= 0,
        rho2 < 1
    )

    if (xnum == 0L && rho2 != 0) {

        stop(
            "rho2 must be zero without integrated regressors."
        )
    }

    # Independent innovations.

    if (rho2 == 0) {
        return(objt$init[, 1L])
    }

    # Correlated innovations.

    corr <- sqrt(rho2 / (1 - rho2)) / sqrt(xnum)

    wvls <- objt$init[, 1L] +
        corr * objt$csmx[, xnum]

    return(wvls)
}


# -----------------------------------------------------------------------------
# 4. Integrated and near-integrated dependent variable
# -----------------------------------------------------------------------------

# Generate the dependent variable according to
#
#   y[t] = (1 - cval / T) * y[t - 1] + w[t],
#
# with initial condition y[0] = 0.
#
# Arguments:
#   wvls: Numeric vector of innovations.
#   cval: Local-to-unity parameter.
#
# Returns:
#   Numeric vector of dependent variable observations.

local_to_unity_response <- function(wvls, cval = 0) {

    stopifnot(
        is.numeric(wvls),
        is.null(dim(wvls)),
        length(wvls) >= 3L,
        all(is.finite(wvls)),
        is.numeric(cval),
        length(cval) == 1L,
        is.finite(cval),
        cval >= 0
    )

    lgth <- length(wvls)

    # Integrated process.

    if (cval == 0) {
        return(cumsum(wvls))
    }

    # Near-integrated process.

    alfa <- 1 - cval / lgth

    yvls <- stats::filter(
        wvls,
        filter = alfa,
        method = "recursive",
        init = 0
    )

    return(as.numeric(yvls))
}

asymptotic_response <- local_to_unity_response
