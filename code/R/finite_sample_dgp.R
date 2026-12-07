# Data-generating processes for the empirical null rejection
# and finite sample power simulations.


# -----------------------------------------------------------------------------
# 1. Gaussian innovations and integrated regressors
# -----------------------------------------------------------------------------

# Generate innovations once per Monte Carlo replication.
#
# Arguments:
#   lgth: Sample size.
#   xnum: Number of integrated regressors.
#   macv: MA(1) coefficient of the regressor innovations.
#
# Returns:
#   init: Matrix of independent Gaussian innovations.
#   csmx: Row sums of the Gaussian regressor innovations.
#   vvls: MA(1) regressor innovations.
#   xvls: Matrix of integrated regressors.

finite_sample_innovations <- function(
    lgth, xnum = 2L, macv = 0.5
) {

    stopifnot(
        is.numeric(lgth),
        length(lgth) == 1L,
        is.finite(lgth),
        lgth >= 3L,
        lgth == floor(lgth),
        is.numeric(xnum),
        length(xnum) == 1L,
        is.finite(xnum),
        xnum >= 1L,
        xnum == floor(xnum),
        is.numeric(macv),
        length(macv) == 1L,
        is.finite(macv)
    )

    # Independent Gaussian innovations.
    #
    # The first column corresponds to the innovation
    # specific to the dependent variable.

    init <- matrix(
        rnorm(lgth * (xnum + 1L)),
        nrow = lgth,
        ncol = xnum + 1L
    )

    # Gaussian innovations of the integrated regressors.

    vvls <- init[, -1L, drop = FALSE]

    # Row sums of the original Gaussian innovations.
    #
    # These must be calculated before applying the
    # MA(1) filter.

    csmx <- rowSums(vvls)

    # MA(1) regressor innovations.
    #
    # Presample innovations are initialized at zero.

    vvls <- vvls + macv * rbind(
        numeric(xnum),
        vvls[-lgth, , drop = FALSE]
    )

    # Integrated regressors.

    xvls <- apply(vvls, 2L, cumsum)

    return(list(
        init = init,
        csmx = csmx,
        vvls = vvls,
        xvls = xvls
    ))
}


# -----------------------------------------------------------------------------
# 2. Innovations of the ARMA process
# -----------------------------------------------------------------------------

# Construct innovations of the ARMA process according to
#
#   eps[t] = init[t, 1] + psi * csmx[t].
#
# Arguments:
#   objt: Output of finite_sample_innovations().
#   psi: Endogeneity parameter.
#
# Returns:
#   Numeric vector of innovations.

finite_sample_errors <- function(objt, psi = 0) {

    stopifnot(
        is.numeric(psi),
        length(psi) == 1L,
        is.finite(psi)
    )

    if (psi == 0) {
        return(objt$init[, 1L])
    }

    evls <- objt$init[, 1L] + psi * objt$csmx

    return(evls)
}


# -----------------------------------------------------------------------------
# 3. ARMA(1,1) process
# -----------------------------------------------------------------------------

# Generate the ARMA process according to
#
#   w[t] = arcf * w[t - 1] + eps[t] + macf * eps[t - 1],
#
# with initial conditions w[0] = eps[0] = 0.
#
# Arguments:
#   evls: Numeric vector of innovations.
#   arcf: AR(1) coefficient.
#   macf: MA(1) coefficient.
#
# Returns:
#   Numeric vector of ARMA(1,1) observations.

finite_sample_arma <- function(
    evls, arcf = 0, macf = 0
) {

    stopifnot(
        is.numeric(evls),
        is.null(dim(evls)),
        length(evls) >= 3L,
        all(is.finite(evls)),
        is.numeric(arcf),
        length(arcf) == 1L,
        is.finite(arcf),
        abs(arcf) < 1,
        is.numeric(macf),
        length(macf) == 1L,
        is.finite(macf)
    )

    lgth <- length(evls)

    # Apply the MA(1) filter.

    if (macf == 0) {

        wvls <- evls

    } else {

        wvls <- evls + macf * c(
            0,
            evls[-lgth]
        )
    }

    # Apply the AR(1) filter.

    if (arcf != 0) {

        wvls <- as.numeric(stats::filter(
            wvls,
            filter = arcf,
            method = "recursive",
            init = 0
        ))
    }

    return(wvls)
}
