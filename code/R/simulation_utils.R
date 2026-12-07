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

# -----------------------------------------------------------------------------
# 4. Validate simulation configurations
# -----------------------------------------------------------------------------

# Validate the statistical design and computational settings
# of a simulation configuration.

validate_config <- function(conf) {

    stopifnot(
        is.list(conf),
        all(
            c("simulation", "design", "computation") %in%
                names(conf)
        )
    )

    simu <- conf$simulation
    dsgn <- conf$design
    comp <- conf$computation

    stopifnot(
        is.list(simu),
        is.list(dsgn),
        is.list(comp)
    )

    # Auxiliary validation functions.

    is_integer_scalar <- function(x, lower = 0L) {

        is.numeric(x) &&
            length(x) == 1L &&
            is.finite(x) &&
            x >= lower &&
            x == floor(x)
    }

    is_numeric_grid <- function(x) {

        is.numeric(x) &&
            length(x) >= 1L &&
            all(is.finite(x)) &&
            !anyDuplicated(x)
    }

    is_integer_grid <- function(x, lower = 0L) {

        is_numeric_grid(x) &&
            all(x >= lower) &&
            all(x == floor(x))
    }

    # Simulation settings.

    stopifnot(
        is.character(simu$name),
        length(simu$name) == 1L,
        simu$name %in% c("cv", "lap", "enr", "fsp"),
        is_integer_scalar(simu$size, 1L),
        is_integer_scalar(simu$lgth, 3L),
        is_integer_scalar(simu$seed, 0L),
        simu$seed <= .Machine$integer.max
    )

    # Regression specifications.

    stopifnot(
        is_integer_grid(dsgn$xnum),
        is_integer_grid(dsgn$dnum),
        max(dsgn$xnum) + max(dsgn$dnum) < simu$lgth
    )

    # Local-to-unity parameters.

    stopifnot(
        is_numeric_grid(dsgn$cval),
        all(dsgn$cval >= 0)
    )

    # Kernel and bandwidth specifications.

    stopifnot(
        is.character(dsgn$krnl),
        length(dsgn$krnl) >= 1L,
        all(
            dsgn$krnl %in%
                c("tr", "ba", "pa", "bo", "da", "qs", "th")
        ),
        !anyDuplicated(dsgn$krnl),
        is_numeric_grid(dsgn$bfrc),
        all(dsgn$bfrc > 0),
        all(dsgn$bfrc <= 1)
    )

    # Statistic selection.

    stopifnot(
        is.character(dsgn$type),
        length(dsgn$type) == 1L,
        dsgn$type %in% c("original", "modified", "both"),
        is.logical(dsgn$df),
        length(dsgn$df) == 1L,
        !is.na(dsgn$df)
    )

    # Asymptotic simulation designs.

    if (simu$name %in% c("cv", "lap")) {

        stopifnot(
            is_numeric_grid(dsgn$rho2),
            all(dsgn$rho2 >= 0),
            all(dsgn$rho2 < 1)
        )

        # A nonzero squared multiple correlation requires
        # at least one integrated regressor.

        if (0L %in% dsgn$xnum) {

            stopifnot(all(dsgn$rho2 == 0))
        }
    }

    # Finite sample simulation designs.

    if (simu$name %in% c("enr", "fsp")) {

        stopifnot(
            all(dsgn$xnum >= 1L),
            is_numeric_grid(dsgn$psi),
            is_numeric_grid(dsgn$arcf),
            all(abs(dsgn$arcf) < 1),
            is_numeric_grid(dsgn$macf),
            is.numeric(dsgn$macv),
            length(dsgn$macv) == 1L,
            is.finite(dsgn$macv),
            dsgn$macv != -1
        )
    }

    # Null simulations.

    if (simu$name %in% c("cv", "enr")) {

        stopifnot(
            length(dsgn$cval) == 1L,
            dsgn$cval == 0
        )
    }

    # Computational settings.

    stopifnot(
        is_integer_scalar(comp$block_size, 1L),
        is.character(comp$output_dir),
        length(comp$output_dir) == 1L,
        !is.na(comp$output_dir),
        nzchar(comp$output_dir)
    )

    invisible(TRUE)
}

# -----------------------------------------------------------------------------
# 5. Construct replication blocks
# -----------------------------------------------------------------------------

# Partition the Monte Carlo replication indices into
# consecutive, nonoverlapping blocks.
#
# Arguments:
#   size: Total number of Monte Carlo replications.
#   block_size: Maximum number of replications per block.
#
# Returns:
#   Data frame containing block identifiers, first and last
#   replication indices, and numbers of replications.

simulation_blocks <- function(size, block_size) {

    stopifnot(
        is.numeric(size),
        length(size) == 1L,
        is.finite(size),
        size >= 1L,
        size == floor(size),
        is.numeric(block_size),
        length(block_size) == 1L,
        is.finite(block_size),
        block_size >= 1L,
        block_size == floor(block_size)
    )

    frst <- seq(
        from = 1,
        to = size,
        by = block_size
    )

    last <- pmin(
        frst + block_size - 1L,
        size
    )

    return(data.frame(
        block = seq_along(frst),
        first = frst,
        last = last,
        size = last - frst + 1L
    ))
}

# -----------------------------------------------------------------------------
# 6. Construct the DGP parameter grid
# -----------------------------------------------------------------------------

# Construct all regression and DGP parameter configurations.
# Kernel, bandwidth and statistic specifications are excluded.

simulation_dgp_grid <- function(conf) {

    validate_config(conf)

    simu <- conf$simulation
    dsgn <- conf$design

    if (simu$name %in% c("cv", "lap")) {

        grid <- expand.grid(
            xnum = dsgn$xnum,
            dnum = dsgn$dnum,
            rho2 = dsgn$rho2,
            cval = dsgn$cval,
            KEEP.OUT.ATTRS = FALSE,
            stringsAsFactors = FALSE
        )

    } else {

        grid <- expand.grid(
            xnum = dsgn$xnum,
            dnum = dsgn$dnum,
            psi = dsgn$psi,
            arcf = dsgn$arcf,
            macf = dsgn$macf,
            macv = dsgn$macv,
            cval = dsgn$cval,
            KEEP.OUT.ATTRS = FALSE,
            stringsAsFactors = FALSE
        )
    }

    grid <- cbind(
        scenario = seq_len(nrow(grid)),
        grid
    )

    rownames(grid) <- NULL

    return(grid)
}

# -----------------------------------------------------------------------------
# 7. Construct the statistic parameter grid
# -----------------------------------------------------------------------------

# Construct the statistic specifications for one
# regression residual sequence.
#
# The ordering of the fixed-b statistics corresponds
# to the columnwise vectorization of the matrices
# returned by po_statistics().

simulation_stat_grid <- function(conf) {

    validate_config(conf)

    dsgn <- conf$design

    grid <- list()

    # DF-type statistics.

    if (dsgn$df) {

        grid[["df"]] <- data.frame(
            type = "df",
            stat = c("zcf", "zts"),
            krnl = NA_character_,
            bfrc = NA_real_,
            stringsAsFactors = FALSE
        )
    }

    # Kernel-bandwidth combinations.
    #
    # The bandwidth fraction varies fastest,
    # consistent with kernel_matrix().

    kern <- expand.grid(
        bfrc = dsgn$bfrc,
        krnl = dsgn$krnl,
        KEEP.OUT.ATTRS = FALSE,
        stringsAsFactors = FALSE
    )

    nkrn <- nrow(kern)

    # Original fixed-b statistics.

    if (dsgn$type %in% c("original", "both")) {

        grid[["original"]] <- data.frame(
            type = "original",
            stat = rep(
                c("zcf", "zts"),
                each = nkrn
            ),
            krnl = rep(kern$krnl, 2L),
            bfrc = rep(kern$bfrc, 2L),
            stringsAsFactors = FALSE
        )
    }

    # Modified fixed-b statistics.

    if (dsgn$type %in% c("modified", "both")) {

        grid[["modified"]] <- data.frame(
            type = "modified",
            stat = rep(
                c("zcfm", "ztsm"),
                each = nkrn
            ),
            krnl = rep(kern$krnl, 2L),
            bfrc = rep(kern$bfrc, 2L),
            stringsAsFactors = FALSE
        )
    }

    grid <- do.call(rbind, grid)

    rownames(grid) <- NULL

    grid <- cbind(
        statistic = seq_len(nrow(grid)),
        grid
    )

    return(grid)
}

# -----------------------------------------------------------------------------
# 8. Construct the complete simulation parameter grid
# -----------------------------------------------------------------------------

# Combine the DGP and statistic parameter grids.
#
# Each row identifies one column of the simulation
# output matrix.

simulation_grid <- function(conf) {

    dsgn <- simulation_dgp_grid(conf)

    stat <- simulation_stat_grid(conf)

    ndsg <- nrow(dsgn)

    nsta <- nrow(stat)

    indx <- rep(
        seq_len(ndsg),
        each = nsta
    )

    jndx <- rep(
        seq_len(nsta),
        times = ndsg
    )

    grid <- cbind(
        dsgn[indx, , drop = FALSE],
        stat[jndx, , drop = FALSE]
    )

    rownames(grid) <- NULL

    grid <- cbind(
        column = seq_len(nrow(grid)),
        grid
    )

    return(grid)
}

# -----------------------------------------------------------------------------
# 9. Collect simulation statistics
# -----------------------------------------------------------------------------

# Convert the output of po_statistics() into a numeric
# vector consistent with simulation_stat_grid().

simulation_statistics <- function(
    rsds, wght, type = "both", df = FALSE
) {

    stopifnot(
        is.character(type),
        length(type) == 1L,
        type %in% c("original", "modified", "both"),
        is.logical(df),
        length(df) == 1L,
        !is.na(df)
    )

    stat <- po_statistics(
        rsds = rsds,
        wght = wght,
        type = type
    )

    res <- c(
        if (df) stat$df,
        if (type %in% c("original", "both")) {
            as.vector(stat$original)
        },
        if (type %in% c("modified", "both")) {
            as.vector(stat$modified)
        }
    )

    return(as.numeric(res))
}

# -----------------------------------------------------------------------------
# 10. Initialize a simulation block
# -----------------------------------------------------------------------------

# Allocate a numerical output matrix for a block of
# Monte Carlo replications.
#
# Rows correspond to replications and columns to
# statistic configurations.
#
# Initialize all entries with NA to detect incomplete
# simulation results before saving a block.

initialize_block <- function(size, nsta) {

    stopifnot(
        is.numeric(size),
        length(size) == 1L,
        is.finite(size),
        size >= 1L,
        size == floor(size),
        is.numeric(nsta),
        length(nsta) == 1L,
        is.finite(nsta),
        nsta >= 1L,
        nsta == floor(nsta)
    )

    return(matrix(
        NA_real_,
        nrow = size,
        ncol = nsta
    ))
}
