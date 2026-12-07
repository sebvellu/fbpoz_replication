# Benchmark alternative implementations of regression residualization.
#
# Run from the repository root.
#
# The benchmark compares:
#   1. Repeated QR decompositions.
#   2. Precomputed deterministic QR decompositions.
#   3. Precomputed deterministic and integrated QR decompositions.
#   4. Precomputed QR decompositions and matrix residualization.
#
# Both residualization alone and residualization combined with
# the calculation of the Phillips-Ouliaris statistics are considered.


source("code/R/asymptotic_dgp.R")
source("code/R/finite_sample_dgp.R")
source("code/R/kernel_matrix.R")
source("code/R/long_run_variance.R")
source("code/R/po_statistics.R")
source("code/R/simulation_utils.R")


# -----------------------------------------------------------------------------
# 1. Benchmark settings
# -----------------------------------------------------------------------------

set.seed(42)

lgth <- 500L

xnum <- 2L

dnum <- 1:2

pgrid <- c(0, 0.9)

agrid <- c(-0.4, 0, 0.4)

mgrid <- c(-0.4, 0, 0.4)

cgrid <- seq(0, 100, 2.5)

bgrid <- c(0.02, 0.1, 0.5, 1)

kgrid <- c("ba", "qs")

# Number of pregenerated Monte Carlo replications.

size <- 10L

# Number of repetitions of each benchmark.

nrep <- 3L

# Numerical comparison tolerances.

tol <- 1e-10

atol <- 1e-10


# -----------------------------------------------------------------------------
# 2. Prepare deterministic regressors and kernel weights
# -----------------------------------------------------------------------------

dvls <- deterministic_regressors(
    lgth = lgth,
    dmax = max(dnum)
)

dmat <- lapply(
    dnum,
    function(q) {

        dvls[, seq_len(q), drop = FALSE]
    }
)

names(dmat) <- as.character(dnum)

qrdv <- prepare_deterministics(
    lgth = lgth,
    dnum = dnum
)

kern <- kernel_matrix(
    lgth = lgth - 1L,
    bwdh = lgth * bgrid,
    krnl = kgrid
)

grid <- expand.grid(
    psi = pgrid,
    arcf = agrid,
    macf = mgrid,
    KEEP.OUT.ATTRS = FALSE
)

nscn <- nrow(grid)

ncvl <- length(cgrid)

ndet <- length(dnum)

nreg <- nscn * ncvl * ndet

nkrn <- nrow(kern$grid)

# Two DF statistics and four fixed-b statistics
# for each kernel-bandwidth combination.

nsta <- 2L + 4L * nkrn


# -----------------------------------------------------------------------------
# 3. Pregenerate simulation data
# -----------------------------------------------------------------------------

# Generate the same input data for all benchmark methods.
# Data generation is excluded from the runtime comparisons.

datf <- vector("list", size)

for (i in seq_len(size)) {

    objt <- finite_sample_innovations(
        lgth = lgth,
        xnum = xnum
    )

    ylst <- vector("list", nscn)

    for (j in seq_len(nscn)) {

        evls <- finite_sample_errors(
            objt = objt,
            psi = grid$psi[j]
        )

        wvls <- finite_sample_arma(
            evls = evls,
            arcf = grid$arcf[j],
            macf = grid$macf[j]
        )

        ylst[[j]] <- vapply(
            cgrid,
            function(cval) {

                local_to_unity_response(
                    wvls = wvls,
                    cval = cval
                )
            },
            numeric(lgth)
        )
    }

    datf[[i]] <- list(
        xvls = objt$xvls,
        ylst = ylst
    )
}


# -----------------------------------------------------------------------------
# 4. Auxiliary functions
# -----------------------------------------------------------------------------

# Calculate and collect all PO statistics for one
# regression residual sequence.

collect_statistics <- function(rsds) {

    res <- po_statistics(
        rsds = rsds,
        wght = kern$wght,
        type = "both"
    )

    return(c(
        res$df,
        as.vector(res$original),
        as.vector(res$modified)
    ))
}


# Compare numerical results using absolute and
# relative tolerances.

check_equal <- function(x, y, label) {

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

    return(max(diff))
}


# -----------------------------------------------------------------------------
# 5. Method 1: Repeated QR decompositions
# -----------------------------------------------------------------------------

# Calculate both QR decompositions separately for
# each dependent variable.

benchmark_repeated <- function(objt, stat = FALSE) {

    res <- matrix(
        NA_real_,
        nrow = if (stat) nsta else lgth,
        ncol = nreg
    )

    indx <- 0L

    for (j in seq_len(nscn)) {

        yvls <- objt$ylst[[j]]

        for (q in dnum) {

            for (k in seq_len(ncvl)) {

                rsds <- po_residuals(
                    yvls = yvls[, k],
                    xvls = objt$xvls,
                    dvls = dmat[[as.character(q)]]
                )

                indx <- indx + 1L

                res[, indx] <- if (stat) {

                    collect_statistics(rsds)

                } else {

                    rsds
                }
            }
        }
    }

    return(res)
}


# -----------------------------------------------------------------------------
# 6. Method 2: Precomputed deterministic QR decompositions
# -----------------------------------------------------------------------------

# Reuse the deterministic QR decompositions, but
# prepare the integrated regressor QR decomposition
# separately for each dependent variable.

benchmark_deterministic <- function(objt, stat = FALSE) {

    res <- matrix(
        NA_real_,
        nrow = if (stat) nsta else lgth,
        ncol = nreg
    )

    indx <- 0L

    for (j in seq_len(nscn)) {

        yvls <- objt$ylst[[j]]

        for (q in dnum) {

            for (k in seq_len(ncvl)) {

                regr <- prepare_regression(
                    lgth = lgth,
                    xvls = objt$xvls,
                    qrdv = qrdv[[as.character(q)]]
                )

                rsds <- regression_residuals(
                    yvls = yvls[, k],
                    regr = regr
                )

                indx <- indx + 1L

                res[, indx] <- if (stat) {

                    collect_statistics(rsds)

                } else {

                    rsds
                }
            }
        }
    }

    return(res)
}


# -----------------------------------------------------------------------------
# 7. Method 3: Fully precomputed QR decompositions
# -----------------------------------------------------------------------------

# Prepare the integrated regressor QR decompositions
# once per replication and deterministic specification.
# Residualize each dependent variable separately.

benchmark_precomputed <- function(objt, stat = FALSE) {

    regr <- lapply(
        qrdv,
        function(qrd) {

            prepare_regression(
                lgth = lgth,
                xvls = objt$xvls,
                qrdv = qrd
            )
        }
    )

    res <- matrix(
        NA_real_,
        nrow = if (stat) nsta else lgth,
        ncol = nreg
    )

    indx <- 0L

    for (j in seq_len(nscn)) {

        yvls <- objt$ylst[[j]]

        for (q in dnum) {

            for (k in seq_len(ncvl)) {

                rsds <- regression_residuals(
                    yvls = yvls[, k],
                    regr = regr[[as.character(q)]]
                )

                indx <- indx + 1L

                res[, indx] <- if (stat) {

                    collect_statistics(rsds)

                } else {

                    rsds
                }
            }
        }
    }

    return(res)
}


# -----------------------------------------------------------------------------
# 8. Method 4: Matrix residualization
# -----------------------------------------------------------------------------

# Prepare the integrated regressor QR decompositions
# once per replication and deterministic specification.
# Residualize all dependent variables corresponding
# to the local-to-unity parameter grid simultaneously.

benchmark_matrix <- function(objt, stat = FALSE) {

    regr <- lapply(
        qrdv,
        function(qrd) {

            prepare_regression(
                lgth = lgth,
                xvls = objt$xvls,
                qrdv = qrd
            )
        }
    )

    res <- matrix(
        NA_real_,
        nrow = if (stat) nsta else lgth,
        ncol = nreg
    )

    indx <- 0L

    for (j in seq_len(nscn)) {

        yvls <- objt$ylst[[j]]

        for (q in dnum) {

            rsds <- regression_residuals(
                yvls = yvls,
                regr = regr[[as.character(q)]]
            )

            cols <- indx + seq_len(ncvl)

            if (stat) {

                res[, cols] <- vapply(
                    seq_len(ncvl),
                    function(k) {

                        collect_statistics(rsds[, k])
                    },
                    numeric(nsta)
                )

            } else {

                res[, cols] <- rsds
            }

            indx <- indx + ncvl
        }
    }

    return(res)
}


# -----------------------------------------------------------------------------
# 9. Verify numerical equivalence
# -----------------------------------------------------------------------------

# Verify all benchmark implementations before
# comparing their runtimes.

meth <- list(
    repeated = benchmark_repeated,
    deterministic = benchmark_deterministic,
    precomputed = benchmark_precomputed,
    matrix = benchmark_matrix
)

maxdiff <- matrix(
    0,
    nrow = length(meth),
    ncol = 2L,
    dimnames = list(
        names(meth),
        c("residuals", "statistics")
    )
)

cat("Verifying numerical equivalence ...\n")

for (i in seq_len(size)) {

    ref_res <- benchmark_repeated(
        datf[[i]],
        stat = FALSE
    )

    ref_sta <- benchmark_repeated(
        datf[[i]],
        stat = TRUE
    )

    for (j in names(meth)[-1L]) {

        res <- meth[[j]](
            datf[[i]],
            stat = FALSE
        )

        sta <- meth[[j]](
            datf[[i]],
            stat = TRUE
        )

        maxdiff[j, "residuals"] <- max(
            maxdiff[j, "residuals"],
            check_equal(
                res,
                ref_res,
                paste(j, "residuals", i)
            )
        )

        maxdiff[j, "statistics"] <- max(
            maxdiff[j, "statistics"],
            check_equal(
                sta,
                ref_sta,
                paste(j, "statistics", i)
            )
        )
    }
}

cat("Numerical equivalence tests passed.\n")

cat("\nMaximum absolute numerical differences:\n")

print(maxdiff)


# -----------------------------------------------------------------------------
# 10. Runtime benchmark
# -----------------------------------------------------------------------------

# Each timing includes all pregenerated Monte Carlo
# replications.
#
# Deterministic QR decompositions and kernel weights
# are prepared outside the timed expressions.
#
# Integrated regressor QR decompositions are prepared
# inside the timed expressions.
#
# The execution order is rotated across repetitions
# to reduce systematic order effects.

run_benchmark <- function(stat = FALSE) {

    time <- matrix(
        NA_real_,
        nrow = nrep,
        ncol = length(meth),
        dimnames = list(
            paste0("run_", seq_len(nrep)),
            names(meth)
        )
    )

    for (r in seq_len(nrep)) {

        ordr <- (
            seq_along(meth) + r - 2L
        ) %% length(meth) + 1L

        for (j in ordr) {

            invisible(gc())

            fun <- meth[[j]]

            time[r, j] <- unname(
                system.time({

                    for (i in seq_len(size)) {

                        invisible(
                            fun(datf[[i]], stat = stat)
                        )
                    }

                })["elapsed"]
            )
        }
    }

    return(time)
}


cat("\nBenchmarking residualization ...\n")

time_res <- run_benchmark(stat = FALSE)

cat("\nBenchmarking residualization and PO statistics ...\n")

time_sta <- run_benchmark(stat = TRUE)


# -----------------------------------------------------------------------------
# 11. Summarize benchmark results
# -----------------------------------------------------------------------------

summarize_benchmark <- function(time) {

    medn <- apply(time, 2L, median)

    return(data.frame(
        method = names(medn),
        min_seconds = apply(time, 2L, min),
        median_seconds = medn,
        max_seconds = apply(time, 2L, max),
        seconds_per_replication = medn / size,
        speedup = unname(medn["repeated"]) / medn,
        row.names = NULL
    ))
}

res_res <- summarize_benchmark(time_res)

res_sta <- summarize_benchmark(time_sta)

cat("\n--- Benchmark settings ---\n")

cat("Sample size:", lgth, "\n")

cat("Monte Carlo replications:", size, "\n")

cat("Benchmark repetitions:", nrep, "\n")

cat("Regression residual sequences per replication:", nreg, "\n")

cat("Statistics per residual sequence:", nsta, "\n")

cat("Statistics per replication:", nreg * nsta, "\n")


cat("\n--- Individual timings: residualization ---\n")

print(time_res)

cat("\n--- Summary: residualization ---\n")

print(
    res_res,
    digits = 6L,
    row.names = FALSE
)


cat("\n--- Individual timings: residualization and PO statistics ---\n")

print(time_sta)

cat("\n--- Summary: residualization and PO statistics ---\n")

print(
    res_sta,
    digits = 6L,
    row.names = FALSE
)


# -----------------------------------------------------------------------------
# 12. Extrapolate runtime to the FSP simulation
# -----------------------------------------------------------------------------

# These estimates exclude data generation, output
# storage, initialization and other simulation overhead.

fsp_size <- 5000L

runtime <- data.frame(
    method = res_sta$method,
    estimated_seconds =
        res_sta$seconds_per_replication * fsp_size,
    estimated_minutes =
        res_sta$seconds_per_replication * fsp_size / 60,
    estimated_hours =
        res_sta$seconds_per_replication * fsp_size / 3600
)

cat("\n--- Estimated computational runtime for FSP ---\n")

cat("Monte Carlo replications:", fsp_size, "\n")

print(
    runtime,
    digits = 6L,
    row.names = FALSE
)

cat("\nBenchmark completed successfully.\n")
