# Computational benchmark for long-run variance estimation.
#
# Run from the repository root.

source("code/R/kernel_matrix.R")
source("code/R/long_run_variance.R")


# -----------------------------------------------------------------------------
# 1. Direct autocovariance calculation
# -----------------------------------------------------------------------------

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


# -----------------------------------------------------------------------------
# 2. Benchmark settings
# -----------------------------------------------------------------------------

set.seed(42)

lgth <- 1000L
size <- 100L

bfrc <- seq_len(50L) / 50

krnl <- c("ba", "pa", "bo", "da", "qs")

objt <- kernel_matrix(
    lgth = lgth - 1L,
    bwdh = lgth * bfrc,
    krnl = krnl
)

# Generate identical residual sequences for all methods.

tsrs <- matrix(
    rnorm((lgth - 1L) * size),
    nrow = lgth - 1L,
    ncol = size
)


# -----------------------------------------------------------------------------
# 3. Benchmark repeated calls to lrvar
# -----------------------------------------------------------------------------

time_package <- system.time({

    res_package <- vapply(
        seq_len(size),
        function(i) {

            vapply(
                seq_len(nrow(objt$grid)),
                function(j) {

                    lrvar::lrvar(
                        tsrs = tsrs[, i],
                        band = objt$grid$bwdh[j],
                        krnl = objt$grid$krnl[j]
                    )$longvar * (lgth - 1L) / lgth

                },
                numeric(1L)
            )
        },
        numeric(nrow(objt$grid))
    )

})


# -----------------------------------------------------------------------------
# 4. Benchmark direct autocovariance calculation
# -----------------------------------------------------------------------------

time_direct <- system.time({

    res_direct <- vapply(
        seq_len(size),
        function(i) {

            acvm <- autocovariances_direct(
                tsrs = tsrs[, i],
                norm = lgth
            )

            drop(crossprod(objt$wght, acvm))
        },
        numeric(nrow(objt$grid))
    )

})


# -----------------------------------------------------------------------------
# 5. Benchmark FFT-based autocovariance calculation
# -----------------------------------------------------------------------------

time_fft <- system.time({

    res_fft <- vapply(
        seq_len(size),
        function(i) {

            long_run_variance(
                tsrs = tsrs[, i],
                wght = objt$wght,
                norm = lgth
            )
        },
        numeric(nrow(objt$grid))
    )

})


# -----------------------------------------------------------------------------
# 6. Verify numerical equivalence
# -----------------------------------------------------------------------------

stopifnot(
    isTRUE(all.equal(
        res_package,
        res_direct,
        tolerance = 1e-10
    )),
    isTRUE(all.equal(
        res_direct,
        res_fft,
        tolerance = 1e-10
    ))
)

cat("Numerical equivalence verified.\n")


# -----------------------------------------------------------------------------
# 7. Benchmark results
# -----------------------------------------------------------------------------

times <- c(
    package = unname(time_package["elapsed"]),
    direct = unname(time_direct["elapsed"]),
    fft = unname(time_fft["elapsed"])
)

res <- data.frame(
    method = names(times),
    elapsed = unname(times),
    seconds_per_replication = unname(times) / size,
    speedup_relative_to_direct = unname(
        times["direct"] / times
    )
)

print(res, row.names = FALSE, digits = 5)

cat("\nMaximum absolute numerical differences:\n")

print(c(
    package_direct = max(abs(res_package - res_direct)),
    direct_fft = max(abs(res_direct - res_fft))
))
