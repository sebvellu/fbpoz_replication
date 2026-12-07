# Benchmark rejection frequency calculations using
# the completed FSP production simulation.
#
# Production files are read but never modified.


source("code/R/simulation_utils.R")
source("code/R/simulation_results.R")
source("code/R/critical_values.R")
source("code/R/rejection_frequencies.R")


# -----------------------------------------------------------------------------
# 1. Load production results
# -----------------------------------------------------------------------------

meta_cv <- load_simulation_metadata(
    "output/rds/cv"
)

meta_fsp <- load_simulation_metadata(
    "output/rds/fsp"
)

cv_cv <- load_critical_values(meta_cv)

cv_fsp <- load_critical_values(meta_fsp)

cv <- list(
    asymptotic = cv_cv,
    size_adjusted = cv_fsp
)

qnts <- match_critical_values(
    meta = meta_fsp,
    cv = cv_cv,
    calibration = "asymptotic"
)

objt <- read_block(
    meta = meta_fsp,
    block = 1L
)

stat <- objt$statistics

rm(objt)

nrep <- 3L

cat("\n--- Rejection frequency benchmark ---\n")

cat("Replications per block:", nrow(stat), "\n")

cat("Statistic configurations:", ncol(stat), "\n")

cat("Significance levels:", ncol(qnts), "\n")


# -----------------------------------------------------------------------------
# 2. Define competing rejection count methods
# -----------------------------------------------------------------------------

meth <- list(

    columnwise = function(stat, qnts) {

        res <- matrix(
            0,
            nrow = ncol(stat),
            ncol = ncol(qnts)
        )

        for (j in seq_len(ncol(stat))) {

            for (k in seq_len(ncol(qnts))) {

                res[j, k] <- sum(
                    stat[, j] < qnts[j, k]
                )
            }
        }

        colnames(res) <- names(
            rejection_frequency_probs()
        )

        return(res)
    },

    vectorized = function(stat, qnts) {

        block_rejection_counts(
            statistics = stat,
            critical_values = qnts
        )
    },

    sweep = function(stat, qnts) {

        res <- matrix(
            0,
            nrow = ncol(stat),
            ncol = ncol(qnts)
        )

        for (j in seq_len(ncol(qnts))) {

            res[, j] <- colSums(

                sweep(
                    stat,
                    2L,
                    qnts[, j],
                    "-"
                ) < 0
            )
        }

        colnames(res) <- names(
            rejection_frequency_probs()
        )

        return(res)
    }
)


# -----------------------------------------------------------------------------
# 3. Verify numerical equivalence
# -----------------------------------------------------------------------------

ref <- meth$columnwise(
    stat,
    qnts
)

for (name in names(meth)) {

    res <- meth[[name]](
        stat,
        qnts
    )

    stopifnot(
        identical(res, ref)
    )
}

cat("Rejection count equivalence verified.\n")


# -----------------------------------------------------------------------------
# 4. Benchmark rejection count calculations
# -----------------------------------------------------------------------------

time <- matrix(
    NA_real_,
    nrow = nrep,
    ncol = length(meth),
    dimnames = list(
        NULL,
        names(meth)
    )
)

for (r in seq_len(nrep)) {

    ordr <- (
        seq_along(meth) + r - 2L
    ) %% length(meth) + 1L

    for (j in ordr) {

        invisible(gc())

        time[r, j] <- unname(
            system.time({

                res <- meth[[j]](
                    stat,
                    qnts
                )

            })["elapsed"]
        )

        stopifnot(
            identical(res, ref)
        )

        cat(
            "Repetition:", r,
            "| Method:", names(meth)[j],
            "| Seconds:", time[r, j],
            "\n"
        )
    }
}

medn <- apply(
    time,
    2L,
    median
)

summ <- data.frame(

    method = names(medn),

    median_seconds = unname(medn),

    speedup_relative_to_columnwise =
        unname(medn["columnwise"] / medn)
)

cat("\n--- Rejection count benchmark summary ---\n")

print(
    summ,
    digits = 6L,
    row.names = FALSE
)

rm(stat, qnts, ref, res)

invisible(gc())


# -----------------------------------------------------------------------------
# 5. Benchmark complete FSP rejection frequency calculation
# -----------------------------------------------------------------------------

time <- numeric(nrep)

for (r in seq_len(nrep)) {

    invisible(gc())

    time[r] <- unname(
        system.time({

            res <- calculate_rejection_frequencies(
                meta = meta_fsp,
                cv = cv,
                verbose = FALSE
            )

        })["elapsed"]
    )

    stopifnot(
        nrow(res) == 94464L,
        validate_rejection_frequencies(
            objt = res,
            meta = meta_fsp
        )
    )

    cat(
        "Repetition:", r,
        "| Complete FSP calculation:",
        time[r],
        "seconds\n"
    )

    rm(res)
}

cat("\n--- Complete FSP benchmark summary ---\n")

print(
    c(
        median_seconds = median(time),
        minimum_seconds = min(time),
        maximum_seconds = max(time)
    )
)

cat("\nRejection frequency benchmark completed.\n")
