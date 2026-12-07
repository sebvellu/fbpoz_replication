# Benchmark empirical quantile calculations using
# the completed CV production simulation.
#
# Production files are read but never modified.


source("code/R/simulation_utils.R")
source("code/R/simulation_results.R")
source("code/R/critical_values.R")


# -----------------------------------------------------------------------------
# 1. Benchmark settings
# -----------------------------------------------------------------------------

meta <- load_simulation_metadata(
    output_dir = "output/rds/cv"
)

probs <- critical_value_probs()

ncols <- 250L

nrep <- 3L

indx <- unique(
    as.integer(
        round(
            seq(
                from = 1,
                to = nrow(meta$grid),
                length.out = ncols
            )
        )
    )
)

stopifnot(
    length(indx) == ncols
)

res <- extract_simulation_results(
    meta = meta,
    cols = indx
)

cat("\n--- Critical value benchmark ---\n")

cat("Monte Carlo replications:", nrow(res), "\n")

cat("Statistic columns:", ncol(res), "\n")

cat("Significance levels:", probs, "\n")

cat("Benchmark repetitions:", nrep, "\n")


# -----------------------------------------------------------------------------
# 2. Define competing quantile methods
# -----------------------------------------------------------------------------

meth <- list(

    separate = function(smpl) {

        vapply(
            probs,
            function(perc) {

                helperkit::get_quantile(
                    smpl = smpl,
                    perc = perc
                )
            },
            numeric(1L)
        )
    },

    joint = function(smpl) {

        simulation_quantiles(
            smpl = smpl,
            probs = probs
        )
    },

    complete = function(smpl) {

        sort(smpl)[
            floor(length(smpl) * probs)
        ]
    },

    type7 = function(smpl) {

        stats::quantile(
            x = smpl,
            probs = probs,
            type = 7L,
            names = FALSE
        )
    }
)


# -----------------------------------------------------------------------------
# 3. Calculate quantiles across statistic columns
# -----------------------------------------------------------------------------

calculate <- function(res, FUN) {

    qnts <- matrix(
        NA_real_,
        nrow = ncol(res),
        ncol = length(probs)
    )

    for (j in seq_len(ncol(res))) {

        qnts[j, ] <- FUN(
            res[, j]
        )
    }

    colnames(qnts) <- names(probs)

    return(qnts)
}


# -----------------------------------------------------------------------------
# 4. Verify numerical equivalence
# -----------------------------------------------------------------------------

qref <- calculate(
    res = res,
    FUN = meth$complete
)

for (name in c("separate", "joint")) {

    temp <- calculate(
        res = res,
        FUN = meth[[name]]
    )

    stopifnot(
        identical(temp, qref)
    )
}

cat("Order statistic equivalence verified.\n")

# Type 7 uses a different quantile definition.

temp <- calculate(
    res = res,
    FUN = meth$type7
)

diff <- abs(
    temp - qref
)

cat("\nDifferences between type 7 and order statistics:\n")

print(
    c(
        maximum_absolute_difference = max(diff),
        mean_absolute_difference = mean(diff)
    )
)


# -----------------------------------------------------------------------------
# 5. Benchmark quantile calculations
# -----------------------------------------------------------------------------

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

        time[r, j] <- unname(
            system.time({

                qnts <- calculate(
                    res = res,
                    FUN = meth[[j]]
                )

            })["elapsed"]
        )

        if (names(meth)[j] != "type7") {

            stopifnot(
                identical(qnts, qref)
            )
        }

        cat(
            "Repetition:", r,
            "| Method:", names(meth)[j],
            "| Seconds:", time[r, j],
            "\n"
        )
    }
}


# -----------------------------------------------------------------------------
# 6. Summarize benchmark results
# -----------------------------------------------------------------------------

medn <- apply(
    time,
    2L,
    median
)

summ <- data.frame(

    method = names(medn),

    median_seconds = unname(medn),

    columns_per_second =
        ncols / unname(medn),

    speedup_relative_to_separate =
        unname(medn["separate"] / medn),

    estimated_full_cv_minutes =
        nrow(meta$grid) /
            ncols * unname(medn) / 60
)

cat("\n--- Critical value benchmark summary ---\n")

print(
    summ,
    digits = 6L,
    row.names = FALSE
)

cat("\nCritical value benchmark completed.\n")
