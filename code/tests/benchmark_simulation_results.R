# Benchmark simulation result extraction using
# the completed CV production simulation.
#
# Production files are read but never modified.


source("code/R/simulation_utils.R")
source("code/R/simulation_results.R")


# -----------------------------------------------------------------------------
# 1. Benchmark settings
# -----------------------------------------------------------------------------

meta <- load_simulation_metadata(
    output_dir = "output/rds/cv"
)

ncols <- c(
    50L,
    100L,
    250L,
    500L,
    1000L
)

nrep <- 3L

size <- meta$config$simulation$size

nsta <- nrow(meta$grid)

stopifnot(
    max(ncols) <= nsta
)

cat("\n--- Simulation extraction benchmark ---\n")

cat("Monte Carlo replications:", size, "\n")

cat("Available statistic columns:", nsta, "\n")

cat("Stored blocks:", nrow(meta$blocks), "\n")

cat("Benchmark column counts:", ncols, "\n")

cat("Benchmark repetitions:", nrep, "\n")


# -----------------------------------------------------------------------------
# 2. Benchmark individual extraction sizes
# -----------------------------------------------------------------------------

time <- matrix(
    NA_real_,
    nrow = nrep,
    ncol = length(ncols),
    dimnames = list(
        paste0("run_", seq_len(nrep)),
        as.character(ncols)
    )
)

mem <- numeric(
    length(ncols)
)

for (r in seq_len(nrep)) {

    # Rotate execution order.

    ordr <- (
        seq_along(ncols) + r - 2L
    ) %% length(ncols) + 1L

    for (j in ordr) {

        indx <- seq_len(ncols[j])

        invisible(gc())

        cat(
            "\nRepetition:", r,
            "| Columns:", ncols[j],
            "\n"
        )

        time[r, j] <- unname(
            system.time({

                res <- extract_simulation_results(
                    meta = meta,
                    cols = indx,
                    max_mb = 1024
                )

            })["elapsed"]
        )

        stopifnot(
            identical(
                dim(res),
                c(size, ncols[j])
            )
        )

        mem[j] <- as.numeric(
            object.size(res)
        ) / 1e6

        cat(
            "Extraction time:",
            time[r, j],
            "seconds\n"
        )

        cat(
            "Extracted matrix size:",
            round(mem[j], 3),
            "MB\n"
        )

        rm(res)
    }
}


# -----------------------------------------------------------------------------
# 3. Summarize extraction performance
# -----------------------------------------------------------------------------

medn <- apply(
    time,
    2L,
    median
)

npass <- ceiling(
    nsta / ncols
)

summ <- data.frame(

    columns = ncols,

    matrix_mb = mem,

    median_seconds = unname(medn),

    columns_per_second =
        ncols / unname(medn),

    complete_passes = npass,

    estimated_full_minutes =
        npass * unname(medn) / 60
)

cat("\n--- Extraction benchmark summary ---\n")

print(
    summ,
    digits = 6L,
    row.names = FALSE
)


# -----------------------------------------------------------------------------
# 4. Benchmark blockwise processing
# -----------------------------------------------------------------------------

# Calculate a simple rejection frequency for
# every stored statistic column.
#
# This is a computational benchmark only.
# The threshold is not a statistical critical value.

cval <- -10

time_block <- numeric(nrep)

for (r in seq_len(nrep)) {

    invisible(gc())

    time_block[r] <- unname(
        system.time({

            res <- apply_simulation_blocks(
                meta = meta,
                FUN = function(objt, cval) {

                    colSums(
                        objt$statistics < cval
                    )
                },
                cval = cval
            )

            freq <- Reduce(
                "+",
                res
            ) / size

        })["elapsed"]
    )

    stopifnot(
        length(freq) == nsta,
        all(is.finite(freq)),
        all(freq >= 0),
        all(freq <= 1)
    )

    rm(res, freq)
}

cat("\n--- Blockwise processing benchmark ---\n")

print(
    c(
        median_seconds = median(time_block),
        minimum_seconds = min(time_block),
        maximum_seconds = max(time_block)
    )
)

cat("\nSimulation extraction benchmark completed.\n")
