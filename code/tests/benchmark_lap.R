# Benchmark the complete sequential local asymptotic
# power simulation engine.
#
# Run from the repository root.
#
# The complete statistical parameter grid is retained.
# Only the number of Monte Carlo replications is reduced.
#
# All output is written to temporary directories.


source("code/config/lap_config.R")

source("code/R/kernel_matrix.R")
source("code/R/long_run_variance.R")
source("code/R/po_statistics.R")
source("code/R/asymptotic_dgp.R")
source("code/R/simulation_utils.R")
source("code/R/lap_simulation.R")


# -----------------------------------------------------------------------------
# 1. Benchmark settings
# -----------------------------------------------------------------------------

size <- 100L

bgrid <- c(25L, 100L)

nrep <- 3L

conf <- lap_config

conf$simulation$size <- size

prep <- prepare_lap(conf)

cat("\n--- LAP benchmark settings ---\n")

cat("Monte Carlo replications:", size, "\n")

cat("Approximation sample size:", prep$lgth, "\n")

cat("Statistics per replication:", prep$ntot, "\n")

cat("Total statistics:", size * prep$ntot, "\n")

cat("Block sizes:", bgrid, "\n")

cat("Benchmark repetitions:", nrep, "\n")


# -----------------------------------------------------------------------------
# 2. Benchmark one complete simulation
# -----------------------------------------------------------------------------

benchmark_lap <- function(conf, block_size) {

    conf$computation$block_size <- block_size

    conf$computation$output_dir <- tempfile(
        pattern = "lap_benchmark_"
    )

    on.exit({

        unlink(
            conf$computation$output_dir,
            recursive = TRUE
        )

    }, add = TRUE)

    # Prepare computational quantities.

    time_prep <- unname(
        system.time({

            prep <- prepare_lap(conf)

        })["elapsed"]
    )

    # Initialize metadata and RNG states.

    time_init <- unname(
        system.time({

            meta <- initialize_simulation(conf)

        })["elapsed"]
    )

    time_calc <- 0

    time_save <- 0

    # Calculate and save the complete simulation.

    for (j in meta$blocks$block) {

        time_calc <- time_calc + unname(
            system.time({

                objt <- lap_block(
                    meta = meta,
                    block = j,
                    prep = prep
                )

            })["elapsed"]
        )

        time_save <- time_save + unname(
            system.time({

                save_block(
                    objt = objt,
                    meta = meta,
                    compress = FALSE
                )

            })["elapsed"]
        )

        rm(objt)
    }

    # Validate all completed blocks.

    time_read <- unname(
        system.time({

            done <- completed_blocks(
                meta = meta,
                validate = TRUE
            )

        })["elapsed"]
    )

    stopifnot(
        identical(
            done,
            meta$blocks$block
        )
    )

    # Record the metadata and block file sizes
    # separately.

    odir <- conf$computation$output_dir

    meta_size <- file.info(
        metadata_filename(odir)
    )$size

    flst <- vapply(
        meta$blocks$block,
        function(j) {

            block_filename(
                output_dir = odir,
                block = j
            )
        },
        character(1L)
    )

    block_size_total <- sum(
        file.info(flst)$size
    )

    return(c(

        preparation = time_prep,

        initialization = time_init,

        calculation = time_calc,

        storage = time_save,

        validation = time_read,

        total = time_prep +
            time_init +
            time_calc +
            time_save,

        metadata_mb = meta_size / 1e6,

        blocks_mb = block_size_total / 1e6
    ))
}


# -----------------------------------------------------------------------------
# 3. Execute the benchmarks
# -----------------------------------------------------------------------------

time <- array(
    NA_real_,
    dim = c(
        nrep,
        8L,
        length(bgrid)
    ),
    dimnames = list(
        paste0("run_", seq_len(nrep)),
        c(
            "preparation",
            "initialization",
            "calculation",
            "storage",
            "validation",
            "total",
            "metadata_mb",
            "blocks_mb"
        ),
        paste0("block_", bgrid)
    )
)

for (r in seq_len(nrep)) {

    # Rotate execution order.

    ordr <- (
        seq_along(bgrid) + r - 2L
    ) %% length(bgrid) + 1L

    for (j in ordr) {

        cat(
            "\nRepetition:", r,
            "| Block size:", bgrid[j],
            "\n"
        )

        invisible(gc())

        time[r, , j] <- benchmark_lap(
            conf = conf,
            block_size = bgrid[j]
        )

        print(time[r, , j])
    }
}


# -----------------------------------------------------------------------------
# 4. Summarize benchmark results
# -----------------------------------------------------------------------------

summ <- do.call(
    rbind,
    lapply(
        seq_along(bgrid),
        function(j) {

            medn <- vapply(
                seq_len(dim(time)[2L]),
                function(k) {

                    median(time[, k, j])
                },
                numeric(1L)
            )

            names(medn) <- dimnames(time)[[2L]]

            data.frame(

                block_size = bgrid[j],

                preparation_seconds =
                    unname(medn["preparation"]),

                initialization_seconds =
                    unname(medn["initialization"]),

                calculation_seconds =
                    unname(medn["calculation"]),

                storage_seconds =
                    unname(medn["storage"]),

                validation_seconds =
                    unname(medn["validation"]),

                total_seconds =
                    unname(medn["total"]),

                metadata_mb =
                    unname(medn["metadata_mb"]),

                blocks_mb =
                    unname(medn["blocks_mb"])
            )
        }
    )
)

rownames(summ) <- NULL

cat("\n--- LAP benchmark summary ---\n")

print(
    summ,
    digits = 6L,
    row.names = FALSE
)


# -----------------------------------------------------------------------------
# 5. Extrapolate to the complete LAP simulation
# -----------------------------------------------------------------------------

factor <- lap_config$simulation$size / size

runtime <- data.frame(

    block_size = summ$block_size,

    preparation_seconds =
        summ$preparation_seconds,

    initialization_minutes =
        summ$initialization_seconds * factor / 60,

    calculation_minutes =
        summ$calculation_seconds * factor / 60,

    storage_minutes =
        summ$storage_seconds * factor / 60,

    validation_minutes =
        summ$validation_seconds * factor / 60,

    estimated_total_minutes = (
        summ$preparation_seconds +
            (
                summ$initialization_seconds +
                summ$calculation_seconds +
                summ$storage_seconds
            ) * factor
    ) / 60,

    estimated_blocks_gb =
        summ$blocks_mb * factor / 1000
)

cat("\n--- Estimated full LAP simulation runtime ---\n")

print(
    runtime,
    digits = 6L,
    row.names = FALSE
)

cat("\nConfigured production block size:\n")

print(
    lap_config$computation$block_size
)

cat("\nRaw numerical storage requirements (GB):\n")

print(
    as.double(lap_config$simulation$size) *
        nrow(simulation_grid(lap_config)) *
        8 / 1e9
)

cat("\nLAP benchmark completed successfully.\n")
