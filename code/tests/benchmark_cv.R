# Benchmark the complete sequential critical value
# simulation engine.
#
# Run from the repository root.
#
# The complete statistical parameter grid is retained.
# Only the number of Monte Carlo replications is reduced.
#
# All output is written to temporary directories.


source("code/config/cv_config.R")

source("code/R/kernel_matrix.R")
source("code/R/long_run_variance.R")
source("code/R/po_statistics.R")
source("code/R/asymptotic_dgp.R")
source("code/R/simulation_utils.R")
source("code/R/cv_simulation.R")


# -----------------------------------------------------------------------------
# 1. Benchmark settings
# -----------------------------------------------------------------------------

size <- 1000L

bgrid <- c(250L, 1000L)

nrep <- 3L

conf <- cv_config

conf$simulation$size <- size

prep <- prepare_cv(conf)

cat("\n--- CV benchmark settings ---\n")

cat("Monte Carlo replications:", size, "\n")

cat("Approximation sample size:", prep$lgth, "\n")

cat("Statistics per replication:", prep$ntot, "\n")

cat("Total statistics:", size * prep$ntot, "\n")

cat("Block sizes:", bgrid, "\n")

cat("Benchmark repetitions:", nrep, "\n")


# -----------------------------------------------------------------------------
# 2. Benchmark one complete simulation
# -----------------------------------------------------------------------------

benchmark_cv <- function(conf, block_size) {

    conf$computation$block_size <- block_size

    conf$computation$output_dir <- tempfile(
        pattern = "cv_benchmark_"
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

            prep <- prepare_cv(conf)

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

                objt <- cv_block(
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

    # Benchmark validation of all completed blocks.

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

    # Calculate the total output size.

    flst <- list.files(
        conf$computation$output_dir,
        full.names = TRUE
    )

    fsize <- sum(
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
        file_size_mb = fsize / 1e6
    ))
}


# -----------------------------------------------------------------------------
# 3. Execute the benchmarks
# -----------------------------------------------------------------------------

time <- array(
    NA_real_,
    dim = c(
        nrep,
        7L,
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
            "file_size_mb"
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

        time[r, , j] <- benchmark_cv(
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

            medn <- apply(
                time[, , j, drop = FALSE][, , 1L],
                2L,
                median
            )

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
                file_size_mb =
                    unname(medn["file_size_mb"])
            )
        }
    )
)

rownames(summ) <- NULL

cat("\n--- CV benchmark summary ---\n")

print(
    summ,
    digits = 6L,
    row.names = FALSE
)


# -----------------------------------------------------------------------------
# 5. Extrapolate to the complete CV simulation
# -----------------------------------------------------------------------------

# Preparation occurs only once.
#
# Initialization, calculation, storage and validation
# are assumed to scale approximately linearly with
# the number of Monte Carlo replications.

factor <- cv_config$simulation$size / size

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

    estimated_storage_gb =
        summ$file_size_mb * factor / 1000
)

cat("\n--- Estimated full CV simulation runtime ---\n")

print(
    runtime,
    digits = 6L,
    row.names = FALSE
)

cat("\nCV benchmark completed successfully.\n")
