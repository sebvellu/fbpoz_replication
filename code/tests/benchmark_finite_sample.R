# Benchmark the complete sequential finite sample
# simulation engine.
#
# Compare separate ENR and FSP execution with
# joint execution.
#
# All output is written to temporary directories.


source("code/config/enr_config.R")
source("code/config/fsp_config.R")

source("code/R/kernel_matrix.R")
source("code/R/long_run_variance.R")
source("code/R/po_statistics.R")
source("code/R/asymptotic_dgp.R")
source("code/R/finite_sample_dgp.R")
source("code/R/simulation_utils.R")
source("code/R/finite_sample_simulation.R")


# -----------------------------------------------------------------------------
# 1. Benchmark settings
# -----------------------------------------------------------------------------

size <- 100L

block_size <- 25L

nrep <- 3L

modes <- c(
    "enr",
    "fsp",
    "both"
)

conf_enr <- enr_config

conf_fsp <- fsp_config

conf_enr$simulation$size <- size

conf_fsp$simulation$size <- size

conf_enr$computation$block_size <- block_size

conf_fsp$computation$block_size <- block_size

cat("\n--- Finite sample benchmark settings ---\n")

cat("Monte Carlo replications:", size, "\n")

cat("Block size:", block_size, "\n")

cat("Benchmark repetitions:", nrep, "\n")

cat("Execution modes:", modes, "\n")


# -----------------------------------------------------------------------------
# 2. Benchmark one complete simulation
# -----------------------------------------------------------------------------

benchmark_finite_sample <- function(
    conf_enr,
    conf_fsp,
    mode
) {

    stopifnot(
        mode %in% c("enr", "fsp", "both")
    )

    conf_enr$computation$output_dir <- tempfile(
        pattern = "enr_benchmark_"
    )

    conf_fsp$computation$output_dir <- tempfile(
        pattern = "fsp_benchmark_"
    )

    on.exit({

        unlink(
            c(
                conf_enr$computation$output_dir,
                conf_fsp$computation$output_dir
            ),
            recursive = TRUE
        )

    }, add = TRUE)

    conf <- list(

        enr = conf_enr,

        fsp = conf_fsp
    )

    if (mode != "both") {

        conf <- conf[mode]
    }

    # Prepare computational quantities.

    time_prep <- unname(
        system.time({

            if (mode == "both") {

                prep <- prepare_finite_sample_joint(
                    conf_enr,
                    conf_fsp
                )

            } else {

                prep <- prepare_finite_sample(
                    conf[[mode]]
                )
            }

        })["elapsed"]
    )

    # Initialize metadata and RNG states.

    time_init <- unname(
        system.time({

            meta <- lapply(
                conf,
                initialize_simulation
            )

            if (mode == "both") {

                validate_joint_metadata(
                    meta$enr,
                    meta$fsp
                )
            }

        })["elapsed"]
    )

    time_calc <- 0

    time_save <- 0

    # Calculate and save all simulation blocks.

    for (j in meta[[1L]]$blocks$block) {

        time_calc <- time_calc + unname(
            system.time({

                objt <- finite_sample_block(
                    meta = if (mode == "both") {

                        meta

                    } else {

                        meta[[mode]]
                    },
                    block = j,
                    prep = prep,
                    mode = mode
                )

            })["elapsed"]
        )

        time_save <- time_save + unname(
            system.time({

                for (name in names(objt)) {

                    save_block(
                        objt = objt[[name]],
                        meta = meta[[name]],
                        compress = FALSE
                    )
                }

            })["elapsed"]
        )

        rm(objt)
    }

    # Validate all completed blocks.

    time_read <- unname(
        system.time({

            for (name in names(meta)) {

                done <- completed_blocks(
                    meta = meta[[name]],
                    validate = TRUE
                )

                stopifnot(
                    identical(
                        done,
                        meta[[name]]$blocks$block
                    )
                )
            }

        })["elapsed"]
    )

    # Record metadata and block file sizes separately.

    meta_size <- 0

    block_size_total <- 0

    for (name in names(meta)) {

        odir <- conf[[name]]$computation$output_dir

        meta_size <- meta_size +
            file.info(
                metadata_filename(odir)
            )$size

        flst <- vapply(
            meta[[name]]$blocks$block,
            function(j) {

                block_filename(
                    output_dir = odir,
                    block = j
                )
            },
            character(1L)
        )

        block_size_total <- block_size_total +
            sum(
                file.info(flst)$size
            )
    }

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
        length(modes)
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
        modes
    )
)

for (r in seq_len(nrep)) {

    # Rotate execution order.

    ordr <- (
        seq_along(modes) + r - 2L
    ) %% length(modes) + 1L

    for (j in ordr) {

        cat(
            "\nRepetition:", r,
            "| Mode:", modes[j],
            "\n"
        )

        invisible(gc())

        time[r, , j] <- benchmark_finite_sample(
            conf_enr = conf_enr,
            conf_fsp = conf_fsp,
            mode = modes[j]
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
        seq_along(modes),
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

                mode = modes[j],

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

cat("\n--- Finite sample benchmark summary ---\n")

print(
    summ,
    digits = 6L,
    row.names = FALSE
)


# -----------------------------------------------------------------------------
# 5. Compare separate and joint execution
# -----------------------------------------------------------------------------

indx <- summ$mode %in% c("enr", "fsp")

jndx <- summ$mode == "both"

separate <- sum(
    summ$total_seconds[indx]
)

joint <- summ$total_seconds[jndx]

separate_calc <- sum(
    summ$calculation_seconds[indx]
)

joint_calc <- summ$calculation_seconds[jndx]

cat("\n--- Joint execution speedup ---\n")

print(
    c(

        separate_seconds = separate,

        joint_seconds = joint,

        total_speedup = separate / joint,

        calculation_speedup =
            separate_calc / joint_calc,

        runtime_reduction_percent =
            100 * (1 - joint / separate)
    )
)


# -----------------------------------------------------------------------------
# 6. Extrapolate to the complete simulations
# -----------------------------------------------------------------------------

stopifnot(
    enr_config$simulation$size ==
        fsp_config$simulation$size
)

factor <- enr_config$simulation$size / size

runtime <- data.frame(

    mode = summ$mode,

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

cat("\n--- Estimated full simulation runtimes ---\n")

print(
    runtime,
    digits = 6L,
    row.names = FALSE
)

cat("\nFinite sample benchmark completed successfully.\n")
