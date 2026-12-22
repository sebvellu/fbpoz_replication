# Calculate critical values from the completed
# CV, LAP, FSP and CMP simulations.
#
# Run from the repository root.


source("code/R/simulation_utils.R")
source("code/R/simulation_results.R")
source("code/R/critical_values.R")


# -----------------------------------------------------------------------------
# 1. Settings
# -----------------------------------------------------------------------------

# Simulation directories in output/rds. The results for
# sample size 200 are stored in a separate directory.

name <- c(
    "cv",
    "lap",
    "fsp",
    "cmp",
    "fsp_T200",
    "cmp_T200"
)

result_dir <- c(
    rep("output/rds/critical_values", 4L),
    rep("output/rds/critical_values/T200", 2L)
)

max_mb <- 800

t0 <- proc.time()[["elapsed"]]


# -----------------------------------------------------------------------------
# 2. Calculate and store critical values
# -----------------------------------------------------------------------------

for (j in seq_along(name)) {

    output_dir <- result_dir[j]

    meta <- load_simulation_metadata(
        output_dir = file.path(
            "output/rds",
            name[j]
        )
    )

    file <- critical_value_filename(
        name = meta$config$simulation$name,
        output_dir = output_dir
    )

    # Reuse existing validated critical values.

    if (file.exists(file)) {

        res <- load_critical_values(
            meta = meta,
            output_dir = output_dir
        )

        cat(
            "\nExisting critical values validated:",
            toupper(name[j]),
            "\n"
        )

    } else {

        res <- calculate_critical_values(
            meta = meta,
            max_mb = max_mb,
            verbose = TRUE
        )

        save_critical_values(
            objt = res,
            meta = meta,
            output_dir = output_dir
        )

        # Verify the stored results.

        stopifnot(
            identical(
                load_critical_values(
                    meta = meta,
                    output_dir = output_dir
                ),
                res
            )
        )

        cat(
            "Critical values saved:",
            file,
            "\n"
        )
    }

    cat(
        "Statistic configurations:",
        nrow(res),
        "\n"
    )

    rm(meta, res)
}


# -----------------------------------------------------------------------------
# 3. Completion message
# -----------------------------------------------------------------------------

cat("\nAll critical value calculations completed.\n")

cat(
    sprintf(
        "Total execution time: %.3f minutes\n",
        (proc.time()[["elapsed"]] - t0) / 60
    )
)
