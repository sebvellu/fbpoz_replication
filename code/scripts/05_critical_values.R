# Calculate critical values from the completed
# CV, LAP and FSP simulations.
#
# Run from the repository root.


source("code/R/simulation_utils.R")
source("code/R/simulation_results.R")
source("code/R/critical_values.R")


# -----------------------------------------------------------------------------
# 1. Settings
# -----------------------------------------------------------------------------

name <- c(
    "cv",
    "lap",
    "fsp"
)

output_dir <- "output/rds/critical_values"

max_mb <- 800

t0 <- proc.time()[["elapsed"]]


# -----------------------------------------------------------------------------
# 2. Calculate and store critical values
# -----------------------------------------------------------------------------

for (simu in name) {

    meta <- load_simulation_metadata(
        output_dir = file.path(
            "output/rds",
            simu
        )
    )

    file <- critical_value_filename(
        name = simu,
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
            toupper(simu),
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
