# Calculate rejection frequencies from the completed
# LAP, ENR and FSP simulations.
#
# Run from the repository root.


source("code/R/simulation_utils.R")
source("code/R/simulation_results.R")
source("code/R/critical_values.R")
source("code/R/rejection_frequencies.R")


# -----------------------------------------------------------------------------
# 1. Load simulation metadata
# -----------------------------------------------------------------------------

meta_cv <- load_simulation_metadata(
    "output/rds/cv"
)

meta_lap <- load_simulation_metadata(
    "output/rds/lap"
)

meta_enr <- load_simulation_metadata(
    "output/rds/enr"
)

meta_fsp <- load_simulation_metadata(
    "output/rds/fsp"
)


# -----------------------------------------------------------------------------
# 2. Load reference critical values
# -----------------------------------------------------------------------------

cv_cv <- load_critical_values(meta_cv)

cv_lap <- load_critical_values(meta_lap)

cv_fsp <- load_critical_values(meta_fsp)


# -----------------------------------------------------------------------------
# 3. Define rejection frequency calculations
# -----------------------------------------------------------------------------

meta <- list(
    lap = meta_lap,
    enr = meta_enr,
    fsp = meta_fsp
)

cv <- list(

    lap = list(
        lap_null = cv_lap
    ),

    enr = list(
        asymptotic = cv_cv
    ),

    fsp = list(
        asymptotic = cv_cv,
        size_adjusted = cv_fsp
    )
)

output_dir <- "output/rds/rejection_frequencies"

t0 <- proc.time()[["elapsed"]]


# -----------------------------------------------------------------------------
# 4. Calculate and store rejection frequencies
# -----------------------------------------------------------------------------

for (name in names(meta)) {

    file <- rejection_frequency_filename(
        name = name,
        output_dir = output_dir
    )

    if (file.exists(file)) {

        res <- load_rejection_frequencies(
            meta = meta[[name]],
            cv = cv[[name]],
            output_dir = output_dir
        )

        cat(
            "\nExisting rejection frequencies validated:",
            toupper(name),
            "\n"
        )

    } else {

        res <- calculate_rejection_frequencies(
            meta = meta[[name]],
            cv = cv[[name]],
            verbose = TRUE
        )

        save_rejection_frequencies(
            objt = res,
            meta = meta[[name]],
            cv = cv[[name]],
            output_dir = output_dir
        )

        stopifnot(
            identical(
                load_rejection_frequencies(
                    meta = meta[[name]],
                    cv = cv[[name]],
                    output_dir = output_dir
                ),
                res
            )
        )

        cat(
            "Rejection frequencies saved:",
            file,
            "\n"
        )
    }

    cat(
        "Statistic and calibration configurations:",
        nrow(res),
        "\n"
    )

    rm(res)
}


# -----------------------------------------------------------------------------
# 5. Completion message
# -----------------------------------------------------------------------------

cat("\nAll rejection frequency calculations completed.\n")

cat(
    sprintf(
        "Total execution time: %.3f minutes\n",
        (proc.time()[["elapsed"]] - t0) / 60
    )
)
