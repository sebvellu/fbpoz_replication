# Calculate rejection frequencies from the completed
# LAP, ENR, FSP and CMP simulations.
#
# Run from the repository root.


source("code/R/simulation_utils.R")
source("code/R/simulation_results.R")
source("code/R/critical_values.R")
source("code/R/rejection_frequencies.R")


# -----------------------------------------------------------------------------
# 1. Load reference critical values
# -----------------------------------------------------------------------------

meta_cv <- load_simulation_metadata(
    "output/rds/cv"
)

cv_cv <- load_critical_values(meta_cv)


# -----------------------------------------------------------------------------
# 2. Simulations
# -----------------------------------------------------------------------------

# Simulation directories in output/rds. The results for
# sample size 200 are stored in separate directories.

simu <- c(
    "lap",
    "enr",
    "fsp",
    "cmp",
    "enr_T200",
    "fsp_T200",
    "cmp_T200"
)


# -----------------------------------------------------------------------------
# 3. Critical values of the rejection frequency calculations
# -----------------------------------------------------------------------------

reference_critical_values <- function(meta, cv_dir) {

    name <- meta$config$simulation$name

    if (name == "enr") {

        return(list(asymptotic = cv_cv))
    }

    cv <- load_critical_values(
        meta,
        output_dir = cv_dir
    )

    if (name == "lap") {

        return(list(lap_null = cv))
    }

    return(list(
        asymptotic = cv_cv,
        size_adjusted = cv
    ))
}

t0 <- proc.time()[["elapsed"]]


# -----------------------------------------------------------------------------
# 4. Calculate and store rejection frequencies
# -----------------------------------------------------------------------------

for (item in simu) {

    subdir <- if (endsWith(item, "_T200")) "/T200" else ""

    output_dir <- paste0(
        "output/rds/rejection_frequencies",
        subdir
    )

    meta <- load_simulation_metadata(
        file.path("output/rds", item)
    )

    name <- meta$config$simulation$name

    cv <- reference_critical_values(
        meta = meta,
        cv_dir = paste0("output/rds/critical_values", subdir)
    )

    file <- rejection_frequency_filename(
        name = name,
        output_dir = output_dir
    )

    if (file.exists(file)) {

        res <- load_rejection_frequencies(
            meta = meta,
            cv = cv,
            output_dir = output_dir
        )

        cat(
            "\nExisting rejection frequencies validated:",
            toupper(item),
            "\n"
        )

    } else {

        res <- calculate_rejection_frequencies(
            meta = meta,
            cv = cv,
            verbose = TRUE
        )

        save_rejection_frequencies(
            objt = res,
            meta = meta,
            cv = cv,
            output_dir = output_dir
        )

        stopifnot(
            identical(
                load_rejection_frequencies(
                    meta = meta,
                    cv = cv,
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

    rm(meta, cv, res)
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
