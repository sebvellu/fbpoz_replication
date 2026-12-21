# Generate LaTeX tables of fixed-b asymptotic critical values.
#
# Run from the repository root.


source("code/R/simulation_utils.R")
source("code/R/simulation_results.R")
source("code/R/critical_values.R")
source("code/R/critical_value_tables.R")


# -----------------------------------------------------------------------------
# 1. Load critical values
# -----------------------------------------------------------------------------

meta <- load_simulation_metadata(
    "output/rds/cv",
    complete = FALSE
)

cv <- load_critical_values(meta)


# -----------------------------------------------------------------------------
# 2. Generate fixed-b critical value tables
# -----------------------------------------------------------------------------

files <- generate_critical_value_tables(
    cv = cv,
    meta = meta,
    output_dir = "output/tables/critical_values",
    digits = 4L,
    ncols = 10L,
    verbose = TRUE
)


# -----------------------------------------------------------------------------
# 3. Verify production output
# -----------------------------------------------------------------------------

stopifnot(
    length(files) == 180L,
    all(
        startsWith(
            basename(files),
            "cv_fixb_"
        )
    ),
    all(file.exists(files)),
    all(file.info(files)$size > 0)
)

cat("\nAll fixed-b critical value tables generated.\n")
