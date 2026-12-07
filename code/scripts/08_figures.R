# Generate simulation figures.
#
# Run from the repository root.

source("code/R/simulation_utils.R")
source("code/R/simulation_results.R")
source("code/R/critical_values.R")
source("code/R/rejection_frequencies.R")
source("code/R/simulation_figures.R")


# -----------------------------------------------------------------------------
# 1. Load aggregated ENR results
# -----------------------------------------------------------------------------

meta_cv <- load_simulation_metadata(
    "output/rds/cv",
    complete = FALSE
)

meta_enr <- load_simulation_metadata(
    "output/rds/enr",
    complete = FALSE
)

cv_cv <- load_critical_values(
    meta = meta_cv
)

rf_enr <- load_rejection_frequencies(
    meta = meta_enr,
    cv = list(
        asymptotic = cv_cv
    )
)


# -----------------------------------------------------------------------------
# 2. Generate ENR figures
# -----------------------------------------------------------------------------

files <- generate_enr_figures(
    freq = rf_enr
)

stopifnot(
    length(files) == 2L,
    all(file.exists(files)),
    all(file.info(files)$size > 0)
)

cat("\nENR figures generated successfully.\n")
