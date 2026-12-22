# Generate simulation figures.
#
# Run from the repository root.

source("code/R/simulation_utils.R")
source("code/R/simulation_results.R")
source("code/R/critical_values.R")
source("code/R/rejection_frequencies.R")
source("code/R/simulation_figures.R")
source("code/R/comparison_output.R")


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

files <- unlist(
    lapply(
        c(1L, 2L),
        function(dnum) generate_enr_figures(
            freq = rf_enr,
            dnum = dnum
        )
    ),
    use.names = FALSE
)

stopifnot(
    length(files) == 4L,
    !anyDuplicated(files),
    all(file.exists(files)),
    all(file.info(files)$size > 0)
)

cat("\nENR figures generated successfully.\n")


# -----------------------------------------------------------------------------
# 3. Load aggregated LAP results
# -----------------------------------------------------------------------------

meta_lap <- load_simulation_metadata(
    "output/rds/lap",
    complete = FALSE
)

cv_lap <- load_critical_values(
    meta = meta_lap
)

rf_lap <- load_rejection_frequencies(
    meta = meta_lap,
    cv = list(
        lap_null = cv_lap
    )
)


# -----------------------------------------------------------------------------
# 4. Generate LAP figures
# -----------------------------------------------------------------------------

files <- unlist(
    lapply(
        c(1L, 2L),
        function(dnum) generate_lap_figures(
            freq = rf_lap,
            dnum = dnum
        )
    ),
    use.names = FALSE
)

stopifnot(
    length(files) == 4L,
    !anyDuplicated(files),
    all(file.exists(files)),
    all(file.info(files)$size > 0)
)

cat("\nLAP figures generated successfully.\n")

# -----------------------------------------------------------------------------
# 5. Load aggregated FSP results
# -----------------------------------------------------------------------------

meta_fsp <- load_simulation_metadata(
    "output/rds/fsp",
    complete = FALSE
)

cv_fsp <- load_critical_values(
    meta = meta_fsp
)

rf_fsp <- load_rejection_frequencies(
    meta = meta_fsp,
    cv = list(
        asymptotic = cv_cv,
        size_adjusted = cv_fsp
    )
)


# -----------------------------------------------------------------------------
# 6. Generate FSP figures
# -----------------------------------------------------------------------------

files <- unlist(
    lapply(
        c(1L, 2L),
        function(dnum) generate_fsp_figures(
            freq = rf_fsp,
            dnum = dnum
        )
    ),
    use.names = FALSE
)

stopifnot(
    length(files) == 8L,
    !anyDuplicated(files),
    all(file.exists(files)),
    all(file.info(files)$size > 0)
)

cat("\nFSP figures generated successfully.\n")


# -----------------------------------------------------------------------------
# 7. Load aggregated CMP results
# -----------------------------------------------------------------------------

meta_cmp <- load_simulation_metadata(
    "output/rds/cmp",
    complete = FALSE
)

cv_cmp <- load_critical_values(
    meta = meta_cmp
)

rf_cmp <- load_rejection_frequencies(
    meta = meta_cmp,
    cv = list(
        asymptotic = cv_cv,
        size_adjusted = cv_cmp
    )
)


# -----------------------------------------------------------------------------
# 8. Generate the CMP figure
# -----------------------------------------------------------------------------

# Intercept and linear trend, no endogeneity. The remaining
# designs are part of the simulation supplement.

file <- file.path(
    "output/figures",
    paste0(comparison_stem(500L, psi = 0, dnum = 2L), ".pdf")
)

plot_comparison_figure(
    freq = rf_cmp,
    file = file,
    lgth = 500L,
    psi = 0,
    dnum = 2L
)

stopifnot(file.info(file)$size > 0)

cat("Figure generated:", file, "\n")

cat("\nAll simulation figures generated successfully.\n")
