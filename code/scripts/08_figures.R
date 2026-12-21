# Generate simulation figures.
#
# Run from the repository root.

source("code/R/simulation_utils.R")
source("code/R/simulation_results.R")
source("code/R/critical_values.R")
source("code/R/rejection_frequencies.R")
source("code/R/simulation_figures.R")

if (!nzchar(tools::find_gs_cmd())) stop("Ghostscript is required to embed the fonts in the figures. Install it (see README) or set R_GSCMD.")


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

# Embed the fonts (requires Ghostscript), so that phi and varphi render correctly in every viewer.
for (f in list.files("output/figures", "\\.pdf$", full.names = TRUE)) grDevices::embedFonts(f, options = "-dPDFSETTINGS=/prepress")

cat("\nAll simulation figures generated successfully.\n")
