# Verification of simulation figure data and generation.
#
# Run from the repository root.

source("code/R/simulation_utils.R")
source("code/R/simulation_results.R")
source("code/R/critical_values.R")
source("code/R/rejection_frequencies.R")
source("code/R/simulation_figures.R")


# -----------------------------------------------------------------------------
# 1. Load production rejection frequencies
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

stopifnot(
    nrow(rf_enr) == 14400L
)


# -----------------------------------------------------------------------------
# 2. Verify ENR figure data
# -----------------------------------------------------------------------------

for (figure in c("kernels", "arma")) {

    objt <- prepare_enr_figure(
        freq = rf_enr,
        figure = figure
    )

    stopifnot(
        identical(
            objt$x,
            seq(2, 100, 2) / 100
        ),
        length(objt$values) == 4L
    )

    for (j in seq_len(4L)) {

        spec <- objt$panels[j, ]

        stopifnot(
            all(objt$values[[j]] >= 0),
            all(objt$values[[j]] <= spec$ymax)
        )

        stopifnot(
            identical(
                dim(objt$values[[j]]),
                c(50L, 4L)
            )
        )

        for (k in seq_len(4L)) {

            typ <- objt$curves$type[k]

            psi <- objt$curves$psi[k]

            sta <- spec$stat

            if (typ == "modified") {

                sta <- paste0(sta, "m")
            }

            ref <- rf_enr[
                rf_enr$calibration == "asymptotic" &
                    rf_enr$xnum == 2 &
                    rf_enr$dnum == 2 &
                    rf_enr$psi == psi &
                    rf_enr$arcf == spec$arcf &
                    rf_enr$macf == spec$macf &
                    rf_enr$macv == 0.5 &
                    rf_enr$cval == 0 &
                    rf_enr$type == typ &
                    rf_enr$stat == sta &
                    rf_enr$krnl == spec$krnl,
                ,
                drop = FALSE
            ]

            ref <- ref[
                order(ref$bfrc),
                ,
                drop = FALSE
            ]

            stopifnot(
                nrow(ref) == 50L,
                identical(
                    ref$bfrc,
                    objt$x
                ),
                identical(
                    ref$rf_05,
                    objt$values[[j]][, k]
                )
            )
        }
    }

    cat(
        "ENR figure data verified:",
        figure,
        "\n"
    )
}


# -----------------------------------------------------------------------------
# 3. Verify invariance to row ordering
# -----------------------------------------------------------------------------

set.seed(42L)

temp <- rf_enr[
    sample(seq_len(nrow(rf_enr))),
    ,
    drop = FALSE
]

for (figure in c("kernels", "arma")) {

    stopifnot(
        identical(
            prepare_enr_figure(rf_enr, figure),
            prepare_enr_figure(temp, figure)
        )
    )
}

cat("ENR row ordering tests passed.\n")


# -----------------------------------------------------------------------------
# 4. Verify figure generation
# -----------------------------------------------------------------------------

odir <- tempfile(
    pattern = "simulation_figures_test_"
)

files <- generate_enr_figures(
    freq = rf_enr,
    output_dir = odir,
    verbose = FALSE
)

stopifnot(
    length(files) == 2L,
    !anyDuplicated(files),
    all(file.exists(files)),
    all(file.info(files)$size > 0)
)

cat("ENR figure generation tests passed.\n")


# -----------------------------------------------------------------------------
# 5. Clean up
# -----------------------------------------------------------------------------

unlink(
    odir,
    recursive = TRUE
)

cat("\nAll simulation figure tests passed.\n")
