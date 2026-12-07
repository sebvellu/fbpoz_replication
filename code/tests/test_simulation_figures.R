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

cat("\nAll ENR figure tests passed.\n")

# -----------------------------------------------------------------------------
# 6. Load production LAP rejection frequencies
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

stopifnot(
    nrow(rf_lap) == 11808L
)


# -----------------------------------------------------------------------------
# 7. Verify LAP figure data
# -----------------------------------------------------------------------------

for (figure in c("xnum", "rho2")) {

    objt <- prepare_lap_figure(
        freq = rf_lap,
        figure = figure
    )

    stopifnot(
        identical(
            objt$x,
            seq(0, 100, 2.5)
        ),
        length(objt$values) == 4L,
        nrow(objt$curves) == 8L,
        identical(
            sort(unique(objt$curves$bfrc)),
            c(0.02, 0.1, 0.5, 1)
        )
    )

    if (figure == "xnum") {

        stopifnot(
            identical(
                sort(unique(objt$curves$xnum)),
                c(1L, 4L)
            ),
            all(objt$curves$rho2 == 0)
        )

    } else {

        stopifnot(
            all(objt$curves$xnum == 2L),
            identical(
                sort(unique(objt$curves$rho2)),
                c(0, 0.9)
            )
        )
    }

    for (j in seq_len(4L)) {

        spec <- objt$panels[j, ]

        stopifnot(
            identical(
                dim(objt$values[[j]]),
                c(41L, 8L)
            ),
            all(objt$values[[j]] >= 0),
            all(objt$values[[j]] <= spec$ymax)
        )

        for (k in seq_len(8L)) {

            ref <- rf_lap[
                rf_lap$calibration == "lap_null" &
                    rf_lap$xnum == objt$curves$xnum[k] &
                    rf_lap$dnum == 2L &
                    rf_lap$rho2 == objt$curves$rho2[k] &
                    rf_lap$type == "modified" &
                    rf_lap$stat == spec$stat &
                    rf_lap$krnl == spec$krnl &
                    rf_lap$bfrc == objt$curves$bfrc[k],
                ,
                drop = FALSE
            ]

            ref <- ref[
                order(ref$cval),
                ,
                drop = FALSE
            ]

            stopifnot(
                nrow(ref) == 41L,
                identical(
                    ref$cval,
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
        "LAP figure data verified:",
        figure,
        "\n"
    )
}


# -----------------------------------------------------------------------------
# 8. Verify LAP null rejection frequencies
# -----------------------------------------------------------------------------

prob <- 0.05

size <- meta_lap$config$simulation$size

qref <- (floor(size * prob) - 1) / size

for (figure in c("xnum", "rho2")) {

    objt <- prepare_lap_figure(
        freq = rf_lap,
        figure = figure
    )

    indx <- which(
        objt$curves$rho2 == 0
    )

    for (j in seq_len(4L)) {

        stopifnot(
            all(
                objt$values[[j]][1L, indx] == qref
            )
        )
    }
}

cat("LAP null rejection frequencies verified.\n")


# -----------------------------------------------------------------------------
# 9. Verify invariance to row ordering
# -----------------------------------------------------------------------------

set.seed(42L)

temp <- rf_lap[
    sample(seq_len(nrow(rf_lap))),
    ,
    drop = FALSE
]

for (figure in c("xnum", "rho2")) {

    stopifnot(
        identical(
            prepare_lap_figure(rf_lap, figure),
            prepare_lap_figure(temp, figure)
        )
    )
}

cat("LAP row ordering tests passed.\n")


# -----------------------------------------------------------------------------
# 10. Verify LAP figure generation
# -----------------------------------------------------------------------------

odir <- tempfile(
    pattern = "simulation_figures_test_"
)

files <- generate_lap_figures(
    freq = rf_lap,
    output_dir = odir,
    verbose = FALSE
)

stopifnot(
    length(files) == 2L,
    !anyDuplicated(files),
    all(file.exists(files)),
    all(file.info(files)$size > 0)
)

cat("LAP figure generation tests passed.\n")


# -----------------------------------------------------------------------------
# 11. Clean up
# -----------------------------------------------------------------------------

unlink(
    odir,
    recursive = TRUE
)

cat("\nAll LAP figure tests passed.\n")

# -----------------------------------------------------------------------------
# 12. Load production FSP rejection frequencies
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

stopifnot(
    nrow(rf_fsp) == 94464L,
    sum(rf_fsp$calibration == "size_adjusted") == 47232L,
    meta_fsp$config$simulation$lgth == 500L
)


# -----------------------------------------------------------------------------
# 13. Verify FSP figure data
# -----------------------------------------------------------------------------

figures <- c(
    "bandwidth",
    "comparison",
    "comparison_ar"
)

for (figure in figures) {

    objt <- prepare_fsp_figure(
        freq = rf_fsp,
        figure = figure
    )

    ncur <- if (
        figure == "bandwidth"
    ) 8L else 4L

    stopifnot(
        identical(
            objt$cval,
            seq(0, 100, 2.5)
        ),
        identical(
            objt$x,
            1 - objt$cval / 500
        ),
        all(diff(objt$x) < 0),
        objt$x[1L] == 1,
        tail(objt$x, 1L) == 0.8,
        length(objt$values) == 4L,
        nrow(objt$curves) == ncur,
        identical(
            sort(unique(objt$curves$psi)),
            c(0, 0.9)
        )
    )

    if (figure == "bandwidth") {

        stopifnot(
            all(objt$curves$type == "modified"),
            identical(
                sort(unique(objt$curves$bfrc)),
                c(0.02, 0.1, 0.5, 1)
            )
        )

    } else {

        stopifnot(
            all(objt$curves$bfrc == 0.02),
            setequal(
                objt$curves$type,
                c("original", "modified")
            )
        )
    }

    stopifnot(
        all(objt$panels$macf == 0),
        all(
            objt$panels$arcf ==
                if (figure == "comparison_ar") 0.4 else 0
        )
    )

    for (j in seq_len(4L)) {

        spec <- objt$panels[j, ]

        stopifnot(
            identical(
                dim(objt$values[[j]]),
                c(41L, ncur)
            ),
            all(objt$values[[j]] >= 0),
            all(objt$values[[j]] <= spec$ymax)
        )

        for (k in seq_len(ncur)) {

            typ <- objt$curves$type[k]

            sta <- spec$stat

            if (typ == "modified") {

                sta <- paste0(sta, "m")
            }

            ref <- rf_fsp[
                rf_fsp$calibration == "size_adjusted" &
                    rf_fsp$xnum == 2L &
                    rf_fsp$dnum == 2L &
                    rf_fsp$psi == objt$curves$psi[k] &
                    rf_fsp$arcf == spec$arcf &
                    rf_fsp$macf == spec$macf &
                    rf_fsp$macv == 0.5 &
                    rf_fsp$type == typ &
                    rf_fsp$stat == sta &
                    rf_fsp$krnl == spec$krnl &
                    rf_fsp$bfrc == objt$curves$bfrc[k],
                ,
                drop = FALSE
            ]

            ref <- ref[
                order(ref$cval),
                ,
                drop = FALSE
            ]

            stopifnot(
                nrow(ref) == 41L,
                identical(
                    ref$cval,
                    objt$cval
                ),
                identical(
                    ref$rf_05,
                    objt$values[[j]][, k]
                )
            )
        }
    }

    cat(
        "FSP figure data verified:",
        figure,
        "\n"
    )
}


# -----------------------------------------------------------------------------
# 14. Verify FSP null rejection frequencies
# -----------------------------------------------------------------------------

prob <- 0.05

size <- meta_fsp$config$simulation$size

qref <- (floor(size * prob) - 1) / size

for (figure in figures) {

    objt <- prepare_fsp_figure(
        freq = rf_fsp,
        figure = figure
    )

    for (j in seq_len(4L)) {

        stopifnot(
            all(
                objt$values[[j]][1L, ] == qref
            )
        )
    }
}

cat("FSP null rejection frequencies verified.\n")


# -----------------------------------------------------------------------------
# 15. Verify invariance to row ordering
# -----------------------------------------------------------------------------

set.seed(42L)

temp <- rf_fsp[
    sample(seq_len(nrow(rf_fsp))),
    ,
    drop = FALSE
]

for (figure in figures) {

    stopifnot(
        identical(
            prepare_fsp_figure(rf_fsp, figure),
            prepare_fsp_figure(temp, figure)
        )
    )
}

cat("FSP row ordering tests passed.\n")


# -----------------------------------------------------------------------------
# 16. Verify FSP figure generation
# -----------------------------------------------------------------------------

odir <- tempfile(
    pattern = "simulation_figures_test_"
)

files <- generate_fsp_figures(
    freq = rf_fsp,
    output_dir = odir,
    verbose = FALSE
)

stopifnot(
    length(files) == 3L,
    !anyDuplicated(files),
    all(file.exists(files)),
    all(file.info(files)$size > 0)
)

cat("FSP figure generation tests passed.\n")


# -----------------------------------------------------------------------------
# 17. Clean up
# -----------------------------------------------------------------------------

unlink(
    odir,
    recursive = TRUE
)

cat("\nAll FSP figure tests passed.\n")

cat("\nAll simulation figure tests passed.\n")
