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

for (dnum in c(1L, 2L)) {
    for (figure in c("kernels", "arma")) {

        objt <- prepare_enr_figure(
            freq = rf_enr,
            figure = figure,
            dnum = dnum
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
                        rf_enr$dnum == dnum &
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
            "dnum =", dnum,
            "\n"
        )
    }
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

for (dnum in c(1L, 2L)) {
    for (figure in c("kernels", "arma")) {

        stopifnot(
            identical(
                prepare_enr_figure(rf_enr, figure, dnum = dnum),
                prepare_enr_figure(temp, figure, dnum = dnum)
            )
        )
    }
}

cat("ENR row ordering tests passed.\n")


# -----------------------------------------------------------------------------
# 4. Verify figure generation
# -----------------------------------------------------------------------------

odir <- tempfile(
    pattern = "simulation_figures_test_"
)

files <- unlist(
    lapply(
        c(1L, 2L),
        function(dnum) generate_enr_figures(
            freq = rf_enr,
            output_dir = odir,
            verbose = FALSE,
            dnum = dnum
        )
    ),
    use.names = FALSE
)

expected <- unlist(
    lapply(
        c(1L, 2L),
        function(dnum) vapply(
            c("kernels", "arma"),
            function(figure) enr_figure_filename(
                figure = figure,
                output_dir = odir,
                dnum = dnum
            ),
            character(1L),
            USE.NAMES = FALSE
        )
    ),
    use.names = FALSE
)

stopifnot(
    identical(files, expected),
    sum(endsWith(files, "_d1.pdf")) == 2L,
    sum(endsWith(files, "_d2.pdf")) == 2L
)

for (figure in c("kernels", "arma")) {
    stopifnot(
        identical(
            prepare_enr_figure(rf_enr, figure),
            prepare_enr_figure(rf_enr, figure, dnum = 2L)
        ),
        identical(
            enr_figure_filename(figure),
            enr_figure_filename(figure, dnum = 2L)
        )
    )
}

for (bad in list(0L, 3L, NA_integer_, integer(0), c(1L, 2L))) {
    stopifnot(
        inherits(try(prepare_enr_figure(rf_enr, dnum = bad), silent = TRUE), "try-error"),
        inherits(try(enr_figure_filename(dnum = bad), silent = TRUE), "try-error"),
        inherits(try(generate_enr_figures(rf_enr, output_dir = odir, dnum = bad), silent = TRUE), "try-error")
    )
}

stopifnot(
    length(files) == 4L,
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

for (dnum in c(1L, 2L)) {
    for (figure in c("xnum", "rho2")) {

        objt <- prepare_lap_figure(
            freq = rf_lap,
            figure = figure,
            dnum = dnum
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
                    c(0, 2 * 0.9^2 / (1 + 2 * 0.9^2))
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
                        rf_lap$dnum == dnum &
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
            "dnum =", dnum,
            "\n"
        )
    }
}


# -----------------------------------------------------------------------------
# 8. Verify LAP null rejection frequencies
# -----------------------------------------------------------------------------

prob <- 0.05

size <- meta_lap$config$simulation$size

qref <- (floor(size * prob) - 1) / size

for (dnum in c(1L, 2L)) {
    for (figure in c("xnum", "rho2")) {

        objt <- prepare_lap_figure(
            freq = rf_lap,
            figure = figure,
            dnum = dnum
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

for (dnum in c(1L, 2L)) {
    for (figure in c("xnum", "rho2")) {

        stopifnot(
            identical(
                prepare_lap_figure(rf_lap, figure, dnum = dnum),
                prepare_lap_figure(temp, figure, dnum = dnum)
            )
        )
    }
}

cat("LAP row ordering tests passed.\n")


# -----------------------------------------------------------------------------
# 10. Verify LAP figure generation
# -----------------------------------------------------------------------------

odir <- tempfile(
    pattern = "simulation_figures_test_"
)

files <- unlist(
    lapply(
        c(1L, 2L),
        function(dnum) generate_lap_figures(
            freq = rf_lap,
            output_dir = odir,
            verbose = FALSE,
            dnum = dnum
        )
    ),
    use.names = FALSE
)

expected <- unlist(
    lapply(
        c(1L, 2L),
        function(dnum) vapply(
            c("xnum", "rho2"),
            function(figure) lap_figure_filename(
                figure = figure,
                output_dir = odir,
                dnum = dnum
            ),
            character(1L),
            USE.NAMES = FALSE
        )
    ),
    use.names = FALSE
)

stopifnot(
    identical(files, expected),
    sum(endsWith(files, "_d1.pdf")) == 2L,
    sum(endsWith(files, "_d2.pdf")) == 2L
)

for (figure in c("xnum", "rho2")) {
    stopifnot(
        identical(
            prepare_lap_figure(rf_lap, figure),
            prepare_lap_figure(rf_lap, figure, dnum = 2L)
        ),
        identical(
            lap_figure_filename(figure),
            lap_figure_filename(figure, dnum = 2L)
        )
    )
}

for (bad in list(0L, 3L, NA_integer_, integer(0), c(1L, 2L))) {
    stopifnot(
        inherits(try(prepare_lap_figure(rf_lap, dnum = bad), silent = TRUE), "try-error"),
        inherits(try(lap_figure_filename(dnum = bad), silent = TRUE), "try-error"),
        inherits(try(generate_lap_figures(rf_lap, output_dir = odir, dnum = bad), silent = TRUE), "try-error")
    )
}

stopifnot(
    length(files) == 4L,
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
    "bandwidth_ar",
    "comparison",
    "comparison_ar"
)

for (dnum in c(1L, 2L)) {
    for (figure in figures) {

        objt <- prepare_fsp_figure(
            freq = rf_fsp,
            figure = figure,
            dnum = dnum
        )

        ncur <- if (
            figure %in% c("bandwidth", "bandwidth_ar")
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

        if (figure %in% c("bandwidth", "bandwidth_ar")) {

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
                    if (figure %in% c("bandwidth_ar", "comparison_ar")) 0.4 else 0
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
                        rf_fsp$dnum == dnum &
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
            "dnum =", dnum,
            "\n"
        )
    }
}


# -----------------------------------------------------------------------------
# 14. Verify FSP null rejection frequencies
# -----------------------------------------------------------------------------

prob <- 0.05

size <- meta_fsp$config$simulation$size

qref <- (floor(size * prob) - 1) / size

for (dnum in c(1L, 2L)) {
    for (figure in figures) {

        objt <- prepare_fsp_figure(
            freq = rf_fsp,
            figure = figure,
            dnum = dnum
        )

        for (j in seq_len(4L)) {

            stopifnot(
                all(
                    objt$values[[j]][1L, ] == qref
                )
            )
        }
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

for (dnum in c(1L, 2L)) {
    for (figure in figures) {

        stopifnot(
            identical(
                prepare_fsp_figure(rf_fsp, figure, dnum = dnum),
                prepare_fsp_figure(temp, figure, dnum = dnum)
            )
        )
    }
}

cat("FSP row ordering tests passed.\n")


# -----------------------------------------------------------------------------
# 16. Verify FSP figure generation
# -----------------------------------------------------------------------------

odir <- tempfile(
    pattern = "simulation_figures_test_"
)

files <- unlist(
    lapply(
        c(1L, 2L),
        function(dnum) generate_fsp_figures(
            freq = rf_fsp,
            output_dir = odir,
            verbose = FALSE,
            dnum = dnum
        )
    ),
    use.names = FALSE
)

expected <- unlist(
    lapply(
        c(1L, 2L),
        function(dnum) vapply(
            figures,
            function(figure) fsp_figure_filename(
                figure = figure,
                output_dir = odir,
                dnum = dnum
            ),
            character(1L),
            USE.NAMES = FALSE
        )
    ),
    use.names = FALSE
)

stopifnot(
    identical(files, expected),
    sum(endsWith(files, "_d1.pdf")) == 4L,
    sum(endsWith(files, "_d2.pdf")) == 4L
)

for (figure in figures) {
    stopifnot(
        identical(
            prepare_fsp_figure(rf_fsp, figure),
            prepare_fsp_figure(rf_fsp, figure, dnum = 2L)
        ),
        identical(
            fsp_figure_filename(figure),
            fsp_figure_filename(figure, dnum = 2L)
        )
    )
}

for (bad in list(0L, 3L, NA_integer_, integer(0), c(1L, 2L))) {
    stopifnot(
        inherits(try(prepare_fsp_figure(rf_fsp, dnum = bad), silent = TRUE), "try-error"),
        inherits(try(fsp_figure_filename(dnum = bad), silent = TRUE), "try-error"),
        inherits(try(generate_fsp_figures(rf_fsp, output_dir = odir, dnum = bad), silent = TRUE), "try-error")
    )
}

stopifnot(
    length(files) == 8L,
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


# -----------------------------------------------------------------------------
# 18. Verify figure filenames
# -----------------------------------------------------------------------------

names_d <- function(dnum, lgth) {

    basename(c(
        vapply(c("kernels", "arma"), enr_figure_filename, character(1L), dnum = dnum, lgth = lgth),
        vapply(c("xnum", "rho2"), lap_figure_filename, character(1L), dnum = dnum),
        vapply(figures, fsp_figure_filename, character(1L), dnum = dnum, lgth = lgth)
    ))
}

stopifnot(
    identical(
        names_d(2L, 500L),
        c(
            "enr_T500_ar0_ma0_n2_d2.pdf",
            "enr_by_arma_T500_zt_ba_n2_d2.pdf",
            "lap_by_n_rho0_d2.pdf",
            "lap_by_rho_n2_d2.pdf",
            "fsp_T500_ar0_ma0_n2_d2.pdf",
            "fsp_T500_ar04_ma0_n2_d2.pdf",
            "fsp_by_test_T500_ar0_ma0_b002_n2_d2.pdf",
            "fsp_by_test_T500_ar04_ma0_b002_n2_d2.pdf"
        )
    ),
    !anyDuplicated(c(names_d(1L, 500L), names_d(2L, 500L))),
    !any(names_d(2L, 200L)[-(3:4)] %in% names_d(2L, 500L)),
    identical(filename_token(-0.4), "neg04"),
    identical(filename_token(0), "0"),
    identical(filename_token(1.62 / 2.62), "0618")
)

cat("\nFigure filename tests passed.\n")

cat("\nAll simulation figure tests passed.\n")
