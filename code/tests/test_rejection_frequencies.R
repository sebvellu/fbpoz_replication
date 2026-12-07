# Verification of rejection frequency calculations.
#
# Run from the repository root.


source("code/config/cv_config.R")
source("code/config/lap_config.R")
source("code/config/enr_config.R")
source("code/config/fsp_config.R")

source("code/R/kernel_matrix.R")
source("code/R/long_run_variance.R")
source("code/R/po_statistics.R")
source("code/R/asymptotic_dgp.R")
source("code/R/finite_sample_dgp.R")
source("code/R/simulation_utils.R")
source("code/R/cv_simulation.R")
source("code/R/lap_simulation.R")
source("code/R/finite_sample_simulation.R")
source("code/R/simulation_results.R")
source("code/R/critical_values.R")
source("code/R/rejection_frequencies.R")


# -----------------------------------------------------------------------------
# 1. Auxiliary functions
# -----------------------------------------------------------------------------

check_error <- function(expr, label) {

    objt <- tryCatch(
        {
            force(expr)
            NULL
        },
        error = function(e) e
    )

    if (!inherits(objt, "error")) {

        stop(
            paste0(
                label,
                ": expected an error."
            ),
            call. = FALSE
        )
    }

    invisible(TRUE)
}


collect_results <- function(meta) {

    do.call(
        rbind,
        lapply(
            meta$blocks$block,
            function(j) {

                read_block(
                    meta = meta,
                    block = j
                )$statistics
            }
        )
    )
}


# -----------------------------------------------------------------------------
# 2. Test rejection counts
# -----------------------------------------------------------------------------

set.seed(42L)

stat <- matrix(
    rnorm(1000L),
    nrow = 100L,
    ncol = 10L
)

qnts <- matrix(
    rep(
        c(-2, -1.5, -1, 0),
        each = ncol(stat)
    ),
    nrow = ncol(stat)
)

res <- block_rejection_counts(
    statistics = stat,
    critical_values = qnts
)

ref <- matrix(
    0,
    nrow = ncol(stat),
    ncol = ncol(qnts)
)

for (j in seq_len(ncol(stat))) {

    for (k in seq_len(ncol(qnts))) {

        ref[j, k] <- sum(
            stat[, j] < qnts[j, k]
        )
    }
}

colnames(ref) <- names(
    rejection_frequency_probs()
)

stopifnot(
    identical(res, ref)
)

# Test strict rejection at the critical value.

stat <- matrix(
    c(-2, -1, 0, 1, 2),
    ncol = 1L
)

qnts <- matrix(
    c(-2, -1, 0, 1),
    nrow = 1L
)

res <- block_rejection_counts(
    statistics = stat,
    critical_values = qnts
)

stopifnot(
    identical(
        as.numeric(res),
        c(0, 1, 2, 3)
    )
)

cat("Block rejection count tests passed.\n")


# -----------------------------------------------------------------------------
# 3. Test production critical value matching
# -----------------------------------------------------------------------------

meta_cv <- list(
    config = cv_config,
    grid = simulation_grid(cv_config)
)

meta_lap <- list(
    config = lap_config,
    grid = simulation_grid(lap_config)
)

meta_enr <- list(
    config = enr_config,
    grid = simulation_grid(enr_config)
)

meta_fsp <- list(
    config = fsp_config,
    grid = simulation_grid(fsp_config)
)

# Assign unique artificial critical values to
# each reference configuration.
#
# This allows the matching itself to be verified
# independently of the actual simulation results.

make_test_cv <- function(meta) {

    indx <- critical_value_columns(meta)

    res <- meta$grid[
        indx, ,
        drop = FALSE
    ]

    res$cv_01 <- as.numeric(res$column)

    res$cv_025 <- res$cv_01 + 0.1

    res$cv_05 <- res$cv_01 + 0.2

    res$cv_10 <- res$cv_01 + 0.3

    rownames(res) <- NULL

    return(res)
}

cv_cv <- make_test_cv(meta_cv)

cv_lap <- make_test_cv(meta_lap)

cv_fsp <- make_test_cv(meta_fsp)

# Independent reference matching using explicit
# restrictions rather than composite keys.

reference_match <- function(
    grid,
    cv,
    calibration
) {

    vars <- c(
        "xnum",
        "dnum",
        "type",
        "stat",
        "krnl",
        "bfrc"
    )

    if (calibration == "size_adjusted") {

        vars <- c(
            vars,
            "psi",
            "arcf",
            "macf",
            "macv"
        )
    }

    res <- integer(
        nrow(grid)
    )

    for (j in seq_len(nrow(grid))) {

        keep <- rep(
            TRUE,
            nrow(cv)
        )

        for (name in vars) {

            val <- grid[[name]][j]

            if (
                calibration == "asymptotic" &&
                grid$type[j] == "original"
            ) {

                if (name == "type") {

                    val <- "modified"

                } else if (name == "stat") {

                    val <- paste0(val, "m")
                }
            }

            if (is.na(val)) {

                keep <- keep &
                    is.na(cv[[name]])

            } else {

                keep <- keep &
                    !is.na(cv[[name]]) &
                    cv[[name]] == val
            }
        }

        indx <- which(keep)

        stopifnot(
            length(indx) == 1L
        )

        res[j] <- indx
    }

    return(res)
}

cases <- list(

    lap = list(
        meta = meta_lap,
        cv = cv_lap,
        calibration = "lap_null"
    ),

    enr = list(
        meta = meta_enr,
        cv = cv_cv,
        calibration = "asymptotic"
    ),

    fsp_asymptotic = list(
        meta = meta_fsp,
        cv = cv_cv,
        calibration = "asymptotic"
    ),

    fsp_size_adjusted = list(
        meta = meta_fsp,
        cv = cv_fsp,
        calibration = "size_adjusted"
    )
)

for (name in names(cases)) {

    objt <- cases[[name]]

    res <- match_critical_values(
        meta = objt$meta,
        cv = objt$cv,
        calibration = objt$calibration
    )

    indx <- reference_match(
        grid = objt$meta$grid,
        cv = objt$cv,
        calibration = objt$calibration
    )

    ref <- as.matrix(
        objt$cv[
            indx,
            names(critical_value_probs()),
            drop = FALSE
        ]
    )

    rownames(ref) <- NULL

    stopifnot(
        identical(res, ref)
    )

    # Permute the reference critical value rows.

    temp <- objt$cv[
        sample(seq_len(nrow(objt$cv))),
        ,
        drop = FALSE
    ]

    stopifnot(
        identical(
            match_critical_values(
                meta = objt$meta,
                cv = temp,
                calibration = objt$calibration
            ),
            ref
        )
    )

    cat(
        "Critical value matching verified:",
        name,
        "\n"
    )
}

cat("Production critical value matching tests passed.\n")


# -----------------------------------------------------------------------------
# 4. Generate reduced simulation results
# -----------------------------------------------------------------------------

odir <- tempfile(
    pattern = "rejection_frequency_test_"
)

dir.create(odir)

conf_cv <- cv_config

conf_cv$simulation$size <- 137L
conf_cv$simulation$lgth <- 100L
conf_cv$design$xnum <- 0:2
conf_cv$design$dnum <- 0:2
conf_cv$design$krnl <- c("ba", "qs")
conf_cv$design$bfrc <- c(0.02, 0.1, 0.5, 1)
conf_cv$computation$block_size <- 25L
conf_cv$computation$output_dir <- file.path(odir, "cv")

conf_lap <- lap_config

conf_lap$simulation$size <- 137L
conf_lap$simulation$lgth <- 100L
conf_lap$design$xnum <- 1:2
conf_lap$design$dnum <- 1:2
conf_lap$design$cval <- c(0, 10, 25)
conf_lap$design$bfrc <- c(0.02, 0.1, 0.5, 1)
conf_lap$computation$block_size <- 25L
conf_lap$computation$output_dir <- file.path(odir, "lap")

conf_enr <- enr_config

conf_enr$simulation$size <- 137L
conf_enr$simulation$lgth <- 100L
conf_enr$design$arcf <- c(-0.4, 0.4)
conf_enr$design$macf <- c(-0.4, 0.4)
conf_enr$design$bfrc <- c(0.02, 0.1, 0.5, 1)
conf_enr$computation$block_size <- 25L
conf_enr$computation$output_dir <- file.path(odir, "enr")

conf_fsp <- fsp_config

conf_fsp$simulation$size <- 137L
conf_fsp$simulation$lgth <- 100L
conf_fsp$design$arcf <- c(-0.4, 0.4)
conf_fsp$design$macf <- c(-0.4, 0.4)
conf_fsp$design$cval <- c(0, 10, 25)
conf_fsp$design$bfrc <- c(0.02, 0.1, 0.5, 1)
conf_fsp$computation$block_size <- 25L
conf_fsp$computation$output_dir <- file.path(odir, "fsp")

meta_cv <- cv_simulation(
    conf = conf_cv,
    verbose = FALSE
)

meta_lap <- lap_simulation(
    conf = conf_lap,
    verbose = FALSE
)

meta <- finite_sample_simulation_joint(
    conf_enr = conf_enr,
    conf_fsp = conf_fsp,
    verbose = FALSE
)

meta_enr <- meta$enr

meta_fsp <- meta$fsp

cv_cv <- calculate_critical_values(
    meta = meta_cv,
    verbose = FALSE
)

cv_lap <- calculate_critical_values(
    meta = meta_lap,
    verbose = FALSE
)

cv_fsp <- calculate_critical_values(
    meta = meta_fsp,
    verbose = FALSE
)

cat("Reference simulations generated.\n")


# -----------------------------------------------------------------------------
# 5. Test end-to-end rejection frequencies
# -----------------------------------------------------------------------------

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

meta <- list(
    lap = meta_lap,
    enr = meta_enr,
    fsp = meta_fsp
)

freq <- vector(
    "list",
    length(meta)
)

names(freq) <- names(meta)

for (name in names(meta)) {

    stat <- collect_results(
        meta[[name]]
    )

    res <- calculate_rejection_frequencies(
        meta = meta[[name]],
        cv = cv[[name]],
        verbose = FALSE
    )

    freq[[name]] <- res

    stopifnot(
        validate_rejection_frequencies(
            objt = res,
            meta = meta[[name]]
        )
    )

    for (calb in names(cv[[name]])) {

        indx <- reference_match(
            grid = meta[[name]]$grid,
            cv = cv[[name]][[calb]],
            calibration = calb
        )

        qnts <- as.matrix(
            cv[[name]][[calb]][
                indx,
                names(critical_value_probs()),
                drop = FALSE
            ]
        )

        ref <- matrix(
            NA_real_,
            nrow = ncol(stat),
            ncol = ncol(qnts)
        )

        for (j in seq_len(ncol(stat))) {

            for (k in seq_len(ncol(qnts))) {

                ref[j, k] <- mean(
                    stat[, j] < qnts[j, k]
                )
            }
        }

        colnames(ref) <- names(
            rejection_frequency_probs()
        )

        temp <- as.matrix(
            res[
                res$calibration == calb,
                names(rejection_frequency_probs()),
                drop = FALSE
            ]
        )

        rownames(temp) <- NULL

        stopifnot(
            identical(temp, ref)
        )
    }

    cat(
        "End-to-end rejection frequencies verified:",
        name,
        "\n"
    )
}


# -----------------------------------------------------------------------------
# 6. Test calibration rejection frequencies
# -----------------------------------------------------------------------------

probs <- rejection_frequency_probs()

size <- conf_lap$simulation$size

ref <- (
    floor(size * probs) - 1
) / size

# LAP calibration configurations.

temp <- subset(
    freq$lap,
    rho2 == 0 & cval == 0
)

res <- as.matrix(
    temp[, names(probs), drop = FALSE]
)

stopifnot(
    all(
        sweep(
            res,
            2L,
            ref,
            "-"
        ) == 0
    )
)

# FSP size-adjusted null configurations.

temp <- subset(
    freq$fsp,
    calibration == "size_adjusted" &
        cval == 0
)

res <- as.matrix(
    temp[, names(probs), drop = FALSE]
)

stopifnot(
    all(
        sweep(
            res,
            2L,
            ref,
            "-"
        ) == 0
    )
)

cat("Calibration rejection frequency tests passed.\n")


# -----------------------------------------------------------------------------
# 7. Test ENR/FSP null equivalence
# -----------------------------------------------------------------------------

# Since the reduced simulations use identical
# bandwidth grids, every ENR configuration has
# a corresponding FSP null configuration.

temp <- subset(
    freq$fsp,
    calibration == "asymptotic" &
        cval == 0
)

vars <- c(
    "xnum",
    "dnum",
    "psi",
    "arcf",
    "macf",
    "macv",
    "type",
    "stat",
    "krnl",
    "bfrc"
)

indx <- match(
    critical_value_keys(
        freq$enr,
        vars
    ),
    critical_value_keys(
        temp,
        vars
    )
)

stopifnot(
    !anyNA(indx),
    !anyDuplicated(indx)
)

res <- as.matrix(
    freq$enr[
        ,
        names(probs),
        drop = FALSE
    ]
)

ref <- as.matrix(
    temp[
        indx,
        names(probs),
        drop = FALSE
    ]
)

rownames(res) <- NULL

rownames(ref) <- NULL

stopifnot(
    identical(res, ref)
)

cat("ENR/FSP null rejection frequency equivalence verified.\n")


# -----------------------------------------------------------------------------
# 8. Test invalid critical value matching
# -----------------------------------------------------------------------------

temp <- rbind(
    cv_cv,
    cv_cv[1L, , drop = FALSE]
)

check_error(
    match_critical_values(
        meta = meta_enr,
        cv = temp,
        calibration = "asymptotic"
    ),
    "Duplicate critical value configuration"
)

# Remove a required reference configuration.

temp <- cv_cv[
    !(
        cv_cv$xnum == 2 &
        cv_cv$dnum == 1 &
        cv_cv$type == "modified" &
        cv_cv$stat == "zcfm" &
        cv_cv$krnl %in% "ba" &
        cv_cv$bfrc %in% 0.1
    ),
    ,
    drop = FALSE
]

check_error(
    match_critical_values(
        meta = meta_enr,
        cv = temp,
        calibration = "asymptotic"
    ),
    "Missing critical value configuration"
)

check_error(
    match_critical_values(
        meta = meta_enr,
        cv = cv_fsp,
        calibration = "size_adjusted"
    ),
    "Invalid calibration method"
)

cat("Invalid critical value matching tests passed.\n")


# -----------------------------------------------------------------------------
# 9. Test rejection frequency validation
# -----------------------------------------------------------------------------

res <- freq$enr

temp <- res

temp$rf_05[1L] <- NA_real_

check_error(
    validate_rejection_frequencies(
        objt = temp,
        meta = meta_enr
    ),
    "Missing rejection frequency"
)

temp <- res

temp$rf_05[1L] <- 1.1

check_error(
    validate_rejection_frequencies(
        objt = temp,
        meta = meta_enr
    ),
    "Invalid rejection frequency"
)

temp <- res

temp$rf_01[1L] <- 1

temp$rf_10[1L] <- 0

check_error(
    validate_rejection_frequencies(
        objt = temp,
        meta = meta_enr
    ),
    "Incorrect rejection frequency ordering"
)

temp <- res

temp$rf_05[1L] <- 0.123456789

check_error(
    validate_rejection_frequencies(
        objt = temp,
        meta = meta_enr
    ),
    "Noninteger rejection count"
)

temp <- res

temp$xnum[1L] <- 99L

check_error(
    validate_rejection_frequencies(
        objt = temp,
        meta = meta_enr
    ),
    "Incorrect metadata"
)

cat("Rejection frequency validation tests passed.\n")


# -----------------------------------------------------------------------------
# 10. Test rejection frequency storage
# -----------------------------------------------------------------------------

rdir <- file.path(
    odir,
    "rejection_frequencies"
)

for (name in names(meta)) {

    file <- save_rejection_frequencies(
        objt = freq[[name]],
        meta = meta[[name]],
        cv = cv[[name]],
        output_dir = rdir
    )

    stopifnot(
        file.exists(file),
        identical(
            load_rejection_frequencies(
                meta = meta[[name]],
                cv = cv[[name]],
                output_dir = rdir
            ),
            freq[[name]]
        )
    )

    check_error(
        save_rejection_frequencies(
            objt = freq[[name]],
            meta = meta[[name]],
            cv = cv[[name]],
            output_dir = rdir
        ),
        "Rejection frequency overwrite protection"
    )
}

# Reject previously calculated rejection frequencies
# if the reference critical values have changed.

temp <- cv$enr

temp$asymptotic$cv_05[1L] <-
    temp$asymptotic$cv_05[1L] + 0.001

check_error(
    load_rejection_frequencies(
        meta = meta_enr,
        cv = temp,
        output_dir = rdir
    ),
    "Incompatible reference critical values"
)

cat("Rejection frequency storage tests passed.\n")


# -----------------------------------------------------------------------------
# 11. Clean up
# -----------------------------------------------------------------------------

unlink(
    odir,
    recursive = TRUE
)

cat("\nAll rejection frequency tests passed.\n")
