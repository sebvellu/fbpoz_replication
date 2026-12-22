# Rejection frequency calculations.
#
# Rejections are defined by a strict inequality
# between the simulated statistic and its critical value.
#
# Rejection frequencies are calculated blockwise,
# without collecting complete simulation result matrices.


# -----------------------------------------------------------------------------
# 1. Rejection frequency column names
# -----------------------------------------------------------------------------

rejection_frequency_probs <- function() {

    probs <- critical_value_probs()

    names(probs) <- sub(
        "^cv_",
        "rf_",
        names(probs)
    )

    return(probs)
}


# -----------------------------------------------------------------------------
# 2. Available calibration methods
# -----------------------------------------------------------------------------

rejection_calibrations <- function(meta) {

    name <- meta$config$simulation$name

    if (name == "lap") {

        return("lap_null")

    } else if (name == "enr") {

        return("asymptotic")

    } else if (name %in% c("fsp", "cmp")) {

        return(c(
            "asymptotic",
            "size_adjusted"
        ))

    } else {

        stop(
            paste0(
                "Rejection frequency calculations are ",
                "not defined for simulation: ",
                name
            )
        )
    }
}


# -----------------------------------------------------------------------------
# 3. Construct critical value matching keys
# -----------------------------------------------------------------------------

critical_value_keys <- function(
    grid,
    vars
) {

    stopifnot(
        is.data.frame(grid),
        all(vars %in% names(grid))
    )

    vals <- lapply(
        grid[, vars, drop = FALSE],
        function(x) {

            if (is.numeric(x)) {

                res <- sprintf("%.17g", x)

            } else {

                res <- as.character(x)
            }

            res[is.na(x)] <- "<NA>"

            return(res)
        }
    )

    return(
        do.call(
            paste,
            c(
                unname(vals),
                sep = "|"
            )
        )
    )
}


# -----------------------------------------------------------------------------
# 4. Match critical values to statistic configurations
# -----------------------------------------------------------------------------

match_critical_values <- function(
    meta,
    cv,
    calibration
) {

    stopifnot(
        is.character(calibration),
        length(calibration) == 1L,
        calibration %in% rejection_calibrations(meta),
        is.data.frame(cv),
        nrow(cv) >= 1L,
        all(
            names(critical_value_probs()) %in%
                names(cv)
        )
    )

    grid <- meta$grid

    ref <- cv

    vars <- c(
        "xnum",
        "dnum",
        "type",
        "stat",
        "krnl",
        "bfrc"
    )

    # -------------------------------------------------------------------------
    # Asymptotic calibration
    # -------------------------------------------------------------------------

    if (calibration == "asymptotic") {

        stopifnot(
            all(ref$type %in% c("df", "modified")),
            all(ref$cval == 0),
            all(ref$rho2 == 0)
        )

        # The original statistics are calibrated using
        # conventional asymptotic critical values.
        #
        # The modified statistics are calibrated using
        # the corresponding fixed-b critical values.
        #
        # The statistics with data-dependent bandwidths and
        # the ADF t-statistic have the same conventional
        # limiting distribution as the original Z_t statistic.
        #
        # DF statistics, if present, remain unchanged.

        indx <- which(
            grid$type %in% c("original", "nw", "and", "adf")
        )

        if (length(indx) > 0L) {

            stopifnot(
                all(
                    grid$stat[indx] %in%
                        c("zcf", "zts", "adf")
                )
            )

            grid$stat[grid$stat == "adf"] <- "zts"

            grid$type[indx] <- "df"

            grid$krnl[indx] <- NA_character_

            grid$bfrc[indx] <- NA_real_
        }

    # -------------------------------------------------------------------------
    # Local asymptotic power calibration
    # -------------------------------------------------------------------------

    } else if (calibration == "lap_null") {

        stopifnot(
            all(ref$cval == 0),
            all(ref$rho2 == 0)
        )

    # -------------------------------------------------------------------------
    # Finite sample size adjustment
    # -------------------------------------------------------------------------

    } else if (calibration == "size_adjusted") {

        stopifnot(
            all(ref$cval == 0)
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
    }

    stopifnot(
        all(vars %in% names(grid)),
        all(vars %in% names(ref))
    )

    # Construct matching keys.

    gkey <- critical_value_keys(
        grid = grid,
        vars = vars
    )

    rkey <- critical_value_keys(
        grid = ref,
        vars = vars
    )

    # Every reference configuration must be unique.

    if (anyDuplicated(rkey)) {

        stop("Duplicate critical value configurations.")
    }

    indx <- match(
        gkey,
        rkey
    )

    # Every statistic configuration must have
    # exactly one corresponding critical value.

    if (anyNA(indx)) {

        stop(
            sprintf(
                paste0(
                    "Critical values could not be matched ",
                    "for %d statistic configurations."
                ),
                sum(is.na(indx))
            )
        )
    }

    res <- as.matrix(
        ref[
            indx,
            names(critical_value_probs()),
            drop = FALSE
        ]
    )

    rownames(res) <- NULL

    stopifnot(
        is.numeric(res),
        all(is.finite(res)),
        nrow(res) == nrow(meta$grid)
    )

    return(res)
}


# -----------------------------------------------------------------------------
# 5. Calculate rejection counts for one block
# -----------------------------------------------------------------------------

block_rejection_counts <- function(
    statistics,
    critical_values
) {

    stopifnot(
        is.matrix(statistics),
        is.numeric(statistics),
        is.matrix(critical_values),
        is.numeric(critical_values),
        ncol(statistics) == nrow(critical_values),
        ncol(critical_values) ==
            length(critical_value_probs())
    )

    nsta <- ncol(statistics)

    nprb <- ncol(critical_values)

    res <- matrix(
        0,
        nrow = nsta,
        ncol = nprb
    )

    for (j in seq_len(nprb)) {

        # Replicate each critical value across
        # the Monte Carlo replications in its column.

        res[, j] <- colSums(

            statistics < rep(
                critical_values[, j],
                each = nrow(statistics)
            )
        )
    }

    colnames(res) <- names(
        rejection_frequency_probs()
    )

    return(res)
}


# -----------------------------------------------------------------------------
# 6. Calculate rejection frequencies
# -----------------------------------------------------------------------------

calculate_rejection_frequencies <- function(
    meta,
    cv,
    verbose = TRUE
) {

    stopifnot(
        is.list(cv),
        is.logical(verbose),
        length(verbose) == 1L,
        !is.na(verbose)
    )

    calb <- rejection_calibrations(meta)

    stopifnot(
        identical(
            names(cv),
            calb
        ),
        length(
            pending_blocks(
                meta = meta,
                validate = FALSE
            )
        ) == 0L
    )

    # Match critical values before reading any
    # simulation blocks.

    qnts <- lapply(
        calb,
        function(name) {

            match_critical_values(
                meta = meta,
                cv = cv[[name]],
                calibration = name
            )
        }
    )

    names(qnts) <- calb

    nsta <- nrow(meta$grid)

    nprb <- length(
        rejection_frequency_probs()
    )

    cnts <- lapply(
        calb,
        function(name) {

            matrix(
                0,
                nrow = nsta,
                ncol = nprb,
                dimnames = list(
                    NULL,
                    names(
                        rejection_frequency_probs()
                    )
                )
            )
        }
    )

    names(cnts) <- calb

    size <- meta$config$simulation$size

    nblk <- nrow(meta$blocks)

    if (verbose) {

        cat(
            "\n--- Rejection frequency calculation:",
            toupper(meta$config$simulation$name),
            "---\n"
        )

        cat("Monte Carlo replications:", size, "\n")

        cat("Statistic configurations:", nsta, "\n")

        cat("Calibration methods:", calb, "\n")

        cat("Stored blocks:", nblk, "\n")
    }

    t0 <- proc.time()[["elapsed"]]

    nobs <- 0L

    for (j in meta$blocks$block) {

        t1 <- proc.time()[["elapsed"]]

        objt <- read_block(
            meta = meta,
            block = j
        )

        for (name in calb) {

            cnts[[name]] <- cnts[[name]] +
                block_rejection_counts(
                    statistics = objt$statistics,
                    critical_values = qnts[[name]]
                )
        }

        nobs <- nobs + nrow(objt$statistics)

        rm(objt)

        if (verbose) {

            cat(
                sprintf(
                    paste0(
                        "Block %d/%d | %.3f s | ",
                        "Elapsed: %.2f min\n"
                    ),
                    j,
                    nblk,
                    proc.time()[["elapsed"]] - t1,
                    (proc.time()[["elapsed"]] - t0) / 60
                )
            )
        }
    }

    stopifnot(
        nobs == size
    )

    # Convert accumulated rejection counts into
    # rejection frequencies.

    res <- lapply(
        calb,
        function(name) {

            stopifnot(
                all(cnts[[name]] >= 0),
                all(cnts[[name]] <= size),
                all(
                    cnts[[name]] ==
                        floor(cnts[[name]])
                )
            )

            cbind(
                meta$grid,
                calibration = name,
                as.data.frame(
                    cnts[[name]] / size
                )
            )
        }
    )

    res <- do.call(
        rbind,
        res
    )

    rownames(res) <- NULL

    validate_rejection_frequencies(
        objt = res,
        meta = meta
    )

    if (verbose) {

        cat("\nRejection frequency calculation completed.\n")

        cat(
            sprintf(
                "Execution time: %.3f minutes\n",
                (proc.time()[["elapsed"]] - t0) / 60
            )
        )
    }

    return(res)
}


# -----------------------------------------------------------------------------
# 7. Validate rejection frequencies
# -----------------------------------------------------------------------------

validate_rejection_frequencies <- function(
    objt,
    meta
) {

    calb <- rejection_calibrations(meta)

    probs <- rejection_frequency_probs()

    nsta <- nrow(meta$grid)

    size <- meta$config$simulation$size

    grid <- meta$grid[
        rep(
            seq_len(nsta),
            times = length(calb)
        ),
        ,
        drop = FALSE
    ]

    rownames(grid) <- NULL

    stopifnot(
        is.data.frame(objt),
        nrow(objt) == nsta * length(calb),
        identical(
            names(objt),
            c(
                names(meta$grid),
                "calibration",
                names(probs)
            )
        ),
        identical(
            objt[, names(meta$grid), drop = FALSE],
            grid
        ),
        identical(
            objt$calibration,
            rep(calb, each = nsta)
        )
    )

    freq <- as.matrix(
        objt[, names(probs), drop = FALSE]
    )

    stopifnot(
        is.numeric(freq),
        all(is.finite(freq)),
        all(freq >= 0),
        all(freq <= 1)
    )

    # Rejection frequencies must correspond to
    # integer rejection counts.

    cnts <- freq * size

    stopifnot(
        all(
            abs(cnts - round(cnts)) <= 1e-8
        )
    )

    # Rejection frequencies must be weakly increasing
    # in the significance level.

    for (j in seq_len(ncol(freq) - 1L)) {

        stopifnot(
            all(freq[, j] <= freq[, j + 1L])
        )
    }

    invisible(TRUE)
}


# -----------------------------------------------------------------------------
# 8. Rejection frequency filenames
# -----------------------------------------------------------------------------

rejection_frequency_filename <- function(
    name,
    output_dir = "output/rds/rejection_frequencies"
) {

    stopifnot(
        is.character(name),
        length(name) == 1L,
        name %in% c("lap", "enr", "fsp", "cmp"),
        is.character(output_dir),
        length(output_dir) == 1L,
        !is.na(output_dir),
        nzchar(output_dir)
    )

    return(
        file.path(
            output_dir,
            paste0(name, ".rds")
        )
    )
}


# -----------------------------------------------------------------------------
# 9. Save rejection frequencies
# -----------------------------------------------------------------------------

save_rejection_frequencies <- function(
    objt,
    meta,
    cv,
    output_dir = "output/rds/rejection_frequencies"
) {

    validate_rejection_frequencies(
        objt = objt,
        meta = meta
    )

    stopifnot(
        identical(
            names(cv),
            rejection_calibrations(meta)
        )
    )

    file <- rejection_frequency_filename(
        name = meta$config$simulation$name,
        output_dir = output_dir
    )

    if (!dir.exists(output_dir)) {

        dir.create(
            output_dir,
            recursive = TRUE
        )
    }

    conf <- meta$config

    conf$computation$output_dir <- NULL

    res <- list(

        version = 2L,

        simulation = meta$config$simulation$name,

        config = conf,

        rng = meta$rng,

        software = meta$software,

        calibration = rejection_calibrations(meta),

        probs = rejection_frequency_probs(),

        rejection = "strict",

        critical_values = cv,

        rejection_frequencies = objt
    )

    save_rds_atomic(
        objt = res,
        file = file,
        compress = FALSE
    )

    invisible(file)
}


# -----------------------------------------------------------------------------
# 10. Load rejection frequencies
# -----------------------------------------------------------------------------

load_rejection_frequencies <- function(
    meta,
    cv,
    output_dir = "output/rds/rejection_frequencies"
) {

    file <- rejection_frequency_filename(
        name = meta$config$simulation$name,
        output_dir = output_dir
    )

    if (!file.exists(file)) {

        stop("Rejection frequency file does not exist.")
    }

    objt <- readRDS(file)

    conf <- meta$config

    conf$computation$output_dir <- NULL

    stopifnot(
        is.list(objt),
        identical(objt$version, 2L),
        identical(
            objt$simulation,
            meta$config$simulation$name
        ),
        identical(objt$config, conf),
        identical(objt$rng, meta$rng),
        identical(objt$software, meta$software),
        identical(
            objt$calibration,
            rejection_calibrations(meta)
        ),
        identical(
            objt$probs,
            rejection_frequency_probs()
        ),
        identical(
            objt$rejection,
            "strict"
        ),
        identical(
            objt$critical_values,
            cv
        )
    )

    validate_rejection_frequencies(
        objt = objt$rejection_frequencies,
        meta = meta
    )

    return(objt$rejection_frequencies)
}
