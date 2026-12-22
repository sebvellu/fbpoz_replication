# Critical value calculations for the simulation results.
#
# Empirical quantiles are calculated using
# helperkit::get_quantile(), i.e. the floor(R * alpha)-th
# order statistic.
#
# Critical values are stored at full numerical precision.


# -----------------------------------------------------------------------------
# 1. Significance levels and column names
# -----------------------------------------------------------------------------

critical_value_probs <- function() {

    return(c(
        cv_01 = 0.01,
        cv_025 = 0.025,
        cv_05 = 0.05,
        cv_10 = 0.10
    ))
}


# -----------------------------------------------------------------------------
# 2. Calculate empirical quantiles
# -----------------------------------------------------------------------------

simulation_quantiles <- function(
    smpl,
    probs = critical_value_probs()
) {

    stopifnot(
        is.numeric(smpl),
        is.null(dim(smpl)),
        length(smpl) >= 1L,
        all(is.finite(smpl)),
        is.numeric(probs),
        length(probs) >= 1L,
        all(is.finite(probs)),
        all(probs > 0),
        all(probs < 1)
    )

    indx <- floor(
        length(smpl) * probs
    )

    if (any(indx < 1L)) {

        stop(
            paste0(
                "Sample size is insufficient for ",
                "the requested quantile levels."
            )
        )
    }

    res <- helperkit::get_quantile(
        smpl = smpl,
        perc = unname(probs)
    )

    names(res) <- names(probs)

    return(res)
}


# -----------------------------------------------------------------------------
# 3. Select critical value configurations
# -----------------------------------------------------------------------------

critical_value_columns <- function(meta) {

    name <- meta$config$simulation$name

    if (name == "cv") {

        indx <- select_simulation_columns(
            meta = meta
        )

    } else if (name == "lap") {

        indx <- select_simulation_columns(
            meta = meta,
            rho2 = 0,
            cval = 0
        )

    } else if (name %in% c("fsp", "cmp")) {

        indx <- select_simulation_columns(
            meta = meta,
            cval = 0
        )

    } else {

        stop(
            paste0(
                "Critical value calculations are not ",
                "defined for simulation: ",
                name
            )
        )
    }

    return(indx)
}


# -----------------------------------------------------------------------------
# 4. Calculate critical values
# -----------------------------------------------------------------------------

calculate_critical_values <- function(
    meta,
    max_mb = 800,
    verbose = TRUE
) {

    stopifnot(
        is.numeric(max_mb),
        length(max_mb) == 1L,
        is.finite(max_mb),
        max_mb > 0,
        is.logical(verbose),
        length(verbose) == 1L,
        !is.na(verbose)
    )

    probs <- critical_value_probs()

    size <- meta$config$simulation$size

    if (any(floor(size * probs) < 1L)) {

        stop(
            paste0(
                "Simulation size is insufficient for ",
                "the requested quantile levels."
            )
        )
    }

    cols <- critical_value_columns(meta)

    btch <- simulation_column_batches(
        meta = meta,
        cols = cols,
        max_mb = max_mb
    )

    nsta <- length(cols)

    nprb <- length(probs)

    qnts <- matrix(
        NA_real_,
        nrow = nsta,
        ncol = nprb,
        dimnames = list(
            NULL,
            names(probs)
        )
    )

    if (verbose) {

        cat(
            "\n--- Critical value calculation:",
            toupper(meta$config$simulation$name),
            "---\n"
        )

        cat("Monte Carlo replications:", size, "\n")

        cat("Statistic configurations:", nsta, "\n")

        cat("Significance levels:", probs, "\n")

        cat("Extraction batches:", length(btch), "\n")
    }

    t0 <- proc.time()[["elapsed"]]

    for (j in seq_along(btch)) {

        t1 <- proc.time()[["elapsed"]]

        indx <- btch[[j]]

        jndx <- match(
            indx,
            cols
        )

        res <- extract_simulation_results(
            meta = meta,
            cols = indx,
            max_mb = max_mb
        )

        for (k in seq_along(indx)) {

            qnts[jndx[k], ] <-
                simulation_quantiles(
                    smpl = res[, k],
                    probs = probs
                )
        }

        rm(res)

        if (verbose) {

            cat(
                sprintf(
                    paste0(
                        "Batch %d/%d | Columns: %d | ",
                        "%.3f s | Elapsed: %.2f min\n"
                    ),
                    j,
                    length(btch),
                    length(indx),
                    proc.time()[["elapsed"]] - t1,
                    (proc.time()[["elapsed"]] - t0) / 60
                )
            )
        }
    }

    res <- cbind(
        meta$grid[cols, , drop = FALSE],
        as.data.frame(qnts)
    )

    rownames(res) <- NULL

    validate_critical_values(
        objt = res,
        meta = meta
    )

    if (verbose) {

        cat("\nCritical value calculation completed.\n")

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
# 5. Validate critical values
# -----------------------------------------------------------------------------

validate_critical_values <- function(
    objt,
    meta
) {

    probs <- critical_value_probs()

    cols <- critical_value_columns(meta)

    grid <- meta$grid[
        cols, ,
        drop = FALSE
    ]

    rownames(grid) <- NULL

    stopifnot(
        is.data.frame(objt),
        nrow(objt) == length(cols),
        identical(
            names(objt),
            c(
                names(grid),
                names(probs)
            )
        ),
        identical(
            objt[, names(grid), drop = FALSE],
            grid
        )
    )

    qnts <- as.matrix(
        objt[, names(probs), drop = FALSE]
    )

    stopifnot(
        is.numeric(qnts),
        all(is.finite(qnts))
    )

    # Quantiles must be weakly increasing in the
    # significance level.

    for (j in seq_len(ncol(qnts) - 1L)) {

        stopifnot(
            all(qnts[, j] <= qnts[, j + 1L])
        )
    }

    invisible(TRUE)
}


# -----------------------------------------------------------------------------
# 6. Critical value filenames
# -----------------------------------------------------------------------------

critical_value_filename <- function(
    name,
    output_dir = "output/rds/critical_values"
) {

    stopifnot(
        is.character(name),
        length(name) == 1L,
        name %in% c("cv", "lap", "fsp", "cmp"),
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
# 7. Save critical values
# -----------------------------------------------------------------------------

save_critical_values <- function(
    objt,
    meta,
    output_dir = "output/rds/critical_values"
) {

    validate_critical_values(
        objt = objt,
        meta = meta
    )

    file <- critical_value_filename(
        name = meta$config$simulation$name,
        output_dir = output_dir
    )

    if (!dir.exists(output_dir)) {

        dir.create(
            output_dir,
            recursive = TRUE
        )
    }

    # Store the statistical convention and source
    # simulation metadata alongside the critical values.
    #
    # Exclude the storage location so that results
    # remain relocatable.

    conf <- meta$config

    conf$computation$output_dir <- NULL

    res <- list(

        version = 1L,

        simulation = meta$config$simulation$name,

        config = conf,

        rng = meta$rng,

        software = meta$software,

        quantile = list(
            method = "floor_order_statistic",
            probs = critical_value_probs(),
            rejection = "strict",
            helperkit = as.character(
                utils::packageVersion("helperkit")
            )
        ),

        critical_values = objt
    )

    save_rds_atomic(
        objt = res,
        file = file,
        compress = FALSE
    )

    invisible(file)
}


# -----------------------------------------------------------------------------
# 8. Load critical values
# -----------------------------------------------------------------------------

load_critical_values <- function(
    meta,
    output_dir = "output/rds/critical_values"
) {

    file <- critical_value_filename(
        name = meta$config$simulation$name,
        output_dir = output_dir
    )

    if (!file.exists(file)) {

        stop("Critical value file does not exist.")
    }

    objt <- readRDS(file)

    conf <- meta$config

    conf$computation$output_dir <- NULL

    stopifnot(
        is.list(objt),
        identical(objt$version, 1L),
        identical(
            objt$simulation,
            meta$config$simulation$name
        ),
        identical(objt$config, conf),
        identical(objt$rng, meta$rng),
        identical(objt$software, meta$software),
        identical(
            objt$quantile$method,
            "floor_order_statistic"
        ),
        identical(
            objt$quantile$probs,
            critical_value_probs()
        ),
        identical(
            objt$quantile$rejection,
            "strict"
        )
    )

    validate_critical_values(
        objt = objt$critical_values,
        meta = meta
    )

    return(objt$critical_values)
}
