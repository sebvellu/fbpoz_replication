# Auxiliary functions for the Monte Carlo simulations.


# -----------------------------------------------------------------------------
# 1. Prepare deterministic regressors
# -----------------------------------------------------------------------------

# Precompute the QR decompositions of the deterministic
# regressors for all requested deterministic specifications.
#
# Arguments:
#   lgth: Sample size.
#   dnum: Numbers of deterministic regressors.
#
# Returns:
#   Named list containing the QR decompositions.
#   The element corresponding to dnum = 0 is NULL.

prepare_deterministics <- function(lgth, dnum = 0:2) {

    stopifnot(
        is.numeric(lgth),
        length(lgth) == 1L,
        is.finite(lgth),
        lgth >= 3L,
        lgth == floor(lgth),
        is.numeric(dnum),
        length(dnum) >= 1L,
        all(is.finite(dnum)),
        all(dnum >= 0L),
        all(dnum == floor(dnum)),
        all(dnum < lgth),
        !anyDuplicated(dnum)
    )

    dvls <- deterministic_regressors(
        lgth = lgth,
        dmax = max(dnum)
    )

    qrdv <- vector("list", length(dnum))

    names(qrdv) <- as.character(dnum)

    for (j in seq_along(dnum)) {

        q <- dnum[j]

        if (q > 0L) {

            temp <- qr(
                dvls[, seq_len(q), drop = FALSE]
            )

            if (temp$rank < q) {

                stop(
                    "Deterministic regressors are rank deficient."
                )
            }

            qrdv[[j]] <- temp
        }
    }

    return(qrdv)
}


# -----------------------------------------------------------------------------
# 2. Prepare regression
# -----------------------------------------------------------------------------

# Precompute the QR decomposition of the integrated
# regressors after removing the deterministic components.
#
# Arguments:
#   lgth: Sample size.
#   xvls: Matrix of integrated regressors, or NULL.
#   qrdv: QR decomposition of the deterministic
#         regressors, or NULL.
#
# Returns:
#   List containing the sample size and the two
#   QR decompositions.

prepare_regression <- function(
    lgth, xvls = NULL, qrdv = NULL
) {

    stopifnot(
        is.numeric(lgth),
        length(lgth) == 1L,
        is.finite(lgth),
        lgth >= 3L,
        lgth == floor(lgth)
    )

    # Number of deterministic regressors.

    dnum <- 0L

    if (!is.null(qrdv)) {

        stopifnot(
            inherits(qrdv, "qr"),
            nrow(qrdv$qr) == lgth,
            qrdv$rank == ncol(qrdv$qr)
        )

        dnum <- ncol(qrdv$qr)
    }

    # Number of integrated regressors.

    xnum <- 0L

    if (!is.null(xvls)) {

        xvls <- as.matrix(xvls)

        stopifnot(
            is.numeric(xvls),
            nrow(xvls) == lgth,
            all(is.finite(xvls))
        )

        xnum <- ncol(xvls)
    }

    # Require positive residual degrees of freedom.

    stopifnot(dnum + xnum < lgth)

    # QR decomposition of the detrended
    # integrated regressors.

    qrxv <- NULL

    if (xnum > 0L) {

        if (!is.null(qrdv)) {

            # Column norms before detrending.

            nrmo <- sqrt(colSums(xvls^2))

            # Remove deterministic components.

            xvls <- qr.resid(qrdv, xvls)

            # Column norms after detrending.

            nrmd <- sqrt(colSums(xvls^2))

            # Detect integrated regressors numerically
            # contained in the deterministic span.

            if (any(nrmd <= 1e-7 * nrmo)) {

                stop(
                    paste0(
                        "Integrated regressors are numerically ",
                        "contained in the deterministic span."
                    )
                )
            }
        }

        qrxv <- qr(xvls)

        if (qrxv$rank < xnum) {

            stop(
                paste0(
                    "Detrended integrated regressors ",
                    "are rank deficient."
                )
            )
        }
    }

    return(list(
        lgth = lgth,
        dnum = dnum,
        xnum = xnum,
        qrdv = qrdv,
        qrxv = qrxv
    ))
}


# -----------------------------------------------------------------------------
# 3. Regression residuals
# -----------------------------------------------------------------------------

# Calculate regression residuals using previously
# constructed QR decompositions.
#
# Arguments:
#   yvls: Numeric vector or matrix of dependent variables.
#   regr: Output of prepare_regression().
#
# Returns:
#   Numeric vector or matrix of regression residuals,
#   depending on the dimensions of yvls.

regression_residuals <- function(yvls, regr) {

    stopifnot(
        is.numeric(yvls),
        is.null(dim(yvls)) || is.matrix(yvls),
        NROW(yvls) == regr$lgth,
        all(is.finite(yvls))
    )

    # Remove deterministic components.

    if (!is.null(regr$qrdv)) {

        yvls <- qr.resid(regr$qrdv, yvls)
    }

    # Remove integrated regressor components.

    if (!is.null(regr$qrxv)) {

        yvls <- qr.resid(regr$qrxv, yvls)
    }

    return(yvls)
}

# -----------------------------------------------------------------------------
# 4. Validate simulation configurations
# -----------------------------------------------------------------------------

# Validate the statistical design and computational settings
# of a simulation configuration.

validate_config <- function(conf) {

    stopifnot(
        is.list(conf),
        all(
            c("simulation", "design", "computation") %in%
                names(conf)
        )
    )

    simu <- conf$simulation
    dsgn <- conf$design
    comp <- conf$computation

    stopifnot(
        is.list(simu),
        is.list(dsgn),
        is.list(comp)
    )

    # Auxiliary validation functions.

    is_integer_scalar <- function(x, lower = 0L) {

        is.numeric(x) &&
            length(x) == 1L &&
            is.finite(x) &&
            x >= lower &&
            x == floor(x)
    }

    is_numeric_grid <- function(x) {

        is.numeric(x) &&
            length(x) >= 1L &&
            all(is.finite(x)) &&
            !anyDuplicated(x)
    }

    is_integer_grid <- function(x, lower = 0L) {

        is_numeric_grid(x) &&
            all(x >= lower) &&
            all(x == floor(x))
    }

    # Simulation settings.

    stopifnot(
        is.character(simu$name),
        length(simu$name) == 1L,
        simu$name %in% c("cv", "lap", "enr", "fsp", "cmp"),
        is_integer_scalar(simu$size, 1L),
        is_integer_scalar(simu$lgth, 3L),
        is_integer_scalar(simu$seed, 0L),
        simu$seed <= .Machine$integer.max
    )

    # Regression specifications.

    stopifnot(
        is_integer_grid(dsgn$xnum),
        is_integer_grid(dsgn$dnum),
        max(dsgn$xnum) + max(dsgn$dnum) < simu$lgth
    )

    # Local-to-unity parameters.

    stopifnot(
        is_numeric_grid(dsgn$cval),
        all(dsgn$cval >= 0)
    )

    # Kernel and bandwidth specifications.

    stopifnot(
        is.character(dsgn$krnl),
        length(dsgn$krnl) >= 1L,
        all(
            dsgn$krnl %in%
                c("tr", "ba", "pa", "bo", "da", "qs", "th")
        ),
        !anyDuplicated(dsgn$krnl),
        is_numeric_grid(dsgn$bfrc),
        all(dsgn$bfrc > 0),
        all(dsgn$bfrc <= 1)
    )

    # Statistic selection.

    stopifnot(
        is.character(dsgn$type),
        length(dsgn$type) == 1L,
        dsgn$type %in% c("original", "modified", "both"),
        is.logical(dsgn$df),
        length(dsgn$df) == 1L,
        !is.na(dsgn$df)
    )

    # Asymptotic simulation designs.

    if (simu$name %in% c("cv", "lap")) {

        stopifnot(
            is_numeric_grid(dsgn$rho2),
            all(dsgn$rho2 >= 0),
            all(dsgn$rho2 < 1)
        )

        # A nonzero squared multiple correlation requires
        # at least one integrated regressor.

        if (0L %in% dsgn$xnum) {

            stopifnot(all(dsgn$rho2 == 0))
        }
    }

    # Finite sample simulation designs.

    if (simu$name %in% c("enr", "fsp", "cmp")) {

        stopifnot(
            all(dsgn$xnum >= 1L),
            is_numeric_grid(dsgn$psi),
            is_numeric_grid(dsgn$arcf),
            all(abs(dsgn$arcf) < 1),
            is_numeric_grid(dsgn$macf),
            is.numeric(dsgn$macv),
            length(dsgn$macv) == 1L,
            is.finite(dsgn$macv),
            dsgn$macv != -1
        )
    }

    # The comparison considers one fixed bandwidth.

    if (simu$name == "cmp") {

        stopifnot(
            length(dsgn$krnl) == 1L,
            length(dsgn$bfrc) == 1L,
            dsgn$type == "both",
            !dsgn$df,
            identical(dsgn$adf, "aic")
        )
    }

    # Null simulations.

    if (simu$name %in% c("cv", "enr")) {

        stopifnot(
            length(dsgn$cval) == 1L,
            dsgn$cval == 0
        )
    }

    # Computational settings.

    stopifnot(
        is_integer_scalar(comp$block_size, 1L),
        is.character(comp$output_dir),
        length(comp$output_dir) == 1L,
        !is.na(comp$output_dir),
        nzchar(comp$output_dir)
    )

    invisible(TRUE)
}

# -----------------------------------------------------------------------------
# 5. Construct replication blocks
# -----------------------------------------------------------------------------

# Partition the Monte Carlo replication indices into
# consecutive, nonoverlapping blocks.
#
# Arguments:
#   size: Total number of Monte Carlo replications.
#   block_size: Maximum number of replications per block.
#
# Returns:
#   Data frame containing block identifiers, first and last
#   replication indices, and numbers of replications.

simulation_blocks <- function(size, block_size) {

    stopifnot(
        is.numeric(size),
        length(size) == 1L,
        is.finite(size),
        size >= 1L,
        size == floor(size),
        is.numeric(block_size),
        length(block_size) == 1L,
        is.finite(block_size),
        block_size >= 1L,
        block_size == floor(block_size)
    )

    frst <- seq(
        from = 1,
        to = size,
        by = block_size
    )

    last <- pmin(
        frst + block_size - 1L,
        size
    )

    return(data.frame(
        block = seq_along(frst),
        first = frst,
        last = last,
        size = last - frst + 1L
    ))
}

# -----------------------------------------------------------------------------
# 6. Construct the DGP parameter grid
# -----------------------------------------------------------------------------

# Construct all regression and DGP parameter configurations.
# Kernel, bandwidth and statistic specifications are excluded.

simulation_dgp_grid <- function(conf) {

    validate_config(conf)

    simu <- conf$simulation
    dsgn <- conf$design

    if (simu$name %in% c("cv", "lap")) {

        grid <- expand.grid(
            xnum = dsgn$xnum,
            dnum = dsgn$dnum,
            rho2 = dsgn$rho2,
            cval = dsgn$cval,
            KEEP.OUT.ATTRS = FALSE,
            stringsAsFactors = FALSE
        )

    } else {

        grid <- expand.grid(
            xnum = dsgn$xnum,
            dnum = dsgn$dnum,
            psi = dsgn$psi,
            arcf = dsgn$arcf,
            macf = dsgn$macf,
            macv = dsgn$macv,
            cval = dsgn$cval,
            KEEP.OUT.ATTRS = FALSE,
            stringsAsFactors = FALSE
        )
    }

    grid <- cbind(
        scenario = seq_len(nrow(grid)),
        grid
    )

    rownames(grid) <- NULL

    return(grid)
}

# -----------------------------------------------------------------------------
# 7. Construct the statistic parameter grid
# -----------------------------------------------------------------------------

# Construct the statistic specifications for one
# regression residual sequence.
#
# The ordering of the fixed-b statistics corresponds
# to the columnwise vectorization of the matrices
# returned by po_statistics().

simulation_stat_grid <- function(conf) {

    validate_config(conf)

    dsgn <- conf$design

    # Statistics of the comparison simulation, ordered
    # according to comparison_statistics().

    if (conf$simulation$name == "cmp") {

        return(data.frame(
            statistic = 1:5,
            type = c("original", "modified", "nw", "and", "adf"),
            stat = c("zts", "ztsm", "zts", "zts", "adf"),
            krnl = c(rep(dsgn$krnl, 4L), NA_character_),
            bfrc = c(rep(dsgn$bfrc, 2L), rep(NA_real_, 3L)),
            stringsAsFactors = FALSE
        ))
    }

    grid <- list()

    # DF-type statistics.

    if (dsgn$df) {

        grid[["df"]] <- data.frame(
            type = "df",
            stat = c("zcf", "zts"),
            krnl = NA_character_,
            bfrc = NA_real_,
            stringsAsFactors = FALSE
        )
    }

    # Kernel-bandwidth combinations.
    #
    # The bandwidth fraction varies fastest,
    # consistent with kernel_matrix().

    kern <- expand.grid(
        bfrc = dsgn$bfrc,
        krnl = dsgn$krnl,
        KEEP.OUT.ATTRS = FALSE,
        stringsAsFactors = FALSE
    )

    nkrn <- nrow(kern)

    # Original fixed-b statistics.

    if (dsgn$type %in% c("original", "both")) {

        grid[["original"]] <- data.frame(
            type = "original",
            stat = rep(
                c("zcf", "zts"),
                each = nkrn
            ),
            krnl = rep(kern$krnl, 2L),
            bfrc = rep(kern$bfrc, 2L),
            stringsAsFactors = FALSE
        )
    }

    # Modified fixed-b statistics.

    if (dsgn$type %in% c("modified", "both")) {

        grid[["modified"]] <- data.frame(
            type = "modified",
            stat = rep(
                c("zcfm", "ztsm"),
                each = nkrn
            ),
            krnl = rep(kern$krnl, 2L),
            bfrc = rep(kern$bfrc, 2L),
            stringsAsFactors = FALSE
        )
    }

    grid <- do.call(rbind, grid)

    rownames(grid) <- NULL

    grid <- cbind(
        statistic = seq_len(nrow(grid)),
        grid
    )

    return(grid)
}

# -----------------------------------------------------------------------------
# 8. Construct the complete simulation parameter grid
# -----------------------------------------------------------------------------

# Combine the DGP and statistic parameter grids.
#
# Each row identifies one column of the simulation
# output matrix.

simulation_grid <- function(conf) {

    dsgn <- simulation_dgp_grid(conf)

    stat <- simulation_stat_grid(conf)

    ndsg <- nrow(dsgn)

    nsta <- nrow(stat)

    indx <- rep(
        seq_len(ndsg),
        each = nsta
    )

    jndx <- rep(
        seq_len(nsta),
        times = ndsg
    )

    grid <- cbind(
        dsgn[indx, , drop = FALSE],
        stat[jndx, , drop = FALSE]
    )

    rownames(grid) <- NULL

    grid <- cbind(
        column = seq_len(nrow(grid)),
        grid
    )

    return(grid)
}

# -----------------------------------------------------------------------------
# 9. Collect simulation statistics
# -----------------------------------------------------------------------------

# Convert the output of po_statistics() into a numeric
# vector consistent with simulation_stat_grid().

simulation_statistics <- function(
    rsds, wght, type = "both", df = FALSE
) {

    stopifnot(
        is.character(type),
        length(type) == 1L,
        type %in% c("original", "modified", "both"),
        is.logical(df),
        length(df) == 1L,
        !is.na(df)
    )

    stat <- po_statistics(
        rsds = rsds,
        wght = wght,
        type = type
    )

    res <- c(
        if (df) stat$df,
        if (type %in% c("original", "both")) {
            as.vector(stat$original)
        },
        if (type %in% c("modified", "both")) {
            as.vector(stat$modified)
        }
    )

    return(as.numeric(res))
}

# -----------------------------------------------------------------------------
# 10. Initialize a simulation block
# -----------------------------------------------------------------------------

# Allocate a numerical output matrix for a block of
# Monte Carlo replications.
#
# Rows correspond to replications and columns to
# statistic configurations.
#
# Initialize all entries with NA to detect incomplete
# simulation results before saving a block.

initialize_block <- function(size, nsta) {

    stopifnot(
        is.numeric(size),
        length(size) == 1L,
        is.finite(size),
        size >= 1L,
        size == floor(size),
        is.numeric(nsta),
        length(nsta) == 1L,
        is.finite(nsta),
        nsta >= 1L,
        nsta == floor(nsta)
    )

    return(matrix(
        NA_real_,
        nrow = size,
        ncol = nsta
    ))
}

# -----------------------------------------------------------------------------
# 11. Manage simulation RNG states
# -----------------------------------------------------------------------------

# Determine the number of Gaussian random variables
# generated in each Monte Carlo replication.

simulation_rng_count <- function(conf) {

    validate_config(conf)

    return(
        as.double(conf$simulation$lgth) *
            (max(conf$design$xnum) + 1L)
    )
}


# Determine the RNG states at the beginning and end
# of each simulation block.
#
# The original sequential random number stream is
# preserved independently of the block size.
#
# The RNG state of the calling environment is restored
# before returning.

simulation_rng_states <- function(conf) {

    validate_config(conf)

    # Preserve the current RNG specification and state.

    kind_before <- RNGkind()

    seed_exists <- exists(
        ".Random.seed",
        envir = .GlobalEnv,
        inherits = FALSE
    )

    if (seed_exists) {

        seed_before <- get(
            ".Random.seed",
            envir = .GlobalEnv,
            inherits = FALSE
        )
    }

    on.exit({

        do.call(
            RNGkind,
            as.list(kind_before)
        )

        if (seed_exists) {

            assign(
                ".Random.seed",
                seed_before,
                envir = .GlobalEnv
            )

        } else if (exists(
            ".Random.seed",
            envir = .GlobalEnv,
            inherits = FALSE
        )) {

            rm(
                ".Random.seed",
                envir = .GlobalEnv
            )
        }

    }, add = TRUE)

    # Explicitly specify the RNG and normal generator.

    RNGkind(
        kind = "Mersenne-Twister",
        normal.kind = "Inversion",
        sample.kind = "Rejection"
    )

    set.seed(conf$simulation$seed)

    blck <- simulation_blocks(
        size = conf$simulation$size,
        block_size = conf$computation$block_size
    )

    nrng <- simulation_rng_count(conf)

    res <- vector("list", nrow(blck))

    for (j in seq_len(nrow(blck))) {

        rng_start <- .Random.seed

        # Advance the RNG by exactly the number of
        # Gaussian random variables used in this block.
        #
        # Generate the random variables replicationwise
        # to reproduce the original sequence of calls.

        for (i in seq_len(blck$size[j])) {

            invisible(rnorm(nrng))
        }

        rng_end <- .Random.seed

        res[[j]] <- list(
            block = blck$block[j],
            first = blck$first[j],
            last = blck$last[j],
            rng_start = rng_start,
            rng_end = rng_end
        )
    }

    return(res)
}


# Restore a previously recorded simulation RNG state.

restore_rng_state <- function(seed) {

    stopifnot(
        is.integer(seed),
        length(seed) == 626L,
        !anyNA(seed)
    )

    assign(
        ".Random.seed",
        seed,
        envir = .GlobalEnv
    )

    invisible(NULL)
}

# -----------------------------------------------------------------------------
# 12. Construct simulation metadata
# -----------------------------------------------------------------------------

# Construct metadata describing the statistical design,
# computational settings, parameter grid, replication
# blocks and RNG states.

simulation_metadata <- function(conf) {

    validate_config(conf)

    blck <- simulation_blocks(
        size = conf$simulation$size,
        block_size = conf$computation$block_size
    )

    grid <- simulation_grid(conf)

    rngs <- simulation_rng_states(conf)

    return(list(

        version = 1L,

        config = conf,

        grid = grid,

        blocks = blck,

        rng = list(
            kind = c(
                "Mersenne-Twister",
                "Inversion",
                "Rejection"
            ),
            count = simulation_rng_count(conf),
            states = rngs
        ),

        software = list(
            R = R.version.string,
            platform = R.version$platform,
            lrvar = as.character(
                utils::packageVersion("lrvar")
            )
        )
    ))
}

# -----------------------------------------------------------------------------
# 13. Construct simulation output filenames
# -----------------------------------------------------------------------------

# Construct the filename of the simulation metadata.

metadata_filename <- function(output_dir) {

    return(
        file.path(
            output_dir,
            "metadata.rds"
        )
    )
}


# Construct the filename of a simulation block.

block_filename <- function(output_dir, block) {

    stopifnot(
        is.numeric(block),
        length(block) == 1L,
        is.finite(block),
        block >= 1L,
        block == floor(block),
        block <= .Machine$integer.max
    )

    return(
        file.path(
            output_dir,
            sprintf(
                "block_%06d.rds",
                as.integer(block)
            )
        )
    )
}

# -----------------------------------------------------------------------------
# 14. Save RDS files safely
# -----------------------------------------------------------------------------

# Write an RDS file to a temporary filename before
# renaming it to its final filename.
#
# Existing output files are not overwritten.
#
# Temporary files are removed if an error occurs.

save_rds_atomic <- function(
    objt, file, compress = FALSE
) {

    stopifnot(
        is.character(file),
        length(file) == 1L,
        !is.na(file),
        nzchar(file),
        dir.exists(dirname(file))
    )

    if (file.exists(file)) {

        stop(
            paste0(
                "Output file already exists: ",
                file
            )
        )
    }

    temp <- tempfile(
        pattern = ".tmp_",
        tmpdir = dirname(file),
        fileext = ".rds"
    )

    on.exit({

        if (file.exists(temp)) {

            unlink(temp)
        }

    }, add = TRUE)

    saveRDS(
        object = objt,
        file = temp,
        compress = compress
    )

    if (file.exists(file)) {

        stop(
            paste0(
                "Output file already exists: ",
                file
            )
        )
    }

    if (!file.rename(temp, file)) {

        stop(
            paste0(
                "Could not rename temporary output file: ",
                file
            )
        )
    }

    invisible(file)
}

# -----------------------------------------------------------------------------
# 15. Initialize a simulation
# -----------------------------------------------------------------------------

# Initialize the simulation output directory and metadata.
#
# If metadata already exist, check compatibility with
# the requested configuration and return the stored
# metadata without regenerating the RNG states.

initialize_simulation <- function(conf) {

    validate_config(conf)

    odir <- conf$computation$output_dir

    if (!dir.exists(odir)) {

        dir.create(
            odir,
            recursive = TRUE,
            showWarnings = FALSE
        )
    }

    if (!dir.exists(odir)) {

        stop(
            paste0(
                "Could not create output directory: ",
                odir
            )
        )
    }

    file <- metadata_filename(odir)

    # Resume an existing simulation.

    if (file.exists(file)) {

        meta <- readRDS(file)

        if (!identical(meta$version, 1L)) {

            stop("Unsupported metadata version.")
        }

        if (!identical(meta$config, conf)) {

            stop(
                paste0(
                    "Stored and requested simulation ",
                    "configurations differ."
                )
            )
        }

        if (!identical(
            meta$grid,
            simulation_grid(conf)
        )) {

            stop("Stored simulation parameter grid differs.")
        }

        if (!identical(
            meta$blocks,
            simulation_blocks(
                size = conf$simulation$size,
                block_size = conf$computation$block_size
            )
        )) {

            stop("Stored replication partition differs.")
        }

        # Verify compatibility with the recorded software
        # environment.

        software <- list(
            R = R.version.string,
            platform = R.version$platform,
            lrvar = as.character(
                utils::packageVersion("lrvar")
            )
        )

        if (!identical(meta$software, software)) {

            stop(
                paste0(
                    "Stored and current software ",
                    "environments differ."
                )
            )
        }

        return(meta)
    }

    # Do not initialize a new simulation in a directory
    # already containing simulation blocks.

    flst <- list.files(
        odir,
        pattern = "^block_[0-9]+\\.rds$"
    )

    if (length(flst) > 0L) {

        stop(
            paste0(
                "Simulation blocks exist without ",
                "a corresponding metadata file."
            )
        )
    }

    # Initialize a new simulation.

    meta <- simulation_metadata(conf)

    save_rds_atomic(
        objt = meta,
        file = file,
        compress = FALSE
    )

    return(meta)
}

# -----------------------------------------------------------------------------
# 16. Construct a completed simulation block
# -----------------------------------------------------------------------------

# Combine the numerical simulation results with the
# corresponding replication identifiers and RNG states.

make_block <- function(
    meta, block, statistics, rng_start, rng_end
) {

    stopifnot(
        is.numeric(block),
        length(block) == 1L,
        is.finite(block),
        block == floor(block),
        block >= 1L,
        block <= nrow(meta$blocks)
    )

    indx <- as.integer(block)

    res <- list(

        version = meta$version,

        simulation = meta$config$simulation$name,

        block = indx,

        first = meta$blocks$first[indx],

        last = meta$blocks$last[indx],

        rng_start = rng_start,

        rng_end = rng_end,

        statistics = statistics
    )

    validate_block(
        objt = res,
        meta = meta,
        block = indx
    )

    return(res)
}

# -----------------------------------------------------------------------------
# 17. Validate simulation blocks
# -----------------------------------------------------------------------------

# Verify the identifiers, RNG states, dimensions and
# completeness of a simulation block.

validate_block <- function(objt, meta, block) {

    stopifnot(
        is.list(objt),
        is.numeric(block),
        length(block) == 1L,
        is.finite(block),
        block == floor(block),
        block >= 1L,
        block <= nrow(meta$blocks)
    )

    indx <- as.integer(block)

    blck <- meta$blocks[indx, , drop = FALSE]

    rngs <- meta$rng$states[[indx]]

    stopifnot(

        # Metadata and replication identifiers.

        identical(
            objt$version,
            meta$version
        ),

        identical(
            objt$simulation,
            meta$config$simulation$name
        ),

        identical(
            objt$block,
            indx
        ),

        identical(
            objt$first,
            blck$first
        ),

        identical(
            objt$last,
            blck$last
        ),

        # RNG states.

        identical(
            objt$rng_start,
            rngs$rng_start
        ),

        identical(
            objt$rng_end,
            rngs$rng_end
        ),

        # Numerical output.

        is.matrix(objt$statistics),

        is.double(objt$statistics),

        nrow(objt$statistics) == blck$size,

        ncol(objt$statistics) == nrow(meta$grid),

        all(is.finite(objt$statistics))
    )

    invisible(TRUE)
}

# -----------------------------------------------------------------------------
# 18. Save and read simulation blocks
# -----------------------------------------------------------------------------

# Validate and save a completed simulation block.

save_block <- function(
    objt, meta, compress = FALSE
) {

    validate_block(
        objt = objt,
        meta = meta,
        block = objt$block
    )

    file <- block_filename(
        output_dir = meta$config$computation$output_dir,
        block = objt$block
    )

    save_rds_atomic(
        objt = objt,
        file = file,
        compress = compress
    )

    invisible(file)
}


# Read and validate a previously saved simulation block.

read_block <- function(meta, block) {

    stopifnot(
        is.numeric(block),
        length(block) == 1L,
        is.finite(block),
        block == floor(block),
        block >= 1L,
        block <= nrow(meta$blocks)
    )

    file <- block_filename(
        output_dir = meta$config$computation$output_dir,
        block = block
    )

    if (!file.exists(file)) {

        stop(
            paste0(
                "Simulation block does not exist: ",
                file
            )
        )
    }

    objt <- readRDS(file)

    validate_block(
        objt = objt,
        meta = meta,
        block = block
    )

    return(objt)
}

# -----------------------------------------------------------------------------
# 19. Identify completed simulation blocks
# -----------------------------------------------------------------------------

# Identify completed simulation blocks.
#
# If validate = TRUE, read and validate every existing
# block before classifying it as completed.

completed_blocks <- function(meta, validate = TRUE) {

    stopifnot(
        is.logical(validate),
        length(validate) == 1L,
        !is.na(validate)
    )

    odir <- meta$config$computation$output_dir

    blck <- meta$blocks$block

    flst <- vapply(
        blck,
        function(j) {

            block_filename(
                output_dir = odir,
                block = j
            )
        },
        character(1L)
    )

    done <- file.exists(flst)

    if (validate) {

        for (j in blck[done]) {

            invisible(
                read_block(
                    meta = meta,
                    block = j
                )
            )
        }
    }

    return(blck[done])
}


# Identify simulation blocks that still need to
# be calculated.

pending_blocks <- function(meta, validate = TRUE) {

    done <- completed_blocks(
        meta = meta,
        validate = validate
    )

    return(
        setdiff(
            meta$blocks$block,
            done
        )
    )
}
