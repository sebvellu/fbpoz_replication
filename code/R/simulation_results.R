# Simulation result extraction and blockwise processing.
#
# The functions operate on existing simulation results.
# No simulation is initialized or modified.


# -----------------------------------------------------------------------------
# 1. Load existing simulation metadata
# -----------------------------------------------------------------------------

load_simulation_metadata <- function(
    output_dir,
    complete = TRUE
) {

    stopifnot(
        is.character(output_dir),
        length(output_dir) == 1L,
        !is.na(output_dir),
        nzchar(output_dir),
        is.logical(complete),
        length(complete) == 1L,
        !is.na(complete)
    )

    file <- metadata_filename(output_dir)

    if (!file.exists(file)) {

        stop("Simulation metadata file does not exist.")
    }

    meta <- readRDS(file)

    stopifnot(
        is.list(meta),
        identical(meta$version, 1L)
    )

    validate_config(meta$config)

    stopifnot(
        identical(
            meta$grid,
            simulation_grid(meta$config)
        ),
        identical(
            meta$blocks,
            simulation_blocks(
                size = meta$config$simulation$size,
                block_size = meta$config$computation$block_size
            )
        )
    )

    # Allow an existing simulation directory to be
    # relocated without modifying the stored metadata.

    meta$config$computation$output_dir <- output_dir

    # Check that all expected block files exist.
    #
    # Block contents are validated when they are read.

    if (complete) {

        todo <- pending_blocks(
            meta = meta,
            validate = FALSE
        )

        if (length(todo) > 0L) {

            stop(
                sprintf(
                    "Simulation is incomplete: %d missing blocks.",
                    length(todo)
                )
            )
        }
    }

    return(meta)
}


# -----------------------------------------------------------------------------
# 2. Select simulation columns
# -----------------------------------------------------------------------------

# Named arguments in ... correspond to columns of
# the simulation metadata grid.
#
# Multiple values within one argument are combined
# using OR. Different arguments are combined using AND.
#
# The original column ordering is retained.

select_simulation_columns <- function(
    meta,
    ...
) {

    grid <- meta$grid

    fltr <- list(...)

    if (length(fltr) == 0L) {

        return(seq_len(nrow(grid)))
    }

    stopifnot(
        !is.null(names(fltr)),
        all(nzchar(names(fltr))),
        !anyDuplicated(names(fltr))
    )

    keep <- rep(
        TRUE,
        nrow(grid)
    )

    for (name in names(fltr)) {

        if (!(name %in% names(grid))) {

            stop(
                paste(
                    "Unknown simulation grid variable:",
                    name
                )
            )
        }

        vals <- fltr[[name]]

        stopifnot(
            is.atomic(vals),
            length(vals) > 0L
        )

        if (!all(vals %in% grid[[name]])) {

            stop(
                paste(
                    "Unknown simulation grid value for:",
                    name
                )
            )
        }

        keep <- keep &
            grid[[name]] %in% vals
    }

    indx <- which(keep)

    if (length(indx) == 0L) {

        stop("No matching simulation columns.")
    }

    return(indx)
}


# -----------------------------------------------------------------------------
# 3. Extract selected simulation results
# -----------------------------------------------------------------------------

# The returned matrix contains:
#   rows: Monte Carlo replications
#   columns: selected simulation statistics
#
# The order of the supplied column indices is retained.

extract_simulation_results <- function(
    meta,
    cols,
    max_mb = 512
) {

    stopifnot(
        is.numeric(cols),
        length(cols) >= 1L,
        all(is.finite(cols)),
        all(cols == floor(cols)),
        all(cols >= 1L),
        all(cols <= nrow(meta$grid)),
        !anyDuplicated(cols),
        is.numeric(max_mb),
        length(max_mb) == 1L,
        !is.na(max_mb),
        max_mb > 0
    )

    size <- meta$config$simulation$size

    nsta <- length(cols)

    # Raw memory requirement of the output matrix.
    #
    # This does not include the current RDS block
    # or temporary allocations.

    mem_mb <- 8 * as.double(size) *
        nsta / 1e6

    if (mem_mb > max_mb) {

        stop(
            sprintf(
                paste0(
                    "Requested result matrix requires %.2f MB ",
                    "and exceeds the %.2f MB limit."
                ),
                mem_mb,
                max_mb
            )
        )
    }

    # Refuse to allocate the result matrix if
    # expected block files are missing.

    stopifnot(
        length(
            pending_blocks(
                meta = meta,
                validate = FALSE
            )
        ) == 0L
    )

    res <- matrix(
        NA_real_,
        nrow = size,
        ncol = nsta
    )

    for (j in meta$blocks$block) {

        objt <- read_block(
            meta = meta,
            block = j
        )

        indx <- seq.int(
            from = objt$first,
            to = objt$last
        )

        res[indx, ] <-
            objt$statistics[, cols, drop = FALSE]

        rm(objt)
    }

    return(res)
}


# -----------------------------------------------------------------------------
# 4. Partition simulation columns into extraction batches
# -----------------------------------------------------------------------------

# max_mb specifies the maximum raw size of one
# extracted result matrix, in decimal megabytes.
#
# It is not a bound on total R process memory.

simulation_column_batches <- function(
    meta,
    cols,
    max_mb = 512
) {

    stopifnot(
        is.numeric(cols),
        length(cols) >= 1L,
        all(is.finite(cols)),
        all(cols == floor(cols)),
        all(cols >= 1L),
        all(cols <= nrow(meta$grid)),
        !anyDuplicated(cols),
        is.numeric(max_mb),
        length(max_mb) == 1L,
        is.finite(max_mb),
        max_mb > 0
    )

    size <- meta$config$simulation$size

    # Number of columns that fit within the
    # specified raw matrix memory budget.

    nmax <- floor(
        max_mb * 1e6 /
            (8 * as.double(size))
    )

    if (nmax < 1L) {

        stop(
            paste0(
                "Memory budget is insufficient ",
                "for one simulation column."
            )
        )
    }

    nmax <- min(
        nmax,
        length(cols)
    )

    indx <- ceiling(
        seq_along(cols) / nmax
    )

    res <- unname(
        split(cols, indx)
    )

    return(res)
}


# -----------------------------------------------------------------------------
# 5. Apply a function to individual simulation blocks
# -----------------------------------------------------------------------------

# FUN receives the validated block object.
#
# Only the returned objects are collected.
# For memory-efficient processing, FUN should return
# small summaries rather than complete block matrices.

apply_simulation_blocks <- function(
    meta,
    FUN,
    ...,
    blocks = meta$blocks$block
) {

    stopifnot(
        is.function(FUN),
        is.numeric(blocks),
        length(blocks) >= 1L,
        all(is.finite(blocks)),
        all(blocks == floor(blocks)),
        all(blocks %in% meta$blocks$block),
        !anyDuplicated(blocks)
    )

    res <- vector(
        "list",
        length(blocks)
    )

    names(res) <- as.character(blocks)

    for (i in seq_along(blocks)) {

        objt <- read_block(
            meta = meta,
            block = blocks[i]
        )

        res[[i]] <- FUN(
            objt,
            ...
        )

        rm(objt)
    }

    return(res)
}
