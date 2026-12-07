# Verification of simulation result extraction
# and blockwise processing.
#
# Run from the repository root.


source("code/config/cv_config.R")

source("code/R/kernel_matrix.R")
source("code/R/long_run_variance.R")
source("code/R/po_statistics.R")
source("code/R/asymptotic_dgp.R")
source("code/R/simulation_utils.R")
source("code/R/cv_simulation.R")
source("code/R/simulation_results.R")


# -----------------------------------------------------------------------------
# 1. Auxiliary function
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


# -----------------------------------------------------------------------------
# 2. Generate reduced simulation results
# -----------------------------------------------------------------------------

conf <- cv_config

conf$simulation$size <- 11L

conf$simulation$lgth <- 100L

conf$design$xnum <- 0:2

conf$design$dnum <- 0:2

conf$design$krnl <- c("ba", "qs")

conf$design$bfrc <- c(
    0.02, 0.1, 0.5, 1
)

conf$computation$block_size <- 3L

conf$computation$output_dir <- tempfile(
    pattern = "results_test_"
)

meta <- cv_simulation(
    conf = conf,
    compress = FALSE,
    verbose = FALSE
)

stopifnot(
    length(completed_blocks(meta)) == 4L,
    length(pending_blocks(meta)) == 0L
)

# Collect the complete reduced simulation as
# an independent extraction reference.

ref <- do.call(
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

stopifnot(
    identical(
        dim(ref),
        c(11L, 162L)
    )
)

cat("Reference simulation generated.\n")


# -----------------------------------------------------------------------------
# 3. Test metadata loading
# -----------------------------------------------------------------------------

temp <- load_simulation_metadata(
    conf$computation$output_dir
)

stopifnot(
    identical(temp, meta)
)

# Metadata loading must not change the RNG state.

seed_before <- .Random.seed

temp <- load_simulation_metadata(
    conf$computation$output_dir
)

stopifnot(
    identical(
        .Random.seed,
        seed_before
    )
)

cat("Metadata loading tests passed.\n")


# -----------------------------------------------------------------------------
# 4. Test simulation column selection
# -----------------------------------------------------------------------------

grid <- meta$grid

indx <- select_simulation_columns(meta)

stopifnot(
    identical(
        indx,
        seq_len(nrow(grid))
    )
)

indx <- select_simulation_columns(
    meta = meta,
    xnum = 2,
    dnum = 1,
    type = "modified",
    stat = "zcfm",
    krnl = "ba"
)

jndx <- which(
    grid$xnum == 2 &
        grid$dnum == 1 &
        grid$type == "modified" &
        grid$stat == "zcfm" &
        grid$krnl == "ba"
)

stopifnot(
    identical(indx, jndx),
    length(indx) == 4L
)

# Multiple values within individual restrictions.

indx <- select_simulation_columns(
    meta = meta,
    xnum = c(1, 2),
    dnum = c(1, 2),
    krnl = c("ba", "qs"),
    bfrc = c(0.1, 0.5)
)

jndx <- which(
    grid$xnum %in% c(1, 2) &
        grid$dnum %in% c(1, 2) &
        grid$krnl %in% c("ba", "qs") &
        grid$bfrc %in% c(0.1, 0.5)
)

stopifnot(
    identical(indx, jndx)
)

# Select DF statistics using missing kernel and
# bandwidth labels.

indx <- select_simulation_columns(
    meta = meta,
    type = "df",
    krnl = NA_character_,
    bfrc = NA_real_
)

stopifnot(
    identical(
        indx,
        which(grid$type == "df")
    ),
    length(indx) == 18L
)

cat("Simulation column selection tests passed.\n")


# -----------------------------------------------------------------------------
# 5. Test result extraction
# -----------------------------------------------------------------------------

# Complete result matrix.

res <- extract_simulation_results(
    meta = meta,
    cols = seq_len(nrow(grid))
)

stopifnot(
    identical(res, ref)
)

# Single column.

res <- extract_simulation_results(
    meta = meta,
    cols = 5L
)

stopifnot(
    identical(
        res,
        ref[, 5L, drop = FALSE]
    ),
    identical(
        dim(res),
        c(11L, 1L)
    )
)

# Nonconsecutive columns.

indx <- c(
    1L, 5L, 17L, 30L, 101L
)

res <- extract_simulation_results(
    meta = meta,
    cols = indx
)

stopifnot(
    identical(
        res,
        ref[, indx, drop = FALSE]
    )
)

# Nonascending column ordering.

indx <- c(
    101L, 17L, 1L, 30L, 5L
)

res <- extract_simulation_results(
    meta = meta,
    cols = indx
)

stopifnot(
    identical(
        res,
        ref[, indx, drop = FALSE]
    )
)

cat("Simulation result extraction tests passed.\n")


# -----------------------------------------------------------------------------
# 6. Test column batching
# -----------------------------------------------------------------------------

indx <- rev(
    seq_len(nrow(grid))
)

# Set the raw memory budget to accommodate
# exactly ten columns.

max_mb <- 8 * nrow(ref) * 10 / 1e6

btch <- simulation_column_batches(
    meta = meta,
    cols = indx,
    max_mb = max_mb
)

stopifnot(
    identical(
        unlist(btch, use.names = FALSE),
        indx
    ),
    all(lengths(btch) <= 10L),
    length(btch) == 17L
)

# Extract all batches and reconstruct the
# corresponding reference matrix.

res <- do.call(
    cbind,
    lapply(
        btch,
        function(cols) {

            extract_simulation_results(
                meta = meta,
                cols = cols,
                max_mb = max_mb
            )
        }
    )
)

stopifnot(
    identical(
        res,
        ref[, indx, drop = FALSE]
    )
)

cat("Simulation column batching tests passed.\n")


# -----------------------------------------------------------------------------
# 7. Test blockwise processing
# -----------------------------------------------------------------------------

# Calculate column sums without collecting
# the complete result matrix.

indx <- c(
    1L, 5L, 17L, 30L, 101L
)

res <- apply_simulation_blocks(
    meta = meta,
    FUN = function(objt, cols) {

        colSums(
            objt$statistics[, cols, drop = FALSE]
        )
    },
    cols = indx
)

temp <- Reduce(
    "+",
    res
)

stopifnot(
    isTRUE(
        all.equal(
            temp,
            colSums(
                ref[, indx, drop = FALSE]
            ),
            tolerance = 1e-12
        )
    )
)

# Calculate rejection counts blockwise.

cval <- -10

res <- apply_simulation_blocks(
    meta = meta,
    FUN = function(objt, cols, cval) {

        colSums(
            objt$statistics[, cols, drop = FALSE] <
                cval
        )
    },
    cols = indx,
    cval = cval
)

stopifnot(
    identical(
        Reduce("+", res),
        colSums(
            ref[, indx, drop = FALSE] < cval
        )
    )
)

# Select individual blocks and preserve their
# requested ordering.

res <- apply_simulation_blocks(
    meta = meta,
    FUN = function(objt) {

        objt$block
    },
    blocks = c(4L, 2L)
)

stopifnot(
    identical(
        unname(unlist(res)),
        c(4L, 2L)
    )
)

cat("Blockwise processing tests passed.\n")


# -----------------------------------------------------------------------------
# 8. Test invalid inputs
# -----------------------------------------------------------------------------

check_error(
    select_simulation_columns(
        meta = meta,
        unknown = 1
    ),
    "Unknown grid variable"
)

check_error(
    select_simulation_columns(
        meta = meta,
        xnum = 99
    ),
    "Unknown grid value"
)

check_error(
    select_simulation_columns(
        meta = meta,
        type = "df",
        krnl = "ba"
    ),
    "Empty column selection"
)

check_error(
    extract_simulation_results(
        meta = meta,
        cols = 0L
    ),
    "Invalid column index"
)

check_error(
    extract_simulation_results(
        meta = meta,
        cols = c(1L, 1L)
    ),
    "Duplicate column indices"
)

check_error(
    extract_simulation_results(
        meta = meta,
        cols = seq_len(nrow(grid)),
        max_mb = 0.001
    ),
    "Extraction memory limit"
)

check_error(
    simulation_column_batches(
        meta = meta,
        cols = 1L,
        max_mb = 0.000001
    ),
    "Insufficient batching memory budget"
)

check_error(
    apply_simulation_blocks(
        meta = meta,
        FUN = identity,
        blocks = 99L
    ),
    "Invalid block index"
)

check_error(
    load_simulation_metadata(
        tempfile()
    ),
    "Missing metadata"
)

cat("Invalid input tests passed.\n")


# -----------------------------------------------------------------------------
# 9. Test relocated simulation results
# -----------------------------------------------------------------------------

odir <- tempfile(
    pattern = "results_relocated_"
)

dir.create(odir)

flst <- list.files(
    conf$computation$output_dir,
    full.names = TRUE
)

stopifnot(
    all(
        file.copy(
            from = flst,
            to = odir
        )
    )
)

temp <- load_simulation_metadata(
    output_dir = odir
)

stopifnot(
    identical(
        temp$config$computation$output_dir,
        odir
    ),
    identical(
        temp$grid,
        meta$grid
    )
)

res <- extract_simulation_results(
    meta = temp,
    cols = seq_len(nrow(grid))
)

stopifnot(
    identical(res, ref)
)

cat("Relocated simulation result tests passed.\n")


# -----------------------------------------------------------------------------
# 10. Test incomplete simulation results
# -----------------------------------------------------------------------------

unlink(
    block_filename(
        output_dir = odir,
        block = 4L
    )
)

check_error(
    load_simulation_metadata(
        output_dir = odir,
        complete = TRUE
    ),
    "Incomplete simulation"
)

temp <- load_simulation_metadata(
    output_dir = odir,
    complete = FALSE
)

stopifnot(
    identical(
        pending_blocks(
            meta = temp,
            validate = FALSE
        ),
        4L
    )
)

check_error(
    extract_simulation_results(
        meta = temp,
        cols = 1L
    ),
    "Extraction from incomplete simulation"
)

# Processing existing individual blocks
# remains possible.

res <- apply_simulation_blocks(
    meta = temp,
    FUN = function(objt) {

        objt$block
    },
    blocks = 1:3
)

stopifnot(
    identical(
        unname(unlist(res)),
        1:3
    )
)

cat("Incomplete simulation result tests passed.\n")


# -----------------------------------------------------------------------------
# 11. Clean up
# -----------------------------------------------------------------------------

unlink(
    c(
        conf$computation$output_dir,
        odir
    ),
    recursive = TRUE
)

cat("\nAll simulation result tests passed.\n")
