# Verification of critical value calculations.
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
source("code/R/simulation_utils.R")
source("code/R/cv_simulation.R")
source("code/R/simulation_results.R")
source("code/R/critical_values.R")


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
# 2. Test empirical quantile calculations
# -----------------------------------------------------------------------------

set.seed(42L)

probs <- critical_value_probs()

for (size in c(100L, 500L, 5000L, 100000L)) {

    smpl <- rnorm(size)

    ref <- sort(smpl)[
        floor(size * probs)
    ]

    names(ref) <- names(probs)

    res <- simulation_quantiles(
        smpl = smpl
    )

    stopifnot(
        identical(res, ref)
    )
}

# Test noninteger order statistic indices.

smpl <- rnorm(137L)

ref <- sort(smpl)[
    floor(length(smpl) * probs)
]

names(ref) <- names(probs)

stopifnot(
    identical(
        simulation_quantiles(smpl),
        ref
    )
)

# Test repeated observations.

smpl <- sample(
    -5:5,
    size = 1000L,
    replace = TRUE
)

ref <- sort(smpl)[
    floor(length(smpl) * probs)
]

names(ref) <- names(probs)

stopifnot(
    identical(
        simulation_quantiles(smpl),
        ref
    )
)

# Test coinciding order statistic indices.

smpl <- rnorm(100L)

pval <- c(
    0.011,
    0.012,
    0.019,
    0.05
)

stopifnot(
    identical(
        simulation_quantiles(
            smpl = smpl,
            probs = pval
        ),
        sort(smpl)[
            floor(length(smpl) * pval)
        ]
    )
)

cat("Empirical quantile tests passed.\n")


# -----------------------------------------------------------------------------
# 3. Test the strict rejection convention
# -----------------------------------------------------------------------------

for (size in c(100L, 5000L, 100000L)) {

    smpl <- sample(
        seq_len(size)
    )

    qnts <- simulation_quantiles(
        smpl = smpl
    )

    res <- vapply(
        qnts,
        function(qval) {

            sum(smpl < qval)
        },
        integer(1L)
    )

    ref <- floor(size * probs) - 1

    stopifnot(
        all(res == ref)
    )
}

# With ties, the number of strict rejections
# cannot exceed the order statistic index minus one.

smpl <- sample(
    -5:5,
    size = 5000L,
    replace = TRUE
)

qnts <- simulation_quantiles(
    smpl = smpl
)

res <- vapply(
    qnts,
    function(qval) {

        sum(smpl < qval)
    },
    integer(1L)
)

stopifnot(
    all(res <= floor(length(smpl) * probs) - 1)
)

cat("Strict rejection convention tests passed.\n")


# -----------------------------------------------------------------------------
# 4. Test critical value column selection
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

indx <- critical_value_columns(meta_cv)

stopifnot(
    identical(
        indx,
        seq_len(nrow(meta_cv$grid))
    ),
    length(indx) == 9036L
)

indx <- critical_value_columns(meta_lap)

stopifnot(
    identical(
        indx,
        which(
            meta_lap$grid$rho2 == 0 &
                meta_lap$grid$cval == 0
        )
    ),
    length(indx) == 144L
)

indx <- critical_value_columns(meta_fsp)

stopifnot(
    identical(
        indx,
        which(meta_fsp$grid$cval == 0)
    ),
    length(indx) == 1152L
)

check_error(
    critical_value_columns(meta_enr),
    "ENR critical value selection"
)

cat("Critical value column selection tests passed.\n")


# -----------------------------------------------------------------------------
# 5. Generate reduced simulation results
# -----------------------------------------------------------------------------

conf <- cv_config

conf$simulation$size <- 137L

conf$simulation$lgth <- 100L

conf$design$xnum <- 0:2

conf$design$dnum <- 0:2

conf$design$krnl <- c("ba", "qs")

conf$design$bfrc <- c(
    0.02, 0.1, 0.5, 1
)

conf$computation$block_size <- 25L

conf$computation$output_dir <- tempfile(
    pattern = "critical_value_test_"
)

meta <- cv_simulation(
    conf = conf,
    compress = FALSE,
    verbose = FALSE
)

stopifnot(
    length(completed_blocks(meta)) == 6L,
    length(pending_blocks(meta)) == 0L
)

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
        c(137L, 162L)
    )
)

cat("Reference simulation generated.\n")


# -----------------------------------------------------------------------------
# 6. Test critical value calculations
# -----------------------------------------------------------------------------

# Calculate reference quantiles using a complete
# sort of each statistic column.

qref <- t(
    vapply(
        seq_len(ncol(ref)),
        function(j) {

            sort(ref[, j])[
                floor(nrow(ref) * probs)
            ]
        },
        numeric(length(probs))
    )
)

colnames(qref) <- names(probs)

# Calculate all critical values in one batch.

res <- calculate_critical_values(
    meta = meta,
    max_mb = 800,
    verbose = FALSE
)

stopifnot(
    validate_critical_values(
        objt = res,
        meta = meta
    ),
    identical(
        as.matrix(
            res[, names(probs), drop = FALSE]
        ),
        qref
    )
)

# Check the metadata grid.

stopifnot(
    identical(
        res[, names(meta$grid), drop = FALSE],
        meta$grid
    )
)

cat("Critical value calculation tests passed.\n")


# -----------------------------------------------------------------------------
# 7. Test invariance to extraction batch size
# -----------------------------------------------------------------------------

# Force extraction batches of at most ten columns.

max_mb <- 8 * nrow(ref) * 10 / 1e6

temp <- calculate_critical_values(
    meta = meta,
    max_mb = max_mb,
    verbose = FALSE
)

stopifnot(
    identical(temp, res)
)

# Force extraction batches of at most one column.

max_mb <- 8 * nrow(ref) / 1e6

temp <- calculate_critical_values(
    meta = meta,
    max_mb = max_mb,
    verbose = FALSE
)

stopifnot(
    identical(temp, res)
)

cat("Critical value batching tests passed.\n")


# -----------------------------------------------------------------------------
# 8. Test calibration rejection frequencies
# -----------------------------------------------------------------------------

for (j in seq_len(ncol(ref))) {

    qnts <- unlist(
        res[j, names(probs), drop = FALSE],
        use.names = FALSE
    )

    cnts <- vapply(
        qnts,
        function(qval) {

            sum(ref[, j] < qval)
        },
        integer(1L)
    )

    stopifnot(
        all(
            cnts ==
                floor(nrow(ref) * probs) - 1
        )
    )
}

cat("Calibration rejection frequency tests passed.\n")


# -----------------------------------------------------------------------------
# 9. Test critical value validation
# -----------------------------------------------------------------------------

# Incorrect metadata.

temp <- res

temp$xnum[1L] <- 99L

check_error(
    validate_critical_values(
        objt = temp,
        meta = meta
    ),
    "Incorrect critical value metadata"
)

# Incorrect row ordering.

temp <- res[
    rev(seq_len(nrow(res))), ,
    drop = FALSE
]

rownames(temp) <- NULL

check_error(
    validate_critical_values(
        objt = temp,
        meta = meta
    ),
    "Incorrect critical value row ordering"
)

# Nonfinite critical value.

temp <- res

temp$cv_05[1L] <- NA_real_

check_error(
    validate_critical_values(
        objt = temp,
        meta = meta
    ),
    "Nonfinite critical value"
)

# Incorrect quantile ordering.

temp <- res

temp$cv_01[1L] <- temp$cv_10[1L] + 1

check_error(
    validate_critical_values(
        objt = temp,
        meta = meta
    ),
    "Incorrect quantile ordering"
)

# Missing critical value column.

temp <- res

temp$cv_05 <- NULL

check_error(
    validate_critical_values(
        objt = temp,
        meta = meta
    ),
    "Missing critical value column"
)

cat("Critical value validation tests passed.\n")


# -----------------------------------------------------------------------------
# 10. Test critical value storage
# -----------------------------------------------------------------------------

odir <- tempfile(
    pattern = "critical_value_storage_"
)

file <- save_critical_values(
    objt = res,
    meta = meta,
    output_dir = odir
)

stopifnot(
    file.exists(file)
)

temp <- load_critical_values(
    meta = meta,
    output_dir = odir
)

stopifnot(
    identical(temp, res)
)

# Check the stored statistical convention.

objt <- readRDS(file)

stopifnot(
    identical(
        objt$quantile$method,
        "floor_order_statistic"
    ),
    identical(
        objt$quantile$probs,
        probs
    ),
    identical(
        objt$quantile$rejection,
        "strict"
    )
)

# Existing files must not be overwritten.

check_error(
    save_critical_values(
        objt = res,
        meta = meta,
        output_dir = odir
    ),
    "Critical value overwrite protection"
)

# Check compatibility with relocated simulation
# results.

temp <- meta

temp$config$computation$output_dir <- tempfile()

stopifnot(
    identical(
        load_critical_values(
            meta = temp,
            output_dir = odir
        ),
        res
    )
)

# Reject incompatible source metadata.

temp <- meta

temp$config$simulation$seed <-
    temp$config$simulation$seed + 1L

check_error(
    load_critical_values(
        meta = temp,
        output_dir = odir
    ),
    "Incompatible source simulation"
)

cat("Critical value storage tests passed.\n")


# -----------------------------------------------------------------------------
# 11. Test invalid inputs
# -----------------------------------------------------------------------------

check_error(
    simulation_quantiles(
        smpl = rnorm(50L)
    ),
    "Insufficient sample size"
)

check_error(
    simulation_quantiles(
        smpl = c(rnorm(100L), NA_real_)
    ),
    "Missing observation"
)

check_error(
    simulation_quantiles(
        smpl = c(rnorm(100L), Inf)
    ),
    "Nonfinite observation"
)

check_error(
    simulation_quantiles(
        smpl = rnorm(100L),
        probs = 0
    ),
    "Zero quantile probability"
)

check_error(
    simulation_quantiles(
        smpl = rnorm(100L),
        probs = 1
    ),
    "Unit quantile probability"
)

check_error(
    calculate_critical_values(
        meta = meta,
        max_mb = 0
    ),
    "Invalid memory budget"
)

check_error(
    load_critical_values(
        meta = meta,
        output_dir = tempfile()
    ),
    "Missing critical value file"
)

cat("Invalid input tests passed.\n")


# -----------------------------------------------------------------------------
# 12. Clean up
# -----------------------------------------------------------------------------

unlink(
    c(
        conf$computation$output_dir,
        odir
    ),
    recursive = TRUE
)

cat("\nAll critical value tests passed.\n")
