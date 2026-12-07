# Benchmark RDS storage for simulation output matrices.
#
# Run from the repository root.


# -----------------------------------------------------------------------------
# 1. Benchmark settings
# -----------------------------------------------------------------------------

set.seed(42)

# Approximate dimensions of a CV simulation block.

nrws <- 1000L

ncls <- 9036L

nrep <- 3L

# Compression methods.

meth <- list(
    none = FALSE,
    gzip = "gzip",
    bzip2 = "bzip2",
    xz = "xz"
)

# Temporary benchmark directory.

odir <- tempfile(
    pattern = "rds_benchmark_"
)

dir.create(odir)


# -----------------------------------------------------------------------------
# 2. Generate numerical benchmark data
# -----------------------------------------------------------------------------

# Generate a dense numerical matrix resembling the
# dimensions of a CV simulation block.

res <- matrix(
    rnorm(
        as.double(nrws) * ncls
    ),
    nrow = nrws,
    ncol = ncls
)

raw_size <- as.double(nrws) * ncls * 8

cat("Uncompressed numerical matrix size (MB):\n")

print(raw_size / 1e6)


# -----------------------------------------------------------------------------
# 3. Benchmark writing and reading
# -----------------------------------------------------------------------------

time_write <- matrix(
    NA_real_,
    nrow = nrep,
    ncol = length(meth),
    dimnames = list(
        NULL,
        names(meth)
    )
)

time_read <- time_write

file_size <- time_write

for (r in seq_len(nrep)) {

    # Rotate execution order.

    ordr <- (
        seq_along(meth) + r - 2L
    ) %% length(meth) + 1L

    for (j in ordr) {

        name <- names(meth)[j]

        file <- file.path(
            odir,
            paste0(name, ".rds")
        )

        cat(
            "Repetition:", r,
            "Method:", name,
            "\n"
        )

        invisible(gc())

        time_write[r, j] <- unname(
            system.time({

                saveRDS(
                    object = res,
                    file = file,
                    compress = meth[[j]]
                )

            })["elapsed"]
        )

        file_size[r, j] <- file.info(file)$size

        invisible(gc())

        time_read[r, j] <- unname(
            system.time({

                temp <- readRDS(file)

            })["elapsed"]
        )

        # Compression must be lossless.

        stopifnot(
            identical(
                temp,
                res
            )
        )

        rm(temp)

        unlink(file)
    }
}


# -----------------------------------------------------------------------------
# 4. Summarize benchmark results
# -----------------------------------------------------------------------------

summ <- data.frame(

    method = names(meth),

    write_seconds = apply(
        time_write,
        2L,
        median
    ),

    read_seconds = apply(
        time_read,
        2L,
        median
    ),

    file_size_mb = apply(
        file_size,
        2L,
        median
    ) / 1e6,

    compression_ratio = apply(
        file_size,
        2L,
        median
    ) / raw_size,

    row.names = NULL
)

summ$total_seconds <-
    summ$write_seconds +
    summ$read_seconds

cat("\n--- Individual writing times ---\n")

print(time_write)

cat("\n--- Individual reading times ---\n")

print(time_read)

cat("\n--- RDS storage benchmark ---\n")

print(
    summ,
    digits = 6L,
    row.names = FALSE
)


# -----------------------------------------------------------------------------
# 5. Extrapolate to the CV simulation
# -----------------------------------------------------------------------------

nblck <- 100L

cv_summ <- data.frame(

    method = summ$method,

    estimated_write_minutes =
        summ$write_seconds * nblck / 60,

    estimated_read_minutes =
        summ$read_seconds * nblck / 60,

    estimated_storage_gb =
        summ$file_size_mb * nblck / 1000
)

cat("\n--- Estimated CV storage requirements ---\n")

print(
    cv_summ,
    digits = 6L,
    row.names = FALSE
)


# -----------------------------------------------------------------------------
# 6. Clean up
# -----------------------------------------------------------------------------

unlink(
    odir,
    recursive = TRUE
)

cat("\nStorage benchmark completed successfully.\n")
