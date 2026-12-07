# Verification of simulation RNG management, metadata,
# blockwise storage and checkpointing.
#
# Run from the repository root.


source("code/config/cv_config.R")
source("code/config/lap_config.R")
source("code/config/enr_config.R")
source("code/config/fsp_config.R")

source("code/R/asymptotic_dgp.R")
source("code/R/finite_sample_dgp.R")
source("code/R/kernel_matrix.R")
source("code/R/long_run_variance.R")
source("code/R/po_statistics.R")
source("code/R/simulation_utils.R")


# -----------------------------------------------------------------------------
# 1. Auxiliary functions
# -----------------------------------------------------------------------------

check_error <- function(expr, label) {

    res <- tryCatch(
        {
            force(expr)
            FALSE
        },
        error = function(e) TRUE
    )

    if (!res) {

        stop(
            paste0(label, ": expected an error."),
            call. = FALSE
        )
    }

    invisible(TRUE)
}


# Construct a reduced simulation configuration.

small_config <- function(conf) {

    conf$simulation$size <- 11L

    conf$simulation$lgth <- 50L

    conf$design$dnum <- 1:2

    conf$design$krnl <- c("ba", "qs")

    conf$design$bfrc <- c(0.1, 0.5)

    if (conf$simulation$name %in% c("cv", "lap")) {

        conf$design$xnum <- 1:2
    }

    if (conf$simulation$name %in% c("lap", "fsp")) {

        conf$design$cval <- c(0, 10)
    }

    conf$computation$block_size <- 3L

    conf$computation$output_dir <- tempfile(
        pattern = paste0(
            conf$simulation$name,
            "_test_"
        )
    )

    return(conf)
}


# Generate the Gaussian innovations associated with
# one Monte Carlo replication.

generate_innovations <- function(conf) {

    T <- conf$simulation$lgth

    n <- max(conf$design$xnum)

    if (conf$simulation$name %in% c("cv", "lap")) {

        objt <- asymptotic_innovations(
            lgth = T,
            xmax = n
        )

    } else {

        objt <- finite_sample_innovations(
            lgth = T,
            xnum = n,
            macv = conf$design$macv
        )
    }

    return(objt$init)
}


# -----------------------------------------------------------------------------
# 2. Prepare reduced configurations
# -----------------------------------------------------------------------------

conf <- lapply(
    list(
        cv = cv_config,
        lap = lap_config,
        enr = enr_config,
        fsp = fsp_config
    ),
    small_config
)


# -----------------------------------------------------------------------------
# 3. Test RNG preservation
# -----------------------------------------------------------------------------

RNGkind(
    kind = "Mersenne-Twister",
    normal.kind = "Inversion",
    sample.kind = "Rejection"
)

set.seed(123)

seed_before <- .Random.seed

kind_before <- RNGkind()

for (item in conf) {

    simulation_rng_states(item)

    stopifnot(
        identical(
            .Random.seed,
            seed_before
        ),
        identical(
            RNGkind(),
            kind_before
        )
    )
}

# Test preservation when a different RNG is active.

RNGkind(
    kind = "L'Ecuyer-CMRG",
    normal.kind = "Inversion",
    sample.kind = "Rejection"
)

set.seed(123)

seed_before <- .Random.seed

kind_before <- RNGkind()

simulation_rng_states(conf$cv)

stopifnot(
    identical(
        .Random.seed,
        seed_before
    ),
    identical(
        RNGkind(),
        kind_before
    )
)

# Test preservation when no RNG state exists.

rm(
    ".Random.seed",
    envir = .GlobalEnv
)

simulation_rng_states(conf$cv)

stopifnot(
    !exists(
        ".Random.seed",
        envir = .GlobalEnv,
        inherits = FALSE
    )
)

cat("RNG preservation tests passed.\n")


# -----------------------------------------------------------------------------
# 4. Test equivalence with sequential RNG generation
# -----------------------------------------------------------------------------

for (item in conf) {

    rngs <- simulation_rng_states(item)

    RNGkind(
        kind = "Mersenne-Twister",
        normal.kind = "Inversion",
        sample.kind = "Rejection"
    )

    set.seed(item$simulation$seed)

    for (j in seq_along(rngs)) {

        stopifnot(
            identical(
                .Random.seed,
                rngs[[j]]$rng_start
            )
        )

        indx <- seq(
            rngs[[j]]$first,
            rngs[[j]]$last
        )

        for (i in indx) {

            invisible(
                generate_innovations(item)
            )
        }

        stopifnot(
            identical(
                .Random.seed,
                rngs[[j]]$rng_end
            )
        )
    }
}

cat("Sequential RNG equivalence tests passed.\n")


# -----------------------------------------------------------------------------
# 5. Test block-size invariance
# -----------------------------------------------------------------------------

generate_blockwise <- function(conf) {

    rngs <- simulation_rng_states(conf)

    res <- vector(
        "list",
        conf$simulation$size
    )

    for (j in seq_along(rngs)) {

        restore_rng_state(
            rngs[[j]]$rng_start
        )

        indx <- seq(
            rngs[[j]]$first,
            rngs[[j]]$last
        )

        for (i in indx) {

            res[[i]] <- generate_innovations(conf)
        }

        stopifnot(
            identical(
                .Random.seed,
                rngs[[j]]$rng_end
            )
        )
    }

    return(res)
}


for (item in conf) {

    temp <- item

    temp$computation$block_size <- 1L

    ref <- generate_blockwise(temp)

    for (bsiz in c(2L, 3L, 5L, 11L, 20L)) {

        temp$computation$block_size <- bsiz

        res <- generate_blockwise(temp)

        stopifnot(
            identical(res, ref)
        )
    }
}

cat("Block-size invariance tests passed.\n")


# -----------------------------------------------------------------------------
# 6. Test independent block execution
# -----------------------------------------------------------------------------

# Calculate blocks in reverse order and verify that
# the innovations are identical to sequential execution.

for (item in conf) {

    ref <- generate_blockwise(item)

    rngs <- simulation_rng_states(item)

    res <- vector(
        "list",
        item$simulation$size
    )

    for (j in rev(seq_along(rngs))) {

        restore_rng_state(
            rngs[[j]]$rng_start
        )

        indx <- seq(
            rngs[[j]]$first,
            rngs[[j]]$last
        )

        for (i in indx) {

            res[[i]] <- generate_innovations(item)
        }

        stopifnot(
            identical(
                .Random.seed,
                rngs[[j]]$rng_end
            )
        )
    }

    stopifnot(
        identical(res, ref)
    )
}

cat("Independent block execution tests passed.\n")


# -----------------------------------------------------------------------------
# 7. Test ENR and FSP RNG equivalence
# -----------------------------------------------------------------------------

enr <- conf$enr

fsp <- conf$fsp

# Deliberately use different block sizes.

enr$computation$block_size <- 2L

fsp$computation$block_size <- 5L

res_enr <- generate_blockwise(enr)

res_fsp <- generate_blockwise(fsp)

stopifnot(
    identical(
        res_enr,
        res_fsp
    )
)

cat("ENR and FSP RNG equivalence tests passed.\n")


# -----------------------------------------------------------------------------
# 8. Test metadata initialization
# -----------------------------------------------------------------------------

for (item in conf) {

    meta <- initialize_simulation(item)

    file <- metadata_filename(
        item$computation$output_dir
    )

    stopifnot(
        file.exists(file),
        identical(
            meta,
            readRDS(file)
        ),
        identical(
            meta$config,
            item
        ),
        identical(
            meta$grid,
            simulation_grid(item)
        ),
        length(meta$rng$states) ==
            nrow(meta$blocks)
    )

    # Reinitialization must return the stored metadata.

    stopifnot(
        identical(
            initialize_simulation(item),
            meta
        )
    )

    # No blocks have been calculated yet.

    stopifnot(
        length(completed_blocks(meta)) == 0L,
        identical(
            pending_blocks(meta),
            meta$blocks$block
        )
    )
}

cat("Metadata initialization tests passed.\n")


# -----------------------------------------------------------------------------
# 9. Test block storage
# -----------------------------------------------------------------------------

# Construct artificial numerical output while advancing
# the RNG exactly as in the actual simulations.
#
# This tests the storage infrastructure independently
# of the PO statistic calculations.

calculate_test_block <- function(meta, block) {

    rngs <- meta$rng$states[[block]]

    restore_rng_state(
        rngs$rng_start
    )

    rng_start <- .Random.seed

    res <- initialize_block(
        size = meta$blocks$size[block],
        nsta = nrow(meta$grid)
    )

    for (i in seq_len(nrow(res))) {

        init <- generate_innovations(
            meta$config
        )

        # Deterministic artificial statistics.

        res[i, ] <- rep(
            sum(init),
            ncol(res)
        )
    }

    rng_end <- .Random.seed

    return(
        make_block(
            meta = meta,
            block = block,
            statistics = res,
            rng_start = rng_start,
            rng_end = rng_end
        )
    )
}


for (item in conf) {

    meta <- initialize_simulation(item)

    objt <- calculate_test_block(
        meta = meta,
        block = 1L
    )

    file <- save_block(
        objt = objt,
        meta = meta,
        compress = FALSE
    )

    stopifnot(
        file.exists(file),
        identical(
            read_block(meta, 1L),
            objt
        ),
        identical(
            completed_blocks(meta),
            1L
        )
    )

    # Existing blocks must not be overwritten.

    check_error(
        save_block(
            objt = objt,
            meta = meta
        ),
        "Attempt to overwrite completed block"
    )

    stopifnot(
        identical(
            read_block(meta, 1L),
            objt
        )
    )
}

cat("Block storage tests passed.\n")


# -----------------------------------------------------------------------------
# 10. Test checkpointing and resumption
# -----------------------------------------------------------------------------

for (item in conf) {

    # Block 1 has already been saved.

    meta <- initialize_simulation(item)

    stopifnot(
        identical(
            completed_blocks(meta),
            1L
        )
    )

    todo <- pending_blocks(meta)

    # Resume the simulation and calculate the
    # remaining blocks.

    for (j in todo) {

        objt <- calculate_test_block(
            meta = meta,
            block = j
        )

        save_block(
            objt = objt,
            meta = meta
        )
    }

    stopifnot(
        length(pending_blocks(meta)) == 0L,
        identical(
            completed_blocks(meta),
            meta$blocks$block
        )
    )

    # Combine the stored simulation results.

    res <- do.call(
        rbind,
        lapply(
            meta$blocks$block,
            function(j) {

                read_block(meta, j)$statistics
            }
        )
    )

    # Calculate the reference results using the
    # uninterrupted sequential RNG stream.

    RNGkind(
        kind = "Mersenne-Twister",
        normal.kind = "Inversion",
        sample.kind = "Rejection"
    )

    set.seed(item$simulation$seed)

    ref <- initialize_block(
        size = item$simulation$size,
        nsta = nrow(meta$grid)
    )

    for (i in seq_len(nrow(ref))) {

        init <- generate_innovations(item)

        ref[i, ] <- rep(
            sum(init),
            ncol(ref)
        )
    }

    stopifnot(
        identical(res, ref)
    )
}

cat("Checkpointing and resumption tests passed.\n")


# -----------------------------------------------------------------------------
# 11. Test invalid blocks
# -----------------------------------------------------------------------------

meta <- initialize_simulation(conf$cv)

objt <- read_block(meta, 1L)

# Incorrect simulation identifier.

temp <- objt
temp$simulation <- "lap"

check_error(
    validate_block(temp, meta, 1L),
    "Incorrect simulation identifier"
)

# Incorrect replication identifier.

temp <- objt
temp$first <- temp$first + 1L

check_error(
    validate_block(temp, meta, 1L),
    "Incorrect replication identifier"
)

# Incorrect initial RNG state.

temp <- objt
temp$rng_start <- temp$rng_end

check_error(
    validate_block(temp, meta, 1L),
    "Incorrect initial RNG state"
)

# Incorrect final RNG state.

temp <- objt
temp$rng_end <- temp$rng_start

check_error(
    validate_block(temp, meta, 1L),
    "Incorrect final RNG state"
)

# Incomplete simulation results.

temp <- objt
temp$statistics[1L, 1L] <- NA_real_

check_error(
    validate_block(temp, meta, 1L),
    "Incomplete simulation results"
)

# Nonfinite simulation results.

temp <- objt
temp$statistics[1L, 1L] <- Inf

check_error(
    validate_block(temp, meta, 1L),
    "Nonfinite simulation results"
)

# Incorrect number of replications.

temp <- objt
temp$statistics <- temp$statistics[
    -1L, , drop = FALSE
]

check_error(
    validate_block(temp, meta, 1L),
    "Incorrect number of replications"
)

# Incorrect number of statistic configurations.

temp <- objt
temp$statistics <- temp$statistics[
    , -1L, drop = FALSE
]

check_error(
    validate_block(temp, meta, 1L),
    "Incorrect number of statistic configurations"
)

# Invalid block identifier.

check_error(
    read_block(meta, 0L),
    "Invalid block identifier"
)

cat("Invalid block tests passed.\n")


# -----------------------------------------------------------------------------
# 12. Test incompatible configurations
# -----------------------------------------------------------------------------

# Different statistical design.

temp <- conf$cv
temp$simulation$seed <- 43L

check_error(
    initialize_simulation(temp),
    "Incompatible simulation seed"
)

# Different replication partition.

temp <- conf$cv
temp$computation$block_size <- 2L

check_error(
    initialize_simulation(temp),
    "Incompatible replication partition"
)

# Different kernel specification.

temp <- conf$cv
temp$design$krnl <- "ba"

check_error(
    initialize_simulation(temp),
    "Incompatible kernel specification"
)

cat("Configuration compatibility tests passed.\n")


# -----------------------------------------------------------------------------
# 13. Test missing and corrupted output files
# -----------------------------------------------------------------------------

temp <- conf$cv

temp$computation$output_dir <- tempfile(
    pattern = "storage_test_"
)

meta <- initialize_simulation(temp)

# Reading a nonexistent block must fail.

check_error(
    read_block(meta, 1L),
    "Missing simulation block"
)

# Create an invalid RDS file.

file <- block_filename(
    temp$computation$output_dir,
    1L
)

writeLines(
    "Invalid RDS file.",
    con = file
)

check_error(
    read_block(meta, 1L),
    "Corrupted simulation block"
)

check_error(
    completed_blocks(meta),
    "Corrupted completed simulation block"
)

# Remove the metadata but retain the block file.

unlink(
    metadata_filename(
        temp$computation$output_dir
    )
)

check_error(
    initialize_simulation(temp),
    "Simulation blocks without metadata"
)

unlink(
    temp$computation$output_dir,
    recursive = TRUE
)

cat("Missing and corrupted output file tests passed.\n")


# -----------------------------------------------------------------------------
# 14. Clean up temporary simulation directories
# -----------------------------------------------------------------------------

for (item in conf) {

    unlink(
        item$computation$output_dir,
        recursive = TRUE
    )
}

cat("\nAll simulation storage tests passed.\n")
