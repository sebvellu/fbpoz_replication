# Verification of the comparison simulation and quick test of the
# designs with sample size 200.
#
# Run from the repository root. No simulation output is required and
# nothing is written outside a temporary directory. If the FSP simulation
# with sample size 500 is available in output/rds/fsp, the comparison is
# additionally checked against its first stored block.


source("code/config/enr_fsp_T200_config.R")
source("code/config/cmp_config.R")

source("code/R/kernel_matrix.R")
source("code/R/long_run_variance.R")
source("code/R/po_statistics.R")
source("code/R/comparison_statistics.R")
source("code/R/asymptotic_dgp.R")
source("code/R/finite_sample_dgp.R")
source("code/R/simulation_utils.R")
source("code/R/finite_sample_simulation.R")
source("code/R/simulation_results.R")
source("code/R/critical_values.R")
source("code/R/rejection_frequencies.R")


# -----------------------------------------------------------------------------
# 1. Reference implementation
# -----------------------------------------------------------------------------

# Direct implementation of the formulas, without FFT, QR updates or lrvar.

reference_bandwidth <- function(e, band) {

    n <- length(e)

    if (band == "and") {
        r <- sum(e[-1L] * e[-n]) / sum(e[-n]^2)
        a <- 4 * r^2 / ((1 - r)^2 * (1 + r)^2)
        return(1.1447 * (a * n)^(1 / 3))
    }

    m <- floor(4 * (n / 100)^(2 / 9))
    g <- vapply(0:m, function(j) sum(e[(1 + j):n] * e[1:(n - j)]) / n, 0)
    s1 <- 2 * sum(seq_len(m) * g[-1L])
    s0 <- g[1L] + 2 * sum(g[-1L])

    1.1447 * ((s1 / s0)^2)^(1 / 3) * n^(1 / 3)
}

# Z_t written as the DF t-statistic with a correction term. If mod is TRUE,
# the bias-corrected coefficient of Z_t^m enters the residuals.

reference_zts <- function(u, bwdh, mod = FALSE) {

    n <- length(u)
    y <- u[-1L]
    x <- u[-n]
    a <- sum(x * y) / sum(x^2)
    e <- y - a * x
    s <- sum(e^2) / n

    if (is.character(bwdh)) bwdh <- reference_bandwidth(e, bwdh)
    if (mod) e <- y - (a + n * s / (2 * sum(x^2))) * x

    l <- sum(e^2) / n

    for (j in seq_len(n - 2L)) {
        if (j < bwdh) {
            l <- l + 2 * (1 - j / bwdh) *
                sum(e[(1 + j):(n - 1L)] * e[1:(n - 1L - j)]) / n
        }
    }

    (a - 1) * sqrt(sum(x^2)) / sqrt(l) -
        (l - s) / 2 / sqrt(l * sum(x^2) / n^2)
}

# ADF t-statistic based on separate calls of lm().

reference_adf <- function(u, kmax) {

    n <- length(u)

    regression <- function(k, first) {
        t <- first:n
        X <- cbind(u[t - 1L])
        for (j in seq_len(k)) X <- cbind(X, u[t - j] - u[t - j - 1L])
        list(fit = lm((u[t] - u[t - 1L]) ~ X - 1), x = X[, 1L])
    }

    maic <- vapply(0:kmax, function(k) {
        r <- regression(k, kmax + 2L)
        s <- mean(residuals(r$fit)^2)
        tau <- coef(r$fit)[[1L]]^2 * sum(r$x^2) / s
        log(s) + 2 * (tau + k) / length(r$x)
    }, 0)

    k <- which.min(maic) - 1L

    c(summary(regression(k, k + 2L)$fit)$coefficients[1L, 3L], k)
}


# -----------------------------------------------------------------------------
# 2. Statistics for individual residual sequences
# -----------------------------------------------------------------------------

stopifnot(
    adf_max_lag(200) == 14L,
    adf_max_lag(500) == 17L
)

set.seed(1)

klag <- integer()

for (lgth in c(200L, 500L)) {

    wght <- kernel_matrix(lgth - 1L, 0.02 * lgth, "ba")$wght

    for (cval in c(0, 10, 100)) for (arcf in c(0, 0.4, -0.4)) for (i in 1:4) {

        objt <- finite_sample_innovations(lgth)
        wvls <- finite_sample_arma(finite_sample_errors(objt, 0.9), arcf, 0)
        rsds <- po_residuals(
            local_to_unity_response(wvls, cval),
            objt$xvls,
            deterministic_regressors(lgth, 2L)
        )

        kmax <- adf_max_lag(lgth)
        comp <- po_components(rsds)
        temp <- reference_adf(rsds, kmax)
        klag <- c(klag, temp[2L])

        stopifnot(
            all.equal(
                comparison_statistics(rsds, wght, "ba", kmax),
                c(
                    reference_zts(rsds, 0.02 * lgth),
                    reference_zts(rsds, 0.02 * lgth, mod = TRUE),
                    reference_zts(rsds, "nw"),
                    reference_zts(rsds, "and"),
                    temp[1L]
                ),
                tolerance = 1e-9
            ),
            adf_statistic(rsds, kmax)[["klag"]] == temp[2L],
            all.equal(
                data_dependent_zts(comp, "ba", "nw")[["bwdh"]],
                reference_bandwidth(comp$rsdo, "nw")
            ),
            all.equal(
                data_dependent_zts(comp, "ba", "and")[["bwdh"]],
                reference_bandwidth(comp$rsdo, "and")
            )
        )
    }
}

# The comparison of the lag selection is only informative if
# different lag lengths are selected.

stopifnot(length(unique(klag)) > 3L)

cat("Statistics agree with the reference implementation.\n")


# -----------------------------------------------------------------------------
# 3. Z_t and Z_t^m coincide with the FSP simulation
# -----------------------------------------------------------------------------

keys <- c("dnum", "psi", "arcf", "macf", "cval", "type", "stat", "krnl", "bfrc")

for (conf in list(cmp_config, cmp_T200_config)) {

    base <- if (conf$simulation$lgth == 500L) fsp_config else fsp_T200_config
    base$design[c("arcf", "macf", "cval")] <- list(c(0, 0.4), 0, c(0, 25))
    conf$design$cval <- c(0, 25)

    stopifnot(simulation_rng_count(conf) == simulation_rng_count(base))

    set.seed(42)
    cmp <- finite_sample_replication(prepare_finite_sample(conf), "cmp")$cmp

    set.seed(42)
    fsp <- finite_sample_replication(prepare_finite_sample(base), "fsp")$fsp

    grid <- simulation_grid(conf)
    keep <- grid$type %in% c("original", "modified")
    indx <- match(
        critical_value_keys(grid[keep, ], keys),
        critical_value_keys(simulation_grid(base), keys)
    )

    stopifnot(!anyNA(indx), identical(cmp[keep], fsp[indx]))
}

cat("Z_t and Z_t^m coincide with the FSP simulation.\n")


# -----------------------------------------------------------------------------
# 4. Comparison with the stored FSP simulation
# -----------------------------------------------------------------------------

if (file.exists(block_filename("output/rds/fsp", 1L))) {

    meta <- load_simulation_metadata("output/rds/fsp", complete = FALSE)
    objt <- read_block(meta, 1L)
    size <- 5L

    prep <- prepare_finite_sample(cmp_config)
    restore_rng_state(meta$rng$states[[1L]]$rng_start)
    cmp <- t(vapply(
        seq_len(size),
        function(i) finite_sample_replication(prep, "cmp")$cmp,
        numeric(prep$ntot)
    ))

    grid <- simulation_grid(cmp_config)
    keep <- grid$type %in% c("original", "modified")
    indx <- match(
        critical_value_keys(grid[keep, ], keys),
        critical_value_keys(meta$grid, keys)
    )

    stopifnot(
        !anyNA(indx),
        all.equal(
            cmp[, keep],
            objt$statistics[seq_len(size), indx],
            tolerance = 1e-10
        )
    )

    cat("Z_t and Z_t^m reproduce the stored FSP results.\n")

} else {

    cat("No stored FSP results with sample size 500, check skipped.\n")
}


# -----------------------------------------------------------------------------
# 5. Small simulation with interruption and aggregation
# -----------------------------------------------------------------------------

# Reduce the configuration to 100 replications in blocks of 50.

reduce <- function(conf, name) {
    conf$simulation$size <- 100L
    conf$design$cval <- if (name == "enr_T200") 0 else c(0, 50)
    conf$computation <- list(
        block_size = 50L,
        output_dir = file.path(root, name)
    )
    conf
}

root <- tempfile("fbpoz_")

conf <- list(
    cmp_T200 = reduce(cmp_T200_config, "cmp_T200"),
    enr_T200 = reduce(enr_T200_config, "enr_T200"),
    fsp_T200 = reduce(fsp_T200_config, "fsp_T200")
)

# A small design is sufficient for the existing engine.

for (name in c("enr_T200", "fsp_T200")) {
    conf[[name]]$design[c("arcf", "macf", "bfrc")] <- list(c(0, 0.4), 0, 0.02)
}

meta <- finite_sample_simulation(conf$cmp_T200, verbose = FALSE)
finite_sample_simulation_joint(conf$enr_T200, conf$fsp_T200, verbose = FALSE)

# Resuming recalculates a missing block identically.

file <- block_filename(conf$cmp_T200$computation$output_dir, 2L)
objt <- readRDS(file)
unlink(file)
finite_sample_simulation(conf$cmp_T200, verbose = FALSE)
stopifnot(identical(readRDS(file), objt))

# Conventional critical values apply to all tests except Z_t^m.

cvs <- data.frame(
    xnum = 2L,
    dnum = rep(1:2, each = 2L),
    rho2 = 0,
    cval = 0,
    type = rep(c("df", "modified"), 2L),
    stat = rep(c("zts", "ztsm"), 2L),
    krnl = rep(c(NA, "ba"), 2L),
    bfrc = rep(c(NA, 0.02), 2L),
    cv_01 = c(-14, -24, -13, -23),
    cv_025 = c(-13, -23, -12, -22),
    cv_05 = c(-12, -22, -11, -21),
    cv_10 = c(-11, -21, -10, -20)
)

qnts <- match_critical_values(meta, cvs, "asymptotic")

stopifnot(identical(
    unname(qnts[, "cv_05"]),
    ifelse(meta$grid$type == "modified", -23, -13) + meta$grid$dnum
))

adj <- calculate_critical_values(meta, verbose = FALSE)
freq <- calculate_rejection_frequencies(
    meta,
    cv = list(asymptotic = cvs, size_adjusted = adj),
    verbose = FALSE
)
null <- freq[freq$calibration == "size_adjusted" & freq$cval == 0, ]

stopifnot(
    nrow(freq) == 2L * nrow(meta$grid),
    all(null$rf_05 == 0.04),
    all(null$rf_10 == 0.09)
)

unlink(root, recursive = TRUE)

cat("\nAll comparison simulation checks passed.\n")
