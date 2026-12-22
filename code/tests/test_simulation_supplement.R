# Run from repository root after generating the simulation supplement.
source("code/R/simulation_figures.R")
source("code/R/supplementary_figures.R")
source("code/R/supplementary_tables.R")
source("code/R/simulation_utils.R")
source("code/R/simulation_results.R")
source("code/R/comparison_output.R")
kinds <- c("lap", "enr", "fsp", "adjusted")
sims <- c("lap", "enr", "fsp", "enr_T200", "fsp_T200")
metadata <- setNames(lapply(sims, function(k) load_simulation_metadata(file.path("output/rds", k), complete = FALSE)), sims)
metadata$adjusted <- metadata$fsp
metadata$adjusted_T200 <- metadata$fsp_T200
root <- "output/tables/simulation_supplement"
probs <- c("rf_01", "rf_025", "rf_05", "rf_10")
ids <- c(kinds, "enr_T200", "fsp_T200", "adjusted_T200")
sets <- setNames(lapply(ids, function(id)
    read.csv(file.path(root, paste0(supplementary_prefix(sub("_T200", "", id), metadata[[id]]$config$simulation$lgth), ".csv")))), ids)
stopifnot(identical(unname(vapply(sets, nrow, integer(1))), c(11808L, 11200L, 36736L, 36736L, 11200L, 36736L, 36736L)))
# The designs with arcf = -macf != 0 duplicate the white noise design and are excluded.
for (k in setdiff(ids, "lap")) stopifnot(!any(sets[[k]]$arcf != 0 & sets[[k]]$arcf == -sets[[k]]$macf),
    nrow(unique(sets[[k]][, c("arcf", "macf")])) == 7L)
stems <- character()
for (id in ids) {
    k <- sub("_T200", "", id)
    d <- sets[[id]]
    size <- metadata[[id]]$config$simulation$size
    lgth <- metadata[[id]]$config$simulation$lgth
    stopifnot(lgth == switch(id, lap = 1000L, enr = , fsp = , adjusted = 500L, 200L))
    a <- as.matrix(d[, probs])
    stopifnot(all(is.finite(a)), all(a >= 0 & a <= 1),
        all(abs(a * size - round(a * size)) < 1e-8),
        all(a[, -1] >= a[, -4]), !anyDuplicated(d[, setdiff(names(d), c(probs, "column", "scenario", "statistic"))]))
    g <- supplementary_groups(d, k)
    stems <- c(stems, vapply(seq_len(nrow(g)), function(i) supplementary_stem(k, g[i, , drop = FALSE], lgth), character(1L)))
    for (i in seq_len(nrow(g))) {
        z <- supplementary_subset(d, g[i, , drop = FALSE])
        for (kernel in c("ba", "qs")) for (stat in c("zcf", "zts")) {
            p <- supplementary_panel(z, k, stat, kernel)
            stopifnot(nrow(p$y) == length(p$x), ncol(p$y) == switch(k, lap = 5L, enr = 2L, 8L), all(is.finite(p$y)))
        }
        f <- tempfile(fileext = ".tex")
        nr <- supplementary_table(z, k, f, lgth, figure_label = "fig:test")
        stopifnot(nr == switch(k, lap = 90L, enr = 32L, 160L), file.info(f)$size > 0)
        txt <- readLines(f)
        stopifnot(sum(grepl("\\caption{", txt, fixed = TRUE)) == 2L,
            sum(grepl("\\label{", txt, fixed = TRUE)) == 2L,
            !any(grepl("Original|Modified|regressor MA", txt)))
        stopifnot(sum(grepl("\\ref{fig:test}", txt, fixed = TRUE)) == 2L)
        selected <- z$bfrc %in% c(0.02, 0.1, 0.5, 1) & z$type == "modified"
        if (k != "enr") selected <- selected & z$cval %in% c(0, 10, 25, 50, 100)
        j <- which(selected)[1L]
        stopifnot(!is.na(j), inherits(try(supplementary_table(z[-j, , drop = FALSE], k, f, lgth), silent = TRUE), "try-error"))
        unlink(f)
    }
}
keys <- c("xnum", "dnum", "psi", "arcf", "macf", "macv", "cval", "type", "stat", "krnl", "bfrc")
same <- function(a, n) stopifnot(nrow(a) == n, all(as.matrix(a[, paste0(probs, ".x")]) == as.matrix(a[, paste0(probs, ".y")])))
same(merge(subset(sets$fsp, cval == 0), sets$enr, by = keys), 896L)
same(merge(subset(sets$fsp_T200, cval == 0), sets$enr_T200, by = keys), 896L)
# The comparison uses the same random numbers as the finite sample power
# simulation and reproduces the results for Z_t and Z_t^m.
cmp <- lapply(c(500L, 200L), function(lgth) read.csv(file.path(root, paste0("fsp_by_method_T", lgth, ".csv"))))
for (i in 1:2) for (k in c("fsp", "adjusted"))
    same(merge(cmp[[i]], sets[[paste0(k, c("", "_T200")[i])]], by = c(keys, "calibration")), 656L)
for (d in list(subset(sets$lap, cval == 0 & rho2 == 0), subset(sets$adjusted, cval == 0), subset(sets$adjusted_T200, cval == 0),
               subset(cmp[[1L]], cval == 0 & calibration == "size_adjusted"), subset(cmp[[2L]], cval == 0 & calibration == "size_adjusted")))
    stopifnot(all(sweep(as.matrix(d[, probs]), 2, c(.0098, .0248, .0498, .0998), "-") == 0))
# At c = 0 and rho2 > 0 the statistics coincide with those at rho2 = 0 up to
# floating-point rounding, so each frequency is (floor(Rp) - 1) / R or floor(Rp) / R.
d <- as.matrix(subset(sets$lap, cval == 0 & rho2 > 0)[, probs])
stopifnot(all(sweep(d, 2, c(.0098, .0248, .0498, .0998), "-") == 0 | sweep(d, 2, c(.01, .025, .05, .1), "-") == 0))
m <- read.csv(file.path(root, "manifest.csv"))
for (lgth in c(500L, 200L)) for (dnum in 1:2) for (psi in c(0, 0.9))
    stems <- c(stems, comparison_stem(lgth, psi, dnum, prefix = "fsp_adj"))
stopifnot(file.exists(file.path(root, paste0("enr_by_method_T", c(500, 200), "_ma0_n2.tex"))))
stopifnot(identical(m$id, stems), all(c("lap_n2_rho0618_d2", "enr_T500_arneg04_ma0_psi09_n2_d1",
    "fsp_asy_T500_ar0_ma04_psi0_n2_d2", "fsp_adj_T500_ar04_ma04_psi09_n2_d2", "fsp_adj_T200_ar04_ma04_psi09_n2_d2",
    "fsp_adj_by_method_T200_ma0_psi09_n2_d1") %in% stems))
stopifnot(nrow(m) == 192L, !anyDuplicated(m$id), all(file.exists(c(m$figure, m$table))))
stopifnot(all(m$selected_rows == c(lap = 90L, enr = 32L, fsp = 160L, adjusted = 160L, comparison = 40L)[m$kind]))
cat("Simulation supplement checks passed.\n")
