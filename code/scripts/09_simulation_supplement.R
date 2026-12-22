# Generate the figures, table fragments, CSV files and manifest
# of the simulation supplement.
#
# Run from the repository root. Only the aggregated results are required.

source("code/R/simulation_utils.R")
source("code/R/simulation_results.R")
source("code/R/critical_values.R")
source("code/R/rejection_frequencies.R")
source("code/R/simulation_figures.R")



source("code/R/supplementary_figures.R")
source("code/R/supplementary_tables.R")
source("code/R/comparison_output.R")


# -----------------------------------------------------------------------------
# 1. Load aggregated results
# -----------------------------------------------------------------------------

meta_cv <- load_simulation_metadata("output/rds/cv", complete = FALSE)
cv_cv <- load_critical_values(meta_cv)

# Load the metadata and rejection frequencies of one simulation. The results
# for sample size 200 are stored in the subdirectories T200.
load_results <- function(item) {
    subdir <- if (endsWith(item, "_T200")) "/T200" else ""
    meta <- load_simulation_metadata(file.path("output/rds", item), complete = FALSE)
    name <- meta$config$simulation$name
    cv <- if (name == "enr") list(asymptotic = cv_cv) else {
        own <- load_critical_values(meta, paste0("output/rds/critical_values", subdir))
        if (name == "lap") list(lap_null = own) else list(asymptotic = cv_cv, size_adjusted = own)
    }
    freq <- load_rejection_frequencies(meta, cv, paste0("output/rds/rejection_frequencies", subdir))
    list(freq = freq, lgth = meta$config$simulation$lgth)
}

items <- c("lap", "enr", "fsp", "cmp", "enr_T200", "fsp_T200", "cmp_T200")
res <- setNames(lapply(items, load_results), items)


# -----------------------------------------------------------------------------
# 2. Figures and tables of the individual designs
# -----------------------------------------------------------------------------

figdir <- "output/figures/simulation_supplement"
tabdir <- "output/tables/simulation_supplement"
for (d in c(figdir, tabdir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
# The designs with arcf = -macf != 0 reproduce the white noise design and
# are excluded (see distinct_arma_designs()).
sections <- list(list(kind = "lap", data = res$lap$freq, lgth = res$lap$lgth))
for (suffix in c("", "_T200")) {
    enr <- res[[paste0("enr", suffix)]]
    fsp <- res[[paste0("fsp", suffix)]]
    calibrated <- function(name) fsp$freq[fsp$freq$calibration == name, , drop = FALSE]
    sections <- c(sections, list(
        list(kind = "enr", data = distinct_arma_designs(enr$freq), lgth = enr$lgth),
        list(kind = "fsp", data = distinct_arma_designs(calibrated("asymptotic")), lgth = fsp$lgth),
        list(kind = "adjusted", data = distinct_arma_designs(calibrated("size_adjusted")), lgth = fsp$lgth)))
}
headings <- c(lap = "Local asymptotic power", enr = "Empirical null rejection frequencies",
              fsp = "Finite-sample power", adjusted = "Size-adjusted finite-sample power")
expected <- c(lap = 16L, enr = 28L, fsp = 28L, adjusted = 28L)
expected_rows <- c(lap = 11808L, enr = 11200L, fsp = 36736L, adjusted = 36736L)
body <- character(); tables <- character(); manifest <- list()
for (section in sections) {
    kind <- section$kind
    freq <- section$data
    lgth <- section$lgth
    title <- paste0(headings[[kind]], if (kind != "lap") paste0(", $T=", lgth, "$"))
    stopifnot(nrow(freq) == expected_rows[[kind]], length(unique(freq$calibration)) == 1L)
    write.csv(freq, file.path(tabdir, paste0(supplementary_prefix(kind, lgth), ".csv")), row.names = FALSE)
    groups <- supplementary_groups(freq, kind)
    stopifnot(nrow(groups) == expected[[kind]])
    body <- c(body, paste0("\\section{", title, "}"))
    tables <- c(tables, paste0("\\subsection{", title, "}"))
    covered <- 0L
    previous_q <- NA_integer_
    for (i in seq_len(nrow(groups))) {
        group <- groups[i, , drop = FALSE]
        if (is.na(previous_q) || previous_q != group$dnum) {
            heading <- if (group$dnum == 1L) "Intercept" else "Intercept and linear time trend"
            body <- c(body, paste0("\\subsection{", heading, "}"))
            tables <- c(tables, paste0("\\subsubsection{", heading, "}"))
            previous_q <- group$dnum
        }
        d <- supplementary_subset(freq, group)
        covered <- covered + nrow(d)
        stem <- supplementary_stem(kind, group, lgth)
        det <- if (group$dnum == 1L) "intercept" else "intercept~+~linear trend"
        desc <- if (kind == "lap") sprintf("%s, $n=%d$, $\\rho^2=%s$", det, group$xnum, format_rho2(group$rho2)) else
            sprintf("%s, $\\psi=%g$, $\\phi=%g$, $\\varphi=%g$", det, group$psi, group$arcf, group$macf)
        caption <- paste(title, desc, sep = ", ")
        f <- file.path(figdir, paste0(stem, ".pdf"))
        t <- file.path(tabdir, paste0(stem, ".tex"))
        supplementary_plot(d, kind, f, lgth)
        nr <- supplementary_table(d, kind, t, lgth, caption, paste0("tab:", stem), paste0("fig:", stem))
        stopifnot(file.info(f)$size > 0, file.info(t)$size > 0)
        body <- c(body, "\\begin{figure}[H]", "\\centering",
            paste0("\\includegraphics[width=0.94\\textwidth]{\\figdir/", stem, ".pdf}"),
            paste0("\\caption{", caption, ". See Tables~\\ref{tab:", stem, ":alpha} and~\\ref{tab:", stem, ":t}.}"),
            paste0("\\label{fig:", stem, "}"), "\\end{figure}", "\\clearpage")
        tables <- c(tables, paste0("\\input{\\tabledir/", stem, ".tex}"))
        manifest[[length(manifest)+1L]] <- data.frame(kind = kind, id = stem, rows = nrow(d), selected_rows = nr,
            figure = f, table = t, stringsAsFactors = FALSE)
    }
    stopifnot(covered == nrow(freq))
}


# -----------------------------------------------------------------------------
# 3. Comparison with data-dependent bandwidths and the ADF t-test
# -----------------------------------------------------------------------------

body <- c(body, "\\section{Comparison with data-dependent bandwidths and the ADF $t$-test}")
tables <- c(tables, "\\subsection{Comparison with data-dependent bandwidths and the ADF $t$-test}")
null <- character(); power <- character()
for (item in c("cmp", "cmp_T200")) {
    freq <- res[[item]]$freq
    lgth <- res[[item]]$lgth
    stopifnot(nrow(freq) == 3280L)
    write.csv(freq, file.path(tabdir, paste0("fsp_by_method_T", lgth, ".csv")), row.names = FALSE)
    stem <- paste0("enr_by_method_T", lgth, "_ma0_n2")
    comparison_null_table(freq, file.path(tabdir, paste0(stem, ".tex")), lgth,
        paste0("Empirical null rejection frequencies of the five tests, $T=", lgth, "$, $\\varphi=0$."), paste0("tab:", stem))
    null <- c(null, paste0("\\input{\\tabledir/", stem, ".tex}"))
    body <- c(body, paste0("\\subsection{Size-adjusted finite-sample power, $T=", lgth, "$}"))
    for (dnum in 1:2) for (psi in c(0, 0.9)) {
        stem <- comparison_stem(lgth, psi, dnum, prefix = "fsp_adj")
        caption <- sprintf("Size-adjusted finite-sample power of the five tests, $T=%d$, %s, $\\psi=%g$, $\\varphi=0$",
            lgth, if (dnum == 1L) "intercept" else "intercept~+~linear trend", psi)
        f <- file.path(figdir, paste0(stem, ".pdf"))
        t <- file.path(tabdir, paste0(stem, ".tex"))
        plot_comparison_figure(freq, f, lgth, psi, dnum)
        nr <- comparison_power_table(freq, t, lgth, psi, dnum,
            paste0(caption, ". See Figure~\\ref{fig:", stem, "}."), paste0("tab:", stem))
        stopifnot(file.info(f)$size > 0, file.info(t)$size > 0)
        body <- c(body, "\\begin{figure}[H]", "\\centering",
            paste0("\\includegraphics[width=0.94\\textwidth]{\\figdir/", stem, ".pdf}"),
            paste0("\\caption{", caption, ". See Table~\\ref{tab:", stem, "}.}"),
            paste0("\\label{fig:", stem, "}"), "\\end{figure}")
        power <- c(power, paste0("\\input{\\tabledir/", stem, ".tex}"))
        manifest[[length(manifest)+1L]] <- data.frame(kind = "comparison", id = stem,
            rows = sum(freq$calibration == "size_adjusted" & freq$dnum == dnum & freq$psi == psi), selected_rows = nr,
            figure = f, table = t, stringsAsFactors = FALSE)
    }
    body <- c(body, "\\clearpage")
}
# The null rejection frequencies are placed next to the figures.
body <- c(body, "\\subsection{Empirical null rejection frequencies}", null, "\\clearpage")
tables <- c(tables, power)
writeLines(c(body, "\\section{Numerical results}", tables), file.path(tabdir, "contents.tex"))
manifest <- do.call(rbind, manifest)
stopifnot(!anyDuplicated(manifest$id))
write.csv(manifest, file.path(tabdir, "manifest.csv"), row.names = FALSE)
cat(sprintf("Simulation supplement generated: %d figures and %d table fragments.\n", length(unique(manifest$figure)), length(unique(manifest$table)) + length(null)))
