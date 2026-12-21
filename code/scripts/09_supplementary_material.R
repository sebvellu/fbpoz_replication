# Generate the supplementary figures, table fragments, CSV files and manifest.
#
# Run from the repository root. Only the aggregated results are required.

source("code/R/simulation_utils.R")
source("code/R/simulation_results.R")
source("code/R/critical_values.R")
source("code/R/rejection_frequencies.R")
source("code/R/simulation_figures.R")

if (!nzchar(tools::find_gs_cmd())) stop("Ghostscript is required to embed the fonts in the figures. Install it (see README) or set R_GSCMD.")



meta_cv <- load_simulation_metadata(
    "output/rds/cv",
    complete = FALSE
)

meta_enr <- load_simulation_metadata(
    "output/rds/enr",
    complete = FALSE
)

cv_cv <- load_critical_values(
    meta = meta_cv
)

rf_enr <- load_rejection_frequencies(
    meta = meta_enr,
    cv = list(
        asymptotic = cv_cv
    )
)



meta_lap <- load_simulation_metadata(
    "output/rds/lap",
    complete = FALSE
)

cv_lap <- load_critical_values(
    meta = meta_lap
)

rf_lap <- load_rejection_frequencies(
    meta = meta_lap,
    cv = list(
        lap_null = cv_lap
    )
)



meta_fsp <- load_simulation_metadata(
    "output/rds/fsp",
    complete = FALSE
)

cv_fsp <- load_critical_values(
    meta = meta_fsp
)

rf_fsp <- load_rejection_frequencies(
    meta = meta_fsp,
    cv = list(
        asymptotic = cv_cv,
        size_adjusted = cv_fsp
    )
)



source("code/R/supplementary_figures.R")
source("code/R/supplementary_tables.R")

figdir <- "output/figures/supplementary"
tabdir <- "output/tables/supplementary"
for (d in c(figdir, tabdir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
# The designs with arcf = -macf != 0 reproduce the white noise design and
# are excluded (see distinct_arma_designs()).
sets <- list(lap = rf_lap, enr = distinct_arma_designs(rf_enr),
    fsp = distinct_arma_designs(rf_fsp[rf_fsp$calibration == "asymptotic", , drop = FALSE]),
    adjusted = distinct_arma_designs(rf_fsp[rf_fsp$calibration == "size_adjusted", , drop = FALSE]))
metadata <- list(lap = meta_lap, enr = meta_enr, fsp = meta_fsp, adjusted = meta_fsp)
headings <- c(lap = "Local asymptotic power", enr = "Empirical null rejection frequencies",
              fsp = "Finite-sample power", adjusted = "Size-adjusted finite-sample power")
expected <- c(lap = 16L, enr = 28L, fsp = 28L, adjusted = 28L)
expected_rows <- c(lap = 11808L, enr = 11200L, fsp = 36736L, adjusted = 36736L)
body <- character(); tables <- character(); manifest <- list()
for (kind in names(sets)) {
    freq <- sets[[kind]]
    lgth <- metadata[[kind]]$config$simulation$lgth
    stopifnot(nrow(freq) == expected_rows[[kind]], length(unique(freq$calibration)) == 1L)
    write.csv(freq, file.path(tabdir, paste0(kind, ".csv")), row.names = FALSE)
    groups <- supplementary_groups(freq, kind)
    stopifnot(nrow(groups) == expected[[kind]])
    body <- c(body, paste0("\\section{", headings[[kind]], "}"))
    tables <- c(tables, paste0("\\subsection{", headings[[kind]], "}"))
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
        stem <- sprintf("%s_%02d", kind, i)
        det <- if (group$dnum == 1L) "intercept" else "intercept~+~linear trend"
        desc <- if (kind == "lap") sprintf("%s, $n=%d$, $\\rho^2=%s$", det, group$xnum, format_rho2(group$rho2)) else
            sprintf("%s, $\\psi=%g$, $\\phi=%g$, $\\varphi=%g$", det, group$psi, group$arcf, group$macf)
        caption <- paste(headings[[kind]], desc, sep = ", ")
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
writeLines(c(body, "\\section{Numerical results}", tables), file.path(tabdir, "contents.tex"))
manifest <- do.call(rbind, manifest)
write.csv(manifest, file.path(tabdir, "manifest.csv"), row.names = FALSE)
# Embed the fonts (requires Ghostscript), so that phi and varphi render correctly in every viewer.
for (f in list.files("output/figures/supplementary", "\\.pdf$", full.names = TRUE)) grDevices::embedFonts(f, options = "-dPDFSETTINGS=/prepress")
cat(sprintf("Supplementary material generated: %d figures and %d table fragments.\n", length(unique(manifest$figure)), length(unique(manifest$table))))
