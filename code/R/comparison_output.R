# Figures and tables of the comparison simulation.
#
# The functions operate on aggregated rejection frequencies.


# -----------------------------------------------------------------------------
# 1. Tests and filenames
# -----------------------------------------------------------------------------

# Labels and line types, ordered as in simulation_stat_grid().

comparison_tests <- function() {

    data.frame(
        type = c("original", "modified", "nw", "and", "adf"),
        label = c("PO", "Fb", "PO-NW", "PO-AND", "ADF"),
        lty = c(1L, 1L, 2L, 4L, 5L),
        pch = c(NA, 1L, NA, NA, 2L),
        stringsAsFactors = FALSE
    )
}


# Filename stem. The prefix is "fsp" for the figures of the paper and
# "fsp_adj" for the simulation supplement.

comparison_stem <- function(lgth, psi, dnum, prefix = "fsp") {

    paste0(
        prefix, "_by_method_T", lgth,
        "_ma0_psi", filename_token(psi),
        "_n2_d", dnum
    )
}


# -----------------------------------------------------------------------------
# 2. Select the results of all five tests
# -----------------------------------------------------------------------------

# Returns a matrix with one row for each value of cval and
# one column for each test.

comparison_values <- function(
    freq, psi, arcf, dnum, calibration, cval, prob = "rf_05"
) {

    test <- comparison_tests()

    res <- vapply(
        test$type,
        function(type) rejection_frequency_curve(
            freq = freq[freq$cval %in% cval, , drop = FALSE],
            xvar = "cval",
            xvec = cval,
            prob = prob,
            calibration = calibration,
            psi = psi,
            arcf = arcf,
            dnum = dnum,
            type = type
        ),
        numeric(length(cval))
    )

    matrix(
        res,
        nrow = length(cval),
        dimnames = list(NULL, test$type)
    )
}


# -----------------------------------------------------------------------------
# 3. Figure of size-adjusted power
# -----------------------------------------------------------------------------

# Two panels, for AR(1) coefficients 0 and 0.4.

plot_comparison_figure <- function(
    freq, file, lgth, psi, dnum,
    width = 7, height = 2.7, lwd = 1.5, pcex = 0.5
) {

    test <- comparison_tests()
    cval <- sort(unique(freq$cval))
    alfa <- 1 - cval / lgth
    indx <- which(cval %% 10 == 0)

    dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)

    grDevices::pdf(
        file = file,
        width = width,
        height = height,
        family = "Helvetica",
        useDingbats = FALSE
    )

    on.exit(grDevices::dev.off(), add = TRUE)

    graphics::layout(
        mat = matrix(c(1, 2, 3, 3), nrow = 2L, byrow = TRUE),
        heights = c(1, 0.15)
    )

    graphics::par(
        mar = c(3.2, 2.8, 1.5, 1.0),
        mgp = c(1.9, 0.65, 0),
        xaxs = "i",
        yaxs = "i",
        las = 1,
        cex = 1,
        cex.main = 1,
        font.main = 1
    )

    for (arcf in c(0, 0.4)) {

        vals <- comparison_values(
            freq, psi, arcf, dnum, "size_adjusted", cval
        )

        graphics::plot(
            x = alfa,
            y = vals[, 1L],
            type = "n",
            xlim = range(alfa)[2:1],
            ylim = c(0, 1),
            xlab = expression(alpha),
            ylab = "",
            main = substitute(phi == a, list(a = arcf))
        )

        graphics::abline(h = 0.05, col = "gray60", lty = 3, lwd = 0.8)

        for (k in seq_len(nrow(test))) {

            graphics::lines(alfa, vals[, k], lty = test$lty[k], lwd = lwd)

            if (!is.na(test$pch[k])) {
                graphics::points(
                    alfa[indx], vals[indx, k],
                    pch = test$pch[k], cex = pcex, lwd = lwd
                )
            }
        }
    }

    graphics::par(mar = rep(0, 4L))
    graphics::plot.new()
    graphics::legend(
        "center",
        legend = test$label,
        lty = test$lty,
        pch = test$pch,
        lwd = lwd,
        pt.cex = pcex,
        ncol = nrow(test),
        text.width = 1.15 * max(graphics::strwidth(test$label, cex = 0.9)),
        bty = "n",
        cex = 0.9
    )

    invisible(file)
}


# -----------------------------------------------------------------------------
# 4. LaTeX tables
# -----------------------------------------------------------------------------

comparison_longtable <- function(keys, rows, caption, label, file) {

    end <- " \\\\"
    test <- comparison_tests()$label
    header <- paste0(paste(c(keys, test), collapse = " & "), end)
    ncol <- length(keys) + length(test)

    writeLines(
        c(
            "\\begingroup\\small",
            paste0("\\begin{longtable}{", strrep("r", ncol), "}"),
            paste0("\\caption{", caption, "}\\label{", label, "}", end),
            "\\toprule", header, "\\midrule", "\\endfirsthead",
            paste0(
                "\\multicolumn{", ncol,
                "}{c}{\\tablename~\\thetable{} (continued)}", end, "[2pt]"
            ),
            "\\toprule", header, "\\midrule", "\\endhead",
            "\\bottomrule", "\\endfoot",
            rows,
            "\\end{longtable}", "\\endgroup"
        ),
        file
    )

    invisible(length(rows))
}


comparison_row <- function(keys, vals) {

    paste0(paste(c(keys, sprintf("%.4f", vals)), collapse = " & "), " \\\\")
}


# Null rejection frequencies of all designs for one sample size.

comparison_null_table <- function(freq, file, lgth, caption, label) {

    grid <- expand.grid(
        arcf = c(0, 0.4),
        psi = c(0, 0.9),
        dnum = 1:2,
        prob = c("rf_01", "rf_025", "rf_05", "rf_10"),
        stringsAsFactors = FALSE
    )

    levels <- c(rf_01 = "1\\%", rf_025 = "2.5\\%", rf_05 = "5\\%", rf_10 = "10\\%")

    rows <- vapply(seq_len(nrow(grid)), function(i) {
        g <- grid[i, ]
        comparison_row(
            c(levels[[g$prob]], g$dnum, g$psi, g$arcf),
            comparison_values(
                freq, g$psi, g$arcf, g$dnum, "asymptotic", 0, g$prob
            )
        )
    }, "")

    comparison_longtable(
        c("Level", "$q$", "$\\psi$", "$\\phi$"),
        rows, caption, label, file
    )
}


# Size-adjusted power for selected alternatives.

comparison_power_table <- function(
    freq, file, lgth, psi, dnum, caption, label
) {

    grid <- expand.grid(
        cval = c(0, 10, 25, 50, 100),
        arcf = c(0, 0.4),
        prob = c("rf_01", "rf_025", "rf_05", "rf_10"),
        stringsAsFactors = FALSE
    )

    levels <- c(rf_01 = "1\\%", rf_025 = "2.5\\%", rf_05 = "5\\%", rf_10 = "10\\%")

    rows <- vapply(seq_len(nrow(grid)), function(i) {
        g <- grid[i, ]
        comparison_row(
            c(levels[[g$prob]], g$arcf, sprintf("%.3f", 1 - g$cval / lgth)),
            comparison_values(
                freq, psi, g$arcf, dnum, "size_adjusted", g$cval, g$prob
            )
        )
    }, "")

    comparison_longtable(
        c("Level", "$\\phi$", "$\\alpha$"),
        rows, caption, label, file
    )
}
