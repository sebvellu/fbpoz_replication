# LaTeX table of fixed-b asymptotic critical values for the paper.
#
# The critical values are read from the table fragments of the critical
# value supplement, so that the paper and the supplement cannot differ and
# the numerical simulation output is not required.


# -----------------------------------------------------------------------------
# 1. Read a table fragment
# -----------------------------------------------------------------------------

# Returns the critical values of one nominal significance level as a
# numeric vector, named by the bandwidth fractions.
#
# Arguments:
#   file: Table fragment written by generate_critical_value_tables().
#   level: Row label of the nominal significance level.

read_critical_value_fragment <- function(file, level = "5\\%") {

    rows <- readLines(file, warn = FALSE)

    entries <- function(label) {

        temp <- rows[startsWith(rows, paste0(label, " &"))]
        temp <- sub(" \\\\", "", temp, fixed = TRUE)

        unlist(lapply(
            strsplit(temp, " & ", fixed = TRUE),
            function(x) trimws(x[-1L])
        ))
    }

    bfrc <- entries("$b$")
    vals <- as.numeric(entries(level))

    stopifnot(
        length(bfrc) >= 1L,
        length(vals) == length(bfrc),
        !anyDuplicated(bfrc),
        all(is.finite(vals))
    )

    return(stats::setNames(vals, bfrc))
}


# -----------------------------------------------------------------------------
# 2. Collect the critical values of the paper
# -----------------------------------------------------------------------------

# Returns a matrix with one row for each combination of deterministic
# specification and number of integrated regressors and one column for
# each combination of kernel, bandwidth fraction and statistic.

paper_critical_values <- function(
    input_dir = "output/tables/critical_values",
    xnum = 1:4,
    dnum = 1:2,
    krnl = c("ba", "qs"),
    bfrc = c("0.02", "0.10"),
    stat = c("zcfm", "ztsm")
) {

    rows <- expand.grid(xnum = xnum, dnum = dnum)

    cols <- expand.grid(
        stat = stat, bfrc = bfrc, krnl = krnl,
        stringsAsFactors = FALSE
    )

    res <- matrix(
        NA_real_,
        nrow = nrow(rows),
        ncol = nrow(cols),
        dimnames = list(
            paste0("d", rows$dnum, "_x", rows$xnum),
            paste(cols$krnl, cols$bfrc, cols$stat, sep = "_")
        )
    )

    for (i in seq_len(nrow(rows))) {

        for (j in seq_len(nrow(cols))) {

            file <- file.path(input_dir, sprintf(
                "cv_fixb_%s_%s_d%d_x%d.tex",
                cols$stat[j], cols$krnl[j], rows$dnum[i], rows$xnum[i]
            ))

            res[i, j] <- read_critical_value_fragment(file)[[cols$bfrc[j]]]
        }
    }

    return(res)
}


# -----------------------------------------------------------------------------
# 3. Construct the LaTeX table
# -----------------------------------------------------------------------------

# Returns the tabular environment. Caption and label are set in the paper.

paper_critical_value_latex <- function(vals, digits = 2L) {

    stopifnot(
        identical(dim(vals), c(8L, 8L)),
        all(is.finite(vals))
    )

    body <- paste0(
        rep(1:4, 2L), " & ",
        apply(
            vals, 1L,
            function(x) paste0(
                "$", sprintf(paste0("%.", digits, "f"), x), "$",
                collapse = " & "
            )
        ),
        " \\\\"
    )

    return(c(
        "\\begin{tabular}{crrrrrrrr}",
        "\\toprule",
        paste0(
            " & \\multicolumn{4}{c}{Bartlett}",
            " & \\multicolumn{4}{c}{Quadratic spectral} \\\\"
        ),
        "\\cmidrule(lr){2-5}\\cmidrule(lr){6-9}",
        paste0(
            strrep(paste0(
                " & \\multicolumn{2}{c}{$b=0.02$}",
                " & \\multicolumn{2}{c}{$b=0.1$}"
            ), 2L),
            " \\\\"
        ),
        paste0(
            "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}",
            "\\cmidrule(lr){6-7}\\cmidrule(lr){8-9}"
        ),
        paste0(
            "$n$",
            strrep(paste0(
                " & \\multicolumn{1}{c}{$Z_{\\alpha}^{m}$}",
                " & \\multicolumn{1}{c}{$Z_{t}^{m}$}"
            ), 4L),
            " \\\\"
        ),
        "\\midrule",
        " & \\multicolumn{8}{c}{Intercept} \\\\",
        "\\cmidrule(lr){2-9}",
        body[1:4],
        "\\midrule",
        " & \\multicolumn{8}{c}{Intercept~+~linear trend} \\\\",
        "\\cmidrule(lr){2-9}",
        body[5:8],
        "\\bottomrule",
        "\\end{tabular}"
    ))
}
