# LaTeX tables of fixed-b asymptotic critical values.
#
# Critical values are retrieved from the previously
# calculated CV dataset.
#
# Rounding is performed only for presentation.


# -----------------------------------------------------------------------------
# 1. Table labels
# -----------------------------------------------------------------------------

critical_value_probability_labels <- function() {

    probs <- critical_value_probs()

    return(
        paste0(
            unname(probs) * 100,
            "\\%"
        )
    )
}


critical_value_deterministic_label <- function(dnum) {

    stopifnot(
        length(dnum) == 1L,
        dnum %in% 0:2
    )

    return(
        switch(
            as.integer(dnum) + 1L,
            "No deterministic components",
            "Intercept only",
            "Intercept and linear trend"
        )
    )
}


# -----------------------------------------------------------------------------
# 2. Extract fixed-b critical values
# -----------------------------------------------------------------------------

fixed_b_critical_value_table <- function(
    cv,
    stat,
    krnl,
    dnum,
    xnum
) {

    stopifnot(
        is.data.frame(cv),
        length(stat) == 1L,
        stat %in% c("zcfm", "ztsm"),
        length(krnl) == 1L,
        length(dnum) == 1L,
        dnum %in% 0:2,
        length(xnum) == 1L,
        is.finite(xnum),
        xnum >= 0,
        xnum == floor(xnum)
    )

    indx <- which(
        cv$type == "modified" &
            cv$stat == stat &
            cv$krnl == krnl &
            cv$dnum == dnum &
            cv$xnum == xnum
    )

    if (length(indx) == 0L) {

        stop("No matching fixed-b critical values.")
    }

    temp <- cv[
        indx, ,
        drop = FALSE
    ]

    temp <- temp[
        order(temp$bfrc), ,
        drop = FALSE
    ]

    stopifnot(
        all(is.finite(temp$bfrc)),
        all(temp$bfrc > 0),
        all(temp$bfrc <= 1),
        !anyDuplicated(temp$bfrc)
    )

    res <- t(
        as.matrix(
            temp[
                ,
                names(critical_value_probs()),
                drop = FALSE
            ]
        )
    )

    stopifnot(
        is.numeric(res),
        all(is.finite(res))
    )

    rownames(res) <-
        critical_value_probability_labels()

    colnames(res) <- trimws(
        texutils::format_number(
            temp$bfrc,
            digits = 2L
        )
    )

    stopifnot(
        !anyDuplicated(colnames(res))
    )

    return(res)
}


# -----------------------------------------------------------------------------
# 3. Format numerical table entries
# -----------------------------------------------------------------------------

format_critical_value_table <- function(
    datb,
    digits = 4L
) {

    stopifnot(
        is.matrix(datb),
        is.numeric(datb),
        all(is.finite(datb)),
        is.numeric(digits),
        length(digits) == 1L,
        is.finite(digits),
        digits >= 0,
        digits == floor(digits)
    )

    res <- texutils::format_number(
        datb,
        digits = digits
    )

    res <- matrix(
        trimws(res),
        nrow = nrow(datb),
        ncol = ncol(datb),
        dimnames = dimnames(datb)
    )

    return(res)
}


# -----------------------------------------------------------------------------
# 4. Split tables into column groups
# -----------------------------------------------------------------------------

split_critical_value_table <- function(
    datb,
    ncols = 10L
) {

    stopifnot(
        is.matrix(datb),
        ncol(datb) >= 1L,
        is.numeric(ncols),
        length(ncols) == 1L,
        is.finite(ncols),
        ncols >= 1,
        ncols == floor(ncols)
    )

    indx <- split(
        seq_len(ncol(datb)),
        ceiling(
            seq_len(ncol(datb)) / ncols
        )
    )

    res <- lapply(
        indx,
        function(j) {

            datb[, j, drop = FALSE]
        }
    )

    return(unname(res))
}


# -----------------------------------------------------------------------------
# 5. Construct LaTeX table rows
# -----------------------------------------------------------------------------

critical_value_latex_rows <- function(
    datb,
    first_column = "$b$"
) {

    stopifnot(
        is.matrix(datb),
        is.character(datb),
        !is.null(rownames(datb)),
        !is.null(colnames(datb))
    )

    temp <- data.frame(
        rownames(datb),
        datb,
        check.names = FALSE,
        stringsAsFactors = FALSE
    )

    names(temp) <- c(
        first_column,
        colnames(datb)
    )

    file <- tempfile(
        fileext = ".tex"
    )

    on.exit(
        unlink(file),
        add = TRUE
    )

    texutils::latex_body_to_file(
        datf = temp,
        file = file,
        coln = TRUE,
        rown = FALSE
    )

    return(
        readLines(
            file,
            warn = FALSE
        )
    )
}


# -----------------------------------------------------------------------------
# 6. Construct LaTeX tables
# -----------------------------------------------------------------------------

fixed_b_critical_value_latex <- function(
    datb,
    caption,
    digits = 4L,
    ncols = 10L
) {

    datb <- format_critical_value_table(
        datb = datb,
        digits = digits
    )

    tabs <- split_critical_value_table(
        datb = datb,
        ncols = ncols
    )

    if (
        any(
            vapply(
                tabs,
                ncol,
                integer(1L)
            ) != ncols
        )
    ) {

        stop(
            paste0(
                "The number of bandwidth fractions ",
                "must be divisible by ncols."
            )
        )
    }

    algn <- paste0(
        "l",
        paste(
            rep("r", ncols),
            collapse = ""
        )
    )

    res <- c(
        "\\begin{table}[H]",
        "\\centering",
        paste0("\\caption{", caption, "}"),
        paste0("\\begin{tabular}{", algn, "}"),
        "\\toprule"
    )

    for (j in seq_along(tabs)) {

        rows <- critical_value_latex_rows(
            datb = tabs[[j]]
        )

        res <- c(
            res,
            rows[1L],
            "\\midrule",
            rows[-1L]
        )

        if (j < length(tabs)) {

            res <- c(
                res,
                "\\midrule"
            )
        }
    }

    res <- c(
        res,
        "\\bottomrule",
        "\\end{tabular}",
        "\\end{table}"
    )

    return(res)
}


# -----------------------------------------------------------------------------
# 7. Generate table filenames
# -----------------------------------------------------------------------------

critical_value_table_filename <- function(
    stat,
    krnl,
    dnum,
    xnum,
    output_dir = "output/tables/critical_values"
) {

    stopifnot(
        length(stat) == 1L,
        stat %in% c("zcfm", "ztsm"),
        length(krnl) == 1L,
        krnl %in% c(
            "ba", "pa", "bo",
            "da", "qs", "tr", "th"
        ),
        length(dnum) == 1L,
        dnum %in% 0:2,
        length(xnum) == 1L,
        is.finite(xnum),
        xnum >= 0,
        xnum == floor(xnum)
    )

    file <- sprintf(
        "cv_fixb_%s_%s_d%d_x%d.tex",
        stat,
        krnl,
        dnum,
        xnum
    )

    return(
        file.path(
            output_dir,
            file
        )
    )
}


# -----------------------------------------------------------------------------
# 8. Generate all fixed-b critical value tables
# -----------------------------------------------------------------------------

generate_critical_value_tables <- function(
    cv,
    meta,
    output_dir = "output/tables/critical_values",
    digits = 4L,
    ncols = 10L,
    verbose = TRUE
) {

    stopifnot(
        meta$config$simulation$name == "cv",
        is.logical(verbose),
        length(verbose) == 1L,
        !is.na(verbose)
    )

    validate_critical_values(
        objt = cv,
        meta = meta
    )

    if (!dir.exists(output_dir)) {

        dir.create(
            output_dir,
            recursive = TRUE
        )
    }

    t0 <- proc.time()[["elapsed"]]

    grid <- unique(
        cv[
            cv$type == "modified",
            c(
                "stat",
                "krnl",
                "dnum",
                "xnum"
            ),
            drop = FALSE
        ]
    )

    stopifnot(
        nrow(grid) >= 1L
    )

    files <- character(
        nrow(grid)
    )

    for (j in seq_len(nrow(grid))) {

        objt <- grid[
            j, ,
            drop = FALSE
        ]

        datb <- fixed_b_critical_value_table(
            cv = cv,
            stat = objt$stat,
            krnl = objt$krnl,
            dnum = objt$dnum,
            xnum = objt$xnum
        )

        stopifnot(
            identical(
                as.numeric(colnames(datb)),
                sort(meta$config$design$bfrc)
            )
        )

        rows <- fixed_b_critical_value_latex(
            datb = datb,
            caption = paste0(
                "$n = ", objt$xnum, "$: ",
                critical_value_deterministic_label(
                    objt$dnum
                )
            ),
            digits = digits,
            ncols = ncols
        )

        file <- critical_value_table_filename(
            stat = objt$stat,
            krnl = objt$krnl,
            dnum = objt$dnum,
            xnum = objt$xnum,
            output_dir = output_dir
        )

        writeLines(
            rows,
            file
        )

        files[j] <- file
    }

    stopifnot(
        !anyDuplicated(files),
        all(file.exists(files)),
        all(file.info(files)$size > 0)
    )

    if (verbose) {

        cat("\n--- Fixed-b critical value tables ---\n")

        cat(
            "Total tables:",
            length(files),
            "\n"
        )

        cat(
            "Total critical values:",
            sum(cv$type == "modified") *
                length(critical_value_probs()),
            "\n"
        )

        cat(
            sprintf(
                "Execution time: %.3f seconds\n",
                proc.time()[["elapsed"]] - t0
            )
        )
    }

    invisible(files)
}
