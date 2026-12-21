# Verification of fixed-b critical value table generation.
#
# Run from the repository root.
#
# Production critical values are read but never modified.
# Test tables are written to a temporary directory.


source("code/R/simulation_utils.R")
source("code/R/simulation_results.R")
source("code/R/critical_values.R")
source("code/R/critical_value_tables.R")


# -----------------------------------------------------------------------------
# 1. Load production critical values
# -----------------------------------------------------------------------------

meta <- load_simulation_metadata(
    "output/rds/cv"
)

cv <- load_critical_values(meta)

probs <- critical_value_probs()

stopifnot(
    nrow(cv) == 9036L,
    sum(cv$type == "modified") == 9000L,
    sum(cv$type == "df") == 36L
)


# -----------------------------------------------------------------------------
# 2. Verify fixed-b table extraction
# -----------------------------------------------------------------------------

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
    nrow(grid) == 180L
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
            dim(datb),
            c(4L, 50L)
        ),
        identical(
            as.numeric(colnames(datb)),
            seq(2, 100, 2) / 100
        )
    )

    for (k in seq_len(ncol(datb))) {

        bfrc <- as.numeric(
            colnames(datb)[k]
        )

        indx <- which(
            cv$type == "modified" &
                cv$stat == objt$stat &
                cv$krnl == objt$krnl &
                cv$dnum == objt$dnum &
                cv$xnum == objt$xnum &
                cv$bfrc == bfrc
        )

        stopifnot(
            length(indx) == 1L
        )

        ref <- unlist(
            cv[
                indx,
                names(probs),
                drop = FALSE
            ],
            use.names = FALSE
        )

        stopifnot(
            identical(
                as.numeric(datb[, k]),
                ref
            )
        )
    }
}

cat("Fixed-b table extraction tests passed.\n")


# -----------------------------------------------------------------------------
# 3. Verify numerical formatting
# -----------------------------------------------------------------------------

datb <- matrix(
    c(
        -1.234567,
        -2,
        -0.123456,
        -10.987654
    ),
    nrow = 2L,
    dimnames = list(
        c("1\\%", "5\\%"),
        c("0.02", "0.04")
    )
)

res <- format_critical_value_table(
    datb = datb,
    digits = 4L
)

ref <- matrix(
    c(
        "-1.2346",
        "-2.0000",
        "-0.1235",
        "-10.9877"
    ),
    nrow = 2L,
    dimnames = dimnames(datb)
)

stopifnot(
    identical(res, ref)
)

cat("Numerical formatting tests passed.\n")


# -----------------------------------------------------------------------------
# 4. Verify column grouping
# -----------------------------------------------------------------------------

datb <- fixed_b_critical_value_table(
    cv = cv,
    stat = "zcfm",
    krnl = "ba",
    dnum = 0L,
    xnum = 0L
)

tabs <- split_critical_value_table(
    datb = datb,
    ncols = 10L
)

stopifnot(
    length(tabs) == 5L,
    all(
        vapply(
            tabs,
            ncol,
            integer(1L)
        ) == 10L
    ),
    identical(
        do.call(cbind, tabs),
        datb
    )
)

cat("Column grouping tests passed.\n")


# -----------------------------------------------------------------------------
# 5. Verify LaTeX row generation
# -----------------------------------------------------------------------------

datb <- matrix(
    c(
        "-1.2346",
        "-2.0000",
        "-0.1235",
        "-10.9877"
    ),
    nrow = 2L,
    dimnames = list(
        c("1\\%", "5\\%"),
        c("0.02", "0.04")
    )
)

res <- critical_value_latex_rows(
    datb = datb
)

ref <- c(
    "$b$ & 0.02 & 0.04 \\\\",
    "1\\% & -1.2346 & -0.1235 \\\\",
    "5\\% & -2.0000 & -10.9877 \\\\"
)

stopifnot(
    identical(res, ref)
)

cat("LaTeX row generation tests passed.\n")


# -----------------------------------------------------------------------------
# 6. Verify table filenames
# -----------------------------------------------------------------------------

stopifnot(
    identical(
        critical_value_table_filename(
            stat = "zcfm",
            krnl = "ba",
            dnum = 1L,
            xnum = 2L
        ),
        file.path(
            "output/tables/critical_values",
            "cv_fixb_zcfm_ba_d1_x2.tex"
        )
    ),
    identical(
        critical_value_table_filename(
            stat = "ztsm",
            krnl = "qs",
            dnum = 2L,
            xnum = 5L
        ),
        file.path(
            "output/tables/critical_values",
            "cv_fixb_ztsm_qs_d2_x5.tex"
        )
    )
)

cat("Table filename tests passed.\n")


# -----------------------------------------------------------------------------
# 7. Generate complete test collection
# -----------------------------------------------------------------------------

odir <- tempfile(
    pattern = "critical_value_tables_"
)

files <- generate_critical_value_tables(
    cv = cv,
    meta = meta,
    output_dir = odir,
    digits = 4L,
    ncols = 10L,
    verbose = FALSE
)

stopifnot(
    length(files) == 180L,
    all(file.exists(files)),
    !anyDuplicated(files),
    all(file.info(files)$size > 0),
    length(
        list.files(
            odir,
            pattern = "^cv_fixb_.*\\.tex$"
        )
    ) == 180L,
    length(
        list.files(
            odir,
            pattern = "^cv_cvntl_.*\\.tex$"
        )
    ) == 0L
)

cat("Complete table generation tests passed.\n")


# -----------------------------------------------------------------------------
# 8. Verify LaTeX table structure
# -----------------------------------------------------------------------------

for (file in files) {

    rows <- readLines(
        file,
        warn = FALSE
    )

    stopifnot(
        sum(
            rows == "\\begin{table}[H]"
        ) == 1L,
        sum(
            rows == "\\end{table}"
        ) == 1L,
        sum(
            rows == "\\begin{tabular}{lrrrrrrrrrr}"
        ) == 1L,
        sum(
            rows == "\\end{tabular}"
        ) == 1L,
        sum(
            rows == "\\toprule"
        ) == 1L,
        sum(
            rows == "\\midrule"
        ) == 9L,
        sum(
            rows == "\\bottomrule"
        ) == 1L,
        sum(
            startsWith(rows, "$b$ &")
        ) == 5L,
        sum(
            startsWith(rows, "1\\% &")
        ) == 5L,
        sum(
            startsWith(rows, "2.5\\% &")
        ) == 5L,
        sum(
            startsWith(rows, "5\\% &")
        ) == 5L,
        sum(
            startsWith(rows, "10\\% &")
        ) == 5L
    )
}

cat("LaTeX table structure tests passed.\n")


# -----------------------------------------------------------------------------
# 9. Verify numerical entries in generated files
# -----------------------------------------------------------------------------

nval <- 0L

for (j in seq_len(nrow(grid))) {

    objt <- grid[
        j, ,
        drop = FALSE
    ]

    file <- critical_value_table_filename(
        stat = objt$stat,
        krnl = objt$krnl,
        dnum = objt$dnum,
        xnum = objt$xnum,
        output_dir = odir
    )

    rows <- readLines(
        file,
        warn = FALSE
    )

    # Extract the five bandwidth header rows.

    hdrs <- rows[
        startsWith(rows, "$b$ &")
    ]

    bfrc <- unlist(
        lapply(
            hdrs,
            function(row) {

                vals <- strsplit(
                    row,
                    " & ",
                    fixed = TRUE
                )[[1L]]

                vals <- vals[-1L]

                vals[length(vals)] <- sub(
                    " \\\\",
                    "",
                    vals[length(vals)],
                    fixed = TRUE
                )

                as.numeric(vals)
            }
        ),
        use.names = FALSE
    )

    stopifnot(
        identical(
            bfrc,
            seq(2, 100, 2) / 100
        )
    )

    # Extract and verify each significance level.

    labs <- critical_value_probability_labels()

    for (k in seq_along(labs)) {

        temp <- rows[
            startsWith(
                rows,
                paste0(labs[k], " &")
            )
        ]

        res <- unlist(
            lapply(
                temp,
                function(row) {

                    vals <- strsplit(
                        row,
                        " & ",
                        fixed = TRUE
                    )[[1L]]

                    vals <- vals[-1L]

                    vals[length(vals)] <- sub(
                        " \\\\",
                        "",
                        vals[length(vals)],
                        fixed = TRUE
                    )

                    trimws(vals)
                }
            ),
            use.names = FALSE
        )

        indx <- which(
            cv$type == "modified" &
                cv$stat == objt$stat &
                cv$krnl == objt$krnl &
                cv$dnum == objt$dnum &
                cv$xnum == objt$xnum
        )

        indx <- indx[
            order(cv$bfrc[indx])
        ]

        ref <- sprintf(
            "%.4f",
            round(
                cv[indx, names(probs)[k]],
                digits = 4L
            )
        )

        stopifnot(
            length(res) == 50L,
            identical(res, ref)
        )

        nval <- nval + length(res)
    }
}

stopifnot(
    nval == 36000L
)

cat(
    "All",
    nval,
    "written critical values verified.\n"
)


# -----------------------------------------------------------------------------
# 10. Verify deterministic regeneration
# -----------------------------------------------------------------------------

ref <- tools::md5sum(files)

temp <- generate_critical_value_tables(
    cv = cv,
    meta = meta,
    output_dir = odir,
    digits = 4L,
    ncols = 10L,
    verbose = FALSE
)

stopifnot(
    identical(files, temp),
    identical(
        tools::md5sum(temp),
        ref
    )
)

cat("Deterministic regeneration tests passed.\n")


# -----------------------------------------------------------------------------
# 11. Clean up
# -----------------------------------------------------------------------------

unlink(
    odir,
    recursive = TRUE
)

cat("\nAll critical value table tests passed.\n")
