# Pair original and modified tests within each kernel/bandwidth/alternative.
# Retain all four nominal levels and all previously printed grid points.
supplementary_table <- function(freq, kind, file, lgth, caption = "Rejection frequencies", label = "tab:results", figure_label = NULL) {
    keep <- if (kind == "enr") freq$bfrc %in% c(0.02, 0.1, 0.5, 1) else
        freq$cval %in% c(0, 10, 25, 50, 100) & (is.na(freq$bfrc) | freq$bfrc %in% c(0.02, 0.1, 0.5, 1))
    d <- freq[keep, , drop = FALSE]
    probs <- c("rf_01", "rf_025", "rf_05", "rf_10")
    end <- " \\\\"
    lines <- character()
    for (stat in c("zcf", "zts")) {
        a <- d[d$stat %in% c(stat, paste0(stat, "m")), , drop = FALSE]
        keys <- c("krnl", "bfrc", if (kind != "enr") "cval")
        g <- expand.grid(krnl = c("ba", "qs"), bfrc = c(0.02, 0.1, 0.5, 1), stringsAsFactors = FALSE)
        if (kind != "enr") {
            g <- merge(g, data.frame(cval = c(0, 10, 25, 50, 100)), by = NULL)
        }
        if (kind == "lap") {
            g <- rbind(g, data.frame(krnl = NA_character_, bfrc = NA_real_, cval = c(0, 10, 25, 50, 100)))
        }
        g <- g[, keys, drop = FALSE]
        g <- g[do.call(order, c(unname(as.list(g)), list(na.last = FALSE))), , drop = FALSE]
        types <- if (kind == "lap") c("df", "modified") else c("original", "modified")
        labels <- if (kind == "lap") c(if (stat == "zcf") "DF coefficient" else "DF $t$", if (stat == "zcf") "$Z_{\\alpha}^{m}$" else "$Z_t^{m}$") else
            if (stat == "zcf") c("$Z_{\\alpha}$", "$Z_{\\alpha}^{m}$") else c("$Z_t$", "$Z_t^{m}$")
        title <- paste(labels, collapse = " and ")
        nkey <- length(keys)
        header <- paste0(paste(c("Kernel", "$b$", if (kind == "lap") "$c$" else if (kind != "enr") "$\\alpha$"), collapse = " & "),
            " & \\multicolumn{4}{c}{", labels[1], "} & \\multicolumn{4}{c}{", labels[2], "}", end)
        levels <- paste0(paste(rep("", nkey), collapse = " & "), " & ",
            paste(rep(c("1\\%", "2.5\\%", "5\\%", "10\\%"), 2), collapse = " & "), end)
        rows <- character()
        for (i in seq_len(nrow(g))) {
            z <- supplementary_subset(a, g[i, , drop = FALSE])
            vals <- unlist(lapply(types, function(type) {
                v <- z[z$type == type, probs, drop = FALSE]
                applicable <- kind != "lap" || (type == "df") == is.na(g$krnl[i])
                if (!applicable) {
                    stopifnot(nrow(v) == 0L)
                    return(rep("--", length(probs)))
                }
                stopifnot(nrow(v) == 1L)
                values <- as.numeric(unlist(v))
                stopifnot(all(is.finite(values)), all(values >= 0 & values <= 1))
                sprintf("%.4f", values)
            }))
            k <- if (is.na(g$krnl[i])) "--" else if (g$krnl[i] == "ba") "Ba" else "QS"
            b <- if (is.na(g$bfrc[i])) "--" else sprintf("%.2f", g$bfrc[i])
            rows <- c(rows, paste0(paste(c(k, b, if (kind == "lap") g$cval[i] else if (kind != "enr") sprintf("%.3f", 1 - g$cval[i] / lgth), vals), collapse = " & "), end))
        }
        # Separate numbered tables avoid run-in headings and split panels.
        suffix <- if (stat == "zcf") "alpha" else "t"
        table_caption <- paste0(caption, ": ", title, ".")
        if (!is.null(figure_label)) table_caption <- paste0(table_caption, " See Figure~\\ref{", figure_label, "}.")
        lines <- c(lines, "\\begingroup\\small\\setlength{\\tabcolsep}{3pt}",
            paste0("\\begin{longtable}{l", paste(rep("r", nkey + 7L), collapse = ""), "}"),
            paste0("\\caption{", table_caption, "}\\label{", label, ":", suffix, "}", end),
            "\\toprule", header, levels, "\\midrule", "\\endfirsthead",
            paste0("\\multicolumn{", nkey + 8L, "}{c}{\\tablename~\\thetable{} (continued)}", end, "[2pt]"),
            "\\toprule", header, levels, "\\midrule", "\\endhead", "\\bottomrule", "\\endfoot",
            rows, "\\end{longtable}", "\\endgroup")
    }
    writeLines(lines, file)
    invisible(nrow(d))
}
