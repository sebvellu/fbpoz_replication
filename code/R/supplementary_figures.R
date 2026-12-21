# Comprehensive supplementary plots from validated aggregate results.
supplementary_groups <- function(freq, kind) {
    vars <- if (kind == "lap") c("dnum", "xnum", "rho2") else
        c("dnum", "xnum", "psi", "arcf", "macf", "macv")
    groups <- unique(freq[, vars, drop = FALSE])
    groups[do.call(order, groups), , drop = FALSE]
}

supplementary_subset <- function(freq, group) {
    keep <- rep(TRUE, nrow(freq))
    for (v in names(group)) keep <- keep & freq[[v]] %in% group[[v]]
    freq[keep, , drop = FALSE]
}

supplementary_panel <- function(freq, kind, stat, krnl, prob = "rf_05") {
    xvar <- if (kind == "enr") "bfrc" else "cval"
    x <- sort(unique(freq[[xvar]]))
    types <- if (kind == "lap") "modified" else c("original", "modified")
    vals <- list(); labels <- character(); cols <- character(); ltys <- integer()
    for (type in types) {
        st <- if (type == "modified") paste0(stat, "m") else stat
        bs <- if (kind == "enr") NA_real_ else sort(unique(freq$bfrc[!is.na(freq$bfrc)]))
        for (i in seq_along(bs)) {
            args <- list(freq = freq, xvar = xvar, xvec = x, prob = prob,
                         type = type, stat = st, krnl = krnl)
            if (kind != "enr") args$bfrc <- bs[i]
            vals[[length(vals) + 1L]] <- do.call(rejection_frequency_curve, args)
            labels <- c(labels, paste(if (type == "modified") "Fb" else "PO",
                                      if (kind != "enr") paste("b =", bs[i]) else ""))
            cols <- c(cols, if (type == "modified") "black" else "gray40")
            ltys <- c(ltys, if (kind == "enr") if (type == "modified") 1L else 2L else i)
        }
    }
    if (kind == "lap") {
        vals[[length(vals) + 1L]] <- rejection_frequency_curve(freq, xvar, x, prob,
            type = "df", stat = stat, krnl = NA_character_, bfrc = NA_real_)
        labels <- c(labels, "DF"); cols <- c(cols, "gray45"); ltys <- c(ltys, 5L)
    }
    list(x = x, y = do.call(cbind, vals), labels = trimws(labels), cols = cols, ltys = ltys)
}

supplementary_plot <- function(freq, kind, file, lgth) {
    grDevices::pdf(file, width = 7.5, height = 7.2, useDingbats = FALSE)
    on.exit(grDevices::dev.off())
    graphics::layout(matrix(c(1, 2, 3, 4, 5, 5), ncol = 2, byrow = TRUE), heights = c(1, 1, 0.25))
    graphics::par(mar = c(4, 4, 2.5, 1))
    ymax <- if (kind == "enr") min(1, max(0.1, ceiling(max(freq$rf_05) * 10) / 10)) else 1
    for (krnl in c("ba", "qs")) for (stat in c("zcf", "zts")) {
        p <- supplementary_panel(freq, kind, stat, krnl)
        xx <- if (kind %in% c("fsp", "adjusted")) 1 - p$x / lgth else p$x
        stat_label <- if (kind == "lap") {
            if (stat == "zcf") quote(Z[alpha]^m) else quote(Z[t]^m)
        } else {
            if (stat == "zcf") quote(Z[alpha]) else quote(Z[t])
        }
        graphics::matplot(xx, p$y, xlim = range(xx)[if (kind %in% c("fsp", "adjusted")) c(2, 1) else c(1, 2)], type = "l", lty = p$ltys, col = p$cols,
            lwd = 1.5, ylim = c(0, ymax), yaxs = "i", xlab = if (kind == "enr") expression(b) else if (kind == "lap") expression(c) else expression(alpha),
            ylab = "Rejection frequency", main = bquote(.(stat_label) ~ ":" ~ .(if (krnl == "ba") "Ba" else "QS")))
        graphics::abline(h = 0.05, lty = 3, col = "gray65")
    }
    graphics::par(mar = c(0, 4, 0, 1))
    graphics::plot.new()
    graphics::legend("center", legend = p$labels, col = p$cols, lty = p$ltys,
        lwd = 1.5, ncol = if (kind == "enr") 2L else if (kind == "lap") 5L else 4L,
        bty = "n", cex = 0.95)
    invisible(file)
}
