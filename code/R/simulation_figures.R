# Simulation figures.
#
# Figures are generated from aggregated rejection frequencies.
# Numerical data selection is separated from graphical rendering.


# -----------------------------------------------------------------------------
# 0. Format the squared multiple correlation coefficient
# -----------------------------------------------------------------------------

format_rho2 <- function(rho2) {

    return(
        as.character(
            round(rho2, 3L)
        )
    )
}


# -----------------------------------------------------------------------------
# 1. Select a rejection frequency curve
# -----------------------------------------------------------------------------

rejection_frequency_curve <- function(
    freq,
    xvar,
    xvec,
    prob = "rf_05",
    ...
) {

    vars <- list(...)

    stopifnot(
        is.data.frame(freq),
        length(xvar) == 1L,
        xvar %in% names(freq),
        length(xvec) >= 1L,
        all(is.finite(xvec)),
        !anyDuplicated(xvec),
        length(prob) == 1L,
        prob %in% names(freq),
        !is.null(names(vars)),
        !anyDuplicated(names(vars)),
        all(names(vars) %in% names(freq)),
        !xvar %in% names(vars)
    )

    keep <- rep(
        TRUE,
        nrow(freq)
    )

    for (name in names(vars)) {

        stopifnot(
            length(vars[[name]]) == 1L
        )

        keep <- keep &
            freq[[name]] %in% vars[[name]]
    }

    res <- freq[
        keep,
        c(xvar, prob),
        drop = FALSE
    ]

    stopifnot(
        nrow(res) == length(xvec),
        !anyDuplicated(res[[xvar]])
    )

    indx <- match(
        xvec,
        res[[xvar]]
    )

    stopifnot(
        !anyNA(indx)
    )

    res <- res[[prob]][indx]

    stopifnot(
        all(is.finite(res)),
        all(res >= 0),
        all(res <= 1)
    )

    return(res)
}


# -----------------------------------------------------------------------------
# 2. ENR panel specifications
# -----------------------------------------------------------------------------

enr_panel_specifications <- function(
    figure = c("kernels", "arma")
) {

    figure <- match.arg(figure)

    if (figure == "kernels") {

        res <- data.frame(
            stat = c("zcf", "zts", "zcf", "zts"),
            krnl = c("ba", "ba", "qs", "qs"),
            arcf = rep(0, 4L),
            macf = rep(0, 4L),
            ymax = rep(0.2, 4L),
            stringsAsFactors = FALSE
        )

    } else {

        res <- data.frame(
            stat = rep("zts", 4L),
            krnl = rep("ba", 4L),
            arcf = c(0, 0.4, 0, -0.4),
            macf = c(0.4, 0, -0.4, 0),
            ymax = c(0.06, 0.06, 1, 1),
            stringsAsFactors = FALSE
        )
    }

    return(res)
}


# -----------------------------------------------------------------------------
# 3. Construct ENR figure data
# -----------------------------------------------------------------------------

prepare_enr_figure <- function(
    freq,
    figure = c("kernels", "arma"),
    prob = "rf_05",
    dnum = 2L
) {

    stopifnot(length(dnum) == 1L, dnum %in% c(1L, 2L))

    figure <- match.arg(figure)

    spec <- enr_panel_specifications(figure)

    bfrc <- seq(2, 100, 2) / 100

    psi <- c(0, 0.9)

    type <- c("original", "modified")

    curves <- expand.grid(
        type = type,
        psi = psi,
        stringsAsFactors = FALSE
    )

    res <- vector(
        "list",
        nrow(spec)
    )

    for (j in seq_len(nrow(spec))) {

        vals <- matrix(
            NA_real_,
            nrow = length(bfrc),
            ncol = nrow(curves)
        )

        for (k in seq_len(nrow(curves))) {

            stat <- spec$stat[j]

            if (curves$type[k] == "modified") {

                stat <- paste0(stat, "m")
            }

            vals[, k] <- rejection_frequency_curve(
                freq = freq,
                xvar = "bfrc",
                xvec = bfrc,
                prob = prob,
                calibration = "asymptotic",
                xnum = 2L,
                dnum = dnum,
                psi = curves$psi[k],
                arcf = spec$arcf[j],
                macf = spec$macf[j],
                macv = 0.5,
                cval = 0,
                type = curves$type[k],
                stat = stat,
                krnl = spec$krnl[j]
            )
        }

        colnames(vals) <- paste(
            curves$type,
            curves$psi,
            sep = "_"
        )

        if (dnum == 1L && max(vals) > spec$ymax[j]) {

            spec$ymax[j] <- min(1, max(pretty(c(0, max(vals)))))
        }

        res[[j]] <- vals
    }

    return(list(
        figure = figure,
        prob = prob,
        x = bfrc,
        panels = spec,
        curves = curves,
        values = res
    ))
}


# -----------------------------------------------------------------------------
# 4. ENR panel titles
# -----------------------------------------------------------------------------

enr_panel_title <- function(
    spec,
    figure
) {

    if (figure == "kernels") {

        stat <- switch(
            spec$stat,
            zcf = quote(Z[alpha]),
            zts = quote(Z[t])
        )

        krnl <- switch(
            spec$krnl,
            ba = "Ba",
            qs = "QS"
        )

        return(
            substitute(
                paste(s, ", ", k),
                list(
                    s = stat,
                    k = krnl
                )
            )
        )
    }

    return(
        substitute(
            paste(
                phi == a,
                ", ",
                varphi == m
            ),
            list(
                a = spec$arcf,
                m = spec$macf
            )
        )
    )
}


# -----------------------------------------------------------------------------
# 5. ENR figure filenames
# -----------------------------------------------------------------------------

enr_figure_filename <- function(
    figure = c("kernels", "arma"),
    output_dir = "output/figures",
    dnum = 2L
) {

    stopifnot(length(dnum) == 1L, dnum %in% c(1L, 2L))

    figure <- match.arg(figure)

    name <- switch(
        figure,
        kernels = paste0(
            "enr_slct_500_nrml_r_",
            "4x4_col_a100_m100_x2_d2.pdf"
        ),
        arma = paste0(
            "enr_slct_500_auto_r_",
            "4x4_row_ztsm_ba_mix_x2_d2.pdf"
        )
    )

    return(
        file.path(output_dir, sub("_d2\\.pdf$", paste0("_d", dnum, ".pdf"), name))
    )
}


# -----------------------------------------------------------------------------
# 6. Render an ENR figure
# -----------------------------------------------------------------------------

plot_enr_figure <- function(
    objt,
    file,
    width = 7,
    height = 4.2,
    lwd = 1.5,
    pcex = 0.5
) {

    stopifnot(
        length(objt$values) == 4L,
        nrow(objt$panels) == 4L,
        nrow(objt$curves) == 4L
    )

    odir <- dirname(file)

    if (!dir.exists(odir)) {

        dir.create(
            odir,
            recursive = TRUE
        )
    }

    grDevices::pdf(
        file = file,
        width = width,
        height = height,
        family = "Helvetica",
        useDingbats = FALSE
    )

    on.exit(
        grDevices::dev.off(),
        add = TRUE
    )

    graphics::layout(
        mat = matrix(
            c(1, 2, 3, 4, 5, 5),
            nrow = 3L,
            byrow = TRUE
        ),
        heights = c(1, 1, 0.15)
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

    lty <- c(1, 1, 2, 2)

    pch <- c(NA, 1, NA, 1)

    for (j in seq_len(4L)) {

        vals <- objt$values[[j]]

        spec <- objt$panels[j, ]

        graphics::plot(
            x = objt$x,
            y = vals[, 1L],
            type = "n",
            xlim = c(0, 1),
            ylim = c(0, spec$ymax),
            xlab = expression(b),
            ylab = "",
            main = enr_panel_title(
                spec,
                objt$figure
            )
        )

        graphics::abline(
            h = unname(rejection_frequency_probs()[objt$prob]),
            col = "gray60",
            lty = 3,
            lwd = 0.8
        )

        for (k in seq_len(4L)) {

            graphics::lines(
                objt$x,
                vals[, k],
                col = "black",
                lty = lty[k],
                lwd = lwd
            )

            if (!is.na(pch[k])) {

                indx <- seq(
                    5L,
                    length(objt$x),
                    by = 5L
                )

                graphics::points(
                    objt$x[indx],
                    vals[indx, k],
                    col = "black",
                    pch = pch[k],
                    cex = pcex,
                    lwd = lwd
                )
            }
        }
    }

    graphics::par(
        mar = rep(0, 4L)
    )

    graphics::plot.new()

    graphics::legend(
        "center",
        legend = expression(
            paste("PO, ", psi == 0),
            paste("Fb, ", psi == 0),
            paste("PO, ", psi == 0.9),
            paste("Fb, ", psi == 0.9)
        ),
        col = rep("black", 4L),
        lty = lty,
        pch = pch,
        lwd = lwd,
        pt.cex = pcex,
        ncol = 4L,
        bty = "n",
        cex = 0.9
    )

    invisible(file)
}


# -----------------------------------------------------------------------------
# 7. Generate ENR figures
# -----------------------------------------------------------------------------

generate_enr_figures <- function(
    freq,
    output_dir = "output/figures",
    verbose = TRUE,
    dnum = 2L
) {

    stopifnot(length(dnum) == 1L, dnum %in% c(1L, 2L))

    figures <- c("kernels", "arma")

    files <- character(
        length(figures)
    )

    for (j in seq_along(figures)) {

        objt <- prepare_enr_figure(
            freq = freq,
            figure = figures[j],
            dnum = dnum
        )

        files[j] <- enr_figure_filename(
            figure = figures[j],
            output_dir = output_dir,
            dnum = dnum
        )

        plot_enr_figure(
            objt = objt,
            file = files[j]
        )

        if (verbose) {

            cat(
                "Figure generated:",
                files[j],
                "\n"
            )
        }
    }

    stopifnot(
        all(file.exists(files)),
        all(file.info(files)$size > 0)
    )

    invisible(files)
}

# -----------------------------------------------------------------------------
# 8. LAP panel specifications
# -----------------------------------------------------------------------------

lap_panel_specifications <- function() {

    data.frame(
        stat = c("zcfm", "ztsm", "zcfm", "ztsm"),
        krnl = c("ba", "ba", "qs", "qs"),
        ymax = rep(1, 4L),
        stringsAsFactors = FALSE
    )
}


# -----------------------------------------------------------------------------
# 9. Construct LAP figure data
# -----------------------------------------------------------------------------

prepare_lap_figure <- function(
    freq,
    figure = c("xnum", "rho2"),
    prob = "rf_05",
    dnum = 2L
) {

    stopifnot(length(dnum) == 1L, dnum %in% c(1L, 2L))

    figure <- match.arg(figure)

    spec <- lap_panel_specifications()

    cval <- seq(0, 100, 2.5)

    bfrc <- c(0.02, 0.1, 0.5, 1)

    if (figure == "xnum") {

        curves <- expand.grid(
            bfrc = bfrc,
            xnum = c(1L, 4L),
            rho2 = 0,
            KEEP.OUT.ATTRS = FALSE
        )

    } else {

        # Values of rho2 as stored by the LAP simulation.

        rho2 <- sort(unique(freq$rho2))

        stopifnot(
            length(rho2) == 2L,
            rho2[1L] == 0
        )

        curves <- expand.grid(
            bfrc = bfrc,
            xnum = 2L,
            rho2 = rho2,
            KEEP.OUT.ATTRS = FALSE
        )
    }

    res <- vector(
        "list",
        nrow(spec)
    )

    for (j in seq_len(nrow(spec))) {

        vals <- matrix(
            NA_real_,
            nrow = length(cval),
            ncol = nrow(curves)
        )

        for (k in seq_len(nrow(curves))) {

            vals[, k] <- rejection_frequency_curve(
                freq = freq,
                xvar = "cval",
                xvec = cval,
                prob = prob,
                calibration = "lap_null",
                xnum = curves$xnum[k],
                dnum = dnum,
                rho2 = curves$rho2[k],
                type = "modified",
                stat = spec$stat[j],
                krnl = spec$krnl[j],
                bfrc = curves$bfrc[k]
            )
        }

        colnames(vals) <- paste(
            curves$bfrc,
            curves$xnum,
            curves$rho2,
            sep = "_"
        )

        res[[j]] <- vals
    }

    return(list(
        figure = figure,
        prob = prob,
        x = cval,
        panels = spec,
        curves = curves,
        values = res
    ))
}


# -----------------------------------------------------------------------------
# 10. LAP panel titles
# -----------------------------------------------------------------------------

lap_panel_title <- function(spec) {

    stat <- switch(
        spec$stat,
        zcfm = quote(Z[alpha]^m),
        ztsm = quote(Z[t]^m)
    )

    krnl <- switch(
        spec$krnl,
        ba = "Ba",
        qs = "QS"
    )

    return(
        substitute(
            paste(s, ", ", k),
            list(
                s = stat,
                k = krnl
            )
        )
    )
}


# -----------------------------------------------------------------------------
# 11. LAP legend labels
# -----------------------------------------------------------------------------

lap_legend_labels <- function(objt) {

    curves <- objt$curves

    res <- vector(
        "list",
        nrow(curves)
    )

    for (k in seq_len(nrow(curves))) {

        if (objt$figure == "xnum") {

            res[[k]] <- substitute(
                paste(b == bb, ", ", n == nn),
                list(
                    bb = curves$bfrc[k],
                    nn = curves$xnum[k]
                )
            )

        } else {

            res[[k]] <- substitute(
                paste(b == bb, ", ", rho^2 == rr),
                list(
                    bb = curves$bfrc[k],
                    rr = format_rho2(curves$rho2[k])
                )
            )
        }
    }

    return(as.expression(res))
}


# -----------------------------------------------------------------------------
# 12. LAP figure filenames
# -----------------------------------------------------------------------------

lap_figure_filename <- function(
    figure = c("xnum", "rho2"),
    output_dir = "output/figures",
    dnum = 2L
) {

    stopifnot(length(dnum) == 1L, dnum %in% c(1L, 2L))

    figure <- match.arg(figure)

    name <- switch(
        figure,
        xnum = "lap_slct_bx_4x4_col_r0_d2.pdf",
        rho2 = "lap_slct_br_4x4_col_x2_d2.pdf"
    )

    return(
        file.path(output_dir, sub("_d2\\.pdf$", paste0("_d", dnum, ".pdf"), name))
    )
}


# -----------------------------------------------------------------------------
# 13. Render a LAP figure
# -----------------------------------------------------------------------------

plot_lap_figure <- function(
    objt,
    file,
    width = 7,
    height = 4.2,
    lwd = 1.5,
    pcex = 0.5
) {

    stopifnot(
        length(objt$values) == 4L,
        nrow(objt$panels) == 4L,
        nrow(objt$curves) == 8L
    )

    odir <- dirname(file)

    if (!dir.exists(odir)) {

        dir.create(
            odir,
            recursive = TRUE
        )
    }

    grDevices::pdf(
        file = file,
        width = width,
        height = height,
        family = "Helvetica",
        useDingbats = FALSE
    )

    on.exit(
        grDevices::dev.off(),
        add = TRUE
    )

    graphics::layout(
        mat = matrix(
            c(1, 2, 3, 4, 5, 5),
            nrow = 3L,
            byrow = TRUE
        ),
        heights = c(1, 1, 0.3)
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

    lty <- rep(
        1:4,
        times = 2L
    )

    pch <- rep(
        c(NA_integer_, 1L),
        each = 4L
    )

    indx <- which(
        objt$x %% 10 == 0
    )

    for (j in seq_len(4L)) {

        vals <- objt$values[[j]]

        spec <- objt$panels[j, ]

        graphics::plot(
            x = objt$x,
            y = vals[, 1L],
            type = "n",
            xlim = c(0, 100),
            ylim = c(0, spec$ymax),
            xlab = expression(c),
            ylab = "",
            main = lap_panel_title(spec)
        )

        graphics::abline(
            h = unname(
                rejection_frequency_probs()[objt$prob]
            ),
            col = "gray60",
            lty = 3,
            lwd = 0.8
        )

        for (k in seq_len(8L)) {

            graphics::lines(
                objt$x,
                vals[, k],
                col = "black",
                lty = lty[k],
                lwd = lwd
            )

            if (!is.na(pch[k])) {

                graphics::points(
                    objt$x[indx],
                    vals[indx, k],
                    col = "black",
                    pch = pch[k],
                    cex = pcex,
                    lwd = lwd
                )
            }
        }
    }

    graphics::par(
        mar = rep(0, 4L)
    )

    graphics::plot.new()

    lord <- c(1L, 5L, 2L, 6L, 3L, 7L, 4L, 8L)

    graphics::legend(
        "center",
        legend = lap_legend_labels(objt)[lord],
        col = rep("black", 8L),
        lty = lty[lord],
        pch = pch[lord],
        lwd = lwd,
        pt.cex = pcex,
        ncol = 4L,
        horiz = FALSE,
        bty = "n",
        cex = 0.85
    )

    invisible(file)
}


# -----------------------------------------------------------------------------
# 14. Generate LAP figures
# -----------------------------------------------------------------------------

generate_lap_figures <- function(
    freq,
    output_dir = "output/figures",
    verbose = TRUE,
    dnum = 2L
) {

    stopifnot(length(dnum) == 1L, dnum %in% c(1L, 2L))

    figures <- c("xnum", "rho2")

    files <- character(
        length(figures)
    )

    for (j in seq_along(figures)) {

        objt <- prepare_lap_figure(
            freq = freq,
            figure = figures[j],
            dnum = dnum
        )

        files[j] <- lap_figure_filename(
            figure = figures[j],
            output_dir = output_dir,
            dnum = dnum
        )

        plot_lap_figure(
            objt = objt,
            file = files[j]
        )

        if (verbose) {

            cat(
                "Figure generated:",
                files[j],
                "\n"
            )
        }
    }

    stopifnot(
        all(file.exists(files)),
        all(file.info(files)$size > 0)
    )

    invisible(files)
}

# -----------------------------------------------------------------------------
# 15. FSP panel specifications
# -----------------------------------------------------------------------------

fsp_panel_specifications <- function(
    figure = c("bandwidth", "bandwidth_ar", "comparison", "comparison_ar")
) {

    figure <- match.arg(figure)

    res <- data.frame(
        stat = c("zcf", "zts", "zcf", "zts"),
        krnl = c("ba", "ba", "qs", "qs"),
        arcf = rep(
            if (figure %in% c("bandwidth_ar", "comparison_ar")) 0.4 else 0,
            4L
        ),
        macf = rep(0, 4L),
        ymax = rep(1, 4L),
        stringsAsFactors = FALSE
    )

    return(res)
}


# -----------------------------------------------------------------------------
# 16. Construct FSP figure data
# -----------------------------------------------------------------------------

prepare_fsp_figure <- function(
    freq,
    figure = c("bandwidth", "bandwidth_ar", "comparison", "comparison_ar"),
    prob = "rf_05",
    dnum = 2L
) {

    stopifnot(length(dnum) == 1L, dnum %in% c(1L, 2L))

    figure <- match.arg(figure)

    spec <- fsp_panel_specifications(figure)

    lgth <- 500L

    cval <- seq(0, 100, 2.5)

    alfa <- 1 - cval / lgth

    if (figure %in% c("bandwidth", "bandwidth_ar")) {

        curves <- expand.grid(
            bfrc = c(0.02, 0.1, 0.5, 1),
            psi = c(0, 0.9),
            type = "modified",
            KEEP.OUT.ATTRS = FALSE,
            stringsAsFactors = FALSE
        )

    } else {

        curves <- expand.grid(
            type = c("original", "modified"),
            psi = c(0, 0.9),
            bfrc = 0.02,
            KEEP.OUT.ATTRS = FALSE,
            stringsAsFactors = FALSE
        )
    }

    res <- vector(
        "list",
        nrow(spec)
    )

    for (j in seq_len(nrow(spec))) {

        vals <- matrix(
            NA_real_,
            nrow = length(cval),
            ncol = nrow(curves)
        )

        for (k in seq_len(nrow(curves))) {

            stat <- spec$stat[j]

            if (curves$type[k] == "modified") {

                stat <- paste0(stat, "m")
            }

            vals[, k] <- rejection_frequency_curve(
                freq = freq,
                xvar = "cval",
                xvec = cval,
                prob = prob,
                calibration = "size_adjusted",
                xnum = 2L,
                dnum = dnum,
                psi = curves$psi[k],
                arcf = spec$arcf[j],
                macf = spec$macf[j],
                macv = 0.5,
                type = curves$type[k],
                stat = stat,
                krnl = spec$krnl[j],
                bfrc = curves$bfrc[k]
            )
        }

        colnames(vals) <- paste(
            curves$type,
            curves$bfrc,
            curves$psi,
            sep = "_"
        )

        res[[j]] <- vals
    }

    return(list(
        figure = figure,
        prob = prob,
        lgth = lgth,
        cval = cval,
        x = alfa,
        panels = spec,
        curves = curves,
        values = res
    ))
}


# -----------------------------------------------------------------------------
# 17. FSP panel titles
# -----------------------------------------------------------------------------

fsp_panel_title <- function(spec, figure) {

    if (figure %in% c("bandwidth", "bandwidth_ar")) {

        spec$stat <- paste0(
            spec$stat,
            "m"
        )

        return(
            lap_panel_title(spec)
        )
    }

    return(
        enr_panel_title(
            spec = spec,
            figure = "kernels"
        )
    )
}


# -----------------------------------------------------------------------------
# 18. FSP legend labels
# -----------------------------------------------------------------------------

fsp_legend_labels <- function(objt) {

    curves <- objt$curves

    res <- vector(
        "list",
        nrow(curves)
    )

    for (k in seq_len(nrow(curves))) {

        if (objt$figure %in% c("bandwidth", "bandwidth_ar")) {

            res[[k]] <- substitute(
                paste(b == bb, ", ", psi == pp),
                list(
                    bb = curves$bfrc[k],
                    pp = curves$psi[k]
                )
            )

        } else {

            typ <- if (
                curves$type[k] == "original"
            ) "PO" else "Fb"

            res[[k]] <- substitute(
                paste(tt, ", ", psi == pp),
                list(
                    tt = typ,
                    pp = curves$psi[k]
                )
            )
        }
    }

    return(as.expression(res))
}


# -----------------------------------------------------------------------------
# 19. FSP figure filenames
# -----------------------------------------------------------------------------

fsp_figure_filename <- function(
    figure = c("bandwidth", "bandwidth_ar", "comparison", "comparison_ar"),
    output_dir = "output/figures",
    dnum = 2L
) {

    stopifnot(length(dnum) == 1L, dnum %in% c(1L, 2L))

    figure <- match.arg(figure)

    name <- switch(
        figure,
        bandwidth = paste0(
            "fsp_slct_500_nrml_br_",
            "4x4_col_a100_m100_x2_d2.pdf"
        ),
        bandwidth_ar = paste0(
            "fsp_slct_500_nrml_br_",
            "4x4_col_a140_m100_x2_d2.pdf"
        ),
        comparison = paste0(
            "fsp_slct_500_nrml_T_",
            "4x4_col_a100_m100_r0_d2.pdf"
        ),
        comparison_ar = paste0(
            "fsp_slct_500_nrml_T_",
            "4x4_col_a140_m100_r0_d2.pdf"
        )
    )

    return(
        file.path(output_dir, sub("_d2\\.pdf$", paste0("_d", dnum, ".pdf"), name))
    )
}


# -----------------------------------------------------------------------------
# 20. Render an FSP figure
# -----------------------------------------------------------------------------

plot_fsp_figure <- function(
    objt,
    file,
    width = 7,
    height = 4.2,
    lwd = 1.5,
    pcex = 0.5
) {

    bandwidth <- objt$figure %in% c("bandwidth", "bandwidth_ar")

    ncur <- if (bandwidth) 8L else 4L

    stopifnot(
        length(objt$values) == 4L,
        nrow(objt$panels) == 4L,
        nrow(objt$curves) == ncur
    )

    odir <- dirname(file)

    if (!dir.exists(odir)) {

        dir.create(
            odir,
            recursive = TRUE
        )
    }

    grDevices::pdf(
        file = file,
        width = width,
        height = height,
        family = "Helvetica",
        useDingbats = FALSE
    )

    on.exit(
        grDevices::dev.off(),
        add = TRUE
    )

    graphics::layout(
        mat = matrix(
            c(1, 2, 3, 4, 5, 5),
            nrow = 3L,
            byrow = TRUE
        ),
        heights = c(
            1,
            1,
            if (bandwidth) 0.3 else 0.15
        )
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

    if (bandwidth) {

        lty <- rep(
            1:4,
            times = 2L
        )

        pch <- rep(
            c(NA_integer_, 1L),
            each = 4L
        )

        lord <- c(
            1L, 5L, 2L, 6L,
            3L, 7L, 4L, 8L
        )

    } else {

        lty <- c(1, 1, 2, 2)

        pch <- c(NA, 1, NA, 1)

        lord <- seq_len(4L)
    }

    indx <- which(
        objt$cval %% 10 == 0
    )

    for (j in seq_len(4L)) {

        vals <- objt$values[[j]]

        spec <- objt$panels[j, ]

        graphics::plot(
            x = objt$x,
            y = vals[, 1L],
            type = "n",
            xlim = c(1, 0.8),
            ylim = c(0, spec$ymax),
            xlab = expression(alpha),
            ylab = "",
            main = fsp_panel_title(
                spec,
                objt$figure
            )
        )

        graphics::abline(
            h = unname(
                rejection_frequency_probs()[objt$prob]
            ),
            col = "gray60",
            lty = 3,
            lwd = 0.8
        )

        for (k in seq_len(ncur)) {

            graphics::lines(
                objt$x,
                vals[, k],
                col = "black",
                lty = lty[k],
                lwd = lwd
            )

            if (!is.na(pch[k])) {

                graphics::points(
                    objt$x[indx],
                    vals[indx, k],
                    col = "black",
                    pch = pch[k],
                    cex = pcex,
                    lwd = lwd
                )
            }
        }
    }

    graphics::par(
        mar = rep(0, 4L)
    )

    graphics::plot.new()

    graphics::legend(
        "center",
        legend = fsp_legend_labels(objt)[lord],
        col = rep("black", ncur),
        lty = lty[lord],
        pch = pch[lord],
        lwd = lwd,
        pt.cex = pcex,
        ncol = 4L,
        horiz = FALSE,
        bty = "n",
        cex = if (bandwidth) 0.85 else 0.9
    )

    invisible(file)
}


# -----------------------------------------------------------------------------
# 21. Generate FSP figures
# -----------------------------------------------------------------------------

generate_fsp_figures <- function(
    freq,
    output_dir = "output/figures",
    verbose = TRUE,
    dnum = 2L
) {

    stopifnot(length(dnum) == 1L, dnum %in% c(1L, 2L))

    figures <- c(
        "bandwidth",
        "bandwidth_ar",
        "comparison",
        "comparison_ar"
    )

    files <- character(
        length(figures)
    )

    for (j in seq_along(figures)) {

        objt <- prepare_fsp_figure(
            freq = freq,
            figure = figures[j],
            dnum = dnum
        )

        files[j] <- fsp_figure_filename(
            figure = figures[j],
            output_dir = output_dir,
            dnum = dnum
        )

        plot_fsp_figure(
            objt = objt,
            file = files[j]
        )

        if (verbose) {

            cat(
                "Figure generated:",
                files[j],
                "\n"
            )
        }
    }

    stopifnot(
        all(file.exists(files)),
        all(file.info(files)$size > 0)
    )

    invisible(files)
}


# -----------------------------------------------------------------------------
# Check that all fonts of a PDF figure are embedded
# -----------------------------------------------------------------------------

pdf_fonts_embedded <- function(file) {

    x <- readBin(file, "raw", file.size(file))

    # Also search the inflated streams, which may contain the
    # font objects (object streams, e.g. Ghostscript 10.08).

    beg <- grepRaw("stream\n", x, all = TRUE, fixed = TRUE)

    end <- grepRaw("endstream", x, all = TRUE, fixed = TRUE)

    txt <- list(x)

    for (b in setdiff(beg, end + 3L)) {

        e <- end[end > b][1L]

        if (is.na(e)) next

        z <- tryCatch(
            memDecompress(x[(b + 7L):(e - 1L)], "gzip"),
            error = function(err) NULL
        )

        if (!is.null(z)) txt[[length(txt) + 1L]] <- z
    }

    count <- function(p) sum(vapply(
        txt,
        function(r) length(grepRaw(p, r, all = TRUE, fixed = TRUE)),
        integer(1L)
    ))

    return(count("/BaseFont") > 0L && count("/FontFile") >= count("/BaseFont"))
}
