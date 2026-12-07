# Simulation figures.
#
# Figures are generated from aggregated rejection frequencies.
# Numerical data selection is separated from graphical rendering.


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
    prob = "rf_05"
) {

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
                dnum = 2L,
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
    output_dir = "output/figures"
) {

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
        file.path(output_dir, name)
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
    verbose = TRUE
) {

    figures <- c("kernels", "arma")

    files <- character(
        length(figures)
    )

    for (j in seq_along(figures)) {

        objt <- prepare_enr_figure(
            freq = freq,
            figure = figures[j]
        )

        files[j] <- enr_figure_filename(
            figure = figures[j],
            output_dir = output_dir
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
