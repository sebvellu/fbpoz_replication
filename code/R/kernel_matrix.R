# Construct a matrix of kernel weights for simultaneous
# long-run variance estimation.
#
# Arguments:
#   lgth: Sample size.
#   bwdh: Vector of bandwidths.
#   krnl: Vector of kernel identifiers.
#
# Returns:
#   A list containing the kernel weight matrix and
#   the corresponding kernel-bandwidth combinations.

kernel_matrix <- function(lgth, bwdh, krnl = "ba") {

    # Check arguments.
    stopifnot(
        is.numeric(lgth),
        length(lgth) == 1L,
        is.finite(lgth),
        lgth >= 2,
        lgth == floor(lgth),
        is.numeric(bwdh),
        length(bwdh) >= 1L,
        all(is.finite(bwdh)),
        all(bwdh > 0),
        is.character(krnl),
        length(krnl) >= 1L,
        all(krnl %in% c(
            "tr", "ba", "pa", "bo", "da", "qs", "th"
        ))
    )

    # Construct all kernel-bandwidth combinations.
    grid <- expand.grid(
        bwdh = bwdh,
        krnl = krnl,
        KEEP.OUT.ATTRS = FALSE,
        stringsAsFactors = FALSE
    )

    # Preallocate kernel weight matrix.
    wght <- matrix(
        0,
        nrow = lgth,
        ncol = nrow(grid)
    )

    # Weight for lag zero.
    wght[1L, ] <- 1

    # Weights for positive lags.
    for (j in seq_len(nrow(grid))) {

        temp <- lrvar::lrwghts(
            lgth = lgth,
            bwdh = grid$bwdh[j],
            krnl = grid$krnl[j]
        )

        wght[seq_along(temp) + 1L, j] <- 2 * temp
    }

    return(list(
        wght = wght,
        grid = grid
    ))
}
