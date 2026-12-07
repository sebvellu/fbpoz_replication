# Configuration for the finite sample power simulation.

fsp_config <- list(

    simulation = list(
        name = "fsp",
        size = 5000L,
        lgth = 500L,
        seed = 42L
    ),

    design = list(
        xnum = 2L,
        dnum = 1:2,
        psi = c(0, 0.9),
        arcf = c(-0.4, 0, 0.4),
        macf = c(-0.4, 0, 0.4),
        macv = 0.5,
        cval = seq(0, 100, 2.5),
        krnl = c("ba", "qs"),
        bfrc = c(0.02, 0.1, 0.5, 1),
        type = "both",
        df = FALSE
    ),

    computation = list(
        block_size = 250L,
        output_dir = "output/rds/fsp"
    )
)
