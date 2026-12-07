# Configuration for the local asymptotic power simulation.

lap_config <- list(

    simulation = list(
        name = "lap",
        size = 5000L,
        lgth = 1000L,
        seed = 42L
    ),

    design = list(
        xnum = 1:4,
        dnum = 1:2,
        rho2 = c(0, 0.9),
        cval = seq(0, 100, 2.5),
        krnl = c("ba", "qs"),
        bfrc = c(0.02, 0.1, 0.5, 1),
        type = "modified",
        df = TRUE
    ),

    computation = list(
        block_size = 1000L,
        output_dir = "output/rds/lap"
    )
)
