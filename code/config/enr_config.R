# Configuration for the empirical null rejection simulation.

enr_config <- list(

    simulation = list(
        name = "enr",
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
        cval = 0,
        krnl = c("ba", "qs"),
        bfrc = seq(2, 100, 2) / 100,
        type = "both",
        df = FALSE
    ),

    computation = list(
        block_size = 1000L,
        output_dir = "output/rds/enr"
    )
)
