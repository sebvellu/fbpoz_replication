# Configuration for the critical value simulation.

cv_config <- list(

    simulation = list(
        name = "cv",
        size = 100000L,
        lgth = 1000L,
        seed = 42L
    ),

    design = list(
        xnum = 0:5,
        dnum = 0:2,
        rho2 = 0,
        cval = 0,
        krnl = c("ba", "pa", "bo", "da", "qs"),
        bfrc = seq(2, 100, 2) / 100,
        type = "modified",
        df = TRUE
    ),

    computation = list(
        block_size = 1000L,
        output_dir = "output/rds/cv"
    )
)
