# fbpoz_replication

Replication code for

**A Fixed-b Perspective on the Phillips-Ouliaris Non-Cointegration Z-Tests**

Sebastian Veldhuis and Martin Wagner

## Repository structure

- `code/R/`: Reusable computational functions.
- `code/config/`: Simulation configurations.
- `code/scripts/`: Simulation and postprocessing scripts.
- `code/tests/`: Numerical verification, implementation checks, and computational benchmarks.
- `latex/`: LaTeX source for compiling the critical value tables.
- `output/rds/`: Numerical simulation output.
- `output/figures/`: Generated PDF figures.
- `output/tables/`: Generated LaTeX table fragments.

## Dependencies

The replication code is written in R. Package dependencies are specified in the `DESCRIPTION` file.

The dependencies can be installed from the repository root using the R package `pak`:

```r
install.packages("pak")
pak::local_install_deps()
```

## Replication

All scripts are intended to be executed from the repository root.

### Simulations

The simulation scripts are:

- `01_cv.R`: Critical value simulations.
- `02_lap.R`: Local asymptotic power simulations.
- `03_enr.R`: Empirical null rejection simulations.
- `04_fsp.R`: Finite-sample power simulations.
- `03_04_enr_fsp.R`: Joint empirical null rejection and finite-sample power simulations.

To reproduce the simulation results, run:

```r
source("code/scripts/01_cv.R")
source("code/scripts/02_lap.R")
source("code/scripts/03_04_enr_fsp.R")
```

The joint simulation script is the recommended alternative to executing `03_enr.R` and `04_fsp.R` separately.

Simulation configurations, including random seeds, are specified in `code/config/`. Simulation results are stored in blocks, allowing interrupted simulations to be resumed.

### Postprocessing

After completing the simulations, run:

```r
source("code/scripts/05_critical_values.R")
source("code/scripts/06_rejection_frequencies.R")
source("code/scripts/07_tables.R")
source("code/scripts/08_figures.R")
```

These scripts calculate empirical critical values and rejection frequencies and generate the LaTeX table fragments and PDF figures.

The critical value tables can subsequently be compiled using `latex/critical_values.tex`.

### Computational requirements

The complete simulation output requires approximately 10 GB of disk space. Execution times depend on the hardware and software environment.

The simulation implementation does not require parallel computing.

## Generated output

Numerical simulation output (`.rds` files) and generated PDF figures are excluded from version control and can be reproduced using the scripts described above.

The generated LaTeX table fragments are included in the repository.

The replication code also generates additional figures not currently included in the paper.

## Numerical verification

The `code/tests/` directory contains numerical verification scripts, implementation checks, and computational benchmarks.

Some tests and benchmarks require the corresponding simulation results to have been generated.

## Contact

Sebastian Veldhuis (sebvellu@outlook.com)
