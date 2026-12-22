# fbpoz_replication

Replication code for

**A Fixed-b Perspective on the Phillips-Ouliaris Non-Cointegration Z-Tests**

Sebastian Veldhuis and Martin Wagner

## Repository structure

- `code/R/`: Reusable computational functions.
- `code/config/`: Simulation configurations.
- `code/scripts/`: Simulation and postprocessing scripts.
- `code/tests/`: Numerical verification, implementation checks, and computational benchmarks.
- `latex/critical_value_supplement/`: Critical value supplement (standalone LaTeX document with the critical value tables).
- `latex/simulation_supplement/`: Simulation supplement (standalone LaTeX document with the additional simulation results).
- `output/rds/`: Numerical simulation output.
- `output/figures/`: Generated PDF figures for the paper and additional figures of the same designs.
- `output/figures/simulation_supplement/`: Generated supplementary PDF figures.
- `output/tables/critical_values/`: Generated critical value table fragments.
- `output/tables/cv_fixb_5pct.tex`: Generated critical value table of the paper.
- `output/tables/simulation_supplement/`: Generated supplementary table fragments, numerical CSV files, and manifest.

## Dependencies

The replication code is written in R. The required packages `helperkit`, `lrvar` and `texutils` are specified in the `DESCRIPTION` file. They are not on CRAN and are installed from GitHub (`sebvellu/helperkit`, `sebvellu/lrvar` and `sebvellu/texutils`).

The dependencies can be installed from the repository root using the R package `pak`:

```r
install.packages("pak")
pak::local_install_deps()
```

Compiling the critical value supplement and the simulation supplement requires a LaTeX installation.

## Replication

All R scripts are intended to be executed from the repository root.

### Simulations

The simulation scripts are:

- `01_cv.R`: Critical value simulations.
- `02_lap.R`: Local asymptotic power simulations.
- `03_enr.R`: Empirical null rejection simulations.
- `04_fsp.R`: Finite sample power simulations.
- `03_04_enr_fsp.R`: Joint empirical null rejection and finite sample power simulations (`T = 500`).
- `03_04_enr_fsp_T200.R`: The same designs with `T = 200`.
- `03_04_cmp.R`: Comparison of `Z_t` and `Z_t^m` with `Z_t` based on the Newey-West (1994) and Andrews (1991) bandwidths and with the residual-based ADF t-test (`T = 200` and `T = 500`).

To reproduce the simulation results, run:

```r
source("code/scripts/01_cv.R")
source("code/scripts/02_lap.R")
source("code/scripts/03_04_enr_fsp.R")
source("code/scripts/03_04_enr_fsp_T200.R")
source("code/scripts/03_04_cmp.R")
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
source("code/scripts/09_simulation_supplement.R")
source("code/scripts/10_paper_table.R")
```

These scripts calculate empirical critical values and rejection frequencies and generate the LaTeX table fragments, PDF figures, and supplementary numerical CSV files.

### Compilation of LaTeX documents

The critical value supplement can be compiled from the repository root using:

```bash
cd latex/critical_value_supplement
latexmk -pdf critical_value_supplement.tex
cd ../..
```

The simulation supplement can be compiled using:

```bash
cd latex/simulation_supplement
latexmk -pdf simulation_supplement.tex
cd ../..
```

### Replication using aggregated simulation results

If the aggregated critical values (`output/rds/critical_values/`), rejection frequencies (`output/rds/rejection_frequencies/`), and corresponding simulation metadata (the `metadata.rds` file in the directory of each simulation) are available, the tables, figures, and simulation supplement can be regenerated without repeating the simulations or accessing the raw simulation blocks:

```r
source("code/scripts/07_tables.R")
source("code/scripts/08_figures.R")
source("code/scripts/09_simulation_supplement.R")
source("code/scripts/10_paper_table.R")
```

The LaTeX documents can subsequently be compiled as described above.

### Computational requirements

The complete simulation output requires approximately 13 GB of disk space. Execution times depend on the hardware and software environment. The following approximate times are extrapolated from runs with fewer replications (R 4.3 on Linux, one process per script):

| Script | Approximate time |
|---|---|
| `01_cv.R` | 25 minutes |
| `02_lap.R` | 15 minutes |
| `03_04_enr_fsp.R` | 35 minutes |
| `03_04_enr_fsp_T200.R` | 25 minutes |
| `03_04_cmp.R` | 45 minutes |

The simulation implementation does not require parallel computing.

## Generated output

Numerical simulation output (`.rds` files), generated PDF figures, and generated supplementary output are excluded from version control and can be reproduced using the scripts described above.

The generated critical value table fragments are included in the repository.

### Tables and figures of the paper

| Paper | File | Script |
|---|---|---|
| Table 1 | `output/tables/cv_fixb_5pct.tex` | `10_paper_table.R` |
| Figure 1 | `output/figures/lap_by_n_rho0_d2.pdf` | `08_figures.R` |
| Figure 2 | `output/figures/lap_by_rho_n2_d2.pdf` | `08_figures.R` |
| Figure 3 | `output/figures/enr_T500_ar0_ma0_n2_d2.pdf` | `08_figures.R` |
| Figure 4 | `output/figures/enr_by_arma_T500_zt_ba_n2_d2.pdf` | `08_figures.R` |
| Figure 5 | `output/figures/fsp_T500_ar0_ma0_n2_d2.pdf` | `08_figures.R` |
| Figure 6 | `output/figures/fsp_T500_ar04_ma0_n2_d2.pdf` | `08_figures.R` |
| Figure 7 | `output/figures/fsp_by_test_T500_ar0_ma0_b002_n2_d2.pdf` | `08_figures.R` |
| Figure 8 | `output/figures/fsp_by_method_T500_ma0_psi0_n2_d2.pdf` | `08_figures.R` |

### Critical value tables

The critical value table fragments are generated by `07_tables.R` and stored in `output/tables/critical_values/`. The corresponding standalone LaTeX document is located in `latex/critical_value_supplement/`.

The critical value table of the paper, `output/tables/cv_fixb_5pct.tex`, is generated by `10_paper_table.R` from these fragments, rounded to two decimal places. The script requires neither simulation output nor additional packages.

### Figures

The figure-generation script `08_figures.R` produces 17 PDF figures: four empirical null rejection frequency figures, four local asymptotic power figures, eight finite sample power figures, and the comparison figure.

The comparison figure is generated for an intercept and linear trend without endogeneity; the remaining designs are part of the simulation supplement. All other eight figure designs are generated for both deterministic specifications, including figures not displayed in the paper.

### Figure filenames

Filenames consist of the type of simulation, what is compared across curves or panels (`by_...`, where needed to tell figures apart), and the fixed parameters, separated by underscores. For example, `fsp_T500_ar04_ma0_n2_d2.pdf` shows finite sample power for `T = 500`, AR coefficient 0.4, MA coefficient 0, two integrated regressors, and an intercept and linear trend.

| Token | Meaning |
|---|---|
| `lap`, `enr`, `fsp` | Local asymptotic power, empirical null rejection frequencies, finite sample power |
| `by_n`, `by_rho`, `by_arma`, `by_test`, `by_method` | Compares numbers of regressors, values of `rho2`, AR and MA coefficients, original and modified tests, or the five tests of the comparison simulation |
| `asy`, `adj` | Finite sample power based on asymptotic or size-adjusted critical values (simulation supplement) |
| `T500`, `T200` | Sample size |
| `ar`, `ma`, `psi`, `rho`, `b`, `n` | AR coefficient, MA coefficient, `psi`, `rho2`, bandwidth fraction, number of integrated regressors |
| `zt`, `ba` | `Z_t` statistics, Bartlett kernel |
| `d1`, `d2` | Intercept only, intercept and linear trend |

Decimal points are dropped and negative values are marked by `neg`: `ar04` is 0.4, `arneg04` is -0.4, and `rho0618` is 0.618. The finite sample power figures of the paper, generated by `08_figures.R`, always show size-adjusted power.

In the simulation supplement, each figure and the table fragment with the same results share the same filename stem.

### Supplementary simulation results

The simulation supplement script `09_simulation_supplement.R` produces:

- 16 local asymptotic power figures.
- 56 empirical null rejection frequency figures (28 for each sample size).
- 56 finite sample power figures.
- 56 size-adjusted finite sample power figures.
- 8 comparison figures of size-adjusted power.
- 194 LaTeX table fragments: 184 comprising two numbered tables each for the individual designs, and 10 for the comparison.
- Nine CSV files containing the complete numerical grids.
- A manifest linking simulation configurations to the generated output.

The supplementary figures are stored in `output/figures/simulation_supplement/`, and the supplementary table fragments, CSV files, and manifest are stored in `output/tables/simulation_supplement/`.

The simulation supplement is located in `latex/simulation_supplement/`.

The finite sample simulations cover all combinations of the AR and MA coefficients in `{-0.4, 0, 0.4}`. The two designs with `macf = -arcf != 0` reduce to white noise and, because common random numbers are used, reproduce the white noise design exactly. `09_simulation_supplement.R` verifies this and excludes them, so the simulation supplement reports 7 distinct serial correlation designs for each value of the endogeneity parameter.

The local asymptotic power simulations use `rho2 = 2 * 0.9^2 / (1 + 2 * 0.9^2) ≈ 0.618`, the squared multiple correlation coefficient of the finite sample designs with `psi = 0.9`.

The figures report rejection frequencies at the 5% nominal significance level. The numerical tables report rejection frequencies at all four nominal significance levels (1%, 2.5%, 5%, and 10%) for selected grid points. The accompanying CSV files contain the results for the complete simulation grids.

## Numerical verification

The `code/tests/` directory contains numerical verification scripts, implementation checks, and computational benchmarks.

Some tests and benchmarks require the corresponding simulation results to have been generated.

The script

```r
source("code/tests/test_comparison.R")
```

is a quick test of the simulations with `T = 200` and of the comparison simulation. It requires no simulation output, checks the statistics against an independent implementation, and takes a few seconds. If the simulation output for `T = 500` is available, it also checks that the stored results are reproduced.

The figure verification script

```r
source("code/tests/test_simulation_figures.R")
```

checks the numerical figure data and PDF generation for both deterministic specifications using the aggregated rejection frequencies.

The simulation supplement verification script

```r
source("code/tests/test_simulation_supplement.R")
```

checks the numerical results of the simulation supplement and generated output.

Both scripts are intended to be executed from the repository root after generating the corresponding output.

## Contact

Sebastian Veldhuis (sebvellu@outlook.com)