# Generate the critical value table of the paper.
#
# Run from the repository root. The script only requires the table
# fragments in output/tables/critical_values/, which are part of the
# repository.

source("code/R/paper_table.R")

file <- "output/tables/cv_fixb_5pct.tex"

writeLines(
    paper_critical_value_latex(paper_critical_values()),
    file
)

stopifnot(file.info(file)$size > 0)

cat("Table generated:", file, "\n")
