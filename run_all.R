# Run from the repository root: Rscript run_all.R
options(stringsAsFactors=FALSE)
set.seed(123)
dir.create("results", showWarnings=FALSE)
source("scripts/01_public_data.R")
source("scripts/02_differential_expression.R")
source("scripts/03_gene_modules.R")
source("scripts/04_functional_enrichment.R")
writeLines(capture.output(sessionInfo()), "results/session_info.txt")
