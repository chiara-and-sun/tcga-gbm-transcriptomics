install.packages(c("tidyverse","gplots","gprofiler2","msigdbr"))
if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager")
BiocManager::install(c("curatedTCGAData","SummarizedExperiment","MultiAssayExperiment","limma","GSEABase","Biobase","GSVA","clusterProfiler","enrichplot"))
