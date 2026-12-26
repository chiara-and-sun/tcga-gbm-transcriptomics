# Retrieve TCGA GBM expression and align subtype metadata.
library(curatedTCGAData)
library(SummarizedExperiment)
library(MultiAssayExperiment)
library(tidyverse)

gbm <- curatedTCGAData(
    diseaseCode = "GBM",
    assays = "RNASeq2GeneNorm",
    version = "2.1.1",
    dry.run = FALSE
)

# RNASeq2GeneNorm (dataset version 2.1.1) contains
# upper-quartile-normalized, log2-transformed
# RSEM TPM gene expression values.
# No additional log transformation is required.
#
# Reference:
# https://waldronlab.io/curatedTCGAData/reference/curatedTCGAData.html

expr <- assay(gbm)

expr.clean <- expr[rowSums(!is.finite(expr)) == 0, ]

subtype <- colData(gbm)$Original.Subtype

expr_patient_ids <- substr(colnames(expr.clean), 1, 12)

idx <- match(expr_patient_ids, rownames(colData(gbm)))

expr_matched <- expr.clean[, !is.na(idx)]
subtype <- colData(gbm)[idx[!is.na(idx)], "Original.Subtype"]

keep <- !is.na(subtype)

expr2 <- expr_matched[, keep]
subtype2 <- subtype[keep]
sampleName <- colnames(expr2)


stopifnot(ncol(expr2) == length(subtype2), !anyDuplicated(rownames(expr2)))
pca.res <- prcomp(t(expr2), scale. = FALSE)
pc.per <- round(100 * pca.res$sdev^2 / sum(pca.res$sdev^2), 1)
pca.res.df <- as_tibble(pca.res$x) %>% mutate(subtype = subtype2, sample = sampleName)
p <- ggplot(pca.res.df, aes(PC1, PC2, color = subtype)) +
  geom_point(size = 3) + labs(title = "PCA of TCGA glioblastoma", x = paste0("PC1 (", pc.per[1], "%)"), y = paste0("PC2 (", pc.per[2], "%)")) + theme_bw() + coord_fixed()
ggsave("results/pca.png", p, width = 8, height = 6, dpi = 300)
write_csv(pca.res.df, "results/pca_scores.csv")
