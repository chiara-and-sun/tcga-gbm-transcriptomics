# Correlation-based hierarchical clustering of DEGs.
library(gplots)
stopifnot(nrow(diffGenes) >= 2, ncol(diffGenes) >= 2)
clustRows <- hclust(as.dist(1-cor(t(diffGenes), method="pearson")), method="complete")
clustColumns <- hclust(as.dist(1-cor(diffGenes, method="spearman")), method="complete")
module.assign <- cutree(clustRows, k=2)
module.color <- rainbow(2, start=0.1, end=0.9)[module.assign]
write_csv(tibble(geneID=names(module.assign), module=as.integer(module.assign)), "results/gene_modules.csv")
for (label in c("sample", "subtype")) {
  png(paste0("results/deg_heatmap_", label, ".png"), width=3000, height=2400, res=200)
  heatmap.2(diffGenes, Rowv=as.dendrogram(clustRows), Colv=as.dendrogram(clustColumns),
    RowSideColors=module.color, col=bluered(75), scale="row", labRow=NA,
    labCol=if (label == "sample") colnames(diffGenes) else subtype_mp,
    density.info="none", trace="none", cexCol=0.5, margins=c(8, 5))
  dev.off()
}
