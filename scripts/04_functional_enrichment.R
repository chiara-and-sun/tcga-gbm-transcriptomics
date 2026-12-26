# Load packages ----
library(tidyverse)
library(limma)
library(gplots) #for heatmaps

library(GSEABase) #functions and methods for Gene Set Enrichment Analysis
library(Biobase) #base functions for bioconductor; required by GSEABase
library(GSVA) #Gene Set Variation Analysis, a non-parametric and unsupervised method for estimating variation of gene set enrichment across samples.
library(gprofiler2) #tools for accessing the GO enrichment results using g:Profiler web resources
library(clusterProfiler) # provides a suite of tools for functional enrichment analysis
library(msigdbr) # access to msigdb collections directly within R
library(enrichplot) # great for making the standard GSEA enrichment plots

# Carry out GO enrichment using gProfiler2 ----
# Define background as all genes successfully tested by limma
background.genes <- rownames(ebFit$coefficients)[
  is.finite(ebFit$p.value[, 1])
]

length(background.genes)
# use topTable result to pick the top genes for carrying out a Gene Ontology (GO) enrichment analysis
myTopHits <- topTable(
  ebFit,
  adjust.method = "BH",
  coef = 1,
  number = 50,
  sort.by = "logFC",
  p.value = fdr.cutoff,
  lfc = lfc.cutoff
)
gost.res <- gost(
  query = rownames(myTopHits),
  organism = "hsapiens",
  correction_method = "fdr",
  custom_bg = background.genes,
  domain_scope = "custom"
)
# produce an interactive manhattan plot of enriched GO terms
#set interactive=FALSE to get plot for publications
mygostplot <- gostplot(gost.res, interactive = FALSE, capped = FALSE)
# produce a publication quality static manhattan plot with specific GO terms highlighted
highlight.terms <- c(
  "TF:M03565",          # SLUG motif
  "TF:M11155",          # ITF-2 motif
  "WP:WP4304",         # Oligodendrocyte differentiation
  "REAC:R-HSA-8948216", # Collagen chain trimerization
  "GO:0022008"         # Neurogenesis
)
ggsave("results/mygostplot.png", publish_gostplot(mygostplot, highlight.terms[ highlight.terms %in% gost.res$result$term_id]), width=12, height=7, dpi=300)

allDEGs <- topTable(
  ebFit,
  coef = 1,
  number = Inf,
  adjust.method = "BH",
  p.value = fdr.cutoff,
  lfc = lfc.cutoff
)

mes.genes <- rownames(allDEGs)[allDEGs$logFC > 0]
pro.genes <- rownames(allDEGs)[allDEGs$logFC < 0]

length(mes.genes)
length(pro.genes)

gost.mes <- gost(
  query = mes.genes,
  organism = "hsapiens",
  correction_method = "fdr",
  custom_bg = background.genes,
  domain_scope = "custom"
)
mygostplot_m <- gostplot(gost.mes, interactive = FALSE, capped = FALSE)
highlight.mes <- c(
  "GO:0006955", # Immune response
  "GO:0006954", # Inflammatory response
  "GO:0001816", # Cytokine production
  "GO:0042110", # T cell activation
  "GO:0050900", # Leukocyte migration
  "GO:0030198"  # Extracellular matrix organization
)
ggsave("results/mygostplot_m.png", publish_gostplot(mygostplot_m, highlight.mes[ highlight.mes %in% gost.mes$result$term_id]), width=12, height=7, dpi=300)

gost.pro <- gost(
  query = pro.genes,
  organism = "hsapiens",
  correction_method = "fdr",
  custom_bg = background.genes,
  domain_scope = "custom",
  evcodes = TRUE
)
mygostplot_p <- gostplot(gost.pro, interactive = FALSE, capped = FALSE)
highlight.pro <- c(
  "GO:0007399", # Nervous system development
  "GO:0007268", # Chemical synaptic transmission
  "GO:0050808", # Synapse organization
  "GO:0022008", # Neurogenesis
  "GO:0048709", # Oligodendrocyte differentiation
  "GO:0098813"  # Nuclear chromosome segregation
)
ggsave("results/mygostplot_p.png", publish_gostplot(mygostplot_p, highlight.pro[ highlight.pro %in% gost.pro$result$term_id]), width=12, height=7, dpi=300)

# Perform GSEA using clusterProfiler ----
# use the msigdb package to access up-to-date collections
msigdbr_species()
hs_gsea <- msigdbr(species = "Homo sapiens") #gets all collections/signatures with human gene IDs
x <- hs_gsea %>%
  dplyr::distinct(gs_collection, gs_subcollection) %>%
  dplyr::arrange(gs_collection, gs_subcollection)

# choose a specific msigdb collection/subcollection
hs_gsea_c2 <- msigdbr(species = "Homo sapiens", # change depending on species your data came from
                      collection = "C2") %>% # choose your msigdb collection of interest
  dplyr::select(gs_name, gene_symbol) #just get the columns corresponding to signature name and gene symbols of genes in each signature

mydata <- topTable(ebFit, adjust.method = "BH", coef=1, number=Inf)
mydata.df <- mydata %>%
  as_tibble(rownames = "geneID")
mydata.df <- arrange(mydata.df, geneID)
# Pull out just the columns corresponding to gene symbols and LogFC for at least one pairwise comparison for the enrichment analysis
mydata.df.sub <- dplyr::select(mydata.df, geneID, logFC)
# construct a named vector
mydata.gsea <- mydata.df.sub$logFC
names(mydata.gsea) <- as.character(mydata.df.sub$geneID)
mydata.gsea <- sort(mydata.gsea, decreasing = TRUE)

# run GSEA using the 'GSEA' function from clusterProfiler
set.seed(123) #set a random seed so that we can reproducible ordering for our GSEA results below
myGSEA.res <- GSEA(mydata.gsea, TERM2GENE=hs_gsea_c2, verbose=FALSE)
myGSEA.df <- as_tibble(myGSEA.res@result)
write_csv(myGSEA.df, "results/gsea.csv")

# view results as an interactive table


# create enrichment plots using the enrichplot package
if (nrow(myGSEA.df) >= 3) gseaplot2(myGSEA.res,
          geneSetID = c(1, 3), #can choose multiple signatures to overlay in this plot
          pvalue_table = FALSE, #can set this to FALSE for a cleaner plot
          #title = myGSEA.res$Description[14]
) #can also turn off this title

# add a variable to this result that matches enrichment direction with phenotype
myGSEA.df <- myGSEA.df %>%
  mutate(phenotype = case_when(
    NES > 0 ~ "mesenchymal",
    NES < 0 ~ "proneural"))

# create 'bubble plot' to summarize y signatures across x phenotypes
ggplot(head(myGSEA.df, 20), aes(x=phenotype, y=ID)) +
  geom_point(aes(size=setSize, color = NES, alpha=-log10(p.adjust))) +
  scale_color_gradient(low="blue", high="red") +
  theme_bw()

# Competitive gene set enrichment using CAMERA ----
# Use externally defined MSigDB canonical pathways
# to avoid circular inference from testing gene sets
# selected using the same differential expression data.
#
# CAMERA evaluates competitive gene set enrichment
# while accounting for inter-gene correlation.

# Load externally defined canonical pathways
C2CP <- getGmt(
  "data/c2.cp.v2026.1.Hs.symbols.gmt.txt",
  geneIdType = SymbolIdentifier()
)

C2CP <- geneIds(C2CP)

# Match pathway genes to the expression matrix
camera.index <- limma::ids2indices(
  C2CP,
  rownames(expr_mp)
)

# Retain pathways containing 5–500 measured genes
camera.index <- camera.index[
  lengths(camera.index) >= 5 &
    lengths(camera.index) <= 500
]

# Run CAMERA using the full expression matrix
camera.res <- limma::camera(
  y = expr_mp,
  index = camera.index,
  design = design,
  contrast = contrast.matrix[,1]
)

# Convert results to tibble
camera.df <- tibble::as_tibble(
  camera.res,
  rownames = "setName"
)

# Assign subtype based on direction
camera.df <- camera.df %>%
  mutate(
    phenotype = case_when(
      Direction == "Up" ~ "mesenchymal",
      Direction == "Down" ~ "proneural"
    )
  )

# Filter significant pathways
camera.sig <- camera.df %>%
  dplyr::filter(FDR <= 0.01) %>%
  dplyr::arrange(FDR)

write_csv(camera.sig, "results/camera_significant.csv")
write_csv(camera.df, "results/camera_all.csv")

# Single sample GSEA using the GSVA package----
# the GSVA package offers a different way of approaching functional enrichment analysis.
# A few comments about the approach:
# In contrast to most GSE methods, GSVA performs a change in coordinate systems,
# transforming the data from a gene by sample matrix to a gene set (signature) by sample matrix.
# this allows for the evaluation of pathway enrichment for each sample.
# the method is both non-parametric and unsupervised
# bypasses the conventional approach of explicitly modeling phenotypes within enrichment scoring algorithms.
# focus is therefore placed on the RELATIVE enrichment of pathways across the sample space rather than the absolute enrichment with respect to a phenotype.
# however, with data with a moderate to small sample size (< 30), other GSE methods that explicitly include the phenotype in their model are more likely to provide greater statistical power to detect functional enrichment.

# first, we build a GSVA parameter object
gsvapar <- gsvaParam(exprData = expr_mp,
                     geneSets = C2CP,
                     minSize=5, maxSize=500,
                     maxDiff=TRUE)
GSVA.res.C2CP <- gsva(gsvapar)
# Apply linear model to GSVA result
fit.C2CP <- lmFit(GSVA.res.C2CP, design)

fit.C2CP <- contrasts.fit(
  fit.C2CP,
  contrast.matrix
)

ebFit.C2CP <- eBayes(fit.C2CP)

# use topTable and decideTests functions to identify the differentially enriched gene sets
write.csv(GSVA.res.C2CP, "results/gsva_scores.csv")
write.csv(topTable(ebFit.C2CP, number=Inf), "results/gsva_limma.csv")
topPaths.C2CP <- topTable(ebFit.C2CP, adjust.method = "BH", coef=1, number=50, sort.by="logFC")
res.C2CP <- decideTests(ebFit.C2CP, method="global", adjust.method="BH", p.value=0.05)
# the summary of the decideTests result shows how many sets were enriched in induced and repressed genes in all sample types
summary(res.C2CP)

# pull out the gene sets that are differentially enriched between groups
diffSets.C2CP <- GSVA.res.C2CP[res.C2CP[,1] !=0,]
head(diffSets.C2CP)
dim(diffSets.C2CP)

# make a heatmap of differentially enriched gene sets
if (nrow(diffSets.C2CP) >= 2) {
hr.C2CP <- hclust(as.dist(1-cor(t(diffSets.C2CP), method="pearson")), method="complete") #cluster rows by pearson correlation
hc.C2CP <- hclust(as.dist(1-cor(diffSets.C2CP, method="spearman")), method="complete") #cluster columns by spearman correlation

# Cut the resulting tree and create color vector for clusters.  Vary the cut height to give more or fewer clusters, or you the 'k' argument to force n number of clusters
mycl.C2CP <- cutree(hr.C2CP, k=2)
mycolhc.C2CP <- rainbow(length(unique(mycl.C2CP)), start=0.1, end=0.9)
mycolhc.C2CP <- mycolhc.C2CP[as.vector(mycl.C2CP)]

myheatcol <- colorRampPalette(colors=c("yellow","white","blue"))(100)
# plot the hclust results as a heatmap
png("results/gsva_heatmap_sample.png", width=3000, height=2400, res=200)
heatmap.2(diffSets.C2CP, 
          Rowv=as.dendrogram(hr.C2CP), 
          Colv=as.dendrogram(hc.C2CP),
          col=myheatcol, scale="row",
          density.info="none", trace="none",
          cexRow=0.9, cexCol=1, margins=c(10,14)) # Creates heatmap for entire data set where the obtained clusters are indicated in the color bar.

dev.off()
diffSets.C2CP.st <- diffSets.C2CP
colnames(diffSets.C2CP.st) <- subtype_mp
png("results/gsva_heatmap_subtype.png", width=3000, height=2400, res=200)
heatmap.2(diffSets.C2CP.st, 
          Rowv=as.dendrogram(hr.C2CP), 
          Colv=as.dendrogram(hc.C2CP),
          col=myheatcol, scale="row",
          density.info="none", trace="none",
          cexRow=0.9, cexCol=1, margins=c(10,14))

dev.off()
}
for (nm in c("gost.res", "gost.mes", "gost.pro")) saveRDS(get(nm), file.path("results", paste0(nm, ".rds")))
