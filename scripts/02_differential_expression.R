# Mesenchymal minus proneural differential expression.
library(limma)
library(tidyverse)
# Set up your design matrix ----
keep_mp <- subtype2 %in% c("Mesenchymal", "Proneural")
expr_mp <- expr2[, keep_mp]
subtype_mp <- subtype2[keep_mp]
group <- factor(subtype_mp)
design <- model.matrix(~0 + group)
colnames(design) <- levels(group)

# Model mean-variance trend and fit linear model to data ----
# fit a linear model to your data
fit <- lmFit(expr_mp, design)

# Contrast matrix ----
contrast.matrix <- makeContrasts(Subtype = Mesenchymal - Proneural,
                                 levels=design)

# extract the linear model fit -----
fits <- contrasts.fit(fit, contrast.matrix)
#get bayesian stats for your linear model fit
ebFit <- eBayes(fits)


fdr.cutoff <- 0.01
lfc.cutoff <- 1
myTopHits <- topTable(ebFit, adjust.method = "BH", coef = 1, number = Inf, sort.by = "logFC")
myTopHits.df <- as_tibble(myTopHits, rownames = "geneID")
results <- decideTests(ebFit, method = "global", adjust.method = "BH", p.value = fdr.cutoff, lfc = lfc.cutoff)
diffGenes <- expr_mp[results[,1] != 0, , drop = FALSE]
write_csv(myTopHits.df, "results/differential_expression.csv")
write_csv(as_tibble(diffGenes, rownames = "geneID"), "results/deg_expression.csv")
vplot <- ggplot(myTopHits.df) +
  aes(
    y = -log10(adj.P.Val),
    x = logFC,
    colour = abs(logFC) >= lfc.cutoff & adj.P.Val <= fdr.cutoff
  ) +
  geom_point(size = 2) +
  geom_hline(
    yintercept = -log10(fdr.cutoff),
    linetype = "longdash",
    colour = "grey"
  ) +
  geom_vline(
    xintercept = lfc.cutoff,
    linetype = "longdash",
    colour = "#BE684D"
  ) +
  geom_vline(
    xintercept = -lfc.cutoff,
    linetype = "longdash",
    colour = "#2C467A"
  ) +
  labs(
    title = "Volcano plot",
    subtitle = "Mesenchymal vs. Proneural GBM",
    x = "Log2 fold change",
    y = "-Log10 adjusted p-value"
  ) +
  theme_bw()

ggsave("results/volcano.png", vplot, width = 8, height = 6, dpi = 300)
