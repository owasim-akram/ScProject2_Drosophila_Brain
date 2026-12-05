# Step 5-6: SCTransform Normalization and PCA
library(tidyverse)
library(Seurat)
library(patchwork)
library(dplyr)
library(ggplot2)
options(future.globals.maxSize = 6 * 1024^3)

# Step 5: Load filtered data and run SCTransform per sample
seu_obj <- readRDS("outputs/rds/filtered_data.rds")

# Split RNA assay by sample (8 layers: Female/Male x Cocaine/Sucrose x Rep 1/2)
seu_obj[["RNA"]] <- split(seu_obj[["RNA"]], f = seu_obj$orig.ident)

t0 <- Sys.time()
seu_obj <- SCTransform(
  seu_obj,
  vst.flavor = "v2",
  verbose = FALSE
)
cat("SCTransform finished in", round(difftime(Sys.time(), t0, units = "mins"), 2), "mins\n")
gc()

# Identify the 10 most highly variable genes
top10 <- head(VariableFeatures(seu_obj), 10)
top10

# Step 6: Run PCA and inspect Elbow Plot
DefaultAssay(seu_obj) <- "SCT"
seu_obj <- RunPCA(seu_obj, npcs = 50, verbose = FALSE)

round(seu_obj[["pca"]]@stdev[1:40], 3)

# dimension reductio
DimPlot(seu_obj, reduction = "pca", group.by = "orig.ident", shuffle = TRUE, raster = TRUE)
FeaturePlot(seu_obj, reduction = "pca", features = "percent_mito")
DimHeatmap(seu_obj, dims = 1:12, cells = 500, balanced = TRUE)

# elbow plot
p_elbow <- ElbowPlot(seu_obj, ndims = 50) +
    geom_vline(xintercept = 30, linetype = "dashed", color = "red", linewidth = 1) +
    ggtitle("PCA Elbow Plot (SCT)")
ggsave("figures/02_elbow_plot.png", p_elbow, width = 7, height = 5, dpi = 300, bg = "white")

saveRDS(seu_obj, "outputs/rds/dimred_data.rds")
