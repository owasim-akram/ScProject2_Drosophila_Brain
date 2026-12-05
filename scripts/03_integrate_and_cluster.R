# Step 7-8: Integration (RPCA on SCT), clustering, UMAP and sample mixing QC
library(tidyverse)
library(Seurat)
library(patchwork)
library(clustree)

options(future.globals.maxSize = 6 * 1024^3)

# Step 7: Integrate across all 8 samples via RPCA on SCT
seu_obj <- readRDS("outputs/rds/dimred_data.rds")
DefaultAssay(seu_obj) <- "SCT"

seu_obj <- IntegrateLayers(
    object = seu_obj,
    assay = "SCT",
    method = RPCAIntegration,
    normalization.method = "SCT",
    orig.reduction = "pca",
    new.reduction = "integrated.rpca",
    dims = 1:30,
    verbose = TRUE
)
gc()
saveRDS(seu_obj, "outputs/rds/integrated_data.rds")

# Step 8: Clustering across resolutions, clustree, UMAP, and sample mixing QC
seu_obj <- FindNeighbors(seu_obj, reduction = "integrated.rpca", dims = 1:30, verbose = FALSE)

res_seq <- seq(0.1, 1.0, by = 0.1)
seu_obj <- FindClusters(seu_obj, resolution = res_seq, verbose = FALSE)

res_cols <- paste0("SCT_snn_res.", res_seq)
cluster_counts <- sapply(res_cols, function(col) length(unique(seu_obj@meta.data[[col]])))
data.frame(resolution = res_seq, n_clusters = cluster_counts)

p_tree <- clustree(seu_obj@meta.data[, res_cols], prefix = "SCT_snn_res.") +
    ggtitle("Cluster Stability Across Resolutions (0.1 - 1.0)")
ggsave("figures/03_clustree.png", p_tree, width = 10, height = 10, dpi = 300, bg = "white")

# Use resolution = 0.4
# and marker DotPlots; gives 35 cluster
seu_obj$seurat_clusters <- seu_obj$SCT_snn_res.0.4
Idents(seu_obj) <- "seurat_clusters"
levels(Idents(seu_obj))
# UMAP
seu_obj <- RunUMAP(seu_obj, reduction = "integrated.rpca", dims = 1:30, verbose = FALSE)

# Mixing diagnostics
p_umap_clusters <- DimPlot(seu_obj, reduction = "umap",
                           label = TRUE, repel = TRUE, raster = TRUE) +
    NoLegend() +
    ggtitle(paste0("Integrated Clusters (res = 0.4, n = ",
                   length(levels(Idents(seu_obj))), ")"))

p_umap_sample <- DimPlot(seu_obj, reduction = "umap", group.by = "orig.ident",
                         shuffle = TRUE, raster = TRUE) +
    ggtitle("Integration Mixing by Sample")

p_umap_sex <- DimPlot(seu_obj, reduction = "umap", group.by = "sex",
                      shuffle = TRUE, raster = TRUE) +
    ggtitle("Mixing by Sex")

p_umap_treat <- DimPlot(seu_obj, reduction = "umap", group.by = "treatment",
                        shuffle = TRUE, raster = TRUE) +
    ggtitle("Mixing by Treatment")

ggsave("figures/03_umap_integration_qc.png",
       (p_umap_clusters | p_umap_sample) / (p_umap_sex | p_umap_treat),
       width = 14, height = 11, dpi = 300, bg = "white")

p_split <- DimPlot(seu_obj, reduction = "umap", split.by = "orig.ident",
                   ncol = 4, raster = TRUE) +
    NoLegend() +
    ggtitle("UMAP Split by Sample")
ggsave("figures/03_umap_split_by_sample.png", p_split,
       width = 16, height = 8, dpi = 300, bg = "white")

# Cluster-by-sample tables
prop_mat <- prop.table(table(seu_obj$seurat_clusters, seu_obj$orig.ident), margin = 1)
write.csv(as.data.frame.matrix(round(prop_mat, 4)), "outputs/tables/03_cluster_sample_proportions.csv")
count_mat <- table(seu_obj$seurat_clusters, seu_obj$orig.ident)
write.csv(as.data.frame.matrix(count_mat), "outputs/tables/03_cluster_sample_counts.csv")

# Save clustered object
saveRDS(seu_obj, "outputs/rds/clustered_data.rds")
