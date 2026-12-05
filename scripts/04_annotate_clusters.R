# Step 9: Cluster marker discovery and cell-type annotation (Figure 2)
library(tidyverse)
library(Seurat)
library(patchwork)
library(dittoSeq)

# Part A: Load object and find cluster markers
seu_obj <- readRDS("outputs/rds/clustered_data.rds")
Idents(seu_obj) <- "seurat_clusters"
cat("Loaded:", ncol(seu_obj), "cells,", nlevels(Idents(seu_obj)), "clusters\n")

DefaultAssay(seu_obj) <- "SCT"

# Make the 8 SCT models comparable before testing
seu_obj <- PrepSCTFindMarkers(seu_obj, verbose = TRUE)

all_markers <- FindAllMarkers(
    seu_obj,
    assay = "SCT",
    only.pos = TRUE,
    min.pct = 0.25,
    logfc.threshold = 0.5,
    recorrect_umi = FALSE,
    verbose = TRUE
)

# Natural-log fold change, as in the paper (|logeFC| > 0.5, adj P < 0.05)
all_markers <- all_markers |>
    mutate(avg_logeFC = avg_log2FC * log(2)) |>
    filter(avg_logeFC > 0.5, p_val_adj < 0.05) |>
    arrange(cluster, desc(avg_logeFC))

write.csv(all_markers, "outputs/tables/04_cluster_markers.csv", row.names = FALSE)

top5_markers <- all_markers |> group_by(cluster) |> slice_head(n = 5) |> ungroup()
write.csv(top5_markers, "outputs/tables/04_top5_markers_per_cluster.csv", row.names = FALSE)

top3_summary <- all_markers |>
    group_by(cluster) |>
    slice_head(n = 3) |>
    summarise(top3_genes = paste(gene, collapse = ", "), .groups = "drop")
write.csv(top3_summary, "outputs/tables/04_top3_markers_summary.csv", row.names = FALSE)
print(top3_summary, n = 35)

# Part B: Canonical marker DotPlot, FeaturePlots, module scores
present <- function(genes) intersect(genes, rownames(seu_obj[["SCT"]]))

canonical_markers <- c(
    "elav", "nSyb", "brp",                                    # neurons
    "repo", "nrv2", "Eaat1", "alrm", "Gat", "Gs2",            # glia / astrocytes
    "moody", "Indy", "Tret1", "Mdr65", "SPARC",               # surface glia
    "ey", "prt", "sNPF", "Dop1R1", "Dop1R2", "Pka-C1", "mub", # Kenyon cells
    "ninaE", "Arr1", "Arr2",                                  # photoreceptors
    "ChAT", "VAChT", "VGlut1", "Gad1", "VGAT",                # neurotransmitters
    "Vmat", "ple", "DAT", "Ddc", "SerT", "Tdc2",              # monoaminergic
    "Tk", "AstA", "AstC", "Ms", "Crz", "Pdf",                 # neuropeptides
    "acj6", "hth", "Lim1", "vvl"
)

# Genes not found in the data (skipped by present())
setdiff(canonical_markers, rownames(seu_obj[["SCT"]]))

p_dot <- DotPlot(seu_obj, features = present(canonical_markers), assay = "SCT") +
    RotatedAxis() +
    ggtitle("Canonical Drosophila Brain Markers (res = 0.4)")
ggsave("figures/04_canonical_markers_dotplot.png", p_dot,
       width = 16, height = 9, dpi = 300, bg = "white")

hallmark_genes <- c("nSyb", "repo", "Eaat1", "alrm", "Tret1", "ninaE",
                    "VGlut1", "Gad1", "VAChT", "Vmat", "Tk", "Pka-C1")
p_feat <- FeaturePlot(seu_obj, features = present(hallmark_genes), ncol = 4, raster = TRUE)
ggsave("figures/04_key_markers_featureplot.png", p_feat,
       width = 16, height = 11, dpi = 300, bg = "white")

seu_obj <- AddModuleScore(seu_obj, features = list(present(c("ey", "prt", "sNPF", "Dop1R1", "Pka-C1", "mub"))), name = "Kenyon_score")
seu_obj <- AddModuleScore(seu_obj, features = list(present(c("repo", "nrv2", "Gs2", "alrm", "Tret1"))), name = "Glia_score")
seu_obj <- AddModuleScore(seu_obj, features = list(present(c("VGlut1", "nSyb", "brp"))), name = "Glutamatergic_score")
seu_obj <- AddModuleScore(seu_obj, features = list(present(c("Gad1", "VGAT", "nSyb"))), name = "GABAergic_score")

p_mod <- FeaturePlot(
    seu_obj,
    features = c("Kenyon_score1", "Glia_score1", "Glutamatergic_score1", "GABAergic_score1"),
    ncol = 2, raster = TRUE
)
ggsave("figures/04_module_scores.png", p_mod, width = 11, height = 9, dpi = 300, bg = "white")

# Check: glia vs neurons (repo vs nSyb) used to validate glial / neuronal calls
p_vln_check <- VlnPlot(seu_obj, features = c("repo", "nSyb"),
                       idents = c("9", "10", "14", "20", "24", "31", "33"), pt.size = 0)
ggsave("figures/04_repo_nSyb_check.png", p_vln_check, width = 12, height = 5, dpi = 300, bg = "white")

# Part C: Annotation table (top3 markers + DotPlot + repo/nSyb check + paper Fig. 2)
# Marker-based calls: clusters named "Unresolved neurons" need finer markers or a
cluster_annotations <- tribble(
    ~cluster, ~cell_type,                                  ~broad_cell_type,
    "0",  "GABAergic neurons (Gad1+/VGAT+)",               "GABAergic neurons",
    "1",  "Neurons (toy+/scro+)",                          "Unresolved neurons",
    "2",  "Central brain neurons (pros+/dati+)",           "Unresolved neurons",
    "3",  "Cholinergic neurons (spab+/jeb+)",              "Cholinergic neurons",
    "4",  "Glutamatergic neurons 1 (VGlut1+)",             "Glutamatergic neurons",
    "5",  "Glutamatergic neurons 2 (VGlut1+/Nplp1+)",      "Glutamatergic neurons",
    "6",  "Cholinergic neurons (ChT+)",                    "Cholinergic neurons",
    "7",  "Kenyon cells (prt+/ey+)",                       "Kenyon cells",
    "8",  "Olfactory projection neurons (acj6+)",          "Olfactory / optic neurons",
    "9",  "Neurons (Obp44a+/CG15201+)",                    "Unresolved neurons",
    "10", "Neurons (rumpel+/CG16743+)",                    "Unresolved neurons",
    "11", "Peptidergic neurons (Dh31+)",                   "Peptidergic neurons",
    "12", "Neurons (Pka-C3+)",                             "Unresolved neurons",
    "13", "Neurons (CNMaR+/Drgx+)",                        "Unresolved neurons",
    "14", "Eaat1+ neurons (Eaat1+/Galm1+/nSyb+)",          "Eaat1+ neurons",
    "15", "Dopaminergic neurons (Vmat+/ple+/DAT+)",        "Dopaminergic neurons",
    "16", "Optic lobe neurons (DIP-theta+)",               "Olfactory / optic neurons",
    "17", "Optic lobe neurons (bi+)",                      "Olfactory / optic neurons",
    "18", "Neurons (CG18598+)",                            "Unresolved neurons",
    "19", "Neurons (CG15537+/bma+)",                       "Unresolved neurons",
    "20", "Surface glia (pippin+/CG8837+)",                "Surface glia",
    "21", "Photoreceptors (ninaA+/Arr1+)",                 "Photoreceptors",
    "22", "Peptidergic neurons (AstC+/sNPF+)",             "Peptidergic neurons",
    "23", "Peptidergic neurons (AstA+)",                   "Peptidergic neurons",
    "24", "Neurons (Cpr72Ec+/Pdh+)",                       "Unresolved neurons",
    "25", "Peptidergic neurons (CCHa2+)",                  "Peptidergic neurons",
    "26", "Unresolved (Mcm5+/Poxn+)",                      "Unresolved neurons",
    "27", "Peptidergic neurons (Ms+)",                     "Peptidergic neurons",
    "28", "Neurons (CG15537+/Nep1+)",                      "Unresolved neurons",
    "29", "Clock neurons (tim+/Fer2+)",                    "Clock neurons",
    "30", "Neurons (KaiR1D+)",                             "Unresolved neurons",
    "31", "Neurons (Sr-CI+/lectin-24Db+)",                 "Unresolved neurons",
    "32", "Neurons (kn+)",                                 "Unresolved neurons",
    "33", "Astrocytes (Gat+/alrm+/Eaat1+)",                "Astrocytes",
    "34", "Neurons (Lmx1a+)",                              "Unresolved neurons"
)

cell_counts <- as.data.frame(table(seu_obj$seurat_clusters))
colnames(cell_counts) <- c("cluster", "n_cells")
cell_counts$cluster <- as.character(cell_counts$cluster)

annot_table <- cluster_annotations |>
    left_join(cell_counts, by = "cluster") |>
    left_join(mutate(top3_summary, cluster = as.character(cluster)), by = "cluster") |>
    mutate(cluster_label = paste0("C", cluster, ": ", cell_type))

write.csv(annot_table, "outputs/tables/04_cluster_annotations.csv", row.names = FALSE)
print(annot_table, n = 35)

idx <- match(as.character(seu_obj$seurat_clusters), annot_table$cluster)
seu_obj$cell_type       <- annot_table$cell_type[idx]
seu_obj$broad_cell_type <- factor(annot_table$broad_cell_type[idx])
seu_obj$cluster_label   <- factor(annot_table$cluster_label[idx], levels = annot_table$cluster_label)

# Check: no cell should be left without a label
sum(is.na(seu_obj$cell_type))   # should be 0
table(seu_obj$broad_cell_type)

## Part D: Annotated UMAPs (Figure 2)

p_umap_broad <- dittoDimPlot(
    seu_obj, var = "broad_cell_type", reduction.use = "umap",
    size = 0.35, do.label = TRUE, labels.size = 3.2, labels.repel = TRUE
) + ggtitle(paste0("Drosophila Brain Atlas (Broad Cell Types, ", ncol(seu_obj), " cells)"))
ggsave("figures/04_umap_broad_cell_types.png", p_umap_broad,
       width = 12, height = 8.5, dpi = 300, bg = "white")

# Numbered clusters on the plot, legend maps each number to its name
pal <- scales::hue_pal()(35)[((0:34) * 13) %% 35 + 1]
names(pal) <- as.character(0:34)

p_umap_fig2 <- DimPlot(seu_obj, reduction = "umap", group.by = "seurat_clusters",
                       label = TRUE, repel = TRUE, label.size = 4, raster = TRUE) +
    scale_color_manual(values = pal, labels = annot_table$cluster_label) +
    guides(color = guide_legend(ncol = 1, override.aes = list(size = 3))) +
    ggtitle(paste0("UMAP of ", ncol(seu_obj), " Drosophila Brain Cells (res = 0.4)")) +
    theme(legend.text = element_text(size = 8))
ggsave("figures/04_umap_annotated_clusters.png", p_umap_fig2,
       width = 15, height = 9, dpi = 300, bg = "white")

Idents(seu_obj) <- "seurat_clusters"

saveRDS(seu_obj, "outputs/rds/annotated_data.rds")
