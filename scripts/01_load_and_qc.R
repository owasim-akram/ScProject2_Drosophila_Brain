# Step 1-4: Load 10x Data, Metadata, Quality Control, and Filtering
# Paper: https://pmc.ncbi.nlm.nih.gov/articles/PMC8494231/


# Load required packages
library(tidyverse)
library(Seurat)
library(patchwork)
library(Matrix)

# Step 1: Load 10x count matrices for all 8 samples
data_dir <- "data"
datadirs <- list.dirs(path = data_dir, full.names = TRUE, recursive = FALSE)

names(datadirs) <- gsub("_", "-", basename(datadirs))

datadirs

# Read sparse count matrix across all 8 samples
sparse_matrix <- Read10X(data.dir = datadirs)
dim(sparse_matrix)

# Step 2: Create Seurat object (Paper filter: genes in >= 5 cells, >= 300 features)
seu_obj <- CreateSeuratObject(
  counts = sparse_matrix,
  project = "CocaineStudy",
  min.cells = 5,
  min.features = 300
)

dim(seu_obj)

# Add biological metadata columns from sample identity
seu_obj@meta.data <- seu_obj@meta.data |>
    tidyr::separate(
        orig.ident,
        into = c("sex", "treatment", "replicate"),
        sep = "-",
        remove = FALSE
    ) |>
    dplyr::mutate(
        sex_treatment = paste(sex, treatment, sep = "_"),
        treatment = factor(treatment, levels = c("Sucrose", "Cocaine")),
        sex = factor(sex, levels = c("Female", "Male"))
    )

head(seu_obj@meta.data)

# checking if metadata still matches the cells
stopifnot(identical(rownames(seu_obj@meta.data), colnames(seu_obj)))
levels(seu_obj$treatment)   # should be "Sucrose" "Cocaine"
table(seu_obj$sex_treatment, seu_obj$replicate)

# Step 3: Calculate Drosophila QC metrics (^mt: and ^Rp[SL])
seu_obj <- PercentageFeatureSet(
  seu_obj,
  pattern = "^mt:",
  col.name = "percent_mito"
)

seu_obj <- PercentageFeatureSet(
  seu_obj,
  pattern = "^Rp[SL]",
  col.name = "percent_ribo"
)

stopifnot(max(seu_obj$percent_mito) > 0, max(seu_obj$percent_ribo) > 0)
# pre filterinng summery
pre_summary <- seu_obj@meta.data |>
    group_by(orig.ident, sex, treatment, replicate) |>
    summarise(
        n_cells_pre     = n(),
        median_UMI      = median(nCount_RNA),
        median_features = median(nFeature_RNA),
        q99_features    = quantile(nFeature_RNA, 0.99),
        median_pct_mito = median(percent_mito),
        q95_pct_mito    = quantile(percent_mito, 0.95),
        median_pct_ribo = median(percent_ribo),
        .groups = "drop"
    )
# Plot QC metrics before filtering
plot_qc_violins <- function(
        obj,
        features = c("nFeature_RNA", "nCount_RNA", "percent_mito", "percent_ribo"),
        group_by = "sex_treatment",
        ncol = 2
) {
    md <- obj[[]]
    md[[group_by]] <- factor(md[[group_by]])

    pal <- c("#3274a1", "#e1812c", "#3a923a", "#c03d3e",
             "#9372b2", "#845b53", "#d685bd", "#7f7f7f")
    pal <- setNames(pal[seq_len(nlevels(md[[group_by]]))], levels(md[[group_by]]))

    titles <- c(
        nFeature_RNA = "Genes per cell",
        nCount_RNA   = "UMIs per cell",
        percent_mito = "Mitochondrial %",
        percent_ribo = "Ribosomal %"
    )

    plots <- lapply(features, function(feat) {
        ggplot(md, aes(x = .data[[group_by]], y = .data[[feat]], fill = .data[[group_by]])) +
            geom_violin(trim = TRUE, scale = "width", width = 0.85,
                        color = "#3d3d3d", linewidth = 0.55) +
            geom_boxplot(width = 0.065, fill = "#3d3d3d", color = "#3d3d3d",
                         outlier.shape = NA, linewidth = 0.45) +
            stat_summary(fun = median, geom = "point", shape = 21,
                         size = 1.6, fill = "white", color = "white") +
            scale_fill_manual(values = pal) +
            labs(title = titles[[feat]], y = feat) +
            theme_bw(base_size = 11) +
            theme(
                plot.title         = element_text(hjust = 0.5, color = "black"),
                axis.title.x       = element_blank(),
                axis.text.x        = element_text(angle = 90, hjust = 1, vjust = 0.5, color = "black"),
                axis.text.y        = element_text(color = "black"),
                axis.title.y       = element_text(color = "black"),
                panel.border       = element_rect(color = "black", fill = NA, linewidth = 0.7),
                panel.grid.major.y = element_line(color = "#cccccc", linewidth = 0.4),
                panel.grid.major.x = element_blank(),
                panel.grid.minor   = element_blank(),
                legend.position    = "none"
            )
    })

    wrap_plots(plots, ncol = ncol)
}

p_vln_pre <- plot_qc_violins(seu_obj)
ggsave("figures/01_qc_violin_pre.png", p_vln_pre, width = 10, height = 10, dpi = 300, bg = "white")

# Feature Scatter plots
p_sc1 <- FeatureScatter(seu_obj, feature1 = "nCount_RNA",   feature2 = "nFeature_RNA", group.by = "orig.ident", pt.size = 0.2, shuffle = TRUE)
p_sc2 <- FeatureScatter(seu_obj, feature1 = "nFeature_RNA", feature2 = "percent_mito", group.by = "orig.ident", pt.size = 0.2, shuffle = TRUE)
p_sc3 <- FeatureScatter(seu_obj, feature1 = "percent_ribo", feature2 = "percent_mito", group.by = "orig.ident", pt.size = 0.2, shuffle = TRUE)

p_scatter_pre <- (p_sc1 | p_sc2 | p_sc3) +
    plot_layout(guides = "collect") &
    guides(color = guide_legend(override.aes = list(size = 3)))
ggsave("figures/01_qc_scatter_pre.png", p_scatter_pre, width = 16, height = 5.5, dpi = 300, bg = "white")

# Top 20 most expressed genes boxplot
most_expressed_boxplot <- function(object, ngenes = 20) {
  cts <- Seurat::GetAssayData(object, assay = "RNA", layer = "counts")
  cts <- t(cts) / Matrix::colSums(cts) * 100
  medians <- SparseArray::colMedians(cts)
  most_expressed <- order(medians, decreasing = TRUE)[ngenes:1]
  most_exp_matrix <- as.matrix(cts[, most_expressed])
  most_exp_df <- stack(as.data.frame(most_exp_matrix))
  colnames(most_exp_df) <- c("perc_total", "gene")
  ggplot(most_exp_df, aes(x = gene, y = perc_total)) +
    geom_boxplot(outlier.size = 0.3) +
    coord_flip() +
    labs(
      title = paste("Top", ngenes, "Most Highly Expressed Genes"),
      x = NULL,
      y = "% of Total Counts per Cell"
    ) +
    theme_bw()
}

p_top20 <- most_expressed_boxplot(seu_obj, 20)
ggsave("figures/01_most_expressed_genes.png", p_top20, width = 8, height = 6, dpi = 300, bg = "white")

# Step 4: Filter cells per (300 <= nFeature_RNA < 2500)
seu_obj <- subset(
    seu_obj,
    subset = nFeature_RNA >= 300 & nFeature_RNA < 2500 & percent_mito < 5
)
dim(seu_obj)

post_summary <- seu_obj@meta.data |>
    group_by(orig.ident) |>
    summarise(
        n_cells_post = n(),
        median_UMI_post = median(nCount_RNA),
        median_features_post = median(nFeature_RNA),
        median_pct_mito_post = median(percent_mito),
        .groups = "drop"
    )

qc_summary <- left_join(pre_summary, post_summary, by = "orig.ident")
write.csv(qc_summary, "outputs/tables/01_qc_sample_summary.csv", row.names = FALSE)
qc_summary

p_vln_post <- plot_qc_violins(seu_obj)
ggsave("figures/01_qc_violin_post.png", p_vln_post, width = 10, height = 10, dpi = 300, bg = "white")

# Save filtered Seurat object
saveRDS(seu_obj, "outputs/rds/filtered_data.rds")
