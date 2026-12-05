set.seed(1011)


#Libraries
library(ggplot2)
library(Seurat)
library(patchwork)
library(DoubletFinder)
library(SingleR)
library(celldex)
library(SeuratWrappers)
library(monocle3)
library(CellChat)

# output folders for figures (PNG and PDF versions kept apart)
dir.create("figures/png", recursive = TRUE, showWarnings = FALSE)
dir.create("figures/pdf", recursive = TRUE, showWarnings = FALSE)
# Directories & setting up
data_dir <- file.path("data", "raw")

rds_files <- list.files(
  "data/raw",
  pattern = "\\.rds$",
  recursive = TRUE,
  full.names = TRUE
)

cat("\n--- Raw .rds files found in data/raw ---\n")
basename(rds_files)



#------------------------------------------------------------------#
####################### WEEK - 1 ###################################
#------------------------------------------------------------------#

# Task 1

# Load the sample files
sample_datas <- list(
  COVID_556 = readRDS(rds_files[grepl("_556_", rds_files)]),
  COVID_557 = readRDS(rds_files[grepl("_557_", rds_files)]),
  COVID_558 = readRDS(rds_files[grepl("_558_", rds_files)]),
  HIP_043   = readRDS(rds_files[grepl("_HIP043_", rds_files)])
)

cat("\n--- Matrices stored in each sample file (COVID_556 shown) ---\n")
names(sample_datas$COVID_556)
cat("\n--- Dimensions of the three matrices for COVID_556 (row 1 = genes, row 2 = cell barcodes) ---\n")
sapply(sample_datas$COVID_556, dim)


# exon matrix = spliced (mature) mRNA -> used for all expression analyses;
# intron/spanning matrices are only used again for the Week 2 bonus
for (s in names(sample_datas)) {
  assign(s, suppressWarnings(CreateSeuratObject(counts = sample_datas[[s]]$exon, project = s)))
}


# Task 2: metadata from Table 1
meta <- data.frame(
  sample    = c("COVID_556", "COVID_557", "COVID_558", "HIP_043"),
  donor     = c("C2", "C3", "C4", "H4"),
  condition = c("COVID", "COVID", "COVID", "Healthy")
)

for (i in 1:nrow(meta)) {
  obj <- get(meta$sample[i])                
  obj$donor     <- meta$donor[i]
  obj$sex       <- "M"
  obj$condition <- meta$condition[i]
  assign(meta$sample[i], obj)               
}

#  Lookup
cat("\n--- First rows of the COVID_556 metadata after adding Table 1 information ---\n")
head(COVID_556@meta.data)
cat("\n--- Number of cells per condition in HIP_043 (check of the metadata) ---\n")
table(HIP_043$condition)

# Sample wise metadata.
all_meta <- rbind(COVID_556@meta.data, COVID_557@meta.data,
                  COVID_558@meta.data, HIP_043@meta.data)

meta_all <- unique(all_meta[, c("orig.ident", "donor", "sex", "condition")])
rownames(meta_all) <- NULL
cat("\n--- Task 2 - metadata per sample (compare with Table 1) ---\n")
print(meta_all)

# Task 3: 
# 3.1 - 
raw_info <- data.frame()

for (s in names(sample_datas)) {
  m <- sample_datas[[s]]
  raw_info <- rbind(raw_info, data.frame(
    sample        = s,
    UMIs_exon     = sum(m$exon),
    UMIs_intron   = sum(m$intron),
    UMIs_spanning = sum(m$spanning),
    cells         = ncol(m$exon),
    genes         = nrow(m$exon)
  ))
}
cat("\n--- Task 3.1 - raw data per sample: UMIs in each matrix, barcodes and genes ---\n")
print(raw_info)


# 3.3 
# Task 3.3: histogram of UMIs per cell for each sample
n_bins <- 50
med <- aggregate(nCount_RNA ~ orig.ident, all_meta, median)

p_umi <- ggplot(all_meta, aes(x = nCount_RNA)) +
  geom_histogram(aes(fill = after_stat(ncount), colour = after_stat(ncount)),
                 bins = n_bins, linewidth = 0.2) +
  geom_vline(data = med, aes(xintercept = nCount_RNA),
             linetype = "dashed", colour = "#E8590C", linewidth = 0.5) +
  scale_x_log10(breaks = c(100, 300, 1000, 3000, 10000, 30000),
                labels = scales::comma) +
  scale_fill_viridis_c(option = "magma", direction = -1, begin = 0.32, end = 0.85,
                       name = "Relative\ndensity") +
  scale_colour_viridis_c(option = "magma", direction = -1, begin = 0.32, end = 0.85,
                         guide = "none") +
  facet_wrap(~ orig.ident, scales = "free_y") +
  labs(title = "Distribution of UMIs per cell barcode",
       subtitle = "Raw exon counts before QC · dashed line = median",
       x = "UMIs per cell (log10)", y = "Number of cells") +
  theme_classic(base_size = 12) +
  theme(plot.title    = element_text(hjust = 0.5, face = "bold"),
        plot.subtitle = element_text(hjust = 0.5, colour = "grey40"),
        strip.background = element_rect(fill = "grey95", colour = NA),
        strip.text    = element_text(face = "bold"))

ggsave("figures/png/task1-3_umi_histogram.png", p_umi, width = 9, height = 6, dpi = 300)
ggsave("figures/pdf/task1-3_umi_histogram.pdf", p_umi, width = 9, height = 6)

# Taks 4 : Save the Seurat object
seurat_list <- list(
  COVID_556 = COVID_556,
  COVID_557 = COVID_557,
  COVID_558 = COVID_558,
  HIP_043   = HIP_043
)

dir.create("data/processed/w1", showWarnings = FALSE)
saveRDS(seurat_list, "data/processed/w1/seurat_list.rds")

#------------------------------------------------------------------#
####################### WEEK - 2 ###################################
#------------------------------------------------------------------#

# Task 1
# Load Week 1 Seurat objects
seurat_list <- readRDS("data/processed/w1/seurat_list.rds")

# Task 5.1.1: 
#Check mitochondrial prefix
genes <- rownames(seurat_list$COVID_556)
cat("\n--- Task 5.1.1 - mitochondrial genes found with the human prefix MT- ---\n")
grep("^MT-", genes, value = TRUE)   # human style: (Mt)
cat("\n--- Mitochondrial genes found with the mouse prefix mt- (should be empty) ---\n")
grep("^mt-", genes, value = TRUE)    # Mouse style : (mt)

# percent of mitochondrial UMIs (MT- %)
for (s in names(seurat_list)) {
  seurat_list[[s]][["percent.mt"]] <- PercentageFeatureSet(seurat_list[[s]], pattern = "^MT-")
}

# Meta-data lookup
for (s in names(seurat_list)) {
  print(paste(s, "Meta-data"))
  print(head(seurat_list[[s]]@meta.data,5), row.names = FALSE)
}

# 5.1.2
# Task 5.1.2: QC metric distributions per sample
# combine metadata of all samples
qc_df <- rbind(seurat_list$COVID_556@meta.data,
               seurat_list$COVID_557@meta.data,
               seurat_list$COVID_558@meta.data,
               seurat_list$HIP_043@meta.data)

# number of genes per cell
p1 <- ggplot(qc_df, aes(x = orig.ident, y = nFeature_RNA, fill = orig.ident)) +
  geom_violin(scale = "width", colour = NA, alpha = 0.85) +
  geom_boxplot(width = 0.12, outlier.shape = NA, fill = "white") +
  scale_y_log10() +
  labs(title = "Genes per cell (log10)", x = "", y = "")

# number of UMIs per cell
p2 <- ggplot(qc_df, aes(x = orig.ident, y = nCount_RNA, fill = orig.ident)) +
  geom_violin(scale = "width", colour = NA, alpha = 0.85) +
  geom_boxplot(width = 0.12, outlier.shape = NA, fill = "white") +
  scale_y_log10() +
  labs(title = "UMIs per cell (log10)", x = "", y = "")

# percentage of mitochondrial UMIs
p3 <- ggplot(qc_df, aes(x = orig.ident, y = percent.mt, fill = orig.ident)) +
  geom_violin(scale = "width", colour = NA, alpha = 0.85) +
  geom_boxplot(width = 0.12, outlier.shape = NA, fill = "white") +
  labs(title = "Mitochondrial UMIs (%)", x = "", y = "")

# same style for all three plots
p_qc <- (p1 | p2 | p3) &
  scale_fill_viridis_d(option = "magma", begin = 0.3, end = 0.85) &
  theme_classic() &
  theme(legend.position = "none",
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.text.x = element_text(angle = 30, hjust = 1))

p_qc <- p_qc + plot_annotation(title = "QC metrics per sample before filtering")

ggsave("figures/png/task5-1-2_qc_violin.png", p_qc, width = 12, height = 5, dpi = 300)
ggsave("figures/pdf/task5-1-2_qc_violin.pdf", p_qc, width = 12, height = 5)



# 5.1.3
# Task 5.1.3: percentiles of QC metrics per sample (to choose cut-offs)
probs <- c(0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99)

qc_quant <- data.frame()

for (s in names(seurat_list)) {
  md <- seurat_list[[s]]@meta.data
  qc_quant <- rbind(qc_quant,
    data.frame(sample = s, metric = "genes", t(quantile(md$nFeature_RNA, probs))),
    data.frame(sample = s, metric = "UMIs",  t(quantile(md$nCount_RNA,   probs))),
    data.frame(sample = s, metric = "mt",    t(round(quantile(md$percent.mt, probs), 1)))
  )
}

cat("\n--- Task 5.1.3 - percentiles of genes, UMIs and %MT per sample (used for the cut-offs) ---\n")
print(qc_quant, row.names = FALSE)

# Task 5.1.3: sorted %MT per sample to justify the mito cut-off
mt_df <- data.frame()
for (s in names(seurat_list)) {
  mt <- sort(seurat_list[[s]]$percent.mt)
  mt_df <- rbind(mt_df, data.frame(sample = s,
                                   rank   = seq_along(mt) / length(mt) * 100,
                                   mt     = mt))
}

p_mt <- ggplot(mt_df, aes(x = rank, y = mt, colour = mt)) +
  geom_point(size = 0.4) +
  geom_hline(yintercept = 20, linetype = "dashed", colour = "red") +
  geom_vline(xintercept = c(75, 95, 99), linetype = "dotted", colour = "grey50") +
  scale_colour_viridis_c(option = "magma", direction = -1, begin = 0.2, end = 0.85) +
  facet_wrap(~ sample) +
  labs(title = "Mitochondrial UMIs per cell (sorted)",
       subtitle = "red line = 20% cut-off; dotted = 75th, 95th, 99th percentile",
       x = "Cells ranked by % MT (percentile)", y = "Mitochondrial UMIs (%)") +
  theme_classic() +
  theme(legend.position = "none",
        plot.title = element_text(hjust = 0.5, face = "bold"),
        plot.subtitle = element_text(hjust = 0.5, colour = "grey40"),
        strip.text = element_text(face = "bold"))

ggsave("figures/png/task5_mt_cutoff.png", p_mt, width = 9, height = 6, dpi = 300)
ggsave("figures/pdf/task5_mt_cutoff.pdf", p_mt, width = 9, height = 6)

# Task 5.1.3: cut-offs per sample and filtering
# cut-offs chosen from the Week 1 UMI histograms and the percentile table:
# min 400 UMIs / 200 genes = dip between empty-barcode peak and cell peak,
# max genes/UMIs ~ 99th percentile (likely doublets), %MT 20 = start of steep rise
cutoffs <- data.frame(
  sample   = c("COVID_556", "COVID_557", "COVID_558", "HIP_043"),
  min_gene = c(200, 200, 200, 200),
  max_gene = c(2500, 3500, 2500, 2500),
  min_umi  = c(400, 400, 400, 400),
  max_umi  = c(7000, 12000, 7500, 6000),
  max_mt   = c(20, 20, 20, 20)
)

seurat_list_filt <- list()

for (i in 1:nrow(cutoffs)) {
  s <- cutoffs$sample[i]
  seurat_list_filt[[s]] <- subset(seurat_list[[s]],
    subset = nFeature_RNA > cutoffs$min_gene[i] &
             nFeature_RNA < cutoffs$max_gene[i] &
             nCount_RNA   > cutoffs$min_umi[i] &
             nCount_RNA   < cutoffs$max_umi[i] &
             percent.mt   < cutoffs$max_mt[i])
}

# Task 5.1.4: number of cells before and after filtering
qc_table <- data.frame(
  sample       = names(seurat_list),
  cells_before = sapply(seurat_list, ncol),
  cells_after  = sapply(seurat_list_filt, ncol)
)
qc_table$removed <- qc_table$cells_before - qc_table$cells_after
cat("\n--- Task 5.1.4 - cells per sample before and after QC filtering ---\n")
print(qc_table, row.names = FALSE)

dir.create("Tables/w2",recursive = TRUE, showWarnings = FALSE)
write.csv(qc_table, "Tables/w2/task5-1-3_qc_table.csv", row.names = FALSE)

dir.create("data/processed/w2", recursive = TRUE, showWarnings = FALSE)
saveRDS(seurat_list_filt, "data/processed/w2/w2_task5-1_filtered.rds")


# Task 5.2: Normalization and feature selection
seurat_list_filt <- readRDS("data/processed/w2/w2_task5-1_filtered.rds")

# Task 5.2.1: normalization
for (s in names(seurat_list_filt)) {
  seurat_list_filt[[s]] <- NormalizeData(seurat_list_filt[[s]],
                                         normalization.method = "LogNormalize",
                                         scale.factor = 10000)
}

# check normalization on genes that are actually expressed
obj    <- seurat_list_filt$HIP_043
counts <- GetAssayData(obj, slot = "counts")
top_g  <- names(sort(rowSums(counts), decreasing = TRUE))[1:5]   # 5 most expressed genes

cat("\n--- Task 5.2.1 - normalization check, HIP_043, 5 most expressed genes x 4 cells ---\n")
print("Raw counts:")
print(as.matrix(counts[top_g, 1:4]))

print("Normalized values:")
print(round(as.matrix(GetAssayData(obj, slot = "data")[top_g, 1:4]), 2))

# Task 5.2.2: 2000 most variable genes per sample
for (s in names(seurat_list_filt)) {
  seurat_list_filt[[s]] <- FindVariableFeatures(seurat_list_filt[[s]],
                                                selection.method = "vst",
                                                nfeatures = 2000)
}

# top 10 variable genes per sample (rows = samples, columns = rank 1-10)
top10_table <- t(sapply(seurat_list_filt, function(x) head(VariableFeatures(x), 10)))
colnames(top10_table) <- paste0("Top", 1:10)
cat("\n--- Task 5.2.2 - top 10 variable genes per sample ---\n")
print(top10_table)
write.csv(top10_table, "Tables/w2/task5-2_top10_variable_genes.csv")

# plot variable genes for all 4 samples and label each sample's top 10
p_list <- list()

for (s in names(seurat_list_filt)) {
  p <- VariableFeaturePlot(seurat_list_filt[[s]])
  p <- LabelPoints(plot = p, points = top10_table[s, ], repel = TRUE, size = 3)
  p_list[[s]] <- p + ggtitle(s) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"),
          legend.position = "bottom")
}

p_var_all <- wrap_plots(p_list, ncol = 2)

ggsave("figures/png/task5-2_variable_genes_all.png", p_var_all, width = 14, height = 11, dpi = 300)
ggsave("figures/pdf/task5-2_variable_genes_all.pdf", p_var_all, width = 14, height = 11)

# checkpoint
saveRDS(seurat_list_filt, "data/processed/w2/w2_task5-2_norm_hvg.rds")



# Task 5.3: 
#doublet detection using  DoubletFinder
# 1-preprocessing) Scale + PCA per sample (DoubletFinder needs this)
# scaled value = (value − mean of the gene) / standard deviation of the gene
seurat_list_filt <- readRDS("data/processed/w2/w2_task5-2_norm_hvg.rds")
for (s in names(seurat_list_filt)) {
  seurat_list_filt[[s]] <- ScaleData(seurat_list_filt[[s]])
  seurat_list_filt[[s]] <- RunPCA(seurat_list_filt[[s]], npcs = 20, verbose = FALSE)
}

# PCA plot per sample (PC1 vs PC2)
p_pca_list <- list()
for (s in names(seurat_list_filt)) {
  p_pca_list[[s]] <- DimPlot(seurat_list_filt[[s]], reduction = "pca") +
    ggtitle(s) + NoLegend() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
}
ggsave("figures/png/task5-3_pca_all.png", wrap_plots(p_pca_list, ncol = 2),
       width = 10, height = 9, dpi = 300)
ggsave("figures/pdf/task5-3_pca_all.pdf", wrap_plots(p_pca_list, ncol = 2),
       width = 10, height = 9)

# PCA coloured by marker genes (T cells, monocytes, B cells, plasmablasts)
# Marker gene expression on PCA (sanity check of the PC space)
# Refered to : Table 2: Marker genes of the cell types in peripheral blood
markers <- c("CD3D", "LYZ", "MS4A1", "IGJ")

p_mark_list <- list()
for (s in names(seurat_list_filt)) {
  for (g in markers) {
    p_mark_list[[paste(s, g)]] <- FeaturePlot(seurat_list_filt[[s]], features = g,
                                              reduction = "pca", pt.size = 0.3) +
      scale_colour_viridis_c(option = "magma", direction = -1) +
      ggtitle(paste(s, "-", g)) +
      theme(plot.title = element_text(hjust = 0.5, size = 10, face = "bold"))
  }
}
ggsave("figures/png/task5-3_pca_markers.png", wrap_plots(p_mark_list, ncol = 4),
       width = 16, height = 15, dpi = 300)
ggsave("figures/pdf/task5-3_pca_markers.pdf", wrap_plots(p_mark_list, ncol = 4),
       width = 16, height = 15)

for (s in names(seurat_list_filt)) {
  print(s)
  print(seurat_list_filt[[s]])
}


# Task 5.3.1: find optimal pK per sample (BCmvn)
best_pK <- c()
p_pk_list <- list()

for (s in names(seurat_list_filt)) {
  sweep_res   <- paramSweep(seurat_list_filt[[s]], PCs = 1:20, sct = FALSE)
  sweep_stats <- summarizeSweep(sweep_res, GT = FALSE)
  bcmvn       <- find.pK(sweep_stats)

  bcmvn$pK <- as.numeric(as.character(bcmvn$pK))
  best_pK[s] <- bcmvn$pK[which.max(bcmvn$BCmetric)]

  p_pk_list[[s]] <- ggplot(bcmvn, aes(x = pK, y = BCmetric)) +
    geom_line() + geom_point() +
    geom_vline(xintercept = best_pK[s], linetype = "dashed", colour = "red") +
    labs(title = s, x = "pK", y = "BCmvn") +
    theme_classic() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
}

p_pk <- wrap_plots(p_pk_list, ncol = 2) +
  plot_annotation(title = "BCmvn across pK values (red = automatic maximum)",
                  theme = theme(plot.title = element_text(hjust = 0.5, face = "bold")))
ggsave("figures/png/task5-3_pK_all.png", p_pk, width = 10, height = 7, dpi = 300)
ggsave("figures/pdf/task5-3_pK_all.pdf", p_pk, width = 10, height = 7)

cat("\n--- Task 5.3.1 - automatic pK (maximum of BCmvn) per sample ---\n")
print(best_pK)   # automatic maxima

# final pK: interior BCmvn peaks (edge maxima at 0.005 / 0.3 excluded)
# 556 and 558 had their maximum at the edge of the tested range (0.005 / 0.3),
# so the interior local maximum was taken instead
best_pK <- c(COVID_556 = 0.04, COVID_557 = 0.16, COVID_558 = 0.05, HIP_043 = 0.16)
saveRDS(best_pK, "data/processed/w2/w2_task5-3_best_pK.rds")


# # Task 5.3.2: run DoubletFinder and remove doublets
# Task 5.3.2: run DoubletFinder and remove doublets
best_pK      <- c(COVID_556 = 0.04, COVID_557 = 0.16, COVID_558 = 0.05, HIP_043 = 0.16)
# Seq-Well arrays have many more wells than loaded cells (Poisson loading),
# and the largest cells were already removed in 5.1 -> 5 % expected doublets
doublet_rate <- 0.05
qc_table     <- read.csv("Tables/w2/task5-1-3_qc_table.csv")

seurat_list_singlet <- list()
n_doublets <- c()

for (s in names(seurat_list_filt)) {
  obj  <- seurat_list_filt[[s]]
  nExp <- round(doublet_rate * ncol(obj))

  obj <- doubletFinder(obj, PCs = 1:20, pN = 0.25, pK = best_pK[[s]],
                       nExp = nExp, reuse.pANN = NULL, sct = FALSE)

  df_col <- grep("^DF.classifications", colnames(obj@meta.data), value = TRUE)
  obj$doublet_class <- obj@meta.data[[df_col]]

  n_doublets[s] <- sum(obj$doublet_class == "Doublet")
  seurat_list_filt[[s]]    <- obj
  seurat_list_singlet[[s]] <- subset(obj, subset = doublet_class == "Singlet")
}

# extend the QC table from Task 5.1
qc_table$doublets_removed <- n_doublets[qc_table$sample]
qc_table$cells_final      <- sapply(seurat_list_singlet, ncol)[qc_table$sample]
cat("\n--- Task 5.3.2 - QC table extended with doublets removed and final cell numbers ---\n")
print(qc_table, row.names = FALSE)

write.csv(qc_table, "Tables/w2/task5-3_qc_table_doublets.csv", row.names = FALSE)
saveRDS(seurat_list_singlet, "data/processed/w2/w2_task5-3_singlets.rds")


# TAsk 5.4 
seurat_list_singlet <- readRDS("data/processed/w2/w2_task5-3_singlets.rds")

#Merge without batch correction
merged_Nbc <- merge(seurat_list_singlet[[1]], y = seurat_list_singlet[-1],
                add.cell.ids = names(seurat_list_singlet))
merged_Nbc <- FindVariableFeatures(merged_Nbc, nfeatures = 2000)
merged_Nbc <- ScaleData(merged_Nbc)
merged_Nbc <- RunPCA(merged_Nbc, npcs = 30, verbose = FALSE)
merged_Nbc <- RunUMAP(merged_Nbc, dims = 1:20)


# Integrate with Seurat’s data integration method
features <- SelectIntegrationFeatures(object.list = seurat_list_singlet, nfeatures = 2000)
anchors <- FindIntegrationAnchors(object.list = seurat_list_singlet, anchor.features = features)
integrated <- IntegrateData(anchorset = anchors)
DefaultAssay(integrated) <- "integrated"
integrated <- ScaleData(integrated)
integrated <- RunPCA(integrated, npcs = 30, verbose = FALSE)
integrated <- RunUMAP(integrated, dims = 1:20)

p_A <- DimPlot(merged_Nbc, group.by = "orig.ident") + ggtitle("A: merged - sample") |
       DimPlot(merged_Nbc, group.by = "condition")  + ggtitle("A: merged - condition")

p_B <- DimPlot(integrated, group.by = "orig.ident") + ggtitle("B: integrated - sample") |
       DimPlot(integrated, group.by = "condition")  + ggtitle("B: integrated - condition")

ggsave("figures/png/task5-4_umap_merge_vs_integrated.png", p_A / p_B, width = 12, height = 10, dpi = 300)
ggsave("figures/pdf/task5-4_umap_merge_vs_integrated.pdf", p_A / p_B, width = 12, height = 10)

saveRDS(merged_Nbc, "data/processed/w2/w2_task5-4_merged.rds")
saveRDS(integrated, "data/processed/w2/w2_task5-4_integrated.rds")


# Bonus: fraction of intronic UMIs per cell, kept vs removed in Task 5.1
rds_files <- list.files("data/raw", pattern = "\\.rds$", full.names = TRUE)

sample_datas <- list(
  COVID_556 = readRDS(rds_files[grepl("_556_", rds_files)]),
  COVID_557 = readRDS(rds_files[grepl("_557_", rds_files)]),
  COVID_558 = readRDS(rds_files[grepl("_558_", rds_files)]),
  HIP_043   = readRDS(rds_files[grepl("_HIP043_", rds_files)])
)

seurat_list_filt <- readRDS("data/processed/w2/w2_task5-1_filtered.rds")   # cells kept after QC

intron_df <- data.frame()

for (s in names(sample_datas)) {
  m     <- sample_datas[[s]]
  total <- colSums(m$exon) + colSums(m$intron) + colSums(m$spanning)
  frac  <- colSums(m$intron) / total

  kept <- colnames(m$exon) %in% colnames(seurat_list_filt[[s]])
  intron_df <- rbind(intron_df, data.frame(sample      = s,
                                           intron_frac = frac,
                                           status      = ifelse(kept, "kept", "removed")))
}

# median intron fraction: kept vs removed
intron_summary <- aggregate(intron_frac ~ sample + status, intron_df, median)
cat("\n--- Bonus - median fraction of intronic UMIs, kept vs removed barcodes ---\n")
print(intron_summary)

dir.create("Tables/w2", recursive = TRUE, showWarnings = FALSE)
write.csv(intron_summary, "Tables/w2/task5-4_bonus_intron_fraction.csv", row.names = FALSE)

# violin plot: kept vs removed per sample
p_intron <- ggplot(intron_df, aes(x = status, y = intron_frac, fill = status)) +
  geom_violin(scale = "width", colour = NA, alpha = 0.85) +
  geom_boxplot(width = 0.12, outlier.shape = NA, fill = "white") +
  scale_fill_manual(values = c(kept = "#4393C3", removed = "#D6604D")) +
  facet_wrap(~ sample, nrow = 1) +
  labs(title = "Fraction of intronic UMIs: kept vs removed cells (Task 5.1)",
       x = NULL, y = "Intronic UMI fraction") +
  theme_classic() +
  theme(legend.position = "none",
        plot.title = element_text(hjust = 0.5, face = "bold"),
        strip.text = element_text(face = "bold"))

ggsave("figures/png/task5-4_bonus_intron_fraction.png", p_intron, width = 12, height = 4, dpi = 300)
ggsave("figures/pdf/task5-4_bonus_intron_fraction.pdf", p_intron, width = 12, height = 4)


# Task 6.1: dimensionality reduction for merged (A) and integrated (B)
merged_Nbc <- readRDS("data/processed/w2/w2_task5-4_merged.rds")
integrated <- readRDS("data/processed/w2/w2_task5-4_integrated.rds")
set.seed(1011)

# 6.1.1 PCA (30 PCs) and elbow plots
merged_Nbc <- RunPCA(merged_Nbc, npcs = 30, verbose = FALSE)
DefaultAssay(integrated) <- "integrated"
integrated <- RunPCA(integrated, npcs = 30, verbose = FALSE)

elbow_plot <- (ElbowPlot(merged_Nbc, ndims = 30) + ggtitle("A: merged")) |
              (ElbowPlot(integrated, ndims = 30) + ggtitle("B: integrated"))
elbow_plot <- elbow_plot & theme_classic() &
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
ggsave("figures/png/task6-1_elbow.png", elbow_plot, width = 10, height = 4, dpi = 300)
ggsave("figures/pdf/task6-1_elbow.pdf", elbow_plot, width = 10, height = 4)


# 6.1.2 recompute UMAP with selected PCs
# elbow at ~PC 9-10, slow decrease until ~PC 18-20 -> 20 PCs kept
n_pcs <- 20  #  until here slow decline no plateau spotted
merged_Nbc <- RunUMAP(merged_Nbc, dims = 1:n_pcs, verbose = FALSE)
integrated <- RunUMAP(integrated, dims = 1:n_pcs, verbose = FALSE)

p_umap <- (DimPlot(merged_Nbc, group.by = "orig.ident") + ggtitle("A: merged")) |
          (DimPlot(integrated, group.by = "orig.ident") + ggtitle("B: integrated"))
p_umap <- p_umap & theme(plot.title = element_text(hjust = 0.5, face = "bold"))
ggsave("figures/png/task6-1_umap.png", p_umap, width = 12, height = 5, dpi = 300)
ggsave("figures/pdf/task6-1_umap.pdf", p_umap, width = 12, height = 5)

# checkpoint
saveRDS(merged_Nbc, "data/processed/w2/w2_task6-1_merged.rds")
saveRDS(integrated, "data/processed/w2/w2_task6-1_integrated.rds")



# Task 6.2.1: Louvain clustering
merged_Nbc <- readRDS("data/processed/w2/w2_task6-1_merged.rds")
integrated <- readRDS("data/processed/w2/w2_task6-1_integrated.rds")
n_pcs <- 20
merged_Nbc <- FindNeighbors(merged_Nbc, dims = 1:n_pcs)
merged_Nbc <- FindClusters(merged_Nbc, resolution = 0.3)

integrated <- FindNeighbors(integrated, dims = 1:n_pcs)
integrated <- FindClusters(integrated, resolution = 0.3)

# number of clusters (should be 7-15)
cat("\n--- Task 6.2.1 - number of Louvain clusters in A (merged) ---\n")
print(length(levels(merged_Nbc$seurat_clusters)))
cat("\n--- Number of Louvain clusters in B (integrated) ---\n")
print(length(levels(integrated$seurat_clusters)))

p_clu <- (DimPlot(merged_Nbc, label = TRUE, label.size = 3, repel = TRUE) + ggtitle("A: merged - Louvain")) |
         (DimPlot(integrated, label = TRUE, label.size = 3, repel = TRUE) + ggtitle("B: integrated - Louvain"))
p_clu <- p_clu & theme(plot.title = element_text(hjust = 0.5, face = "bold"))
ggsave("figures/png/task6-2_louvain_umap.png", p_clu, width = 12, height = 5, dpi = 300)
ggsave("figures/pdf/task6-2_louvain_umap.pdf", p_clu, width = 12, height = 5)
saveRDS(merged_Nbc, "data/processed/w2/w2_task6-2-1_merged_louvain.rds")
saveRDS(integrated, "data/processed/w2/w2_task6-2-1_integrated_louvain.rds")



# Task 6.2.2: Leiden clustering on integrated data and comparison to Louvain
snn <- integrated@graphs$integrated_snn
g   <- igraph::graph_from_adjacency_matrix(snn, mode = "undirected",
                                           weighted = TRUE, diag = FALSE)

leiden_res <- igraph::cluster_leiden(g, objective_function = "modularity",
                                     resolution_parameter = 0.3, n_iterations = 10)
integrated$leiden <- factor(igraph::membership(leiden_res))

cat("\n--- Task 6.2.2 - number of Leiden clusters in B ---\n")
print(length(levels(integrated$leiden)))   # number of Leiden clusters
saveRDS(integrated, "data/processed/w2/w2_task6-2-2_integrated_louvain_leiden.rds")


# cross-table Louvain vs Leiden
cluster_xtab <- table(Louvain = integrated$seurat_clusters, Leiden = integrated$leiden)
cat("\n--- Task 6.2.2 - cross-table Louvain (rows) vs Leiden (columns), number of cells ---\n")
print(cluster_xtab)
write.csv(as.data.frame.matrix(cluster_xtab), "Tables/w2/task6-2_louvain_vs_leiden.csv")

# UMAP: Louvain vs Leiden side by side
p_ll <- (DimPlot(integrated, group.by = "seurat_clusters", label = TRUE, label.size = 3, repel = TRUE) +
           ggtitle("Louvain")) |
        (DimPlot(integrated, group.by = "leiden", label = TRUE, label.size = 3, repel = TRUE) +
           ggtitle("Leiden"))
p_ll <- p_ll & theme(plot.title = element_text(hjust = 0.5, face = "bold"))
ggsave("figures/png/task6-2_louvain_vs_leiden.png", p_ll, width = 12, height = 5, dpi = 300)
ggsave("figures/pdf/task6-2_louvain_vs_leiden.pdf", p_ll, width = 12, height = 5)


# load checkpoints: A with Louvain clusters, B with Louvain + Leiden clusters
merged_Nbc <- readRDS("data/processed/w2/w2_task6-2-1_merged_louvain.rds")
integrated <- readRDS("data/processed/w2/w2_task6-2-2_integrated_louvain_leiden.rds")

# Task 6.2.3: cells per Louvain cluster and sample
tab_A <- table(cluster = merged_Nbc$seurat_clusters, sample = merged_Nbc$orig.ident)
tab_B <- table(cluster = integrated$seurat_clusters, sample = integrated$orig.ident)

cat("\n--- Task 6.2.3 - cells per Louvain cluster and sample: first A (merged), then B (integrated) ---\n")
print(tab_A); print(tab_B)
write.csv(as.data.frame.matrix(tab_A), "Tables/w2/task6-2-3_cells_per_cluster_A.csv")
write.csv(as.data.frame.matrix(tab_B), "Tables/w2/task6-2-3_cells_per_cluster_B.csv")

# share of each sample per cluster (> 0.8 = dominated by one sample)
cat("\n--- Share of each sample per cluster in A (row sums = 1; > 0.8 = dominated) ---\n")
print(round(prop.table(tab_A, margin = 1), 2))
cat("\n--- Share of each sample per cluster in B ---\n")
print(round(prop.table(tab_B, margin = 1), 2))

# check that A cluster 2 and B cluster 2 contain the same cells
stopifnot(ncol(merged_Nbc) == ncol(integrated),
          all(merged_Nbc$orig.ident == integrated$orig.ident))
AB_xtab <- table(A = merged_Nbc$seurat_clusters, B = integrated$seurat_clusters)
cat("\n--- Where the cells of A cluster 2 end up in the clusters of B ---\n")
print(AB_xtab["2", ])



# Task 6.2.4: investigate a sample-dominated cluster
cl_A <- "2"   # cluster in A dominated by one sample (update after 6.2.3)
cl_B <- "2"   # matching separate cluster in B (update after 6.2.3)

# QC metrics per cluster (5.1 metrics)
p_qcA <- VlnPlot(merged_Nbc, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
                 group.by = "seurat_clusters", pt.size = 0, ncol = 3)
p_qcB <- VlnPlot(integrated, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
                 group.by = "seurat_clusters", pt.size = 0, ncol = 3)
ggsave("figures/png/task6-2-4_qc_by_cluster_A.png", p_qcA, width = 14, height = 4, dpi = 300)
ggsave("figures/pdf/task6-2-4_qc_by_cluster_A.pdf", p_qcA, width = 14, height = 4)
ggsave("figures/png/task6-2-4_qc_by_cluster_B.png", p_qcB, width = 14, height = 4, dpi = 300)
ggsave("figures/pdf/task6-2-4_qc_by_cluster_B.pdf", p_qcB, width = 14, height = 4)

# median QC values: chosen cluster vs all other cells
qc_cmp <- function(obj, cl) {
  md <- obj@meta.data
  md$group <- ifelse(md$seurat_clusters == cl, paste("cluster", cl), "other")
  aggregate(cbind(nFeature_RNA, nCount_RNA, percent.mt) ~ group, md, median)
}
cat("\n--- Task 6.2.4 - median genes / UMIs / %MT: A cluster 2 vs all other cells ---\n")
print(qc_cmp(merged_Nbc, cl_A))
cat("\n--- Median genes / UMIs / %MT: B cluster 2 vs all other cells ---\n")
print(qc_cmp(integrated, cl_B))

# marker genes of the cluster vs all other cells (sorted by fold change)
Idents(merged_Nbc) <- "seurat_clusters"
mk_A <- FindMarkers(merged_Nbc, ident.1 = cl_A, only.pos = TRUE)
mk_A <- mk_A[order(-mk_A$avg_log2FC), ]
cat("\n--- Top 20 marker genes of A cluster 2 (sorted by fold change) ---\n")
print(head(mk_A, 20))

DefaultAssay(integrated) <- "RNA"          # markers on original expression, not corrected
Idents(integrated) <- "seurat_clusters"
mk_B <- FindMarkers(integrated, ident.1 = cl_B, only.pos = TRUE)
mk_B <- mk_B[order(-mk_B$avg_log2FC), ]
cat("\n--- Top 20 marker genes of B cluster 2 (sorted by fold change) ---\n")
print(head(mk_B, 20))
DefaultAssay(integrated) <- "integrated"

write.csv(head(mk_A, 50), "Tables/w2/task6-2-4_markers_A.csv")
write.csv(head(mk_B, 50), "Tables/w2/task6-2-4_markers_B.csv")

# Task 6.2.4 (continued): final check, removal and re-clustering

# check canonical markers (Table 2) across clusters of A
DefaultAssay(merged_Nbc) <- "RNA"
p_dot <- DotPlot(merged_Nbc, group.by = "seurat_clusters",
                 features = c("CD3D", "NKG7", "MS4A1", "IGJ", "MZB1",
                              "CD14", "LYZ", "FCGR3A", "FCGR3B", "LTF", "CAMP",
                              "PPBP", "HBB")) + RotatedAxis()
ggsave("figures/png/task6-2-4_markers_dotplot_A.png", p_dot, width = 10, height = 6, dpi = 300)
ggsave("figures/pdf/task6-2-4_markers_dotplot_A.pdf", p_dot, width = 10, height = 6)


# remove cluster 2 (low-quality cells dominated by ambient RNA) from A and B
n_pcs <- 20
# cluster 2: half the genes/UMIs of other cells, normal %MT, mixed Ig/DEFA1B/LYZ
# markers -> low-quality cells dominated by ambient RNA from COVID_558 plasmablasts
bad <- merged_Nbc$seurat_clusters == cl_A     # same cell order in A and B
cat("\n--- Number of cells removed (cluster 2) ---\n")
print(sum(bad))                               # number of cells removed

merged_Nbc <- merged_Nbc[, !bad]
integrated <- integrated[, !bad]

# A: repeat PCA, neighbours, Louvain clustering, UMAP
DefaultAssay(merged_Nbc) <- "RNA"
merged_Nbc <- ScaleData(merged_Nbc)
merged_Nbc <- RunPCA(merged_Nbc, npcs = 30, verbose = FALSE)
merged_Nbc <- FindNeighbors(merged_Nbc, dims = 1:n_pcs)
merged_Nbc <- FindClusters(merged_Nbc, resolution = 0.3)
merged_Nbc <- RunUMAP(merged_Nbc, dims = 1:n_pcs, verbose = FALSE)

# B: repeat on the integrated assay
DefaultAssay(integrated) <- "integrated"
integrated <- ScaleData(integrated)
integrated <- RunPCA(integrated, npcs = 30, verbose = FALSE)
integrated <- FindNeighbors(integrated, dims = 1:n_pcs)
integrated <- FindClusters(integrated, resolution = 0.3)
integrated <- RunUMAP(integrated, dims = 1:n_pcs, verbose = FALSE)

# number of clusters (should be 7-15)
cat("\n--- Number of Louvain clusters in A after removal ---\n")
print(length(levels(merged_Nbc$seurat_clusters)))
cat("\n--- Number of Louvain clusters in B after removal ---\n")
print(length(levels(integrated$seurat_clusters)))

# UMAPs with new clusters
p_new <- (DimPlot(merged_Nbc, label = TRUE, label.size = 3, repel = TRUE) +
            ggtitle("A: merged (cluster 2 removed)")) |
         (DimPlot(integrated, label = TRUE, label.size = 3, repel = TRUE) +
            ggtitle("B: integrated (cluster 2 removed)"))
p_new <- p_new & theme(plot.title = element_text(hjust = 0.5, face = "bold"))
ggsave("figures/png/task6-2-4_louvain_after_removal.png", p_new, width = 12, height = 5, dpi = 300)
ggsave("figures/pdf/task6-2-4_louvain_after_removal.pdf", p_new, width = 12, height = 5)

# final save of both data sets with clusters (for Week 3)
saveRDS(merged_Nbc, "data/processed/w2/w2_final_merged_clusters.rds")
saveRDS(integrated, "data/processed/w2/w2_final_integrated_clusters.rds")




# Task 7.1: automatic annotation with SingleR (HumanPrimaryCellAtlasData)
merged_Nbc <- readRDS("data/processed/w2/w2_final_merged_clusters.rds")
integrated <- readRDS("data/processed/w2/w2_final_integrated_clusters.rds")
dir.create("data/processed/w3", recursive = TRUE, showWarnings = FALSE)
dir.create("Tables/w3", recursive = TRUE, showWarnings = FALSE)

# reference data set
ref <- celldex::HumanPrimaryCellAtlasData()

# normalized RNA expression (same cells and values in A and B)
expr <- GetAssayData(merged_Nbc, assay = "RNA", slot = "data")

# annotate each cell
sr <- SingleR(test = expr, ref = ref, labels = ref$label.main)

# add labels to both data sets (same cell order)
stopifnot(ncol(merged_Nbc) == ncol(integrated),
          all(merged_Nbc$orig.ident == integrated$orig.ident))
merged_Nbc$singler <- sr$pruned.labels
integrated$singler <- sr$pruned.labels

cat("\n--- Task 7.1 - number of cells per SingleR label ---\n")
print(sort(table(merged_Nbc$singler), decreasing = TRUE))

# UMAPs coloured by SingleR label
# group rare SingleR labels (<50 cells) as "Other" for a readable plot
lab_n <- table(merged_Nbc$singler)
keep  <- names(lab_n)[lab_n >= 50]
merged_Nbc$singler_plot <- ifelse(merged_Nbc$singler %in% keep, merged_Nbc$singler, "Other")
integrated$singler_plot <- unname(merged_Nbc$singler_plot)

lev  <- sort(unique(merged_Nbc$singler_plot))
cols <- setNames(scales::hue_pal()(length(lev)), lev)
cols["Other"] <- "grey70"

p_sr <- (DimPlot(merged_Nbc, group.by = "singler_plot", cols = cols) + ggtitle("A: merged - SingleR")) |
        (DimPlot(integrated, group.by = "singler_plot", cols = cols) + ggtitle("B: integrated - SingleR"))
p_sr <- p_sr & theme(plot.title = element_text(hjust = 0.5, face = "bold"))
ggsave("figures/png/task7-1_singler_umap.png", p_sr, width = 16, height = 6, dpi = 300)
ggsave("figures/pdf/task7-1_singler_umap.pdf", p_sr, width = 16, height = 6)

saveRDS(sr, "data/processed/w3/w3_task7-1_singler_results.rds")
saveRDS(merged_Nbc, "data/processed/w3/w3_task7-1_merged.rds")
saveRDS(integrated, "data/processed/w3/w3_task7-1_integrated.rds")




# Task 7.2.1: in A, do cells of the same type from different samples lie together?
merged_Nbc <- readRDS("data/processed/w3/w3_task7-1_merged.rds")
integrated <- readRDS("data/processed/w3/w3_task7-1_integrated.rds")
# Task 7.2.1: each cell type coloured by sample on grey background (A)
umap_A <- as.data.frame(Embeddings(merged_Nbc, "umap"))
colnames(umap_A) <- c("UMAP_1", "UMAP_2")
umap_A$sample  <- merged_Nbc$orig.ident
umap_A$singler <- merged_Nbc$singler

sample_cols <- c(COVID_556 = "#E41A1C", COVID_557 = "#4DAF4A",
                 COVID_558 = "#377EB8", HIP_043   = "#984EA3")
main_types  <- c("T_cells", "NK_cell", "B_cell", "Monocyte")

p_list <- list()
for (ct in main_types) {
  p_list[[ct]] <- ggplot() +
    geom_point(data = umap_A, aes(UMAP_1, UMAP_2), colour = "grey85", size = 0.2) +
    geom_point(data = subset(umap_A, singler == ct)[sample(sum(umap_A$singler == ct, na.rm = TRUE)), ],
           aes(UMAP_1, UMAP_2, colour = sample), size = 0.3) +
    scale_colour_manual(values = sample_cols) +
    ggtitle(ct) +
    theme_classic() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold")) +
    guides(colour = guide_legend(override.aes = list(size = 3)))
}

p_split <- wrap_plots(p_list, ncol = 2, guides = "collect") +
  plot_annotation(title = "A: merged - each cell type coloured by sample",
                  theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14)))
ggsave("figures/png/task7-2-1_A_celltype_by_sample.png", p_split, width = 12, height = 10, dpi = 300)
ggsave("figures/pdf/task7-2-1_A_celltype_by_sample.pdf", p_split, width = 12, height = 10)



# Task 7.2.2: cell types in sample-dominated clusters (A and B)
cluster_sample_A <- table(cluster = merged_Nbc$seurat_clusters, sample = merged_Nbc$orig.ident)
cluster_sample_B <- table(cluster = integrated$seurat_clusters, sample = integrated$orig.ident)

dom_A <- round(prop.table(cluster_sample_A, margin = 1), 2)
dom_B <- round(prop.table(cluster_sample_B, margin = 1), 2)
cat("\n--- Task 7.2.2 - share of each sample per cluster: first A, then B ---\n")
print(dom_A); print(dom_B)

write.csv(as.data.frame.matrix(cluster_sample_A), "Tables/w3/task7-2_cluster_by_sample_A.csv")
write.csv(as.data.frame.matrix(cluster_sample_B), "Tables/w3/task7-2_cluster_by_sample_B.csv")

# clusters where one sample has > 80 % of the cells
dom_clu_A <- rownames(dom_A)[apply(dom_A, 1, max) > 0.8]
dom_clu_B <- rownames(dom_B)[apply(dom_B, 1, max) > 0.8]
cat("\ndominated clusters A:", dom_clu_A, "\n")
cat("dominated clusters B:", dom_clu_B, "\n")

# SingleR cell types inside the dominated clusters (only labels present)
show_types <- function(obj, clus) {
  if (length(clus) == 0) return(cat("none\n"))
  t <- table(cluster = obj$seurat_clusters, singler = obj$singler)[clus, , drop = FALSE]
  print(t[, colSums(t) > 0, drop = FALSE])
}
cat("\nA:\n"); show_types(merged_Nbc, dom_clu_A)
cat("\nB:\n"); show_types(integrated, dom_clu_B)
cat("\n--- Rows of the dominated clusters only: first A, then B ---\n")
print(dom_A[dom_clu_A, ]); print(dom_B[dom_clu_B, ])

DefaultAssay(integrated) <- "RNA"
p_pb <- VlnPlot(integrated, features = c("IGJ", "MZB1", "MS4A1"),
                group.by = "seurat_clusters", pt.size = 0, ncol = 3)
ggsave("figures/png/task7-2-2_plasmablast_check_B.png", p_pb, width = 14, height = 4, dpi = 300)
ggsave("figures/pdf/task7-2-2_plasmablast_check_B.pdf", p_pb, width = 14, height = 4)
# decision: integrated data (B). In A, NK cells (HIP_043) and monocytes (COVID_558)
# split by sample; B mixes them but keeps the COVID_558 plasmablasts separate
saveRDS(integrated, "data/processed/w3/w3_task7-2_chosen_B.rds")



# Task 7.3.1: top 5 marker genes per cluster vs all other cells (B, RNA assay)
integrated <- readRDS("data/processed/w3/w3_task7-2_chosen_B.rds")

DefaultAssay(integrated) <- "RNA"
Idents(integrated) <- "seurat_clusters"

all_markers <- FindAllMarkers(integrated, only.pos = TRUE,
                              min.pct = 0.25, logfc.threshold = 0.25,
                              max.cells.per.ident = 1000)

# sort within each cluster by fold change and take top 5
all_markers <- all_markers[order(all_markers$cluster, -all_markers$avg_log2FC), ]
top5 <- do.call(rbind, lapply(split(all_markers, all_markers$cluster), head, 5))
cat("\n--- Task 7.3.1 - top 5 marker genes per cluster of B ---\n")
print(top5[, c("cluster", "gene", "avg_log2FC", "pct.1", "pct.2", "p_val_adj")], row.names = FALSE)

# compact table: one row per cluster with its 5 genes
top5_wide <- aggregate(gene ~ cluster, top5, paste, collapse = ", ")
cat("\n--- Task 7.3.1 - top 5 marker genes per cluster (compact table) ---\n")
print(top5_wide, row.names = FALSE)

write.csv(all_markers, "Tables/w3/task7-3-1_all_markers_B.csv", row.names = FALSE)
write.csv(top5_wide,   "Tables/w3/task7-3-1_top5_markers_B.csv", row.names = FALSE)
saveRDS(all_markers, "data/processed/w3/w3_task7-3-1_all_markers.rds")





# Task 7.3.2: dot plot of Table 2 markers and manual annotation (B)
integrated <- readRDS("data/processed/w3/w3_task7-2_chosen_B.rds")
DefaultAssay(integrated) <- "RNA"          # gene expression -> RNA assay
Idents(integrated) <- "seurat_clusters"

# Table 2 marker genes, grouped by cell type
table2_markers <- list(
  T      = c("CD3D", "CD3E"),
  CD4    = c("IL7R", "CD4"),
  CD8    = c("CD8A", "CD8B"),
  gdT    = c("TRDC", "TRGC2"),
  NK     = c("GNLY", "NKG7", "KLRD1", "KLRF1"),
  B      = c("MS4A1", "CD79A", "CD19"),
  PB     = c("IGJ", "MZB1", "XBP1"),
  CD14   = c("CD14", "LYZ", "S100A8", "S100A9"),
  CD16   = c("FCGR3A", "MS4A7", "LST1"),
  cDC    = c("CD1C", "FCER1A", "CLEC10A"),
  pDC    = c("LILRA4", "CLEC4C", "IL3RA"),
  Neu    = c("FCGR3B", "CXCR2", "CSF3R"),
  Plt    = c("PPBP", "PF4"),
  RBC    = c("HBB", "HBA1", "HBA2"),
  Prolif = c("MKI67", "TOP2A"),
  HSPC   = c("CD34")
)

# keep only genes present in the data
present <- lapply(table2_markers, function(g) g[g %in% rownames(integrated)])
missing <- setdiff(unlist(table2_markers), unlist(present))
if (length(missing) > 0) cat("missing genes:", missing, "\n")
present <- present[lengths(present) > 0]

p_dot <- DotPlot(integrated, features = present) +
  RotatedAxis() +
  labs(title = "Table 2 marker genes across clusters (B)", x = NULL, y = "Cluster") +
  theme(plot.title  = element_text(hjust = 0.5, face = "bold"),
        strip.text  = element_text(size = 8, face = "bold"),
        axis.text.x = element_text(size = 8))
ggsave("figures/png/task7-3-2_dotplot_table2_B.png", p_dot, width = 18, height = 6, dpi = 300)
ggsave("figures/pdf/task7-3-2_dotplot_table2_B.pdf", p_dot, width = 18, height = 6)

# cluster 9: quality metrics vs other clusters
md <- integrated@meta.data
md$group <- ifelse(md$seurat_clusters == "9", "cluster 9", "other")
cat("\n--- Task 7.3.2 - median genes / UMIs / %MT: cluster 9 vs all other cells ---\n")
print(aggregate(cbind(nFeature_RNA, nCount_RNA, percent.mt) ~ group, md, median))
cat("\n--- Cells of cluster 9 per sample ---\n")
print(table(integrated$orig.ident[integrated$seurat_clusters == "9"]))

# manual annotation from top-5 markers (7.3.1) + dot plot (7.3.2)
# 0/7 CD8 (CD8A/B, GZMH), 1/5 CD4 (IL7R, CD4; 1 = naive: CCR7, TCF7, LEF1),
# 2 CD14 (CD14, LYZ, S100A8/9), 3/11 NK (GNLY, NKG7, KLRD1, KLRF1; 11 = NCAM1+),
# 4 B (MS4A1, CD79A, CD19), 6 PB (IGJ, MZB1, XBP1), 8 Prolif (MKI67, TOP2A),
# 10 Plt (PPBP, PF4), 12 HSPC (CD34, GATA2, MYB), 13 Neu (FCGR3B, CXCR2, CSF3R),
# 14 pDC (LILRA4, CLEC4C, IL3RA; also IGJ),
# 9 unclear: weak NK/T genes, low genes/UMIs -> low-quality NK/T, kept as own group
cluster_names <- c(
  "0"  = "CD8",   "1"  = "CD4",    "2"  = "CD14",  "3"  = "NK",
  "4"  = "B",     "5"  = "CD4",    "6"  = "PB",    "7"  = "CD8",
  "8"  = "Prolif","9"  = "NK/T?",  "10" = "Plt",   "11" = "NK",
  "12" = "HSPC",  "13" = "Neu",    "14" = "pDC"
)

cl <- as.character(integrated$seurat_clusters)
stopifnot(all(unique(cl) %in% names(cluster_names)))

# cluster label "3 (B)" and merged cell type (clusters of one type -> one group)
integrated$cluster_label <- factor(paste0(cl, " (", cluster_names[cl], ")"),
                                   levels = paste0(names(cluster_names), " (", cluster_names, ")"))
integrated$celltype <- unname(cluster_names[cl])
cat("\n--- Number of cells per annotated cluster ---\n")
print(table(integrated$cluster_label))
cat("\n--- Number of cells per merged cell type ---\n")
print(table(integrated$celltype))

p_lab <- DimPlot(integrated, group.by = "cluster_label", label = TRUE,
                 label.size = 3.5, repel = TRUE) +
  ggtitle("B: manual annotation per cluster") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
ggsave("figures/png/task7-3-2_umap_manual_labels_B.png", p_lab, width = 11, height = 7, dpi = 300)
ggsave("figures/pdf/task7-3-2_umap_manual_labels_B.pdf", p_lab, width = 11, height = 7)


# Task 7.3.3: manual annotation vs SingleR
# cell types contained in the reference (explains differences)
ref <- celldex::HumanPrimaryCellAtlasData()
cat("\n--- Task 7.3.3 - main cell type labels contained in the SingleR reference ---\n")
print(sort(unique(ref$label.main)))

p_cmp <- (DimPlot(integrated, group.by = "celltype", label = TRUE, label.size = 3.5, repel = TRUE) +
            ggtitle("Manual annotation")) |
         (DimPlot(integrated, group.by = "singler_plot") +
            ggtitle("SingleR (HumanPrimaryCellAtlas)"))
p_cmp <- p_cmp & theme(plot.title = element_text(hjust = 0.5, face = "bold"))
ggsave("figures/png/task7-3-3_manual_vs_singler_B.png", p_cmp, width = 18, height = 7, dpi = 300)
ggsave("figures/pdf/task7-3-3_manual_vs_singler_B.pdf", p_cmp, width = 18, height = 7)

# for each manual cell type: share of SingleR labels
cmp_tab  <- table(manual = integrated$celltype, singler = integrated$singler_plot)
cmp_prop <- round(prop.table(cmp_tab, margin = 1), 2)
cat("\n--- Share of SingleR labels within each manually annotated cell type ---\n")
print(cmp_prop)
write.csv(as.data.frame.matrix(cmp_tab),  "Tables/w3/task7-3-3_manual_vs_singler_counts.csv")
write.csv(as.data.frame.matrix(cmp_prop), "Tables/w3/task7-3-3_manual_vs_singler_prop.csv")

# main SingleR label per manual cell type
main_sr <- apply(cmp_prop, 1, function(x) paste0(names(which.max(x)), " (", max(x), ")"))
cat("\n--- Most frequent SingleR label per manual cell type (share in brackets) ---\n")
print(data.frame(manual = names(main_sr), main_singler = main_sr), row.names = FALSE)

# what does SingleR call cluster 9?
cat("\n--- SingleR labels of the cells in cluster 9 ---\n")
print(sort(table(integrated$singler[integrated$seurat_clusters == "9"]), decreasing = TRUE))


# Task 7.3.4: three marker genes separating the main cell types
key_genes <- c("CD3D", "MS4A1", "LYZ")   # T cells, B cells, monocytes

# violin plots per cluster
Idents(integrated) <- "cluster_label"
p_vln <- VlnPlot(integrated, features = key_genes, pt.size = 0, ncol = 1) &
  theme(axis.title.x = element_blank(), legend.position = "none")
ggsave("figures/png/task7-3-4_violin_keygenes_B.png", p_vln, width = 10, height = 10, dpi = 300)
ggsave("figures/pdf/task7-3-4_violin_keygenes_B.pdf", p_vln, width = 10, height = 10)

# UMAP feature plots per cell
p_feat <- FeaturePlot(integrated, features = key_genes, ncol = 3, order = TRUE) &
  scale_colour_viridis_c(option = "magma", direction = -1)
ggsave("figures/png/task7-3-4_umap_keygenes_B.png", p_feat, width = 15, height = 5, dpi = 300)
ggsave("figures/pdf/task7-3-4_umap_keygenes_B.pdf", p_feat, width = 15, height = 5)

# reset identities to cell types for the following tasks
Idents(integrated) <- "celltype"
saveRDS(integrated, "data/processed/w3/w3_task7-3_annotated_B.rds")



#------------------------------------------------------------------#
####################### WEEK - 3 (continued) #######################
#------------------------------------------------------------------#
integrated <- readRDS("data/processed/w3/w3_task7-3_annotated_B.rds")  
DefaultAssay(integrated) <- "RNA"
Idents(integrated) <- "celltype"


# Task 7.4 (bonus): cell-type proportions per sample
set.seed(1011)
ct_counts <- table(sample = integrated$orig.ident, celltype = integrated$celltype)
ct_prop   <- round(prop.table(ct_counts, margin = 1), 3)
cat("\n--- Task 7.4 - cell-type proportions per sample ---\n")
print(ct_prop)
write.csv(as.data.frame.matrix(ct_prop), "Tables/w3/task7-4_celltype_proportions.csv")

prop_df <- as.data.frame(ct_prop)
colnames(prop_df) <- c("sample", "celltype", "fraction")
p_prop <- ggplot(prop_df, aes(x = sample, y = fraction, fill = celltype)) +
  geom_col(width = 0.7) +
  labs(title = "Cell-type proportions per sample", x = NULL, y = "Fraction of cells") +
  theme_classic() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
ggsave("figures/png/task7-4_celltype_proportions.png", p_prop, width = 7, height = 5, dpi = 300)
ggsave("figures/pdf/task7-4_celltype_proportions.pdf", p_prop, width = 7, height = 5)


# Task 8: differential expression, COVID vs Healthy (RNA assay)
set.seed(1011)
fc_cut <- 0.5      # |log2FC| threshold for up/down
p_cut  <- 0.05     # adjusted p-value threshold

run_de <- function(ct) {
  de <- FindMarkers(integrated, subset.ident = ct, group.by = "condition",
                    ident.1 = "COVID", ident.2 = "Healthy",
                    logfc.threshold = 0, min.pct = 0.1)
  de$gene <- rownames(de)
  de
}

# 8.1 CD14 monocytes: volcano + top 10 up/down
de_cd14 <- run_de("CD14")
write.csv(de_cd14, "Tables/w3/task8-1_DE_CD14.csv", row.names = FALSE)

sig_cd14 <- subset(de_cd14, p_val_adj < p_cut)
up10   <- head(sig_cd14[order(-sig_cd14$avg_log2FC), ], 10)
down10 <- head(sig_cd14[order(sig_cd14$avg_log2FC), ], 10)
cat("\n--- Task 8.1 - 10 most upregulated genes in CD14 monocytes (COVID vs Healthy) ---\n")
print(up10[, c("gene", "avg_log2FC", "pct.1", "pct.2", "p_val_adj")], row.names = FALSE)
cat("\n--- Task 8.1 - 10 most downregulated genes in CD14 monocytes (COVID vs Healthy) ---\n")
print(down10[, c("gene", "avg_log2FC", "pct.1", "pct.2", "p_val_adj")], row.names = FALSE)
write.csv(rbind(cbind(direction = "up", up10), cbind(direction = "down", down10)),
          "Tables/w3/task8-1_top10_up_down_CD14.csv", row.names = FALSE)

de_cd14$padj <- pmax(de_cd14$p_val_adj, 1e-300)
de_cd14$sig  <- ifelse(de_cd14$p_val_adj < p_cut & de_cd14$avg_log2FC >  fc_cut, "Up in COVID",
                ifelse(de_cd14$p_val_adj < p_cut & de_cd14$avg_log2FC < -fc_cut, "Down in COVID", "n.s."))
p_volc <- ggplot(de_cd14, aes(avg_log2FC, -log10(padj), colour = sig)) +
  geom_point(size = 0.8) +
  ggrepel::geom_text_repel(data = subset(de_cd14, gene %in% c(up10$gene, down10$gene)),
                           aes(label = gene), size = 3, max.overlaps = 30, colour = "black") +
  scale_colour_manual(values = c("Up in COVID" = "#D6604D", "Down in COVID" = "#4393C3", "n.s." = "grey70")) +
  geom_vline(xintercept = c(-fc_cut, fc_cut), linetype = "dashed") +
  geom_hline(yintercept = -log10(p_cut), linetype = "dashed") +
  labs(title = "CD14 monocytes: COVID vs Healthy", x = "log2 fold change", y = "-log10 adj. p-value") +
  theme_classic() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"), legend.title = element_blank())
ggsave("figures/png/task8-1_volcano_CD14.png", p_volc, width = 7, height = 6, dpi = 300)
ggsave("figures/pdf/task8-1_volcano_CD14.pdf", p_volc, width = 7, height = 6)

# 8.2 CD4, CD8, NK, B: number of up/down genes and shared up-genes
de_list <- list()
for (ct in c("CD4", "CD8", "NK", "B")) de_list[[ct]] <- run_de(ct)

de_summary <- data.frame(
  celltype = names(de_list),
  up   = sapply(de_list, function(d) sum(d$p_val_adj < p_cut & d$avg_log2FC >  fc_cut)),
  down = sapply(de_list, function(d) sum(d$p_val_adj < p_cut & d$avg_log2FC < -fc_cut))
)
cat("\n--- Task 8.2 - number of up- and downregulated genes per cell type ---\n")
print(de_summary, row.names = FALSE)
write.csv(de_summary, "Tables/w3/task8-2_DE_counts.csv", row.names = FALSE)

up_genes <- lapply(de_list, function(d) d$gene[d$p_val_adj < p_cut & d$avg_log2FC > fc_cut])
up_freq  <- sort(table(unlist(up_genes)), decreasing = TRUE)
shared   <- names(up_freq)[up_freq > 1]
cat("\nup in >1 cell type:", length(shared), "genes\n")
cat("\n--- Genes upregulated in more than one cell type (number of cell types) ---\n")
print(head(up_freq[up_freq > 1], 30))
write.csv(data.frame(gene = names(up_freq), n_celltypes = as.integer(up_freq)),
          "Tables/w3/task8-2_shared_up_genes.csv", row.names = FALSE)
for (ct in names(de_list)) write.csv(de_list[[ct]], paste0("Tables/w3/task8-2_DE_", ct, ".csv"), row.names = FALSE)

# 8.3 ISGs, HLA class II and cytokines in CD14 monocytes per sample
genes_83 <- list(
  ISG      = c("ISG15", "IFI6", "IFI27", "IFITM3", "MX1", "IFI44L"),
  HLA_II   = c("HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "CD74"),
  Cytokine = c("TNF", "IL6", "IL1B", "CCL3", "CCL4", "CXCL2", "CXCL8")
)
# older gene names (e.g. CXCL8 = IL8)
alias <- c(CXCL8 = "IL8")
genes_83 <- lapply(genes_83, function(g) {
  g <- ifelse(g %in% rownames(integrated) | !(g %in% names(alias)), g, alias[g])
  g[g %in% rownames(integrated)]
})
cat("\n--- Task 8.3 - genes shown in the dot plot (after checking names in the data) ---\n")
print(genes_83)

cd14 <- subset(integrated, idents = "CD14")
p_83 <- DotPlot(cd14, features = genes_83, group.by = "orig.ident") +
  RotatedAxis() +
  labs(title = "CD14 monocytes: ISGs, HLA class II and cytokines", x = NULL, y = NULL) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
ggsave("figures/png/task8-3_dotplot_CD14_genes.png", p_83, width = 12, height = 4, dpi = 300)
ggsave("figures/pdf/task8-3_dotplot_CD14_genes.pdf", p_83, width = 12, height = 4)


# Task 9: GO enrichment (GO_Biological_Process_2021) of CD14 up/down genes
library(enrichR)
set.seed(1011)
setEnrichrSite("Enrichr")
db <- "GO_Biological_Process_2021"

up_cd14   <- de_cd14$gene[de_cd14$p_val_adj < p_cut & de_cd14$avg_log2FC >  fc_cut]
down_cd14 <- de_cd14$gene[de_cd14$p_val_adj < p_cut & de_cd14$avg_log2FC < -fc_cut]
cat("up:", length(up_cd14), " down:", length(down_cd14), "\n")

go_up   <- enrichr(up_cd14,   db)[[db]]
go_down <- enrichr(down_cd14, db)[[db]]
go_up   <- go_up[order(go_up$P.value), ]
go_down <- go_down[order(go_down$P.value), ]
write.csv(go_up,   "Tables/w3/task9_GO_up_CD14.csv",   row.names = FALSE)
write.csv(go_down, "Tables/w3/task9_GO_down_CD14.csv", row.names = FALSE)

cat("\nlowest p-value UP:  ", go_up$Term[1],   "\n")
cat("lowest p-value DOWN:", go_down$Term[1], "\n")
cat("\n--- Task 9 - top 10 GO terms of the genes upregulated in COVID CD14 monocytes ---\n")
print(head(go_up[,   c("Term", "Overlap", "P.value", "Adjusted.P.value", "Genes")], 10), row.names = FALSE)
cat("\n--- Task 9 - top 10 GO terms of the genes downregulated in COVID CD14 monocytes ---\n")
print(head(go_down[, c("Term", "Overlap", "P.value", "Adjusted.P.value", "Genes")], 10), row.names = FALSE)

go_plot <- function(go, title, col) {
  d <- head(go, 10)
  d$Term <- factor(d$Term, levels = rev(d$Term))
  ggplot(d, aes(x = -log10(P.value), y = Term)) +
    geom_col(fill = col) +
    labs(title = title, x = "-log10 p-value", y = NULL) +
    theme_classic() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"), axis.text.y = element_text(size = 7))
}
p_go <- go_plot(go_up, "GO BP: up in COVID (CD14)", "#D6604D") /
        go_plot(go_down, "GO BP: down in COVID (CD14)", "#4393C3")
ggsave("figures/png/task9_GO_CD14.png", p_go, width = 10, height = 8, dpi = 300)
ggsave("figures/pdf/task9_GO_CD14.pdf", p_go, width = 10, height = 8)

saveRDS(integrated, "data/processed/w3/w3_final_annotated_B.rds")


#------------------------------------------------------------------#
####################### WEEK - 4 ###################################
#------------------------------------------------------------------#
dir.create("data/processed/w4", recursive = TRUE, showWarnings = FALSE)
dir.create("Tables/w4",         recursive = TRUE, showWarnings = FALSE)


# Task 10.1: one trajectory graph on all cells
set.seed(1011)
cds <- as.cell_data_set(integrated)
rowData(cds)$gene_short_name <- rownames(cds)
cds <- cluster_cells(cds, reduction_method = "UMAP")
cds <- learn_graph(cds)

cat("number of partitions:", length(unique(partitions(cds))), "\n")
part_tab <- table(partition = partitions(cds), celltype = integrated$celltype)
cat("\n--- Task 10.1 - cells per monocle3 partition and cell type ---\n")
print(part_tab)
write.csv(as.data.frame.matrix(part_tab), "Tables/w4/task10-1_partition_by_celltype.csv")

p_101 <- plot_cells(cds, color_cells_by = "partition", label_cell_groups = FALSE,
                    label_leaves = FALSE, label_branch_points = FALSE) + ggtitle("Partitions") |
         plot_cells(cds, color_cells_by = "celltype", label_groups_by_cluster = FALSE,
                    label_leaves = FALSE, label_branch_points = FALSE, group_label_size = 3) + ggtitle("Cell types")
p_101 <- p_101 & theme(plot.title = element_text(hjust = 0.5, face = "bold"))
ggsave("figures/png/task10-1_partitions_celltypes.png", p_101, width = 14, height = 6, dpi = 300)
ggsave("figures/pdf/task10-1_partitions_celltypes.pdf", p_101, width = 14, height = 6)


# Task 10.2.1: B cells + plasmablasts, re-run DR, sub-cluster (res 0.3), markers
set.seed(1011)
bpb <- subset(integrated, idents = c("B", "PB"))
bpb <- FindVariableFeatures(bpb, nfeatures = 2000)
bpb <- ScaleData(bpb)
bpb <- RunPCA(bpb, npcs = 30, verbose = FALSE)
ggsave("figures/png/task10-2_elbow_BPB.png", ElbowPlot(bpb, ndims = 30), width = 6, height = 4, dpi = 300)
ggsave("figures/pdf/task10-2_elbow_BPB.pdf", ElbowPlot(bpb, ndims = 30), width = 6, height = 4)

n_pcs_bpb <- 15
bpb <- RunUMAP(bpb, dims = 1:n_pcs_bpb, verbose = FALSE)
bpb <- FindNeighbors(bpb, dims = 1:n_pcs_bpb)
bpb <- FindClusters(bpb, resolution = 0.3)
cat("\n--- Task 10.2.1 - B/PB sub-clusters vs original cell type ---\n")
print(table(subcluster = bpb$seurat_clusters, celltype = bpb$celltype))
cat("\n--- B/PB sub-clusters per sample ---\n")
print(table(subcluster = bpb$seurat_clusters, sample = bpb$orig.ident))

bpb_markers <- FindAllMarkers(bpb, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
bpb_markers <- bpb_markers[order(bpb_markers$cluster, -bpb_markers$avg_log2FC), ]
bpb_top <- do.call(rbind, lapply(split(bpb_markers, bpb_markers$cluster), head, 10))
cat("\n--- Top 10 marker genes per B/PB sub-cluster ---\n")
print(aggregate(gene ~ cluster, bpb_top, paste, collapse = ", "), row.names = FALSE)
write.csv(bpb_markers, "Tables/w4/task10-2_BPB_subcluster_markers.csv", row.names = FALSE)

p_bpb <- (DimPlot(bpb, label = TRUE, repel = TRUE) + ggtitle("B/PB sub-clusters")) |
         (DimPlot(bpb, group.by = "celltype") + ggtitle("Cell type")) |
         (DimPlot(bpb, group.by = "orig.ident") + ggtitle("Sample"))
p_bpb <- p_bpb & theme(plot.title = element_text(hjust = 0.5, face = "bold"))
ggsave("figures/png/task10-2_BPB_subclusters.png", p_bpb, width = 18, height = 5, dpi = 300)
ggsave("figures/pdf/task10-2_BPB_subclusters.pdf", p_bpb, width = 18, height = 5)

saveRDS(bpb, "data/processed/w4/w4_task10-2_BPB_subclustered.rds")


# Task 10.2.1 : name B/PB sub-clusters from their markers
bpb <- readRDS("data/processed/w4/w4_task10-2_BPB_subclustered.rds")
integrated <- readRDS("data/processed/w3/w3_final_annotated_B.rds")   
Idents(integrated) <- "celltype"
n_pcs_bpb <- 15

bpb_names <- c("0" = "Naive B", "1" = "Memory B", "2" = "Plasmablast",
               "3" = "NK/T (contam.)", "4" = "Prolif. PB")
bpb$sub_name <- unname(bpb_names[as.character(bpb$seurat_clusters)])
cat("\n--- Number of cells per named B/PB sub-cluster ---\n")
print(table(bpb$sub_name))

# helper: graph node closest to a group of cells (monocle3 tutorial)
get_root_node <- function(cds, group_col, group) {
  cell_ids <- which(colData(cds)[, group_col] == group)
  closest  <- cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
  closest  <- as.matrix(closest[colnames(cds), ])
  igraph::V(principal_graph(cds)[["UMAP"]])$name[
    as.numeric(names(which.max(table(closest[cell_ids, ]))))]
}

# helper: Seurat -> monocle3, learn graph, order from root group
run_traj <- function(obj, root_group) {
  cds <- as.cell_data_set(obj)
  rowData(cds)$gene_short_name <- rownames(cds)
  cds <- cluster_cells(cds, reduction_method = "UMAP")
  cds <- learn_graph(cds, use_partition = FALSE)
  order_cells(cds, root_pr_nodes = get_root_node(cds, "sub_name", root_group))
}


# Task 10.2.2: trajectory on all B/PB cells, root = naive B cells
set.seed(1011)
cds_bpb <- run_traj(bpb, "Naive B")
bpb$pseudotime <- pseudotime(cds_bpb)
cat("\n--- Task 10.2.2 - median pseudotime per B/PB sub-cluster (root = naive B) ---\n")
print(aggregate(pseudotime ~ sub_name, bpb@meta.data, median))

p_1022 <- plot_cells(cds_bpb, color_cells_by = "sub_name", label_groups_by_cluster = FALSE,
                     label_leaves = FALSE, label_branch_points = FALSE, group_label_size = 3) +
            ggtitle("B/PB: sub-clusters") |
          plot_cells(cds_bpb, color_cells_by = "pseudotime",
                     label_leaves = FALSE, label_branch_points = FALSE) +
            ggtitle("B/PB: pseudotime (root = naive B)")
p_1022 <- p_1022 & theme(plot.title = element_text(hjust = 0.5, face = "bold"))
ggsave("figures/png/task10-2-2_BPB_trajectory.png", p_1022, width = 14, height = 6, dpi = 300)
ggsave("figures/pdf/task10-2-2_BPB_trajectory.pdf", p_1022, width = 14, height = 6)


# Task 10.2.3: remove non-lineage sub-cluster, repeat trajectory, genes along pseudotime
set.seed(1011)
bpb2 <- subset(bpb, subset = sub_name != "NK/T (contam.)")
bpb2 <- FindVariableFeatures(bpb2, nfeatures = 2000)
bpb2 <- ScaleData(bpb2)
bpb2 <- RunPCA(bpb2, npcs = 30, verbose = FALSE)
bpb2 <- RunUMAP(bpb2, dims = 1:n_pcs_bpb, verbose = FALSE)

cds_bpb2 <- run_traj(bpb2, "Naive B")
bpb2$pseudotime <- pseudotime(cds_bpb2)
order_tab <- aggregate(pseudotime ~ sub_name, bpb2@meta.data, median)
cat("\n--- Task 10.2.3 - median pseudotime per sub-cluster after removing NK/T (sorted) ---\n")
print(order_tab[order(order_tab$pseudotime), ])

p_1023 <- plot_cells(cds_bpb2, color_cells_by = "sub_name", label_groups_by_cluster = FALSE,
                     label_leaves = FALSE, label_branch_points = FALSE, group_label_size = 3) +
            ggtitle("B lineage: sub-clusters") |
          plot_cells(cds_bpb2, color_cells_by = "pseudotime",
                     label_leaves = FALSE, label_branch_points = FALSE) +
            ggtitle("B lineage: pseudotime")
p_1023 <- p_1023 & theme(plot.title = element_text(hjust = 0.5, face = "bold"))
ggsave("figures/png/task10-2-3_Blineage_trajectory.png", p_1023, width = 14, height = 6, dpi = 300)
ggsave("figures/pdf/task10-2-3_Blineage_trajectory.pdf", p_1023, width = 14, height = 6)

genes_b <- c("TCL1A", "MS4A1", "MKI67", "PRDM1", "XBP1", "MZB1")
genes_b <- genes_b[genes_b %in% rownames(cds_bpb2)]
p_genes_b <- plot_genes_in_pseudotime(cds_bpb2[rowData(cds_bpb2)$gene_short_name %in% genes_b, ],
                                      color_cells_by = "sub_name", min_expr = 0.5, ncol = 2)
ggsave("figures/png/task10-2-3_Blineage_genes_pseudotime.png", p_genes_b, width = 10, height = 8, dpi = 300)
ggsave("figures/pdf/task10-2-3_Blineage_genes_pseudotime.pdf", p_genes_b, width = 10, height = 8)
saveRDS(bpb2, "data/processed/w4/w4_task10-2_Blineage.rds")


# Task 10.3.1: monocytes, re-run DR, sub-cluster (res 0.3), markers
set.seed(1011)
mono <- subset(integrated, idents = "CD14")      # CD16 monocytes did not form own cluster
mono <- FindVariableFeatures(mono, nfeatures = 2000)
mono <- ScaleData(mono)
mono <- RunPCA(mono, npcs = 30, verbose = FALSE)
n_pcs_mono <- 15
mono <- RunUMAP(mono, dims = 1:n_pcs_mono, verbose = FALSE)
mono <- FindNeighbors(mono, dims = 1:n_pcs_mono)
mono <- FindClusters(mono, resolution = 0.3)
cat("\n--- Task 10.3.1 - monocyte sub-clusters per sample ---\n")
print(table(subcluster = mono$seurat_clusters, sample = mono$orig.ident))

mono_markers <- FindAllMarkers(mono, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
mono_markers <- mono_markers[order(mono_markers$cluster, -mono_markers$avg_log2FC), ]
mono_top <- do.call(rbind, lapply(split(mono_markers, mono_markers$cluster), head, 10))
cat("\n--- Top 10 marker genes per monocyte sub-cluster ---\n")
print(aggregate(gene ~ cluster, mono_top, paste, collapse = ", "), row.names = FALSE)
write.csv(mono_markers, "Tables/w4/task10-3_mono_subcluster_markers.csv", row.names = FALSE)

p_mono <- (DimPlot(mono, label = TRUE, repel = TRUE) + ggtitle("Monocyte sub-clusters")) |
          (FeaturePlot(mono, features = c("CD14", "FCGR3A"), order = TRUE))
ggsave("figures/png/task10-3_mono_subclusters.png", p_mono, width = 16, height = 5, dpi = 300)
ggsave("figures/pdf/task10-3_mono_subclusters.pdf", p_mono, width = 16, height = 5)
saveRDS(mono, "data/processed/w4/w4_task10-3_mono_subclustered.rds")






# Task 10.3.1 : name monocyte sub-clusters, keep only monocytes
integrated <- readRDS("data/processed/w3/w3_final_annotated_B.rds")   # for CellChat (Task 11)
Idents(integrated) <- "celltype"
DefaultAssay(integrated) <- "RNA"

mono <- readRDS("data/processed/w4/w4_task10-3_mono_subclustered.rds")
n_pcs_mono <- 15

# helper: graph node closest to a group of cells (monocle3 tutorial)
get_root_node <- function(cds, group_col, group) {
  cell_ids <- which(colData(cds)[, group_col] == group)
  closest  <- cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
  closest  <- as.matrix(closest[colnames(cds), ])
  igraph::V(principal_graph(cds)[["UMAP"]])$name[
    as.numeric(names(which.max(table(closest[cell_ids, ]))))]
}

# helper: Seurat -> monocle3, learn graph, order from root group
run_traj <- function(obj, root_group) {
  cds <- as.cell_data_set(obj)
  rowData(cds)$gene_short_name <- rownames(cds)
  cds <- cluster_cells(cds, reduction_method = "UMAP")
  cds <- learn_graph(cds, use_partition = FALSE)
  order_cells(cds, root_pr_nodes = get_root_node(cds, "sub_name", root_group))
}

mono_names <- c("0" = "CD14 classical", "1" = "CD14 IFN-stim.", "2" = "T (contam.)",
                "3" = "Low quality", "4" = "CD16 non-classical", "5" = "Platelets (contam.)",
                "6" = "B (contam.)")
mono$sub_name <- unname(mono_names[as.character(mono$seurat_clusters)])
mono2 <- subset(mono, subset = sub_name %in% c("CD14 classical", "CD14 IFN-stim.", "CD16 non-classical"))
mono2 <- FindVariableFeatures(mono2, nfeatures = 2000)
mono2 <- ScaleData(mono2)
mono2 <- RunPCA(mono2, npcs = 30, verbose = FALSE)
mono2 <- RunUMAP(mono2, dims = 1:n_pcs_mono, verbose = FALSE)


# Task 10.3.2: trajectory, root = classical CD14 monocytes
cds_mono <- run_traj(mono2, "CD14 classical")
mono2$pseudotime_cd14root <- pseudotime(cds_mono)

mono_counts <- table(subcluster = mono2$sub_name, sample = mono2$orig.ident)
cat("\n--- Task 10.3.2 - cells per monocyte sub-cluster and sample ---\n")
print(mono_counts)
write.csv(as.data.frame.matrix(mono_counts), "Tables/w4/task10-3_mono_cells_per_subcluster_sample.csv")
cat("\n--- Median pseudotime per monocyte sub-cluster (root = CD14 classical) ---\n")
print(aggregate(pseudotime_cd14root ~ sub_name, mono2@meta.data, median))

p_1032 <- plot_cells(cds_mono, color_cells_by = "sub_name", label_groups_by_cluster = FALSE,
                     label_leaves = FALSE, label_branch_points = FALSE, group_label_size = 3) +
            ggtitle("Monocytes: sub-clusters") |
          plot_cells(cds_mono, color_cells_by = "pseudotime",
                     label_leaves = FALSE, label_branch_points = FALSE) +
            ggtitle("Pseudotime (root = CD14)") |
          plot_cells(cds_mono, color_cells_by = "orig.ident", label_cell_groups = FALSE,
                     label_leaves = FALSE, label_branch_points = FALSE) +
            ggtitle("Sample")
p_1032 <- p_1032 & theme(plot.title = element_text(hjust = 0.5, face = "bold"))
ggsave("figures/png/task10-3-2_mono_trajectory_CD14root.png", p_1032, width = 18, height = 6, dpi = 300)
ggsave("figures/pdf/task10-3-2_mono_trajectory_CD14root.pdf", p_1032, width = 18, height = 6)

genes_m <- c("S100A8", "VCAN", "HLA-DRA", "FCGR3A", "CDKN1C", "IFI27")
genes_m <- genes_m[genes_m %in% rownames(cds_mono)]
p_genes_m <- plot_genes_in_pseudotime(cds_mono[rowData(cds_mono)$gene_short_name %in% genes_m, ],
                                      color_cells_by = "sub_name", min_expr = 0.5, ncol = 2)
ggsave("figures/png/task10-3-2_mono_genes_pseudotime.png", p_genes_m, width = 10, height = 8, dpi = 300)
ggsave("figures/pdf/task10-3-2_mono_genes_pseudotime.pdf", p_genes_m, width = 10, height = 8)


# Task 10.3.3: root in non-classical CD16 monocytes instead
cds_mono16 <- order_cells(cds_mono, root_pr_nodes = get_root_node(cds_mono, "sub_name", "CD16 non-classical"))
mono2$pseudotime_cd16root <- pseudotime(cds_mono16)
cat("\n--- Task 10.3.3 - median pseudotime per monocyte sub-cluster (root = CD16 non-classical) ---\n")
print(aggregate(pseudotime_cd16root ~ sub_name, mono2@meta.data, median))

p_1033 <- plot_cells(cds_mono, color_cells_by = "pseudotime", label_leaves = FALSE,
                     label_branch_points = FALSE) + ggtitle("Root = CD14 classical") |
          plot_cells(cds_mono16, color_cells_by = "pseudotime", label_leaves = FALSE,
                     label_branch_points = FALSE) + ggtitle("Root = CD16 non-classical")
p_1033 <- p_1033 & theme(plot.title = element_text(hjust = 0.5, face = "bold"))
ggsave("figures/png/task10-3-3_mono_root_comparison.png", p_1033, width = 14, height = 6, dpi = 300)
ggsave("figures/pdf/task10-3-3_mono_root_comparison.pdf", p_1033, width = 14, height = 6)
saveRDS(mono2, "data/processed/w4/w4_task10-3_monocytes.rds")


Task 11: cell-cell communication, COVID vs Healthy (CellChat)
---- already computed and saved (slow step) - not rerun ----
cell types for CellChat (no RBC cluster exists; low-quality NK/T? excluded)
cc_obj <- subset(integrated, subset = celltype != "NK/T?")

make_cellchat <- function(obj) {
  data_in <- GetAssayData(obj, assay = "RNA", slot = "data")
  meta    <- data.frame(labels = obj$celltype, row.names = colnames(obj))
  cc <- createCellChat(object = data_in, meta = meta, group.by = "labels")
  cc@DB <- CellChatDB.human
  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc)
  cc <- identifyOverExpressedInteractions(cc)
  cc <- computeCommunProb(cc)
  cc <- filterCommunication(cc, min.cells = 10)
  cc <- computeCommunProbPathway(cc)
  cc <- aggregateNet(cc)
  netAnalysis_computeCentrality(cc, slot.name = "netP")
}

cc_covid   <- make_cellchat(subset(cc_obj, subset = condition == "COVID"))
cc_healthy <- make_cellchat(subset(cc_obj, subset = condition == "Healthy"))

# same cell groups in both objects (needed for merging)
groups_all <- union(levels(cc_covid@idents), levels(cc_healthy@idents))
cc_covid   <- liftCellChat(cc_covid,   group.new = groups_all)
cc_healthy <- liftCellChat(cc_healthy, group.new = groups_all)

cc_list <- list(Healthy = cc_healthy, COVID = cc_covid)
saveRDS(cc_list, "data/processed/w4/w4_task11_cellchat_list.rds")

# ---- load the saved CellChat objects ----
cc_list    <- readRDS("data/processed/w4/w4_task11_cellchat_list.rds")
cc_healthy <- cc_list$Healthy
cc_covid   <- cc_list$COVID
groups_all <- levels(cc_covid@idents)          # both objects were lifted to the same groups
cc_merged  <- mergeCellChat(cc_list, add.names = names(cc_list))

# 11.1 total number and strength of interactions
p_111 <- compareInteractions(cc_merged, show.legend = FALSE, group = c(1, 2)) +
         compareInteractions(cc_merged, show.legend = FALSE, group = c(1, 2), measure = "weight")
ggsave("figures/png/task11-1_interactions_number_strength.png", p_111, width = 8, height = 4, dpi = 300)
ggsave("figures/pdf/task11-1_interactions_number_strength.pdf", p_111, width = 8, height = 4)

# 11.2 differential number / strength between cell types (red = higher in COVID)
# each plot gets its own file first (netVisual_diffInteraction ignores par(mfrow))
circle_plots <- list(
  number   = list(measure = "count",  title = "Differential number of interactions"),
  strength = list(measure = "weight", title = "Differential interaction strength")
)

for (nm in names(circle_plots)) {
  m <- circle_plots[[nm]]
  for (dev in c("png", "pdf")) {
    f <- paste0("figures/", dev, "/task11-2_diff_", nm, "_circle.", dev)
    if (dev == "png") png(f, width = 7, height = 7, units = "in", res = 300) else pdf(f, width = 7, height = 7)
    par(mar = c(1, 1, 3, 1), xpd = TRUE)
    netVisual_diffInteraction(cc_merged, weight.scale = TRUE, measure = m$measure,
                              comparison = c(1, 2), vertex.label.cex = 0.9,
                              title.name = m$title)
    dev.off()
  }
}

# then both circle plots are joined side by side into one figure (PNG + PDF)
img_num <- png::readPNG("figures/png/task11-2_diff_number_circle.png")
img_str <- png::readPNG("figures/png/task11-2_diff_strength_circle.png")
p_circle <- gridExtra::arrangeGrob(grid::rasterGrob(img_num), grid::rasterGrob(img_str), ncol = 2)
ggsave("figures/png/task11-2_diff_interactions_circle.png", p_circle, width = 14, height = 7, dpi = 300)
ggsave("figures/pdf/task11-2_diff_interactions_circle.pdf", p_circle, width = 14, height = 7)

# senders / receivers: total interactions per cell type (COVID - Healthy)
send_recv <- data.frame(
  celltype      = groups_all,
  out_COVID     = rowSums(cc_covid@net$count),   out_Healthy = rowSums(cc_healthy@net$count),
  in_COVID      = colSums(cc_covid@net$count),   in_Healthy  = colSums(cc_healthy@net$count)
)
send_recv$out_diff <- send_recv$out_COVID - send_recv$out_Healthy
send_recv$in_diff  <- send_recv$in_COVID  - send_recv$in_Healthy
cat("\n--- Task 11.2 - outgoing and incoming interactions per cell type (COVID, Healthy, difference) ---\n")
print(send_recv[order(-send_recv$out_diff), ], row.names = FALSE)
write.csv(send_recv, "Tables/w4/task11-2_senders_receivers.csv", row.names = FALSE)

# cell groups taking part in only one condition
active <- function(cc) groups_all[rowSums(cc@net$count) + colSums(cc@net$count) > 0]
cat("\n--- Task 11.2 - cell groups communicating in only one condition ---\n")
cat("only COVID:  ", setdiff(active(cc_covid), active(cc_healthy)), "\n")
cat("only Healthy:", setdiff(active(cc_healthy), active(cc_covid)), "\n")

# 11.3 signaling pathways of both conditions
p_113 <- rankNet(cc_merged, mode = "comparison", stacked = TRUE, do.stat = TRUE)
ggsave("figures/png/task11-3_rankNet_pathways.png", p_113, width = 7, height = 10, dpi = 300)
ggsave("figures/pdf/task11-3_rankNet_pathways.pdf", p_113, width = 7, height = 10)
cat("\n--- Task 11.3 - signaling pathways found in only one condition ---\n")
cat("pathways only COVID:  ", setdiff(cc_covid@netP$pathways, cc_healthy@netP$pathways), "\n")
cat("pathways only Healthy:", setdiff(cc_healthy@netP$pathways, cc_covid@netP$pathways), "\n")

# MHC-II pathway: ligand-receptor pairs, senders and receivers
for (nm in names(cc_list)) {
  if ("MHC-II" %in% cc_list[[nm]]@netP$pathways) {
    mhc2 <- subsetCommunication(cc_list[[nm]], signaling = "MHC-II")
    cat("\n--- Task 11.3 - MHC-II", nm, ": ligand-receptor pairs (summed probability), then senders x receivers ---\n")
    print(aggregate(prob ~ ligand + receptor, mhc2, sum))
    print(table(source = mhc2$source, target = mhc2$target))
    write.csv(mhc2, paste0("Tables/w4/task11-3_MHCII_", nm, ".csv"), row.names = FALSE)
  }
}