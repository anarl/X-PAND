rm(list = ls())

## Paths 
Path_Output <- "/Users/arl/Documentos/XPAND/Transfection/Sample_3mPB/Sample_3mPB_newFilters/"
path_plot <- paste0(Path_Output, "plots/")
path_seuobjs <- paste0(Path_Output, "seuObj/")

# Library ------------------------------------------------
set.seed(23)
suppressMessages(library(BuenColors))
suppressMessages(library(RColorBrewer))
suppressMessages(library(ggplot2))
suppressMessages(library(cowplot))
suppressMessages(library(dplyr))
suppressMessages(library(clusterProfiler))
suppressMessages(library(org.Hs.eg.db))
suppressMessages(library(DESeq2))
suppressMessages(library(ggpubr))
suppressMessages(library(biomaRt))
setwd(Path_Output)

## Read pseudoBulk counts
pseudoBulk10dpt <- read.csv(paste0(Path_Output, "Merge10dpt_pseudobulk.csv"), row.names = 1)
pseudoBulk10dpt[1:5,1:5]


## Loop to do DESeq on each cell type
metadata <- data.frame(row.names = colnames(pseudoBulk10dpt),
                       orig.ident = sapply(strsplit(colnames(pseudoBulk10dpt), "_"), `[`, 1),
                       cellType =  sapply(strsplit(colnames(pseudoBulk10dpt), "_"), `[`, 2),
                       vector = sapply(strsplit(colnames(pseudoBulk10dpt), "_"), `[`, 3))
metadata$patient <- sapply(strsplit(metadata$orig.ident, "\\."), `[`, 2) %>% sub("RV|LV", "", .)
cellTypes <- unique(metadata$cellType)

### Define variables to save results
LVvsRV <- list()
GSEA_go_LVvsRV <- list()
GSEA_kegg_LVvsRV <- list()

LVvsnoLV <- list()
GSEA_go_LVvsnoLV <- list()
GSEA_kegg_LVvsnoLV <- list()

RVvsnoRV <- list()
GSEA_go_RVvsnoRV <- list()
GSEA_kegg_RVvsnoRV <- list()


for (i in cellTypes[11:13]) {
  metadata_cell <- subset(metadata, cellType == i)
  counts <- pseudoBulk10dpt[,rownames(metadata_cell)]
  
  dds <- DESeqDataSetFromMatrix(countData = counts, colData = metadata_cell, 
                                design = ~vector + patient)
  keep <- rowSums(counts(dds) >= 10) > 0
  dds <- dds[keep,]
  dds <- DESeq(dds)
  
  LVvsRV[[i]] <- results(dds, contrast = c("vector", "LV", "RV"))
  write.csv(LVvsRV[[i]], paste0(Path_Output,"DEG_",i,"_LVvsRV_pseudo.csv"))
  
  LVvsRV[[i]]$ENTREZ <- mapIds(org.Hs.eg.db, keys = rownames(LVvsRV[[i]]), 
                             keytype = "SYMBOL", column = "ENTREZID")
  
  ## GSEA
  gsea <- LVvsRV[[i]]$log2FoldChange
  names(gsea) <- rownames(LVvsRV[[i]])
  gsea <- gsea[order(gsea, decreasing = T)]
  GSEA_go_LVvsRV[[i]] <- gseGO(geneList = gsea,ont = "All", OrgDb = org.Hs.eg.db, keyType = "SYMBOL")
  write.csv(GSEA_go_LVvsRV[[i]], paste0(Path_Output,"GSEA_go_",i,"_LVvsRV_pseudo.csv"))
  
  gsea <- LVvsRV[[i]][!(is.na(LVvsRV[[i]]$ENTREZ)),"log2FoldChange"]
  names(gsea) <- LVvsRV[[i]][!(is.na(LVvsRV[[i]]$ENTREZ)),"ENTREZ"]
  gsea <- gsea[order(gsea, decreasing = T)]
  GSEA_kegg_LVvsRV[[i]] <- gseKEGG(geneList = gsea, organism = "hsa")
  GSEA_kegg_LVvsRV[[i]] <- setReadable(GSEA_kegg_LVvsRV[[i]], OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
  write.csv(GSEA_kegg_LVvsRV[[i]], paste0(Path_Output,"GSEA_kegg_",i,"_LVvsRV_pseudo.csv"))
  
  
  
  LVvsnoLV[[i]] <- results(dds, contrast = c("vector", "LV", "noLV"))
  write.csv(LVvsnoLV[[i]], paste0(Path_Output,"DEG_",i,"_LVvsnoLV_pseudo.csv"))
  
  LVvsnoLV[[i]]$ENTREZ <- mapIds(org.Hs.eg.db, keys = rownames(LVvsnoLV[[i]]), 
                               keytype = "SYMBOL", column = "ENTREZID")
  
  ## GSEA
  gsea <- LVvsnoLV[[i]]$log2FoldChange
  names(gsea) <- rownames(LVvsnoLV[[i]])
  gsea <- gsea[order(gsea, decreasing = T)]
  GSEA_go_LVvsnoLV[[i]] <- gseGO(geneList = gsea,ont = "All", OrgDb = org.Hs.eg.db, keyType = "SYMBOL")
  write.csv(GSEA_go_LVvsnoLV[[i]], paste0(Path_Output,"GSEA_go_",i,"_LVvsnoLV_pseudo.csv"))
  
  gsea <- LVvsnoLV[[i]][!(is.na(LVvsnoLV[[i]]$ENTREZ)),"log2FoldChange"]
  names(gsea) <- LVvsnoLV[[i]][!(is.na(LVvsnoLV[[i]]$ENTREZ)),"ENTREZ"]
  gsea <- gsea[order(gsea, decreasing = T)]
  GSEA_kegg_LVvsnoLV[[i]] <- gseKEGG(geneList = gsea, organism = "hsa")
  GSEA_kegg_LVvsnoLV[[i]] <- setReadable(GSEA_kegg_LVvsnoLV[[i]], OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
  write.csv(GSEA_kegg_LVvsnoLV[[i]], paste0(Path_Output,"GSEA_kegg_",i,"_LVvsnoLV_pseudo.csv"))
  
  
  RVvsnoRV[[i]] <- results(dds, contrast = c("vector", "RV", "noRV"))
  write.csv(RVvsnoRV[[i]], paste0(Path_Output,"DEG_",i,"_RVvsnoRV_pseudo.csv"))
  
  RVvsnoRV[[i]]$ENTREZ <- mapIds(org.Hs.eg.db, keys = rownames(RVvsnoRV[[i]]), 
                               keytype = "SYMBOL", column = "ENTREZID")
  
  ## GSEA
  gsea <- RVvsnoRV[[i]]$log2FoldChange
  names(gsea) <- rownames(RVvsnoRV[[i]])
  gsea <- gsea[order(gsea, decreasing = T)]
  GSEA_go_RVvsnoRV[[i]] <- gseGO(geneList = gsea,ont = "All", OrgDb = org.Hs.eg.db, keyType = "SYMBOL")
  write.csv(GSEA_go_RVvsnoRV[[i]], paste0(Path_Output,"GSEA_go_",i,"_RVvsnoRV_pseudo.csv"))
  
  gsea <- RVvsnoRV[[i]][!(is.na(RVvsnoRV[[i]]$ENTREZ)),"log2FoldChange"]
  names(gsea) <- RVvsnoRV[[i]][!(is.na(RVvsnoRV[[i]]$ENTREZ)),"ENTREZ"]
  gsea <- gsea[order(gsea, decreasing = T)]
  GSEA_kegg_RVvsnoRV[[i]] <- gseKEGG(geneList = gsea, organism = "hsa")
  GSEA_kegg_RVvsnoRV[[i]] <- setReadable(GSEA_kegg_RVvsnoRV[[i]], OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
  write.csv(GSEA_kegg_RVvsnoRV[[i]], paste0(Path_Output,"GSEA_kegg_",i,"_RVvsnoRV_pseudo.csv"))
}


pseudoBulk10dpt_All <- read.csv(paste0(Path_Output, "Merge10dpt_pseudobulk_AllCellTypes.csv"), row.names = 1)
metadata_All <- data.frame(row.names = colnames(pseudoBulk10dpt_All),
                          orig.ident = sapply(strsplit(colnames(pseudoBulk10dpt_All), "_"), `[`, 1),
                          vector = sapply(strsplit(colnames(pseudoBulk10dpt_All), "_"), `[`, 2))
metadata_All$patient <- sapply(strsplit(metadata_All$orig.ident, "\\."), `[`, 2) %>% sub("RV|LV", "", .)
dds <- DESeqDataSetFromMatrix(countData = pseudoBulk10dpt_All, colData = metadata_All, 
                              design = ~vector + patient)
keep <- rowSums(counts(dds) >= 100) > 0
dds <- dds[keep,]
dds <- DESeq(dds)

#Estracting transformed values
vsd <- vst(dds, blind = FALSE)

### DEG 
LVvsRV[["AllCells"]] <- results(dds, contrast = c("vector", "LV", "RV"))
LVvsnoLV[["AllCells"]] <- results(dds, contrast = c("vector", "RV", "noRV"))
RVvsnoRV[["AllCells"]] <- results(dds, contrast = c("vector", "RV", "noRV"))

##Plot PCA
assay(vsd) <- removeBatchEffect(assay(vsd), batch = vsd$patient,
                                design = model.matrix(~ vector, colData(vsd)))
data <- plotPCA(vsd, intgroup = c("vector", "patient"), returnData=TRUE)
data.frame(data$name)
percentVar <- round(100*attr(data, "percentVar"))
png("plots/Merge10dpt_PCA.Replicates.png", width = 1000, height = 1000)
ggplot(data, aes(PC1, PC2, color= vector)) + 
  geom_text(data = data, aes(x = PC1+1, y = PC2+2,label=patient), cex =4) +
  geom_point(cex=5) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) + 
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        panel.background = element_blank(), axis.line = element_line(colour = "black", size = 2),
        legend.text = element_text(size = 40), legend.title = element_text(size = 40),
        axis.title = element_text(size = 40), axis.text = element_text(size = 40))
dev.off()

### Heatmap DEG
LVvsRV_sig <- subset(LVvsRV$AllCells, padj < 0.05)
LVvsnoLV_sig <- subset(LVvsnoLV$AllCells, padj < 0.05)
RVvsnoRV_sig <- subset(RVvsnoRV$AllCells, padj < 0.05)
pheatmap_counts <- assay(vsd)[which(row.names(assay(vsd)) %in% row.names(LVvsRV_sig)|
                                  row.names(assay(vsd)) %in% row.names(LVvsnoLV_sig)|
                                  row.names(assay(vsd)) %in% row.names(RVvsnoRV_sig)),]

png("plots/Merge10dpt_DEG_allcells.png", width = 400, height = 700)
pheatmap(as.matrix(pheatmap_counts), show_rownames = F, scale = "row",
         clustering_distance_rows = "euclidean", clustering_method = "complete", 
         border_color = NA)
dev.off()


Merge10dpt_HSC <- readRDS(paste0(path_seuobjs, "Merge10dpt_HSC.rds"))
table(Merge10dpt_HSC$cellTypeMerge)
Merge10dpt_HSC <- subset(Merge10dpt_HSC, cellTypeMerge %in% c("ActivatedHSC", "LT_HSC"))
Merge10dpt_HSC_pseudo <- AggregateExpression(Merge10dpt_HSC, group.by = c("orig.ident", "vector"))
Merge10dpt_HSC_pseudo <- Merge10dpt_HSC_pseudo$RNA
Merge10dpt_HSC <- NULL

metadata_HSC <- data.frame(row.names = colnames(Merge10dpt_HSC_pseudo),
                           orig.ident = sapply(strsplit(colnames(Merge10dpt_HSC_pseudo), "_"), `[`, 1),
                           vector = sapply(strsplit(colnames(Merge10dpt_HSC_pseudo), "_"), `[`, 2))
metadata_HSC$patient <- sapply(strsplit(metadata_HSC$orig.ident, "-"), `[`, 1) %>% sub("RV|LV", "", .)
dds <- DESeqDataSetFromMatrix(countData = Merge10dpt_HSC_pseudo, colData = metadata_HSC, 
                              design = ~vector + patient)
keep <- rowSums(counts(dds) >= 100) > 0
dds <- dds[keep,]
dds <- DESeq(dds)

#Estracting transformed values
vsd <- vst(dds, blind = FALSE)

### DEG 
LVvsRV[["HSC"]] <- results(dds, contrast = c("vector", "LV", "RV"))
LVvsnoLV[["HSC"]] <- results(dds, contrast = c("vector", "RV", "noRV"))
RVvsnoRV[["HSC"]] <- results(dds, contrast = c("vector", "RV", "noRV"))

##Plot PCA
assay(vsd) <- removeBatchEffect(assay(vsd), batch = vsd$patient,
                                design = model.matrix(~ vector, colData(vsd)))
data <- plotPCA(vsd, intgroup = c("vector", "patient"), returnData=TRUE)
data.frame(data$name)
percentVar <- round(100*attr(data, "percentVar"))
png("plots/Merge10dpt_HSC_PCA.Replicates.png", width = 1000, height = 1000)
ggplot(data, aes(PC1, PC2, color= vector)) + 
  geom_text(data = data, aes(x = PC1+1, y = PC2+2,label=patient), cex =4) +
  geom_point(cex=5) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) + 
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        panel.background = element_blank(), axis.line = element_line(colour = "black", size = 2),
        legend.text = element_text(size = 40), legend.title = element_text(size = 40),
        axis.title = element_text(size = 40), axis.text = element_text(size = 40))
dev.off()

### Heatmap DEG
LVvsRV_sig <- subset(LVvsRV$HSC, padj < 0.05)
LVvsnoLV_sig <- subset(LVvsnoLV$HSC, padj < 0.05)
RVvsnoRV_sig <- subset(RVvsnoRV$HSC, padj < 0.05)
pheatmap_counts <- assay(vsd)[which(row.names(assay(vsd)) %in% row.names(LVvsRV_sig)|
                                      row.names(assay(vsd)) %in% row.names(LVvsnoLV_sig)|
                                      row.names(assay(vsd)) %in% row.names(RVvsnoRV_sig)),]

png("plots/Merge10dpt_DEG_HSC.png", width = 400, height = 700)
pheatmap(as.matrix(pheatmap_counts), show_rownames = T, scale = "row",
         clustering_distance_rows = "euclidean", clustering_method = "complete", 
         border_color = NA)
dev.off()



### Heatmap DEG
LVvsRV_sig <- subset(LVvsRV$ActivatedHSC, padj < 0.05)
LVvsnoLV_sig <- subset(LVvsnoLV$ActivatedHSC, padj < 0.05)
RVvsnoRV_sig <- subset(RVvsnoRV$ActivatedHSC, padj < 0.05)
pheatmap_counts <- assay(vsd)[which(row.names(assay(vsd)) %in% row.names(LVvsRV_sig)|
                                      row.names(assay(vsd)) %in% row.names(LVvsnoLV_sig)|
                                      row.names(assay(vsd)) %in% row.names(RVvsnoRV_sig)),]

png("plots/Merge10dpt_DEG_activatedHSC.png", width = 400, height = 700)
pheatmap(as.matrix(pheatmap_counts), show_rownames = T, scale = "row",
         clustering_distance_rows = "euclidean", clustering_method = "complete", 
         border_color = NA)
dev.off()




#### Downsampling

min_cells <- 40
pseudobulk_downsample <- function(seu, patient_col, lv_col) {
  meta <- seu@meta.data
  counts <- GetAssayData(seu, layer = "counts")
  pb_list <- list()
  pb_meta <- list()
  for (pat in unique(meta[[patient_col]])) {
    meta_pat <- meta[meta[[patient_col]] == pat, ]
    lv_counts <- table(meta_pat[[lv_col]])
    if (any(lv_counts < min_cells)) next
    n <- min(lv_counts)
    for (lv in names(lv_counts)) {
      cells <- rownames(meta_pat)[meta_pat[[lv_col]] == lv]
      cells_ds <- sample(cells, n)
      pb <- Matrix::rowSums(counts[, cells_ds, drop = FALSE])
      pb_list[[paste(pat, lv, sep = "_")]] <- pb
      pb_meta[[paste(pat, lv, sep = "_")]] <- data.frame(patient = pat,
                                                         LV_type = lv,
                                                         n_cells = n)
    }
  }
  pb_mat <- do.call(cbind, pb_list)
  pb_meta <- do.call(rbind, pb_meta)
  return(list(counts = pb_mat, meta = pb_meta))
}

Merge10dpt_HSC$patient <- sapply(strsplit(Merge10dpt_HSC$orig.ident, "_"), `[`, 1) %>% sub("RV|LV", "", .)
pb <- pseudobulk_downsample(Merge10dpt_HSC, patient_col = "patient", lv_col = "vector")

pb <- readRDS("seuObj/Merge10dpt_pseudobulk_downsampled.RDS")
dds <- DESeqDataSetFromMatrix(countData = pb$counts, colData = pb$meta, 
                              design = ~LV_type + patient)
keep <- rowSums(counts(dds) >= 10) > 0
dds <- dds[keep,]
dds <- DESeq(dds)

#Estracting transformed values
vsd <- varianceStabilizingTransformation(dds, blind = FALSE)

### DEG 
LVvsRV[["All_subsampled"]] <- results(dds, contrast = c("LV_type", "LV", "RV"))
LVvsnoLV[["All_subsampled"]] <- results(dds, contrast = c("LV_type", "RV", "noRV"))
RVvsnoRV[["All_subsampled"]] <- results(dds, contrast = c("LV_type", "RV", "noRV"))

##Plot PCA
assay(vsd) <- removeBatchEffect(assay(vsd), batch = vsd$patient,
                                design = model.matrix(~ LV_type, colData(vsd)))
data <- plotPCA(vsd, intgroup = c("LV_type", "patient"), returnData=TRUE)
data.frame(data$name)
percentVar <- round(100*attr(data, "percentVar"))
png("plots/Merge10dpt_HSCsubsampled_PCA.Replicates.png", width = 1000, height = 1000)
ggplot(data, aes(PC1, PC2, color= LV_type)) + 
  geom_text(data = data, aes(x = PC1+1, y = PC2+2,label=patient), cex =4) +
  geom_point(cex=5) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) + 
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        panel.background = element_blank(), axis.line = element_line(colour = "black", size = 2),
        legend.text = element_text(size = 40), legend.title = element_text(size = 40),
        axis.title = element_text(size = 40), axis.text = element_text(size = 40))
dev.off()

### Heatmap DEG
LVvsRV_sig <- subset(LVvsRV$HSC_subsampled, padj < 0.05)
LVvsnoLV_sig <- subset(LVvsnoLV$HSC_subsampled, padj < 0.05)
RVvsnoRV_sig <- subset(RVvsnoRV$HSC_subsampled, padj < 0.05)
pheatmap_counts <- assay(vsd)[which(row.names(assay(vsd)) %in% row.names(LVvsRV_sig)|
                                      row.names(assay(vsd)) %in% row.names(LVvsnoLV_sig)|
                                      row.names(assay(vsd)) %in% row.names(RVvsnoRV_sig)),]

png("plots/Merge10dpt_DEG_HSCsubsampling.png", width = 400, height = 700)
pheatmap(as.matrix(pheatmap_counts), show_rownames = T, scale = "row",
         clustering_distance_rows = "euclidean", clustering_method = "complete", 
         border_color = NA)
dev.off()



dge <- DGEList(pb$counts)
dge <- calcNormFactors(dge)

design <- model.matrix(~ patient + LV_type, data = pb$meta)

v <- voomWithQualityWeights(dge, design, plot = FALSE)
fit <- lmFit(v, design)
fit <- eBayes(fit)

res <- topTable(
  fit,
  coef = "LV_typeRV",   # change to match your factor
  number = Inf,
  sort.by = "none"
)


