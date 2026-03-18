## R

## Paths 
Path_Output <- "/home/alopez.1/XPAND/scATAC/Sample_3mPB_new/"
path_counts <-"/home/alopez.1/XPAND/scATAC/Counts/"
path_seuobjs <- paste0(Path_Output, "seuObj/")
path_plot <- paste0(Path_Output, "plots/")

# Library ------------------------------------------------
set.seed(23)
suppressMessages(library(Seurat))
suppressMessages(library(Signac))
suppressMessages(library(scDblFinder))
suppressMessages(library(EnsDb.Hsapiens.v86))
suppressMessages(library(BSgenome.Hsapiens.UCSC.hg38))
suppressMessages(library(scCustomize))
suppressMessages(library(scNextPlot))
suppressMessages(library(RColorBrewer))
suppressMessages(library(BuenColors))
suppressMessages(library(ggplot2))
suppressMessages(library(patchwork))
suppressMessages(library(dplyr))

setwd(Path_Output)

# Build Raw SeuObj ---------------------------------------
# Settings

SampleName <- c("LV12_2dpt", "LV13_2dpt", "RV12_2dpt", "RV13_2dpt", "LV12_10dpt", "LV13_10dpt", "RV12_10dpt", "RV13_10dpt")

my_pal <- c(jdb_palette("corona"),jdb_palette("lawhoops"),jdb_palette("brewer_spectra"),
            jdb_palette("samba_color"),jdb_palette("wolfgang_basic"))

sampleCol <- my_pal[1:13]
names(sampleCol) <- c("LV11_2dpt", "LV12_2dpt", "LV13_2dpt", "RV11_2dpt", "RV13_2dpt", 
  "LV11_10dpt", "LV12_10dpt", "LV12_10dpt_rep", "LV13_10dpt", "RV11_10dpt", "RV12_10dpt", "RV13_10dpt", "RV12_2dpt")


annotation <- GetGRangesFromEnsDb(ensdb = EnsDb.Hsapiens.v86)
seqlevelsStyle(annotation) <- 'Ensembl'
seqlevelsStyle(blacklist_hg38_unified) <- 'Ensembl'
genome(annotation) <- "hg38"

SeuObj_ATAC <- list()

for (sample_name in SampleName) {
      counts_ATAC <- Read10X_h5(paste0(path_counts,sample_name,"/outs/filtered_peak_bc_matrix.h5"))
      SeuObj_ATAC_raw <- CreateChromatinAssay(counts= counts_ATAC, sep = c(":","-"),  
                           fragments= paste0(path_counts,sample_name,"/outs/fragments.tsv.gz"))
      SeuObj_ATAC_raw <-  CreateSeuratObject(counts = SeuObj_ATAC_raw, assay = "ATAC", meta.data = paste0(path_counts, "ATAC/", sample_name))
      
      barcode_metrics <- read.csv(file = paste0(path_counts,sample_name,"/outs/singlecell.csv"), header = TRUE, row.names = 1)
      SeuObj_ATAC_raw <- AddMetaData(object = SeuObj_ATAC_raw, metadata = barcode_metrics)
 

      vectorCounts <- sapply(rownames(SeuObj_ATAC_raw@assays$ATAC@counts), function(x) {strsplit(x, split = "-")[[1]][1]})
      if (length(which(vectorCounts %in% c("LV","RV"))) > 1 ) {
            SeuObj_ATAC_raw[["counts.vector.ATAC"]] <- colSums(SeuObj_ATAC_raw@assays$ATAC@counts[which(vectorCounts %in% c("LV","RV")),])
      } else if (length(which(vectorCounts %in% c("LV","RV"))) == 1) {
            SeuObj_ATAC_raw[["counts.vector.ATAC"]] <- SeuObj_ATAC_raw@assays$ATAC@counts[which(vectorCounts %in% c("LV","RV")),]
      } else {print(paste0(sample_name," has no vector peaks"))}
      SeuObj_ATAC_raw[["percent.vector.ATAC"]] <-  PercentageFeatureSet(SeuObj_ATAC_raw, pattern = vectorCounts[1], assay = "ATAC")

      
# scDblFinder Decontamination -----------------------
            # RNA
    grange.counts <- StringToGRanges(rownames(counts_ATAC), sep = c(":", "-"))
    grange.use <- seqnames(grange.counts) %in% standardChromosomes(grange.counts)
    counts_ATAC <- counts_ATAC[as.vector(grange.use),]
    atac_sce <- scDblFinder(SingleCellExperiment(list(counts=counts_ATAC)))
    
    atac_counts <- assays(atac_sce)[[1]]
    
    # Build Seurat Object with scDbl ------------------------------
            # RNA      
    SeuObj_ATAC[[sample_name]] <- CreateChromatinAssay(counts= atac_counts, sep = c(":","-"), genome = "hg38",
            min.cells = 10, annotation = annotation, fragments= paste0(path_counts,sample_name,"/outs/fragments.tsv.gz"))
    SeuObj_ATAC[[sample_name]] <-  CreateSeuratObject(counts = SeuObj_ATAC[[sample_name]], assay = "ATAC")
    
    SeuObj_ATAC[[sample_name]] <- AddMetaData(object = SeuObj_ATAC[[sample_name]], metadata = barcode_metrics)
    SeuObj_ATAC[[sample_name]] <- AddMetaData(object = SeuObj_ATAC[[sample_name]], metadata = as.data.frame(atac_sce@colData))
    SeuObj_ATAC[[sample_name]][["counts.vector"]] <- SeuObj_ATAC_raw[["counts.vector.ATAC"]]
    SeuObj_ATAC[[sample_name]][["percent.vector"]] <-  SeuObj_ATAC_raw[["percent.vector.ATAC"]]

           # Add Metadata
    SeuObj_ATAC[[sample_name]] <- Store_Misc_Info_Seurat(SeuObj_ATAC[[sample_name]], data_to_store =  summary(SeuObj_ATAC[[sample_name]]@meta.data$scDblFinder.class_RNA)[[2]][1], 
        data_name = "Doblets_ATAC",overwrite = TRUE)

    SeuObj_ATAC[[sample_name]]@meta.data$orig.ident <- sample_name
    
      # Save SeuObj Raw ----------------------------------
      saveRDS(SeuObj_ATAC[[sample_name]], file = paste0(path_seuobjs,sample_name,"_SeuObj_ATAC_raw.rds"))
    
      # Plots --------------------------------------------
    pdf(paste0(path_plot,sample_name,"_raw_Features_ViolinPlot.pdf"), width=15, height=15)
    print(VlnPlot(object = SeuObj_ATAC[[sample_name]], features = c("nCount_ATAC","nFeature_ATAC","mitochondrial","counts.vector","percent.vector"), pt.size= 0.1, ncol =4))
    dev.off()

}


metadata <- data.frame()

for (sample_name in SampleName) {
  SeuObj_ATAC[[sample_name]] <- readRDS(paste0(path_seuobjs,sample_name,"_SeuObj_ATAC_raw.rds"))
  SeuObj_ATAC[[sample_name]]$orig.ident <- sample_name
  metadata <- rbind(metadata, SeuObj_ATAC[[sample_name]]@meta.data)
}

metadata$orig.ident <- factor(metadata$orig.ident, levels = c(SampleName))

pdf(paste0(path_plot,"Features_Density_BySample_scDblFinder.pdf"), width=10, height=6)
features_to_plot <- c("nCount_ATAC", "nFeature_ATAC","counts.vector","percent.vector")
for (feature in features_to_plot) {
  plot_title <- paste("Distribution of", feature, "by sample")
  
  p <- ggplot(metadata, aes(x = .data[[feature]], fill = orig.ident)) +
    geom_density(alpha = 0.5) + labs(title = plot_title, x = feature, y = "Density") +
    scale_fill_manual(values = sampleCol) + theme_minimal() 
  
  print(p)
}
dev.off()
pdf(paste0(path_plot,"Features_Vln_BySample_scDblFinder.pdf"), width=6, height=6)
features_to_plot <- c("nCount_ATAC", "nFeature_ATAC","counts.vector","percent.vector")
for (feature in features_to_plot) {
  plot_title <- paste("Distribution of", feature, "by sample")
  
  p <- ggplot(metadata, aes(y = .data[[feature]], x = orig.ident, fill = orig.ident)) + 
    geom_jitter(size=.2, width = .2, alpha = .3) +
    geom_violin(alpha = 0.5) + labs(title = plot_title, x = feature, y = "Density") +
    scale_fill_manual(values = sampleCol) + theme_minimal() 
  
  print(p)
}
dev.off()






##########################################
#######    Filtering per sample    #######
##########################################

SeuObjs_filter <- list()

for (sample_name in SampleName) {

 # Filtering ----------------------------------------------
      
  SeuObj_ATAC[[sample_name]] <- NucleosomeSignal(SeuObj_ATAC[[sample_name]], assay = "ATAC")
  SeuObj_ATAC[[sample_name]] <- TSSEnrichment(SeuObj_ATAC[[sample_name]], assay = "ATAC")
          
  SeuObj_ATAC[[sample_name]]$FRIP <- SeuObj_ATAC[[sample_name]]$peak_region_fragments/SeuObj_ATAC[[sample_name]]$passed_filters
  SeuObj_ATAC[[sample_name]]$pct_reads_in_peaks <- SeuObj_ATAC[[sample_name]]$peak_region_fragments / SeuObj_ATAC[[sample_name]]$passed_filters * 100

  SeuObj_ATAC[[sample_name]]$blacklist_ratio <- FractionCountsInRegion(SeuObj_ATAC[[sample_name]], assay = "ATAC", regions = blacklist_hg38_unified)


  pdf(paste0(path_plot, sample_name, "_DensityScatter.pdf"))
      print(DensityScatter(SeuObj_ATAC[[sample_name]], x = "nCount_ATAC", y = "TSS.enrichment", log_x=T, quantiles=T))
  dev.off()


  SeuObjs_filter[[sample_name]] <- subset(x = SeuObj_ATAC[[sample_name]],
    subset = pct_reads_in_peaks > 15 &   #Maybe up to 35?
             nucleosome_signal < 2 &
             TSS.enrichment > 1 &
             blacklist_ratio < 0.05 &
             scDblFinder.class == "singlet" & 
             nCount_ATAC > 1000) 
             
      
      SeuObjs_filter[[sample_name]] <- Store_Misc_Info_Seurat(SeuObjs_filter[[sample_name]], data_to_store = c("singlet", "pct_reads_in_peaks > 15" , "blacklist_hg38 < 0.05",
            "nucleosome_signal < 2", "TSS.enrichment > 1"), data_name = "Filtering")  
      SeuObjs_filter[[sample_name]] <- Store_Misc_Info_Seurat(SeuObjs_filter[[sample_name]], data_to_store = dim(SeuObjs_filter[[sample_name]])[2], data_name = "Ncells_After_Filter")      

  
      # Save SeuObj 
  saveRDS(SeuObjs_filter[[sample_name]], file = paste0(path_seuobjs,sample_name,"_SeuObj_ATAC_filter.rds"))
    
  # Plost ------------------------------------------------ 
  pdf(paste0(path_plot,sample_name,"_Filter_Features_ViolinPlot.pdf"), width=15, height=15)
  print(VlnPlot(object = SeuObjs_filter[[sample_name]], features = c("nCount_ATAC","nFeature_ATAC","mitochondrial","counts.vector","percent.vector","pct_reads_in_peaks","TSS.enrichment"), pt.size= 0.1, ncol = 5))
  dev.off()
  
}

   
  # Load Object --------------------------------------------
metadata <- data.frame()

for (sample_name in SampleName) {
  SeuObjs_filter[[sample_name]]$orig.ident <- sample_name
  metadata <- rbind(metadata, SeuObjs_filter[[sample_name]]@meta.data)
}

metadata$orig.ident <- factor(metadata$orig.ident, levels = c(SampleName))

pdf(paste0(path_plot,"Features_Density_BySample_filter.pdf"), width=10, height=6)
features_to_plot <- c("nCount_ATAC","nFeature_ATAC","mitochondrial","counts.vector","percent.vector","pct_reads_in_peaks","TSS.enrichment")
for (feature in features_to_plot) {
  plot_title <- paste("Distribution of", feature, "by sample")
  
  p <- ggplot(metadata, aes(x = .data[[feature]], fill = orig.ident)) +
    geom_density(alpha = 0.5) + labs(title = plot_title, x = feature, y = "Density") +
    scale_fill_manual(values = my_pal) + theme_minimal() 
  
  print(p)
}
dev.off()

pdf(paste0(path_plot,"Features_Vln_BySample_filter.pdf"), width=6, height=6)
features_to_plot <- c("nCount_ATAC","nFeature_ATAC","mitochondrial","counts.vector","percent.vector","pct_reads_in_peaks","TSS.enrichment")
for (feature in features_to_plot) {
  plot_title <- paste("Distribution of", feature, "by sample")
  
  p <- ggplot(metadata, aes(y = .data[[feature]], x= orig.ident, fill = orig.ident)) + 
    geom_jitter(size=.2, width = .2, alpha = .2) +
    geom_violin(alpha = 0.8) + labs(title = plot_title, x = feature, y = "Density") +
    scale_fill_manual(values = my_pal) + theme_minimal() 
  
  print(p)
}
dev.off()





##########################################
#######    Processing by Sample    #######
##########################################

suppressMessages(library(scNextPlot))
for (sample_name in SampleName) {
  # Mono-Omic Processing ---------------------------------
      # Gene Expression Processing ----------------------
        # DNA Accessibility Processing ---------------------
  SeuObjs_filter[[sample_name]] <- FindTopFeatures(SeuObjs_filter[[sample_name]], min.cutoff = "q0") 
  SeuObjs_filter[[sample_name]] <- RunTFIDF(SeuObjs_filter[[sample_name]])
  SeuObjs_filter[[sample_name]] <- RunSVD(SeuObjs_filter[[sample_name]])
  SeuObjs_filter[[sample_name]] <- RunUMAP(SeuObjs_filter[[sample_name]], reduction = "lsi", dims = 2:30, reduction.name = "umap_atac")
  SeuObjs_filter[[sample_name]] <- FindNeighbors(object = SeuObjs_filter[[sample_name]], reduction = 'lsi', dims = 2:30)
  SeuObjs_filter[[sample_name]] <- FindClusters(object = SeuObjs_filter[[sample_name]], verbose = T, algorithm = 3)
  

  pdf(paste0(path_plot,sample_name,"_UMAP_ATAC_Clustering.pdf"), width=8, height=8)
  DimPlot(SeuObjs_filter[[sample_name]], reduction = "umap_atac", label = TRUE, label.size = 3, cols= my_pal)
  dev.off()
   
  
  # Save SeuObj Process --------------------------------------
  saveRDS(SeuObjs_filter[[sample_name]], file = paste0(path_seuobjs,sample_name,"_SeuObj_ATAC_Process.rds"))
}



