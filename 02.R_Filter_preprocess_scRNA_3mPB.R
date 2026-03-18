######   Filter and preprocess   ########

## /opt_repository/R-4.2.2/bin/R

## Paths 
Path_Output <- "/home/alopez.1/XPAND/scRNA/Sample_3mPB_new/"
path_counts <-"/home/alopez.1/XPAND/scRNA/Counts/"
path_seuobjs <- paste0(Path_Output, "seuObj/")
path_plot <- paste0(Path_Output, "plots/")

# Library ------------------------------------------------
set.seed(23)
suppressMessages(library(Seurat))
suppressMessages(library(scDblFinder))
suppressMessages(library(scCustomize))
suppressMessages(library(BuenColors))
suppressMessages(library(Matrix))

setwd(Path_Output)


# Build Raw SeuObj ---------------------------------------
# Settings

SampleName <- c("LV11_2dpt", "LV13_2dpt", "RV11_2dpt", "RV13_2dpt", "LV11_10dpt", "LV12_10dpt", "LV13_10dpt", "RV11_10dpt", "RV12_10dpt", "RV13_10dpt")

SeuObjs <- list()
SampleName <- c("LV12_2dpt", "LV12_10dpt_rep")
######################################
#######    Create SeuObject    #######
######################################

for (sample_name in SampleName) {
    
    paste0(path_counts,sample_name,"/outs/filtered_feature_bc_matrix.h5")
    counts <- Read10X_h5(paste0(path_counts,sample_name,"/outs/filtered_feature_bc_matrix.h5"))
    SeuObjs_raw <- CreateSeuratObject(counts = counts, assay = "RNA")
    
    if ("RV" %in% rownames(counts)) {
       SeuObjs_raw[["counts.vector"]] <- counts["RV",]
       SeuObjs_raw[["percent.vector"]] <-  PercentageFeatureSet(SeuObjs_raw, pattern = "RV", assay = "RNA")
    }
    if ("LV" %in% rownames(counts)) {
       SeuObjs_raw[["counts.vector"]] <- counts["LV",]
       SeuObjs_raw[["percent.vector"]] <-  PercentageFeatureSet(SeuObjs_raw, pattern = "LV", assay = "RNA")
    }
    
    # scDblFinder Decontamination -----------------------
            # RNA
    counts <- counts[!rownames(counts) %in% c("RV", "LV"), ]
    rna_sce <- scDblFinder(SingleCellExperiment(list(counts=counts)))
    # Build Seurat Object with scDbl ------------------------------
            # RNA      
    SeuObjs[[sample_name]] <- CreateSeuratObject(counts= counts(rna_sce), meta.data= as.data.frame(colData(rna_sce)), assay = "RNA",
                                 project= sample_name, min.cells = 10)
    SeuObjs[[sample_name]][["percent.mt"]] <- PercentageFeatureSet(SeuObjs[[sample_name]], pattern = "^MT-", assay = "RNA")
    SeuObjs[[sample_name]][["percent.rb"]] <- PercentageFeatureSet(SeuObjs[[sample_name]], pattern = "^RP[SL]", assay = "RNA")

    SeuObjs[[sample_name]][["counts.vector"]] <- SeuObjs_raw[["counts.vector"]]
    SeuObjs[[sample_name]][["percent.vector"]] <-  SeuObjs_raw[["percent.vector"]]
    

            # Add Metadata
    SeuObjs[[sample_name]] <- Store_Misc_Info_Seurat(SeuObjs[[sample_name]], data_to_store =  summary(SeuObjs[[sample_name]]@meta.data$scDblFinder.class_RNA)[[2]][1], 
        data_name = "Doblets_RNA",overwrite = TRUE)

    SeuObjs[[sample_name]]@meta.data$orig.ident <- sample_name
    
      # Save SeuObj Raw ----------------------------------
    DefaultAssay(SeuObjs[[sample_name]]) <- "RNA"
    saveRDS(SeuObjs[[sample_name]], file = paste0(path_seuobjs,sample_name,"_SeuObj_raw.rds"))
    
      # Plots --------------------------------------------
    pdf(paste0(path_plot,sample_name,"_raw_Features_ViolinPlot.pdf"), width=15, height=15)
    print(VlnPlot(object = SeuObjs[[sample_name]], features = c("nCount_RNA", "nFeature_RNA","percent.mt","percent.rb","counts.vector","percent.vector"), pt.size= 0.1, ncol = 5))
    dev.off()
      
}


SampleName <- c("LV11_2dpt", "LV12_2dpt", "LV13_2dpt", "RV11_2dpt", "RV13_2dpt", 
  "LV11_10dpt", "LV12_10dpt", "LV12_10dpt_rep", "LV13_10dpt", "RV11_10dpt", "RV12_10dpt", "RV13_10dpt")


# Plot QCs -----------------------------------------------
my_pal <- c(jdb_palette("corona"),jdb_palette("lawhoops"),jdb_palette("brewer_spectra"),
            jdb_palette("samba_color"),jdb_palette("wolfgang_basic"))

for (sample_name in SampleName) {
  SeuObjs[[sample_name]] <- readRDS(paste0(path_seuobjs,sample_name,"_SeuObj_raw.rds"))
}

Merge_UnInteg <- Merge_Seurat_List(SeuObjs, add.cell.ids = SampleName)
Merge_UnInteg@meta.data$orig.ident <- factor(Merge_UnInteg@meta.data$orig.ident,
  levels = SampleName)

pdf(paste0(path_plot,"Features_Density_BySample_scDblFinder.pdf"), width=10, height=6)
features_to_plot <- c("nCount_RNA", "nFeature_RNA","percent.mt","percent.rb","counts.vector")
for (feature in features_to_plot) {
  plot_title <- paste("Distribution of", feature, "by sample")
  
  p <- ggplot(Merge_UnInteg@meta.data, aes(x = .data[[feature]], fill = orig.ident)) +
    geom_density(alpha = 0.5) + labs(title = plot_title, x = feature, y = "Density") +
    scale_fill_manual(values = my_pal) + theme_minimal() 
  
  print(p)
}
dev.off()
pdf(paste0(path_plot,"Features_Vln_BySample_scDblFinder.pdf"), width=6, height=6)
features_to_plot <- c("nCount_RNA", "nFeature_RNA","percent.mt","percent.rb","counts.vector")
for (feature in features_to_plot) {
  plot_title <- paste("Distribution of", feature, "by sample")
  
  p <- ggplot(Merge_UnInteg@meta.data, aes(y = .data[[feature]], x = orig.ident, fill = orig.ident)) + 
    geom_jitter(size=.2, width = .2, alpha = .3) +
    geom_violin(alpha = 0.5) + labs(title = plot_title, x = feature, y = "Density") +
    scale_fill_manual(values = my_pal) + theme_minimal() 
  
  print(p)
}
dev.off()



##########################################
#######    Filtering per sample    #######
##########################################

SeuObjs_filter <- list()
for (sample_name in SampleName) {

 # Filtering ----------------------------------------------
      
         # quantile filter
  Count_90 <- quantile(SeuObjs[[sample_name]]@meta.data$nCount_RNA, 0.9)
  Count_10 <- quantile(SeuObjs[[sample_name]]@meta.data$nCount_RNA, 0.1)
  Feature_90 <- quantile(SeuObjs[[sample_name]]@meta.data$nFeature_RNA, 0.9)
  Feature_10 <- quantile(SeuObjs[[sample_name]]@meta.data$nFeature_RNA, 0.1)
  
      # Filtering
  SeuObjs_filter[[sample_name]] <- subset(x = SeuObjs[[sample_name]],
    subset = nCount_RNA > Count_10 &
             nFeature_RNA > Feature_10 &
             percent.mt < 40 &
             scDblFinder.class == "singlet") 
             
            
  SeuObjs_filter[[sample_name]] <- Store_Misc_Info_Seurat(SeuObjs_filter[[sample_name]], data_to_store = c("nCount_RNA > q10", "nFeature_RNA > q10", 
        "percent.mt < 40", "singlet"), data_name = "Filtering")   
     
      # Add Metadata 
  SeuObjs_filter[[sample_name]] <- Store_Misc_Info_Seurat(SeuObjs_filter[[sample_name]], data_to_store = dim(SeuObjs_filter[[sample_name]])[2], data_name = "Ncells_After_Filter")
  
  
      # Save SeuObj 
  DefaultAssay(SeuObjs_filter[[sample_name]]) <- "RNA"
  saveRDS(SeuObjs_filter[[sample_name]], file = paste0(path_seuobjs,sample_name,"_SeuObj_filter.rds"))
    
  # Plost ------------------------------------------------ 
  pdf(paste0(path_plot,sample_name,"_Filter_Features_ViolinPlot.pdf"), width=15, height=15)
  print(VlnPlot(object = SeuObjs_filter[[sample_name]], features = c("nCount_RNA", "nFeature_RNA", "percent.mt","percent.rb","counts.vector"), pt.size= 0.1, ncol = 5))
  dev.off()
  
}

   
  # Load Object --------------------------------------------
Merge_UnInteg <- Merge_Seurat_List(SeuObjs_filter, add.cell.ids = SampleName)
Merge_UnInteg@meta.data$orig.ident <- factor(Merge_UnInteg@meta.data$orig.ident,
  levels = SampleName)

pdf(paste0(path_plot,"Features_Density_BySample_filter.pdf"), width=10, height=6)
features_to_plot <- c("nCount_RNA", "nFeature_RNA", "percent.mt","percent.rb","counts.vector")
for (feature in features_to_plot) {
  plot_title <- paste("Distribution of", feature, "by sample")
  
  p <- ggplot(Merge_UnInteg@meta.data, aes(x = .data[[feature]], fill = orig.ident)) +
    geom_density(alpha = 0.5) + labs(title = plot_title, x = feature, y = "Density") +
    scale_fill_manual(values = my_pal) + theme_minimal() 
  
  print(p)
}
dev.off()

pdf(paste0(path_plot,"Features_Vln_BySample_filter.pdf"), width=6, height=6)
features_to_plot <- c("nCount_RNA", "nFeature_RNA","percent.mt","percent.rb","counts.vector")
for (feature in features_to_plot) {
  plot_title <- paste("Distribution of", feature, "by sample")
  
  p <- ggplot(Merge_UnInteg@meta.data, aes(y = .data[[feature]], x= orig.ident, fill = orig.ident)) + 
    geom_jitter(size=.2, width = .2, alpha = .2) +
    geom_violin(alpha = 0.8) + labs(title = plot_title, x = feature, y = "Density") +
    scale_fill_manual(values = my_pal) + theme_minimal() 
  
  print(p)
}
dev.off()





##########################################
#######    Processing by Sample    #######
##########################################

SeuObjs_scale <- list()

suppressMessages(library(scNextPlot))
for (sample_name in SampleName) {
  # Mono-Omic Processing ---------------------------------
      # Gene Expression Processing ----------------------
  SeuObjs_scale[[sample_name]] <- readRDS(file = paste0(path_seuobjs,sample_name,"_SeuObj_filter.rds"))
  
    # Normalize the counts
  SeuObjs_scale[[sample_name]]<- NormalizeData(SeuObjs_scale[[sample_name]])
  
              # Discovers the most variable features (genes)
  SeuObjs_scale[[sample_name]]<- FindVariableFeatures(SeuObjs_scale[[sample_name]], selection.method= "vst", nfeatures = 2000) 
  
               # Cell Cycle Scores
  SeuObjs_scale[[sample_name]] <- CellCycleScoring(SeuObjs_scale[[sample_name]], s.features= cc.genes.updated.2019$s.genes, g2m.features= cc.genes.updated.2019$g2m.genes)
  SeuObjs_scale[[sample_name]]@meta.data$CC_Diff <- SeuObjs_scale[[sample_name]]@meta.data$S.Score - SeuObjs_scale[[sample_name]]@meta.data$G2M.Score
  
            # Scale Data
  SeuObjs_scale[[sample_name]] <- ScaleData(SeuObjs_scale[[sample_name]], features= rownames(SeuObjs_scale[[sample_name]]), vars.to.regress = c("nCount_RNA", "nFeature_RNA", "percent.mt", "CC_Diff"))  
  
             # Dimensionality Reduction 
  SeuObjs_scale[[sample_name]] <- RunPCA(SeuObjs_scale[[sample_name]], features = VariableFeatures(object = SeuObjs_scale[[sample_name]]))
  
             # Clustering 
  SeuObjs_scale[[sample_name]] <- FindNeighbors(SeuObjs_scale[[sample_name]], dims = 1:30)   
  SeuObjs_scale[[sample_name]] <- RunUMAP(SeuObjs_scale[[sample_name]], dims = 1:30, reduction.name = "umap_rna", verbose = F)
  
  
  
        # Print Plots ------------------------------------
  pdf(paste0(path_plot,sample_name,"_Process_ViolinPlot_Clustering_Scale.pdf"), width=15, height=7)
  print(VlnPlot(object = SeuObjs_scale[[sample_name]], features = c("nCount_RNA", "nFeature_RNA","percent.mt","percent.rb","counts.vector"), pt.size= 0.1, ncol = 5))
  dev.off()
  
  pdf(paste0(path_plot,sample_name,"_Process_UMAP_RNA_Clustering_Scale.pdf"), width=8, height=8)
  DimPlot(SeuObjs_scale[[sample_name]], reduction = "umap_rna", label = TRUE, label.size = 3, cols= my_pal)
  scPlot_allres(SeuObjs_scale[[sample_name]],clustree=T,UMAPs=T,clustreeGenes=NULL,reduction="umap_rna")
  dev.off()
  
  # Save SeuObj  --------------------------------------
  saveRDS(SeuObjs_scale[[sample_name]], file = paste0(path_seuobjs,sample_name,"_SeuObj_Scale.rds"))   
}

