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
suppressMessages(library(UCell))
suppressMessages(library(harmony))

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
genome(annotation) <- "hg38"

SeuObjs_filter <- list()

for (sample_name in SampleName[5:8]) {
SeuObjs_filter[[sample_name]] <- readRDS(file = paste0(path_seuobjs,sample_name,"_SeuObj_ATAC_filter.rds"))   
}

### Merge 10dpt ATAC samples

Merge10dpt <- Merge_Seurat_List(SeuObjs_filter, add.cell.ids = names(SeuObjs_filter))
#rm(SeuObjs_filter)

Merge10dpt <- RunTFIDF(Merge10dpt)
Merge10dpt <- FindTopFeatures(Merge10dpt, min.cutoff = "q0") 
Merge10dpt <- RunSVD(Merge10dpt)

Merge10dpt <- RunHarmony(Merge10dpt, group.by.vars = "orig.ident", reduction = "lsi", assay.use = "ATAC",
                 reduction.save = "harmony_atac", dims = 2:30, project.dim = F) 

Merge10dpt <- RunUMAP(Merge10dpt, reduction = "harmony_atac", dims = 1:29, reduction.name = "umap_atac")
Merge10dpt <- FindNeighbors(object = Merge10dpt, reduction = 'harmony_atac', dims = 1:29)
  

    # Plots ---------------------------
      pdf(paste0(path_plot,"Merge10dpt_Features.pdf"), width=8, height=8)
            print(FeaturePlot(Merge10dpt, reduction = "umap_atac", features = "nCount_ATAC"))
            print(FeaturePlot(Merge10dpt, reduction = "umap_atac", features = "nFeature_ATAC"))
            print(FeaturePlot(Merge10dpt, reduction = "umap_atac", features = "counts.vector"))
            print(FeaturePlot(Merge10dpt, reduction = "umap_atac", features = "percent.vector"))
      dev.off()

      pdf(paste0(path_plot,"Merge10dpt_Clustering.pdf"), width=8, height=8)
            print(DimPlot(Merge10dpt, reduction = "umap_atac", group.by = "orig.ident",cols=sampleCol))
            print(scPlot_allres(Merge10dpt, clustree=T, UMAPs=T, clustreeGenes=NULL, reduction = "umap_atac"))
      dev.off()



      pdf(paste0(path_plot,"Merge10dpt_OrigSplit.pdf"), width=30, height=8)
            print(DimPlot(Merge10dpt, split.by ="orig.ident", reduction = "umap_atac", group.by = "orig.ident", pt.size = 1.1, cols=sampleCol))
      dev.off()
      
saveRDS(Merge10dpt, paste0(path_seuobjs, "Merge10dpt_Integrated_ATAC.rds"))

Merge10dpt <- readRDS(paste0(path_seuobjs, "Merge10dpt_Integrated_ATAC.rds"))




####  Integrate with scRNAseq

Merge10dpt_RNA<-  readRDS("/home/alopez.1/XPAND/scRNA/Sample_3mPB_new/seuObj/Merge10dpt_FinalAnnot.rds")
  
gene.activities <- GeneActivity(Merge10dpt, features = VariableFeatures(Merge10dpt_RNA))
Merge10dpt[['GeneActivity']] <- CreateAssayObject(counts = gene.activities)
DefaultAssay(Merge10dpt) <- "GeneActivity"
Merge10dpt <- NormalizeData(object = Merge10dpt, assay = 'GeneActivity')
Merge10dpt <- ScaleData(Merge10dpt, assay = "GeneActivity", features = row.names(Merge10dpt))

transfer.anchors <- FindTransferAnchors(reference = Merge10dpt_RNA, query = Merge10dpt, reduction = "cca",
            features = VariableFeatures(object = Merge10dpt_RNA), reference.assay = "RNA", query.assay = "GeneActivity")

predicted.labels <- TransferData(anchorset = transfer.anchors, refdata = Merge10dpt_RNA$cellType, 
            weight.reduction = Merge10dpt[["lsi"]], dims = 2:30)
Merge10dpt <- AddMetaData(Merge10dpt, metadata = predicted.labels)



plot1 <- DimPlot(object = Merge10dpt_RNA, group.by = 'cellType', label = TRUE, repel = TRUE, cols = my_pal) + NoLegend() + ggtitle('scRNA-seq')
plot2 <- DimPlot(object = Merge10dpt, group.by = 'predicted.id', reduction = "umap_atac", label = TRUE, repel = TRUE, cols = my_pal) + ggtitle('scATAC-seq')

pdf(paste0(path_plot,"Merge10dpt_CellType_RNA_ATAC.pdf"), width = 12, height = 6)
  plot1 + plot2
dev.off()

saveRDS(Merge10dpt, paste0(path_seuobjs, "Merge10dpt_Integrated_ATAC_RNA.rds"))



MarkerGenes <- list(HSC = c("CRHBP","HOPX","KIT","CD34","AVP","PRSS2","MLLT3","IDS","BTS2","MYCT1","BEX1","NPR3","CRYGD","MSRB3","NPDC1"),
  LMPP = c("PTPRC","FLT3","PROM1","SATB1","ACY3","IGJ","LSP1","NEGR1","SPINK2","AVP","CRHBP","C1QTNF4","BEX1","NPR3","CD34","NPW","SMIM24","CSF3R","NPDC1"),
  GMP = c("CSF3R","CTSG","PRTN3","MPO","CFD","CSTA","CST7","SERPINB10","RNASE3","MS4A3","ELANE","AZU1","RNASE2","RETN","NPW"),
  Granul = c("ELANE","AZU1","CEBPA","CEBPE","CST7","RNASE2"),
  Mono = c("LYZ","CSTA","FCER1G","TLR1","IFNGR2","FOLR3","CLEC4E","MCEMP1","RBP7","CDA","FPR1","CD300E","C5AR1","CD93","APOBEC3A","LYPD2","VMO1","TPPP3",
    "C1QA","C5AR1","GPBAR1","LILRA1","HES4"),
  DC = c("IRF8","IRF7","IL3RA","CLEC4","IRF4","ZEB2","KLF4","AXL","SCT","LILRA4","PPP1R14A","TGFBI","UPK3A","SCN9A","CLEC10A","PROC","PLD4"),
  Tcell = c("JCHAIN","IKZF1","CYTH1","GZMA","SH2D1A","IL32","MT1E","CXCR3","CD3","CD8","CD4","CD45RA","CD62L","CCR7","CD69","CXCR4","CD127","CD122","CD25","FOXP3","CTLA-4"),
  CLP = c("IL7R","DNTT","CYGB","LTB","IGJ","ADA","ACY3","PRSS2","C1QTNF4","SPINK2","SMIM24","NREP","CD34","FLT3","SPNS3"),
  proB = c("VPREB1","EBF1","CD79A","CD79B","TCL1A","IRF4","CCDC42B","FCRLA","IGLL5","CYGB","UMODL1","MME","DNTT","IGLL1","UHRF1","BLNK","AGPS"),
  MEP = c("NFE2","HFS1","TAL1","FCER1A","PBX1","PLEK","DAD1","IGSF10","MYCT1","CRHBP","NPR3","AVP","GATA2","HPGDS","CYTL1","CRYGD"),
  prog_MK = c("PBX1","MPL","VWF","FLI1","ITGA22B","GP1BA","CMTM5","PF4","GP9","CLEC1B","PPBP","SPX","WFDC1","ANXA3","SELP","RBPMS2","ARHGAP6","LTBP1"), 
  ery_early = c("CNRIP1","SLC40A1","PKIG","PDZD8","FCER1A","CSF2RB","EMP3","HBD","GATA2","ITGA2B","TFR2","GATA1","KLF1","CYTL1","MAP7","FSCN1","APOC1"),
  ery_late = c("APOC1","BLVRB","APOE","FAM178B","CA1","CNRIP1","AHSP","KCNH2","TFR2","HBB","KLF1", "S100A6","CTSE","TSPO2","IFIT1B","TMEM56","RHCE","RHAG",
    "SPTA1","ADD2","EPCAM","HBG1"),
  baso = c("RUNX1","HDC","MS4A2","MS4A3","TPSAB1","TPSB2","CLC","CPA3","IL1RL1","PRG2","HPGDS"))

Scores <- ScoreSignatures_UCell(GetAssayData(Merge10dpt, layer = "data"), features = MarkerGenes)
Merge10dpt <- AddMetaData(Merge10dpt, metadata = as.data.frame(Scores))


pdf(paste0(path_plot,"Merge10dpt_AUCscores.pdf"), width=8, height=8)
  for (j in colnames(Scores)) {
    print(FeaturePlot(Merge10dpt, features= j, label.size = 3, raster = T))
  }
dev.off()


pdf(paste0(path_plot,"Merge10dpt_GeneMarkers_CIMA.pdf"), width=15, height=15)
for (i in names(MarkerGenes)) {
  print(FeaturePlot(Merge10dpt, features = MarkerGenes[[i]], raster = T, order=T) + plot_annotation(i))

}
dev.off()



Merge10dpt <- readRDS(paste0(path_seuobjs, "Merge10dpt_Integrated_ATAC_RNA.rds"))

### Co-embedding scRNA and scATACseq
Merge10dpt_RNA <- JoinLayers(Merge10dpt_RNA)
refdata <- GetAssayData(Merge10dpt_RNA, assay = "RNA", layer = "data")
imputation <- TransferData(anchorset = transfer.anchors, refdata = refdata, 
            weight.reduction = Merge10dpt[["lsi"]], dims = 2:30)
Merge10dpt[["RNA"]] <- imputation
coembed <- merge(x = Merge10dpt_RNA, y = Merge10dpt)

coembed <- ScaleData(coembed, do.scale = FALSE)
coembed <- FindVariableFeatures(coembed)
coembed <- RunPCA(coembed, verbose = FALSE)
coembed <- RunUMAP(coembed, dims = 1:30)

pdf(paste0(path_plot,"Merge10dpt_Coembedding.pdf"), width = 15)
  print(DimPlot(coembed, group.by = c("orig.ident", "predicted.id", "cellType"), cols= my_pal))
dev.off()

saveRDS(coembed, paste0(path_seuobjs, "Merge10dpt_Coembed_ATAC_RNA.rds"))
