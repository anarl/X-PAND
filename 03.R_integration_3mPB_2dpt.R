## Paths 
Path_Output <- "/home/alopez.1/XPAND/scRNA/Sample_3mPB_new/"
path_seuobjs <- paste0(Path_Output, "seuObj/")
path_plot <- paste0(Path_Output, "plots/")

# Library ------------------------------------------------
set.seed(23)
suppressMessages(library(Seurat))
suppressMessages(library(scCustomize))
suppressMessages(library(scNextPlot))
suppressMessages(library(RColorBrewer))
suppressMessages(library(BuenColors))
suppressMessages(library(ggplot2))
suppressMessages(library(patchwork))
suppressMessages(library(dplyr))
suppressMessages(library(harmony))
suppressMessages(library(UCell))
suppressMessages(library(GSEABase))
#suppressMessages(library(celldex))
suppressMessages(library(SingleR))
suppressMessages(library(scProportionTest))

setwd(Path_Output)


# Build Raw SeuObj ---------------------------------------
# Settings

SampleName <- c("LV11_2dpt", "LV12_2dpt", "LV13_2dpt", "RV11_2dpt", "RV13_2dpt",
  "LV11_10dpt", "LV12_10dpt", "LV13_10dpt", "RV11_10dpt", "RV12_10dpt", "RV13_10dpt")

my_pal <- c(jdb_palette("corona"),jdb_palette("lawhoops"),jdb_palette("brewer_spectra"),
            jdb_palette("samba_color"),jdb_palette("wolfgang_basic"))

sampleCol <- my_pal[c(1:7,9:12)]
names(sampleCol) <- SampleName

SeuObjs <- list()

for (sample_name in SampleName[1:5]) {
SeuObjs[[sample_name]] <- readRDS(file = paste0(path_seuobjs,sample_name,"_SeuObj_filter.rds"))   
}


##################################################
#######    Integrate Samples in 2 gropus   #######
##################################################


# Annotation ---------------------------------------------------------------------------
# SingleR ------------------------------------

# Function for annotation scoring
calcSingleRscore <- function(row) {
  max_value <- max(row) 
  return(max_value)
}

calcSingleRobustness <- function(row) {
  max_value <- max(row) 
  sorted_row <- sort(row, decreasing = TRUE) 
  second_max_value <- sorted_row[2] 
  singleR_score <- max_value / second_max_value 
  return(singleR_score)
}



Merge2dpt <- Merge_Seurat_List(SeuObjs[1:5], add.cell.ids = names(SeuObjs)[1:5])
rm(SeuObjs)

   # Integration ---------------------
Merge2dpt <- NormalizeData(Merge2dpt, verbose= F) %>% 
		FindVariableFeatures(selection.method="vst", nfeatures=2000)
Merge2dpt <- CellCycleScoring(Merge2dpt, s.features= cc.genes.updated.2019$s.genes, g2m.features= cc.genes.updated.2019$g2m.genes)
Merge2dpt@meta.data$CC_Diff <- Merge2dpt@meta.data$S.Score - Merge2dpt@meta.data$G2M.Score
  
Merge2dpt <- ScaleData(Merge2dpt, features= rownames(Merge2dpt), vars.to.regress = c("nCount_RNA", "nFeature_RNA", "percent.mt", "CC_Diff"))
saveRDS(Merge2dpt, "Merge2dpt_scale.rds")	
Merge2dpt <- RunPCA(Merge2dpt, features = VariableFeatures(object = Merge2dpt))

Merge2dpt <- RunHarmony(Merge2dpt, group.by.vars = "orig.ident", reduction = "pca", 
                 reduction.save = "harmony_rna", dims = 1:30, plot_convergence = F, project.dim = F) 
Merge2dpt <- FindNeighbors(Merge2dpt, reduction ="harmony_rna", dims = 1:30)
Merge2dpt <- RunUMAP(Merge2dpt, dims = 1:30, reduction = "harmony_rna", verbose = F)


    # Plots ---------------------------
	pdf(paste0(path_plot,"Merge2dpt_Features.pdf"), width=8, height=8)
		print(FeaturePlot(Merge2dpt, reduction = "umap", features = "nCount_RNA"))
		print(FeaturePlot(Merge2dpt, reduction = "umap", features = "nFeature_RNA"))
		print(FeaturePlot(Merge2dpt, reduction = "umap", features = "percent.mt"))
		print(DimPlot(Merge2dpt, reduction = "umap", group.by = "Phase"))
		print(FeaturePlot(Merge2dpt, reduction = "umap", features = "counts.vector"))
	  print(FeaturePlot(Merge2dpt, reduction = "umap", features = "percent.vector"))
	dev.off()

	pdf(paste0(path_plot,"Merge2dpt_Clustering.pdf"), width=8, height=8)
		print(DimPlot(Merge2dpt, reduction = "umap", group.by = "orig.ident",cols=sampleCol))
		print(scPlot_allres(Merge2dpt, clustree=T, UMAPs=T, clustreeGenes=NULL))
	dev.off()



	pdf(paste0(path_plot,"Merge2dpt_OrigSplit.pdf"), width=30, height=8)
		print(DimPlot(Merge2dpt, split.by ="orig.ident" ,group.by = "orig.ident", pt.size = 1.1, cols=sampleCol))
	dev.off()
	
saveRDS(Merge2dpt, paste0(path_seuobjs, "Merge2dpt_Integrated.rds"))

Merge2dpt <- readRDS(paste0(path_seuobjs, "Merge2dpt_Integrated.rds"))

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
MarkerGenes$Dani_Score <- c("ST6GALNAC5","CNTN1","CDH7","ST8SIA1","MEG3","RASSF9","LYPD6B","SH3GL3","TMTC1","ARHGAP20","ZNF804B","GALNTL6","PDE1C","MEG8","ANOS1","DLK1",
		"GASK1B","RASSF6","ABI3BP","SCN7A","NR3C2","FAM110B","CXCL8","SLC1A6","ESR2","LIMCH1","NFIB","AFDN","TAMALIN","MECOM","PDZRN4","SHANK2",
		"ENSG00000223838","HLF","C4orf45","PLCL1","CFH","PTGS2","PTGS1","PHLDB2","ENSG00000283458","PPP2R2B","LINGO2","CLU","ZFPM2","PREX2","EMCN",
		"DNM3","PCDH9","PRKD1","PCDH9-AS2","WWTR1","ENSG00000286151","IL12A-AS1","ST6GAL2","THRB","BMP6","PGAP4","LINC02955","ENSG00000289130","NR4A2",
		"KLF5","GPAT3","MDGA2","MAGI2","GASK1B-AS1","CRHBP","PGM5","ELL2","ENSG00000251314","RARB","ENSG00000229308","CLEC9A","FAT4","MYCT1","SOCS2",
		"FOXO1","SGIP1","SKAP1","TSBP1-AS1","SGCZ","TMEM163","MPDZ","LINC02160","PRKG2","ENSG00000229425","THRB-AS1","SUCLG2","ENSG00000234147","RORA",
		"FREM1","BEX1","ALDH1A1","SETBP1","CDC14B","UST","AVP","ENSG00000248242","PRDM16","MIPOL1","ADAM32","ABCA13","FOSB","MLF1","BIRC3","PTK2",
		"PRKG1","JUN","CEMIP2","STAT4","TNFAIP3","RASAL2","GPC5","PTGER4","ENSG00000285673","CEBPB","SNED1","ENSG00000253619","FGD5","PCLO","PLAG1",
		"PARD3","SLC8A3","TAFA2","FER1L6-AS1","FOS","BMAL2-AS1","COL5A1","XIRP2","ARHGAP6","SYTL4","ENSG00000289340","ST6GALNAC3","LRIG1","DUSP1",
		"PRR16","LINC00513","ANKRD6","ENSG00000280138","GUCY1B1","DELEC1","ADGRG6","MPL","DOCK3","RAPGEF2","HOXB3","RIC3","MIR99AHG","PHTF1",
		"LINC01798","TRPC1","DISC1FP1","JAML","MMRN1","ENSG00000229855","LINC01725","JUNB","LMNA","MLLT3","SOCS2-AS1","STOX2","HLA-DQA1","BMPR1B",
		"AHR","DLG2","INPP4B","IL15","IDS","GGTA1","CD83","ENSG00000249806","RBPMS","BST2","PRKCH","EGFEM1P","PBX1","TC2N","ANK3","GFOD1","ITGB8",
		"PARD3B","ABCB1","YES1","LINC-PINT","STAC","SELENOP","MEIS1","CPED1","SAMD4A","EVA1C","LINC02082","CABLES1","EVA1B","HLA-DQB1",
		"ENSG00000231201","SNX9","RGS18","LINC01122","NAMPT","ARHGEF12","BMERB1","HSPA1A","LINC01266","CAVIN1","SPTBN1","TTC28","PPP1CB","VPS37B",
		"TTTY10","KLHL3","GUCY1A1","TUBA1A","LINC02232","ACVR2A","ZHX2","HMGA2","PLXDC2","CD109","PER1","NRIP1","ELOVL7","IL12RB2","CDK17","THSD7A",
		"NLRP1","ARMCX4","EPHA1-AS1","MDK","PLOD2","HMGA2-AS1","TPTEP1","SCN1A-AS1","SAMD12","PDZD2","CAVIN2","FYN","SCN9A","ST8SIA6-AS1","NPR3","PCSK5",
		"CCND3","FAM3C","SPTLC3","DYTN","NKAIN2","TSC22D3","ZNF462","PTPRM")

MarkerGenesUnique <- list(HSC = c("CRHBP","HOPX","KYT","CD34","AVP","PRSS2","MLLT3","IDS","BTS2","MYCT1","BEX1","NPR3","CRYGD","MSRB3","NPDC1"),
	LMPP = c("PTPRC","FLT3","PROM1","SATB1","ACY3","IGJ","LSP1","NEGR1","SPINK2","C1QTNF4","NPW","SMIM24","CSF3R"),
	GMP = c("CTSG","PRTN3","MPO","CFD","CSTA","CST7","SERPINB10","RNASE3","MS4A3","ELANE","AZU1","RNASE2","RETN"),
	Granul = c("CEBPA","CEBPE"),
	Mono = c("LYZ","FCER1G","TLR1","IFNGR2","FOLR3","CLEC4E","MCEMP1","RBP7","CDA","FPR1","CD300E","C5AR1","CD93","APOBEC3A","LYPD2","VMO1","TPPP3",
		"C1QA","GPBAR1","LILRA1","HES4"),
	DC = c("IRF8","IRF7","IL3RA","CLEC4","IRF4","ZEB2","KLF4","AXL","SCT","LILRA4","PPP1R14A","TGFBI","UPK3A","SCN9A","CLEC10A","PROC","PLD4"),
	Tcell = c("JCHAIN","IKZF1","CYTH1","GZMA","SH2D1A","IL32","MT1E","CXCR3","CD3","CD8","CD4","CD45RA","CD62L","CCR7","CD69","CXCR4","CD127","CD122","CD25","FOXP3","CTLA-4"),
	CLP = c("IL7R","DNTT","CYGB","LTB","ADA","NREP","SPNS3"),
	proB = c("VPREB1","EBF1","CD79A","CD79B","TCL1A","CCDC42B","FCRLA","IGLL5","CYGB","UMODL1","MME","DNTT","IGLL1","UHRF1","BLNK","AGPS"),
	MEP = c("NFE2","HFS1","TAL1","FCER1A","PBX1","PLEK","DAD1","IGSF10","GATA2","HPGDS","CYTL1"),
	prog_MK = c("PBX1","MPL","VWF","FLI1","ITGA22B","GP1BA","CMTM5","PF4","GP9","CLEC1B","PPBP","SPX","WFDC1","ANXA3","SELP","RBPMS2","ARHGAP6","LTBP1"), 
	ery_early = c("CNRIP1","SLC40A1","PKIG","PDZD8","FCER1A","CSF2RB","EMP3","HBD","ITGA2B","TFR2","GATA1","KLF1","CYTL1","MAP7","FSCN1","APOC1"),
	ery_late = c("APOC1","BLVRB","APOE","FAM178B","CA1","CNRIP1","AHSP","KCNH2","TFR2","HBB","KLF1","S100A6","CTSE","TSPO2","IFIT1B","TMEM56","RHCE","RHAG",
		"SPTA1","ADD2","EPCAM","HBG1"),
	baso = c("RUNX1","HDC","MS4A2","TPSAB1","TPSB2","CLC","CPA3","IL1RL1","PRG2","HPGDS"))


library(UCell)
Merge2dpt <- JoinLayers(Merge2dpt, assay = "RNA")
Scores <- ScoreSignatures_UCell(GetAssayData(Merge2dpt, layer = "data"), features = MarkerGenes)
Merge2dpt <- AddMetaData(Merge2dpt, metadata = as.data.frame(Scores))

pdf(paste0(path_plot,"Merge2dpt_AUCscores.pdf"), width=8, height=8)
	for (j in colnames(Scores)) {
		print(FeaturePlot(Merge2dpt, features= j, label.size = 3, raster = T))
	}
dev.off()


my_pal_cells <- my_pal
names(my_pal_cells)[15:39] <- c("CLP","cycling_HSC","CyclingMyeloidHSC","cycling_GMP","LMPP","MEP",
	"CyclingMast_progenitors","Monocytes_progenitors","cycling_ProB","Bas_Mas_progenitors","cycling_Tcells",
	"MK_progenitors","CMP","Neutrophil_progenitors","Tcell","ProB","Endothelial","HSC","GMP","Mast_progenitors",
	"cycling_progenitors","Eosinophils_progenitors","Mitochondrial","MPP","CD38")




### XPAND reference
Transfer_Merge <- readRDS("/home/alopez.1/XPAND/scRNA/Sample_3mPB/seuObj/Merge2dpt_FinalAnnot.rds")
Idents(Transfer_Merge) <- "cellType"

seurat_anchors <- FindTransferAnchors(reference= Transfer_Merge, query= Merge2dpt)   
predictions <- TransferData(anchorset = seurat_anchors, refdata = Transfer_Merge$cellType)
predictions.scores <- predictions[, !(colnames(predictions) %in% c("predicted.id", "prediction.score.max"))]
predictions$LabelTransfer.robust <- apply(predictions.scores, 1, calcSingleRobustness)

# Add To metadata
Merge2dpt@meta.data <- Merge2dpt@meta.data %>%  dplyr::select(-matches("LabelTransfer"))
Merge2dpt@meta.data$LabelTransfer <- predictions$predicted.id
Merge2dpt@meta.data$LabelTransfer.score <- predictions$prediction.score.max
Merge2dpt@meta.data$LabelTransfer.robust <- predictions$LabelTransfer.robust
Merge2dpt@meta.data$LabelTransfer.robust[as.numeric(Merge2dpt@meta.data$LabelTransfer.robust) > 100] <- 100

pdf(paste0(path_plot,"Merge2dpt_LabelTransfer.pdf"), width = 8, height = 8)
print(DimPlot(Merge2dpt, group.by = "LabelTransfer", reduction = "umap", label = TRUE, label.size = 3,
    cols = my_pal_cells, raster = T))
dev.off()


TM_meta <- Transfer_Merge@meta.data 
TM_meta <- TM_meta[,c("cellType","vector")]
colnames(TM_meta) <- c("LabelTransfer","vector")

Merge2dpt <- AddMetaData(Merge2dpt, metadata = TM_meta)


pdf(paste0(path_plot,"Merge2dpt_LabelTransferByCell.pdf"), width = 8, height = 8)
print(DimPlot(Merge2dpt, group.by = "LabelTransfer", reduction = "umap", label = TRUE, label.size = 3,
    cols = my_pal_cells, raster = T))
dev.off()


saveRDS(Merge2dpt, paste0(path_seuobjs, "Merge2dpt_LT.rds"))



####
Merge2dpt <- FindClusters(Merge2dpt, resolution = 0.7)

Merge2dpt@meta.data <- Merge2dpt@meta.data %>% mutate(cellType = case_when(
	seurat_clusters == 0 ~ "cycling_HSC",
	seurat_clusters == 1 ~ "HSC", 
	seurat_clusters == 2 ~ "LMPP", 
	seurat_clusters == 3 ~ "cycling_LMPP",
	seurat_clusters == 4 ~ "LMPP", 
	seurat_clusters == 5 ~ "HSC", 
	seurat_clusters == 6 ~ "cycling_MEP",
	seurat_clusters == 7 ~ "cycling_MEP", 
	seurat_clusters == 8 ~ "cycling_CLP", 
	seurat_clusters == 9 ~ "GMP",
	seurat_clusters == 10 ~ "Erythrocytes_progenitors", 
	seurat_clusters == 11 ~ "Bas_Mas_progenitors", 
	seurat_clusters == 12 ~ "Mitochondrial",
	seurat_clusters == 13 ~ "CLP", 
	seurat_clusters == 14 ~ "Monocytes_progenitors", 
	seurat_clusters == 15 ~ "MK_progenitors",
	TRUE ~ seurat_clusters))

Merge2dpt$cellType <- factor(Merge2dpt$cellType, levels = c("HSC", "cycling_HSC", "LMPP", "cycling_LMPP", "cycling_progenitors",
                                           "MEP", "cycling_MEP", "GMP", "cycling_GMP", "Bas_Mas_progenitors", 
                                           "Monocytes_progenitors", "MK_progenitors", "CyclingMast_progenitors",
                                           "Erythrocytes_progenitors", "CLP", "cycling_CLP", "Tcell"))

my_pal_cells <- my_pal
names(my_pal_cells)[15:45] <- c("", "cycling_CLP","cycling_GMP","LMPP","Bas_Mas_progenitors",
                                "Monocytes_progenitors","GMP", "", "CD38", "MK_progenitors", "CLP", "HSC", "cycling_MEP", 
                                "cycling_LMPP", "MPP","cycling_progenitors", "Tcell", "Mitochondrial", "cycling_HSC", 
                                "Erythrocytes_progenitors", "", "CyclingMast_progenitors", "", "MEP", "" ,"","LV",
                                "","","","RV")

pdf(paste0(path_plot, "Merge2dpt_sampleAnno.pdf"), width = 8)
print(DimPlot(Merge2dpt, group.by = "cellType", reduction = "umap", label = TRUE, label.size = 3,
    cols = my_pal_cells, raster = T))
print(DimPlot(Merge2dpt, group.by = "Phase", reduction = "umap", label = TRUE, label.size = 3,
    raster = T, cols = my_pal))
print(scPlot_proportions(Merge2dpt, by_ident="cellType") + scale_fill_manual(values = my_pal))
dev.off()


Merge2dpt@meta.data <- Merge2dpt@meta.data %>% mutate(vector = case_when(orig.ident %in% c("LV11_2dpt", "LV12_2dpt", "LV13_2dpt") & counts.vector > 1 ~ "LV",
	orig.ident %in% c("LV11_2dpt", "LV12_2dpt", "LV13_2dpt") & counts.vector <= 1 ~ "noLV",
	orig.ident %in% c("RV11_2dpt", "RV12_2dpt", "RV13_2dpt") & counts.vector > 1 ~ "RV",
		orig.ident %in% c("RV11_2dpt", "RV12_2dpt", "RV13_2dpt") & counts.vector <= 1 ~ "noRV",
		TRUE ~ "No"))

prop_test <- sc_utils(Merge2dpt)
prop_test <- permutation_test(prop_test, cluster_identity = "cellType", sample_1 = "LV", sample_2 = "RV", sample_identity = "vector")
pdf(paste0(path_plot, "Merge2dpt_CellType_ProportionTest.pdf"), width = 30, height = 8)
print(DimPlot(Merge2dpt, group.by = "cellType", cols = my_pal_cells, split.by = "vector"))
dev.off()

pdf(paste0(path_plot,"Merge2dpt_LV_RV_perCellType.pdf"), width = 10, height = 8)
print(VlnPlot(Merge2dpt, features = "counts.vector", group.by = "cellType", cols = my_pal_cells, split.by = "vector", pt.size = 0))
permutation_plot(prop_test)
dev.off()

pdf(paste0(path_plot,"Merge2dpt_Features_Vln_BySample.pdf"), width=6, height=6)
features_to_plot <- c("nCount_RNA", "nFeature_RNA","percent.mt","percent.rb","counts.vector")
for (feature in features_to_plot) {
  plot_title <- paste("Distribution of", feature, "by sample")
  
  p <- ggplot(Merge2dpt@meta.data, aes(y = .data[[feature]], x= orig.ident, fill = orig.ident)) + 
    geom_jitter(size=.2, width = .2, alpha = .2) +
    geom_violin(alpha = 0.8) + labs(title = plot_title, x = feature, y = "Density") +
    scale_fill_manual(values = my_pal) + theme_minimal() 
  
  print(p)
}
dev.off()


Merge2dpt@meta.data <- mutate(Merge2dpt@meta.data, cellTypeFACS = ifelse(
  cellType %in% c("HSC","cycling_HSC"), "HSC",ifelse(
    cellType %in% c("LMPP","cycling_LMPP"), "MPP", ifelse(
      cellType %in% c("CLP","cycling_CLP"), "CLP", ifelse(
    cellType %in% c("cycling_GMP","Bas_Mas_progenitors","Monocytes_progenitors","GMP",
    	"MK_progenitors","cycling_MEP","cycling_progenitors","Erythrocytes_progenitors",
    	"CyclingMast_progenitors","MEP","Tcell"), "CD38", cellType)))))


pdf(paste0(path_plot, "Merge2dpt_sampleAnno_FACS.pdf"), width = 8)
	print(DimPlot(Merge2dpt, group.by = "cellType", reduction = "umap", label = TRUE, label.size = 3,
    alpha=.7, pt.size = .7, cols = my_pal_cells, raster = T))
	print(DimPlot(Merge2dpt, group.by = "cellTypeFACS", reduction = "umap", label = TRUE, label.size = 3,
    alpha=.7, pt.size = .7, cols = my_pal_cells, raster = T))
	print(scPlot_proportions(Merge2dpt, by_ident="cellType") + scale_fill_manual(values = my_pal_cells))
	print(scPlot_proportions(Merge2dpt, by_ident="cellTypeFACS") + scale_fill_manual(values = my_pal_cells))
dev.off()


saveRDS(Merge2dpt, paste0(path_seuobjs, "Merge2dpt_FinalAnnot.rds"))

Merge2dpt_metadata <- Merge2dpt@meta.data
saveRDS(Merge2dpt_metadata, paste0(path_seuobjs, "Merge2dpt_FinalAnnot_metadata.rds"))


Merge2dpt <- readRDS(paste0(path_seuobjs, "Merge2dpt_FinalAnnot.rds"))
Merge2dpt <- subset(Merge2dpt, cellType != "Mitochondrial")
Merge2dpt <- NormalizeData(Merge2dpt, verbose= F) %>% 
		FindVariableFeatures(selection.method="vst", nfeatures=2000) 
Merge2dpt <- ScaleData(Merge2dpt, features= rownames(Merge2dpt), vars.to.regress = c("nCount_RNA", "nFeature_RNA", "percent.mt", "CC_Diff"))
Merge2dpt <- RunPCA(Merge2dpt, features = VariableFeatures(object = Merge2dpt))
Merge2dpt <- FindNeighbors(Merge2dpt, reduction ="harmony_rna", dims = 1:30)
Merge2dpt <- RunUMAP(Merge2dpt, dims = 1:30, reduction = "harmony_rna", verbose = F)


####
Merge2dpt <- FindClusters(Merge2dpt, resolution = 0.7)

pdf(paste0(path_plot, "Merge2dpt_seuratClusters_noMit.pdf"), width = 8)
	print(DimPlot(Merge2dpt, group.by = "seurat_clusters", reduction = "umap", label = TRUE, label.size = 3,
    alpha=.7, pt.size = .7, raster = T))
	print(DimPlot(Merge2dpt, group.by = "cellType", reduction = "umap", label = TRUE, label.size = 3,
    alpha=.7, pt.size = .7, cols = my_pal_cells, raster = T))
dev.off()

saveRDS(paste0(path_seuobjs, "Merge2dpt_noMit.rds"))

Merge2dpt@meta.data <- Merge2dpt@meta.data %>% mutate(cellType = case_when(
	seurat_clusters == 0 ~ "cycling_HSC",
	seurat_clusters == 1 ~ "HSC", 
	seurat_clusters == 2 ~ "LMPP", 
	seurat_clusters == 3 ~ "cycling_LMPP",
	seurat_clusters == 4 ~ "LMPP", 
	seurat_clusters == 5 ~ "HSC", 
	seurat_clusters == 6 ~ "cycling_MEP",
	seurat_clusters == 7 ~ "cycling_MEP", 
	seurat_clusters == 8 ~ "cycling_CLP", 
	seurat_clusters == 9 ~ "GMP",
	seurat_clusters == 10 ~ "Erythrocytes_progenitors", 
	seurat_clusters == 11 ~ "Bas_Mas_progenitors", 
	seurat_clusters == 12 ~ "Mitochondrial",
	seurat_clusters == 13 ~ "CLP", 
	seurat_clusters == 14 ~ "Monocytes_progenitors", 
	seurat_clusters == 15 ~ "MK_progenitors",
	TRUE ~ seurat_clusters))

Merge2dpt$cellType <- factor(Merge2dpt$cellType, levels = c("HSC", "cycling_HSC", "LMPP", "cycling_LMPP", "cycling_progenitors",
                                           "MEP", "cycling_MEP", "GMP", "cycling_GMP", "Bas_Mas_progenitors", 
                                           "Monocytes_progenitors", "MK_progenitors", "CyclingMast_progenitors",
                                           "Erythrocytes_progenitors", "CLP", "cycling_CLP", "Tcell"))

pdf(paste0(path_plot, "Merge2dpt_sampleAnno_FACS_noMit.pdf"), width = 8)
	print(DimPlot(Merge2dpt, group.by = "cellType", reduction = "umap", label = TRUE, label.size = 3,
    alpha=.7, pt.size = .7, cols = my_pal_cells, raster = T))
	print(DimPlot(Merge2dpt, group.by = "cellTypeFACS", reduction = "umap", label = TRUE, label.size = 3,
    alpha=.7, pt.size = .7, cols = my_pal_cells, raster = T))
	print(scPlot_proportions(Merge2dpt, by_ident="cellType") + scale_fill_manual(values = my_pal_cells))
	print(scPlot_proportions(Merge2dpt, by_ident="cellTypeFACS") + scale_fill_manual(values = my_pal_cells))
dev.off()


saveRDS(Merge2dpt, paste0(path_seuobjs, "Merge2dpt_FinalAnnot.rds"))

Merge2dpt_metadata <- Merge2dpt@meta.data
saveRDS(Merge2dpt_metadata, paste0(path_seuobjs, "Merge2dpt_FinalAnnot_metadata.rds"))
