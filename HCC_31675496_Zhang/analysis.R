library(Seurat)
library(dplyr)
library(io)

dc3features <- read.csv("dc3_sig.csv", header = FALSE)
dc3features <- list(dc3features[, 1])

meta <- read.csv("./hcc_zhang/tumor_meta_10x.csv")
tumor_seu <- readRDS("./hcc_zhang/tumor_seurat_10x.rds")

# for CD8-c3
meta_f <- meta[meta$celltype_sub == "CD8-C4-CX3CR1", ]
table(meta_f$Donor)

tumor_seu <- NormalizeData(tumor_seu, normalization.method="LogNormalize", scale.factor=10000)

tumor_seu <- FindVariableFeatures(tumor_seu, selection.method="vst")
all.genes <- rownames(tumor_seu)
tumor_seu <- ScaleData(tumor_seu, features = all.genes)

tumor_seu <- RunPCA(tumor_seu, features = VariableFeatures(object = tumor_seu))
tumor_seu <- RunUMAP(tumor_seu, dims = 1:10)

tumor_seu <- AddModuleScore(tumor_seu, features=dc3features, name="dc3features")
Idents(tumor_seu) <- meta$Donor
p <- FeaturePlot(tumor_seu, features="dc3features1", label=TRUE, repel=TRUE, 
                 min.cutoff=0)

########
dc3cells <- p$data %>% filter(umap_1 < -5) %>% filter(umap_1 > -10) %>%
  filter(umap_2 > -5) %>% filter(umap_2 < 0) %>% filter(dc3features1 > 0.3)
########
dc3cells %>% group_by(ident) %>% summarise(n()) ### use this for the summary table 

dc3_cells <- subset(tumor_seu, cells=rownames(dc3cells))
dc3_cells <- AddModuleScore(dc3_cells, features="CD83", name="cd83")
dc3_cells <- AddModuleScore(dc3_cells, features="TNFSF18", name="TNFSF18") 
dc3_scores <- data.frame(patient=Idents(dc3_cells), cd83=dc3_cells$cd831, tnf=dc3_cells$TNFSF181)
dc3_scores %>% group_by(patient) %>% summarise(across(everything(), list(mean))) 

