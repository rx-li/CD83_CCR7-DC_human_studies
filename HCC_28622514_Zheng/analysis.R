library(Seurat)
library(dplyr)

dc3features <- read.csv("dc3_sig.csv", header = FALSE)
dc3features <- list(dc3features[, 1])

############################################################### 28622514 zheng hcc
meta <- read.csv("./GSE98638_gene.length.txt", sep="\t")
data <- read.csv("./GSE98638_HCC.TCell.S5063.count.txt", sep="\t")
data <- data[!is.na(data$symbol), ]

data_tumor <- data[, grepl("TTC|TTH|TTR", colnames(data))]
rownames(data_tumor) <- data$symbol
zheng_seu <- CreateSeuratObject(data_tumor, project="zheng_hcc")
zheng_seu <- NormalizeData(zheng_seu, normalization.method="LogNormalize", scale.factor=10000)

zheng_seu <- FindVariableFeatures(zheng_seu, selection.method="vst")
all.genes <- rownames(zheng_seu)
zheng_seu <- ScaleData(zheng_seu, features = all.genes)
zheng_seu <- RunPCA(zheng_seu, features = VariableFeatures(object = zheng_seu))
zheng_seu <- RunUMAP(zheng_seu, dims = 1:10)
Idents(zheng_seu) <- gsub(".*\\.", "", colnames(zheng_seu))


zheng_seu <- AddModuleScore(zheng_seu, features=dc3features, name="dc3features")
p <- FeaturePlot(zheng_seu, features="dc3features1", label=TRUE, repel=TRUE, min.cutoff=0)  
dc3cells <- p$data %>% filter(dc3features1 > 0.05)
dc3cells <- p$data %>% filter(dc3features1 > 0.09)
dc3cells %>% group_by(ident) %>% summarise(n()) 

# subset dc3 cells
dc3_cells <- subset(zheng_seu, cells=rownames(dc3cells))
dc3_cells <- AddModuleScore(dc3_cells, features="CD83", name="cd83")
dc3_cells <- AddModuleScore(dc3_cells, features="TNFSF18", name="TNFSF18")

dc3_scores <- data.frame(patient=Idents(dc3_cells), cd83=dc3_cells$cd831, tnf=dc3_cells$TNFSF181)

dc3_scores %>% group_by(patient) %>% summarise(across(everything(), list(mean))) ### use this for the summary table 

################# for the transitory cd8
sig <- readxl::read_xlsx("28622514_f2data.xlsx", sheet = 2)
features <- list(as.vector(sig$...2[-1]))
zheng_seu <- AddModuleScore(zheng_seu, features=features, name="cd8")
p <- FeaturePlot(zheng_seu, features="cd81", label=TRUE, repel=TRUE, min.cutoff=0)  
cells <- p$data %>% filter(umap_1 < 10) %>% filter(umap_1 > 2) %>% 
     filter(umap_2 > 1) %>% filter(umap_2 < 5) %>% filter(cd81 > 0.5)
cells %>% group_by(ident) %>% summarise(n())
