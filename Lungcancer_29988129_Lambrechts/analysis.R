library(Seurat)
library(dplyr)
library(io)

load("AllSamplesCelllview.RData") # download from paper 
meta_tumor <- readRDS("meta_tumor_29988129.RDS") #  download from paper and extract tumor samples
count_tumor <- log2cpm[, colnames(log2cpm) %in% meta_tumor$cells]
tumor_feature <- featuredata[rownames(featuredata) %in% rownames(count_tumor), ]
tumor_feature <- tumor_feature[order(match(rownames(tumor_feature), rownames(count_tumor))), ]
sum(rownames(tumor_feature) != rownames(count_tumor))
rownames(count_tumor) <- tumor_feature$Associated.Gene.Name

seu <- CreateSeuratObject(count_tumor, project="lung")
seu <- NormalizeData(seu, normalization.method="LogNormalize", scale.factor=10000)
seu@assays[["RNA"]]@layers[["data"]]@x <- seu@assays[["RNA"]]@layers[["counts"]]@x

seu <- FindVariableFeatures(seu, selection.method="vst")
all.genes <- rownames(seu)
seu <- ScaleData(seu, features = all.genes)
seu <- RunPCA(seu, features = VariableFeatures(object = seu))
seu <- RunUMAP(seu, dims = 1:10)

meta_tumor_s <- meta_tumor[order(match(meta_tumor$cells, colnames(count_tumor))), ]
sum(colnames(seu) != meta_tumor_s$cells)
Idents(seu) <- meta_tumor_s$patient

dc3features <- read.csv("../dc3_sig.csv", header = FALSE)
dc3features <- list(dc3features[, 1])

seu <- AddModuleScore(seu, features=dc3features, name="dc3features")
p <- FeaturePlot(seu, features="dc3features1", label=TRUE, repel=TRUE, min.cutoff=0)  


dc3cells <- p$data %>% filter(umap_1 < 15) %>% filter(umap_1 > 5) %>%
  filter(umap_2 > -10) %>% filter(umap_2 < -3) %>% filter(dc3features1 > 0.05)
dc3cells %>% group_by(ident) %>% summarise(n()) ### use this for the summary table 

dc3_seu <- subset(seu, cells=rownames(dc3cells))
dc3_seu <- AddModuleScore(dc3_seu, features="CD83", name="cd83")
dc3_seu <- AddModuleScore(dc3_seu, features="TNFSF18", name="TNFSF18")
dc3_scores <- data.frame(patient=Idents(dc3_seu), cd83=dc3_seu$cd831, tnf=dc3_seu$TNFSF181)
dc3_scores %>% group_by(patient) %>% summarise(across(everything(), list(mean)))


########### T cells
load("T_cell_Cellview.RData")
meta_t <- readRDS("meta_tcells_29988129.RDS")

meta_t_tumor <- meta_t[meta_t$cells %in% meta_tumor$cells, ]
count_t_tumor <- log2cpm[, colnames(log2cpm) %in% meta_t_tumor$cells]
t_tumor_tsne <- tsne.data[rownames(tsne.data) %in% meta_t_tumor$cells, 1:2]
sum(rownames(t_tumor_tsne) != meta_t_tumor$cells)

t_feature <- featuredata[rownames(featuredata) %in% rownames(count_t_tumor), ]
t_feature <- t_feature[order(match(rownames(t_feature), rownames(count_t_tumor))), ]
sum(rownames(t_feature) != rownames(count_t_tumor))
rownames(count_t_tumor) <- t_feature$Associated.Gene.Name

remove(featuredata)

seu <- CreateSeuratObject(count_t_tumor, project="lung")
seu <- NormalizeData(seu, normalization.method="LogNormalize", scale.factor=10000)
seu@assays[["RNA"]]@layers[["data"]]@x <- seu@assays[["RNA"]]@layers[["counts"]]@x

seu[["tsne"]] <- CreateDimReducObject(
  embeddings = as.matrix(t_tumor_tsne),
  key = "tSNE_",
  assay = "RNA"
)

meta_t_tumor <- meta_t_tumor[order(match(meta_t_tumor$cells, colnames(count_t_tumor))), ]
meta_t_tumor <- meta_t_tumor %>% left_join(meta_tumor)
sum(colnames(seu) != meta_t_tumor$cells)
Idents(seu) <- meta_t_tumor$patient

seu <- AddModuleScore(seu, features="CX3CR1", name="cd8")
p <- FeaturePlot(
  seu,
  features = "cd81",
  reduction = "tsne"
)
qdraw(p, "CX3CR1_feature.png")

# read gene module from zheng
sig <- readxl::read_xlsx("../28622514_f2data.xlsx", sheet = 2)
effect_features <- list(as.vector(sig$...2[-1]))
seu <- AddModuleScore(seu, features=effect_features, name="cd8_effect")
p <- FeaturePlot(
  seu,
  features = "cd8_effect1",
  reduction = "tsne"
)
cells <- p$data %>% filter(cd8_effect1 > 0.5)
cells %>% group_by(ident) %>% summarise(n())


# get the gene module from zhang HCC
zhang_gene <- list(c("CD3D", "CD3E", "CD3G", "CX3CR1", "KLRG1", 
                     "FCGR3A", "FGFBP2", "S1PR1", "GZMH"))

seu <- AddModuleScore(seu, features=zhang_gene, name="cd8_effect")
p <- FeaturePlot(
  seu,
  features = "cd8_effect1",
  reduction = "tsne"
)
cells <- p$data %>% filter(cd8_effect1 > 0.8)
cells %>% group_by(ident) %>% summarise(n())



