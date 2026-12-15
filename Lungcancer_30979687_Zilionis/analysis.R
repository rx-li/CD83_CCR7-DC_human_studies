library(Seurat)
library(dplyr)
library(io)

meta <- read.csv("./lung_zili/meta_tumor.csv")
# tumor_seu <- readRDS("./lung_zili/tumor_seurat.rds")
# 
# tumor_seu <- NormalizeData(tumor_seu, normalization.method="LogNormalize", scale.factor=10000)
# tumor_seu@assays[["RNA"]]@layers[["data"]]@x <- tumor_seu@assays[["RNA"]]@layers[["counts"]]@x
# 
# tumor_seu <- FindVariableFeatures(tumor_seu, selection.method="vst")
# all.genes <- rownames(tumor_seu)
# tumor_seu <- ScaleData(tumor_seu, features = all.genes)
# 
# tumor_seu <- RunPCA(tumor_seu, features = VariableFeatures(object = tumor_seu))
# tumor_seu <- RunUMAP(tumor_seu, dims = 1:10)
# 
# Idents(tumor_seu) <- meta$Patient

# meta data has the dc3 cell annotation 
meta_f <- meta[meta$Minor.subset == "tDC3", ]
meta_f %>% group_by(Patient) %>% summarize(n())

tdc3_idx <- which(meta$Minor.subset == "tDC3")
# Subset the corresponding cells from the Seurat object
dc3_cells <- tumor_seu[, tdc3_idx]

dc3_cells <- AddModuleScore(dc3_cells, features="CD83", name="cd83")
dc3_cells <- AddModuleScore(dc3_cells, features="TNFSF18", name="TNFSF18")
dc3_scores <- data.frame(patient=Idents(dc3_cells), cd83=dc3_cells$cd831, tnf=dc3_cells$TNFSF181)

dc3_scores %>% group_by(patient) %>% summarise(across(everything(), list(mean)))

# effector t cells
meta <- read.csv("./lung_zili/meta_tumor.csv")
t_idx <- which(meta$Major.cell.type == "tT cells")
tumor_seu <- readRDS("./lung_zili/tumor_seurat.rds")
t_seu <- tumor_seu[, t_idx]
remove(tumor_seu)
t_seu <- NormalizeData(t_seu, normalization.method="LogNormalize", scale.factor=10000)
t_seu@assays[["RNA"]]@layers[["data"]]@x <- t_seu@assays[["RNA"]]@layers[["counts"]]@x

t_seu <- FindVariableFeatures(t_seu, selection.method="vst")
all.genes <- rownames(t_seu)
t_seu <- ScaleData(t_seu, features = all.genes)

t_seu <- RunPCA(t_seu, features = VariableFeatures(object = t_seu))
t_seu <- RunUMAP(t_seu, dims = 1:10)
Idents(t_seu) <- meta[t_idx, ]$Patient

# gene module from zhang hcc 31675496
zhang_gene <- list(c("CD3D", "CD3E", "CD3G", "CX3CR1", "KLRG1", 
                     "FCGR3A", "FGFBP2", "S1PR1", "GZMH"))

t_seu <- AddModuleScore(t_seu, features=zhang_gene, name="cd8_effect")
p <- FeaturePlot(t_seu, features="cd8_effect1", label=TRUE, repel=TRUE,
                 min.cutoff=0)
cells <- p$data %>% filter(cd8_effect1 > 0.8)
cells %>% group_by(ident) %>% summarise(n())


# read gene module from zheng 28622514 
sig <- readxl::read_xlsx("./28622514_f2data.xlsx", sheet = 2) # figure 2 supp data
effect_features <- list(as.vector(sig$...2[-1]))
t_seu <- AddModuleScore(t_seu, features=effect_features, name="cd8_effect")
p <- FeaturePlot(t_seu, features="cd8_effect1", label=TRUE, repel=TRUE,
                 min.cutoff=0)
cells <- p$data %>% filter(cd8_effect1 > 0.3)
cells %>% group_by(ident) %>% summarise(n())
