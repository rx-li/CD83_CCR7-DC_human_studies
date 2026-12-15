library(Seurat)
library(io)
library(dplyr)

expression_matrix <- ReadMtx(
  mtx = "./Li2018_umi_counts/Li2018_matrix.mtx",
  cells = "./Li2018_umi_counts/Li2018_cells.tsv",
  features = "./Li2018_umi_counts/Li2018_genes.tsv", feature.column = 1
)

meta <- read.csv("./Li2018_umi_counts/Li2018_metadata.tsv", sep="\t")
mmc3 <- readxl::read_xlsx("./mmc3.xlsx", sheet=1) # figure 1 supp data
meta_f <- meta[rownames(meta) %in% mmc3$cell_id, ]
sum(rownames(meta_f) != mmc3$cell_id)
remove(mmc3)
remove(meta)
remove(expression_matrix)

seurat_obj <- CreateSeuratObject(counts = expression_matrix, min.cells = 3)
seurat_obj <- subset(seurat_obj, cells = rownames(meta_f))
Idents(seurat_obj) <- meta_f$new.PID
seurat_obj <- NormalizeData(seurat_obj, normalization.method="LogNormalize", scale.factor=10000)
seurat_obj <- FindVariableFeatures(seurat_obj, selection.method="vst")
all.genes <- rownames(seurat_obj)
seurat_obj <- ScaleData(seurat_obj, features = all.genes)
seurat_obj <- RunPCA(seurat_obj, features = VariableFeatures(object = seurat_obj))
seurat_obj <- RunUMAP(seurat_obj, dims = 1:10)

#### use melyoid 
mmc3_myeloid <- mmc3[mmc3$mc_group == "myeloid", ]
meta_myeloid <- meta[rownames(meta) %in% mmc3_myeloid$cell_id, ]
sum(rownames(meta_myeloid) != mmc3_myeloid$cell_id)
seurat_myeloid <- subset(seurat_obj, cells = rownames(meta_myeloid))
remove(seurat_obj)

seurat_myeloid <- AddModuleScore(seurat_myeloid, features=dc3features, name="dc3features")
p <- FeaturePlot(seurat_myeloid, features="dc3features1", label=TRUE, repel=TRUE, min.cutoff=0)  
dc3cells <- p$data %>% filter(dc3features1 > 0.1)
dc3 <- dc3cells %>% group_by(ident) %>% summarise(n()) %>% rename(patient = ident) %>% print(n=25)

dc3_cells <- subset(seurat_myeloid, cells=rownames(dc3cells))
dc3_cells <- AddModuleScore(dc3_cells, features="CD83", name="cd83")
dc3_cells <- AddModuleScore(dc3_cells, features="TNFSF18", name="TNFSF18")
dc3_scores <- data.frame(patient=Idents(dc3_cells), cd83=dc3_cells$cd831, tnf=dc3_cells$TNFSF181)

score_d <- dc3_scores %>% group_by(patient) %>% summarise(across(everything(), list(mean))) %>% print(n=25)### use this for the summary table 
out_all <- dc3 %>% left_join(score_d)



