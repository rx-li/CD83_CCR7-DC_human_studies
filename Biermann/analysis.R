library(data.table)
library(Seurat)
library(dplyr)

# read and check datasets
df <- Matrix::readMM('GSE200218_sc_sn_counts.mtx')
names <- read.csv("GSE200218_sc_sn_gene_names.csv")
names[1:5, 1]
dim(df)
rownames(df) <- names[, 1]

# read meta data 
meta <- read.csv("GSE200218_sc_sn_metadata.csv")
colnames(df) <- meta$X

# create seurat subj
bier_sc_sn_seu <- CreateSeuratObject(counts=df, project="bier_sc_sn_seu")

# work on the myeloid subsets
mye_sub <- meta[meta$cell_type_main == "Myeloid cells", ]
seu_sub <- subset(bier_sc_sn_seu, cells = mye_sub$X)
rm(bier_sc_sn_seu)
rm(df)
rm(names)

# process the data 
seu_sub <- NormalizeData(seu_sub, normalization.method="LogNormalize", scale.factor=10000)
seu_sub <- FindVariableFeatures(seu_sub, selection.method="vst")
all.genes <- rownames(seu_sub)
seu_sub <- ScaleData(seu_sub, features = all.genes)
seu_sub <- RunPCA(seu_sub, features = VariableFeatures(object = seu_sub))
seu_sub <- RunUMAP(seu_sub, dims = 1:10)
Idents(seu_sub) <- mye_sub$patient

# read the gene signature
dc3_sig <- readxl::read_xlsx("../signature.xlsx")
dc3_sig <- list(dc3_sig[[1]]) # make the signature as a lis for the code to run

# module score
seu_sub <- AddModuleScore(seu_sub, features=dc3_sig, name="dc3")
p <- FeaturePlot(seu_sub, features="dc31", label=TRUE, repel=TRUE, min.cutoff=0)  
dc3cells <- p$data %>% filter(umap_1 > -5) %>% filter(dc31 > 0.05) # filter based on the umap
dc3 <- dc3cells %>% group_by(ident) %>% summarise(n()) %>% rename(patient = ident) %>% print(n=25)

dc3_cells <- subset(seu_sub, cells=rownames(dc3cells))
dc3_cells <- AddModuleScore(dc3_cells, features="CD83", name="cd83")
dc3_cells <- AddModuleScore(dc3_cells, features="TNFSF18", name="TNFSF18")
dc3_scores <- data.frame(patient=Idents(dc3_cells), cd83=dc3_cells$cd831, tnf=dc3_cells$TNFSF181)

score_d <- dc3_scores %>% group_by(patient) %>% summarise(across(everything(), list(mean))) %>% print(n=25)### use this for the summary table 
out_all <- dc3 %>% left_join(score_d)

#GITRL+ CCR7+ DC number
p <- FeaturePlot(dc3_cells, features="TNFSF181", label=TRUE, repel=TRUE, min.cutoff=0)  
d <- p$data %>% filter(TNFSF181 > 0)
d %>% group_by(ident) %>% summarise(n()) %>% rename(patient = ident) %>% print(n=25)


