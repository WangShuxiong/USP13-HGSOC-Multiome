library(Seurat)
library(ggplot2)
library(Signac)

# read sample sheet
filename <- "01_OPTUASPool_Multiome_mm"

rds_dir <- 'RDATA'
ndims <-30 # Number of dimensions for PCA/SVD
neighbor_knn <- 20 # Number of neighbors for the kNN graph
resolution <- seq(0.1,1,0.1) # Resolution for clustering
neighbor_umap <- 30 # Number of neighbors for the UMAP. 
min_dist <- 0.3 # Minimum distance for the UMAP. 

rna_dims <- 1:ndims
scatac_dims <- 2:ndims


message(paste('Processing',filename))
#Get data

graphics_dir <-'Analysis/graphics'
if(!(file.exists(graphics_dir))){
  message('Creating directory: ', graphics_dir)
  null_var <- dir.create(graphics_dir,showWarnings=TRUE,recursive=TRUE)
}

# -------------------- --------------------
#       Integration Via Harmoney
# -------------------- --------------------
integrated <- readRDS(paste0('RDATA/',filename,'.rds'))

DefaultAssay(integrated)<-"scRNA"
integrated <- RunPCA(integrated,npcs=50) %>% FindNeighbors(k.param = 20) 
integrated <- RunUMAP(integrated,dims = 1:20, reduction.name="umap.rna", reduction.key = "rnaUMAP_")


DefaultAssay(integrated) <- "scATAC"
integrated<-RunTFIDF(integrated) %>% FindTopFeatures(min.cutoff='q5') %>% RunSVD() # %>%
integrated <- RunUMAP(integrated,reduction='lsi',dims=2:20,reduction.name="umap.atac",reduction.key="atacUMAP_") 

integrated<-FindMultiModalNeighbors(integrated, reduction.list=list("pca", "lsi"), dims.list=list(1:20,2:20))
integrated<-RunUMAP(integrated,nn.name="weighted.nn", reduction.name="wnn.umap",reduction.key="wnnUMAP_")

resolution <- seq(0.1,1.2,0.1)
integrated<-FindClusters(integrated, graph.name="wsnn", resolution=resolution)
integrated<-FindClusters(integrated, graph.name="wknn", resolution=resolution)


integrated <- AddMetaData(integrated,integrated@meta.data$wknn_res.1.2,col.name = "cluster")

# GeneActivity
gene_activities <- GeneActivity(object=integrated,assay="ATAC",extend.upstream = 2000)

integrated[['GeneActivity']] <- CreateAssayObject(counts=gene_activities)
integrated <- NormalizeData(object=integrated,assay='GeneActivity',
                            normalization.method = 'LogNormalize',
                            scale.factor = median(integrated$nCount_GeneActivity))

saveRDS(integrated,"RDATA/integrated.rds")
