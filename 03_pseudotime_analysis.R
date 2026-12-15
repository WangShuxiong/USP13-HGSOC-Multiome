library(scop)
library(magick)
library(scales)
library(Seurat)
library(ComplexHeatmap)
library(grid)
library(ggplot2)

filename <- "01_OPTUASPool_Multiome_mm"
pbmc <- readRDS(paste0('RDATA/',filename,'.rds'))


# ----------- From Here -------------------#
pbmc_sub <- subset(x = pbmc, idents = c("myCAF", "iCAF"), invert = TRUE)


Idents(pbmc_sub) <- "celltype"
my_color_palette <- hue_pal()(7)
my_color_palette

clustercolor <- my_color_palette[c(2,3,4,6,7)]
names(clustercolor) <- levels(Idents(pbmc_sub))
clustercolor
line_cols <- c("Lineage1" = "darkblue","Lineage2" = "maroon")  

graphics_dir <- 'TrajectoryAnalysis/graphics'
graphics_dir

if(!(file.exists(graphics_dir))){
  message('Creating directory: ', graphics_dir)
  null_var <- dir.create(graphics_dir,showWarnings=TRUE,recursive=TRUE)
}


pbmc_sub <- scop::RunSlingshot(srt = pbmc_sub, group.by = "celltype", reduction = "umap",start = "Epi",end = c("Mes","ProgTD"))


CellDimPlot(
  pbmc_sub,
  group.by = "celltype",
  reduction = "umap",
  lineages = paste0("Lineage", 1:2),
  palcolor = clustercolor,
  lineages_palcolor = line_cols
)

ggsave(filename = paste0(graphics_dir,"/umap_linages.png"),width = 7, height = 4, units = "in", dpi = 300)
ggsave(filename = paste0(graphics_dir,"/umap_linages.svg"),width = 7, height = 4, units = "in", dpi = 300)




FeatureDimPlot(
  pbmc_sub,
  features = paste0("Lineage", 1:2),
  reduction = "umap",
  theme_use = "theme_blank"
)


ggsave(filename = paste0(graphics_dir,"/umap_pseudotime_per_linage.png"),width = 8, height = 3, units = "in", dpi = 300)
ggsave(filename = paste0(graphics_dir,"/umap_pseudotime_per_linage.svg"),width = 8, height = 3, units = "in", dpi = 300)



DefaultAssay(pbmc_sub) <- "scRNA"
pbmc_sub <- scop::RunDynamicFeatures(
  srt = pbmc_sub,
  lineages = c("Lineage1", "Lineage2"),
  n_candidates = 200
)


df_ptime_features1 <- pbmc_sub@tools$DynamicFeatures_Lineage1$DynamicFeatures
head(df_ptime_features1)

df_ptime_features2 <- pbmc_sub@tools$DynamicFeatures_Lineage2$DynamicFeatures
head(df_ptime_features2)

write.csv(df_ptime_features1,"TrajectoryAnalysis/dynamic_features_lineage1.csv",row.names = F)
write.csv(df_ptime_features2,"TrajectoryAnalysis/dynamic_features_lineage2.csv",row.names = F)


df_ptime_features <- df_ptime_features1
length(unique(df_ptime_features$features))

#  --------------------- Motifs --------------------- #
DefaultAssay(pbmc_sub) <- "chromvar" 

pbmc_sub <- scop::RunDynamicFeatures(
  srt        = pbmc_sub,
  lineages   = c("Lineage1", "Lineage2"),
  features   = motifs_use,      # <- key: avoid HVF-based selection
  layer       = "data",          # chromvar deviations live here
  assay      = "chromvar",
  libsize      = 1,
  minfreq      = 0,
  n_candidates = NULL           # ignored when `features` is provided
)


df_ptime_features1 <- pbmc_sub@tools$DynamicFeatures_Lineage1$DynamicFeatures
head(df_ptime_features1)

df_ptime_features2 <- pbmc_sub@tools$DynamicFeatures_Lineage2$DynamicFeatures
head(df_ptime_features2)

write.csv(df_ptime_features1,"TrajectoryAnalysis/dynamic_motifs_lineage1.csv",row.names = F)
write.csv(df_ptime_features2,"TrajectoryAnalysis/dynamic_motifs_lineage2.csv",row.names = F)


