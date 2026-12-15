library(Seurat)
library(ggplot2)
library(GenomeInfoDb)
library(Signac)
library(EnsDb.Mmusculus.v79)

# read sample sheet
filenames <- "01_OPTUASPool_Multiome_mm"
genome_used <- "mm10"
MT_prefix <- "^mt-"


rds_dir <- 'RDATA'
mito_max <- 15 
rna_var_method <- 'vst' 
rna_nfeatures <- 2000 
tfidf_method <- '1' 
scatac_percent_variable <- 95 
tss_threshold <- 2 
nucleosome_threshold <- 4 
frip_threshold <- 10 


## --------------------------------------------- FUNCTIONs ---------------------------------------------------##
# Make function for finding MADs and creating output files
find_outlier <- function(vals,log_transform=FALSE,nmads=3,direction=c('both','lower','higher'),static_upper=NULL,static_lower=NULL,label=''){
  # This code is conceptually based off https://github.com/LTLA/scuttle/blob/8694b8c8a4858103b4f0aa202b3490c11d3de480/R/isOutlier.R
  # Which is in turn based off https://github.com/davismcc/archive-scater/blob/a493fc09daca9befee3dd6364d5461cc2a21c9d2/R/qc.R
  if (log_transform){
    vals <- log2(vals) 
  }
  na_vals <- is.na(vals)
  if (any(na_vals)){
    pct_na <- format(round(sum(na_vals)/length(na_vals) * 100,2),nsmall=2)
    warning(paste0('WARNING: removing missing values (',pct_na,'%), for outlier detection of',col_label))
    vals <- vals[!na_vals]
  }
  med <- median(vals)
  dev <- mad(vals,center=med)
  threshold_upper <- med + (dev * nmads)
  if(threshold_upper > max(vals)){
    threshold_upper = max(vals)
  }
  threshold_lower <- med - (dev *nmads)
  if(threshold_lower < min(vals)){
    threshold_lower = min(vals)
  }
  if (log_transform){
    med <- 2^med
    threshold_upper <- 2^threshold_upper
    threshold_lower <- 2^threshold_lower
  }
  if (is.numeric(static_upper)){
    threshold_upper <- static_upper
    nmads <- NA
  }
  if (is.numeric(static_lower)){
    threshold_lower <- static_lower
    nmads <- NA
  }
  # Determine thresholds
  if (direction == 'both'){ #Restrict based off both tails of distribution
    threshold_out <- data.frame(med=med,nmads=nmads,upper=threshold_upper,lower=threshold_lower)
  } else if (direction == 'lower'){ #Restrict based off left tail of distribution
    threshold_out <- data.frame(med=med,nmads=nmads,upper=Inf,lower=threshold_lower)
  } else if (direction == 'upper'){ #Restrict based off right tail of distribution
    threshold_out <- data.frame(med=med,nmads=nmads,upper=threshold_upper,lower=0)
  } else {
    stop(paste0('ERROR: incorrect value for parameter direction (', direction, ') passed'))
  }
  rownames(threshold_out) <- label
  return(threshold_out)
}
## --------------------------------------------- FUNCTIONs END ---------------------------------------------------##

min_cutoff <- paste0('q',round(100-scatac_percent_variable,digits=0))

if(!(file.exists(rds_dir))){
  message('Creating directory: ', rds_dir)
  null_var <- dir.create(rds_dir,showWarnings=TRUE,recursive=TRUE)
}

annotations <- GetGRangesFromEnsDb(ensdb = EnsDb.Mmusculus.v79)
seqlevelsStyle(annotations) <- "UCSC"


for (filename in filenames){
  message('Processing ',filename)
  
  graphics_dir <- "graphics"
  if(!(file.exists(graphics_dir))){
    message('Creating directory: ', graphics_dir)
    null_var <- dir.create(graphics_dir,showWarnings=TRUE,recursive=TRUE)
  }
  
  input_data <- Read10X_h5(filename=file.path(filename,'outs/filtered_feature_bc_matrix.h5'),use.names=FALSE,unique.features=TRUE)
  fragment_path <- file.path(filename,'outs/atac_fragments.tsv.gz')
  features_10x <- read.csv(file.path(filename,"outs/filtered_feature_bc_matrix/features.tsv.gz"),header = F,sep = "\t")
  
  rownames(features_10x) <- features_10x$V1
  gid0 <- input_data$`Gene Expression`@Dimnames[[1]]
  gname <- features_10x[gid0,]$V2
  
  input_data$`Gene Expression`@Dimnames[[1]] <- gname

  # create a Seurat object containing the RNA adata
  data_obj <- CreateSeuratObject(
    counts = input_data$`Gene Expression`,
    assay = "scRNA",
    project= filename, 
    min.cells = 0, min.features = 0
  )
  
  # create ATAC assay and add it to the object
  data_obj[["scATAC"]] <- CreateChromatinAssay(
    counts = input_data$Peaks,
    sep = c(":", "-"),
    fragments = fragment_path,
    annotation = annotations
  )
  
  
  Annotation(data_obj[['scATAC']]) <- annotations
  barcode_metadata <- read.csv(file.path(filename,'outs/per_barcode_metrics.csv'),row.names=1)
  data_obj <- AddMetaData(object=data_obj,metadata=barcode_metadata)
  
  data_obj[['mito_gene_pct']] <- PercentageFeatureSet(data_obj,assay='scRNA',pattern = MT_prefix) # new by swang, since we used gene symbles, no need to load mt gene list
  
  data_obj <- NucleosomeSignal(object=data_obj,assay='scATAC')
  data_obj <- TSSEnrichment(object=data_obj,fast=FALSE,assay='scATAC') #fast=FALSE increases memory and runtime but enables plots
  
  data_obj@meta.data$TSS.enrichment[is.na(data_obj@meta.data$TSS.enrichment)] <- 0
  data_obj@meta.data$TSS.percentile[is.na(data_obj@meta.data$TSS.percentile)] <- 0
  data_obj@meta.data$nucleosome_signal[is.na(data_obj@meta.data$nucleosome_signal)] <- 0
  data_obj@meta.data$nucleosome_percentile[is.na(data_obj@meta.data$nucleosome_percentile)] <- 0
  
  
  data_obj@meta.data$mito_frag_pct <- data_obj@meta.data$atac_mitochondrial_reads / data_obj@meta.data$atac_raw_reads * 100 #Is number of read pairs not fragments
  data_obj@meta.data$frip <- data_obj@meta.data$atac_peak_region_fragments / data_obj@meta.data$atac_fragments * 100 #Percent like bulk ATAC
  # Make qc dataframe
  qc_df <- data.frame(samplename = as.factor(data_obj@meta.data$orig.ident),barcode = row.names(data_obj@meta.data),
                      number_scrna_umi = data_obj@meta.data$nCount_scRNA,
                      number_genes = data_obj@meta.data$nFeature_scRNA,
                      mito_gene_pct=data_obj@meta.data$mito_gene_pct,
                      number_fragments = data_obj@meta.data$atac_peak_region_fragments,
                      frip = data_obj@meta.data$frip,
                      mito_frag_pct = data_obj@meta.data$mito_frag_pct,
                      tss_enrich = data_obj@meta.data$TSS.enrichment,
                      nucleosome = data_obj@meta.data$nucleosome_signal,
                      stringsAsFactors = FALSE)
  
  output_qc <- qc_df
  colnames(output_qc) <- c('Sample','Barcode','Number of RNA UMIs','Number of detected genes',
                           'UMIs in mitochondrial genes (in percent)',
                           'Number of ATAC fragments in peaks',
                           'FRIP (in percent)',
                           'Mitochondrial ATAC fragments (in percent)',
                           'TSS enrichment','Nucleosome signal')
  
  umi_df <- find_outlier(qc_df$number_scrna_umi,log_transform=TRUE,nmads=3,direction='both',label='library',static_upper=NULL,static_lower=NULL)
  gene_df <- find_outlier(qc_df$number_genes,log_transform=TRUE,nmads=3,direction='both',label='genes',static_upper=NULL,static_lower=NULL)
  mito_gene_df <- find_outlier(qc_df$mito_gene_pct,log_transform=FALSE,nmads=3,direction='upper',label='mito_gene',static_upper=mito_max,static_lower=0)
  umi_qc <- qc_df$number_scrna_umi >= umi_df$lower & qc_df$number_scrna_umi <= umi_df$upper
  gene_qc <- qc_df$number_genes >= gene_df$lower & qc_df$number_genes <= gene_df$upper
  mito_gene_qc <- qc_df$mito_gene_pct >= mito_gene_df$lower & qc_df$mito_gene_pct <= mito_gene_df$upper
  fragment_df <- find_outlier(qc_df$number_fragments,log_transform=TRUE,nmads=3,direction='both',label='number_fragments',static_upper=NULL,static_lower=NULL)
  frip_df <- find_outlier(qc_df$frip,log_transform=FALSE,nmads=3,direction='lower',label='frip',static_upper=NULL,static_lower=frip_threshold)
  mito_frag_df <- find_outlier(qc_df$mito_frag_pct,log_transform=FALSE,nmads=3,direction='upper',label='mito_frag',static_upper=mito_max,static_lower=0)
  tss_df <- find_outlier(qc_df$tss_enrich,log_transform=FALSE,nmads=3,direction='lower',label='tss',static_upper=NULL,static_lower=tss_threshold)
  nucleosome_df <- find_outlier(qc_df$nucleosome,log_transform=FALSE,nmads=3,direction='upper',label='nucleosome',static_upper=nucleosome_threshold,static_lower=0)
  fragment_qc <- qc_df$number_fragments >= fragment_df$lower & qc_df$number_fragments <= fragment_df$upper
  frip_qc <- qc_df$frip >= frip_df$lower & qc_df$frip <= frip_df$upper
  mito_frag_qc <- qc_df$mito_frag_pct >= mito_frag_df$lower & qc_df$mito_frag_pct <= mito_frag_df$upper
  tss_qc <- qc_df$tss_enrich >= tss_df$lower & qc_df$tss_enrich <= tss_df$upper
  nucleosome_qc <- qc_df$nucleosome >= nucleosome_df$lower & qc_df$nucleosome <= nucleosome_df$upper
  keep_idx <- umi_qc & gene_qc & mito_gene_qc & fragment_qc & frip_qc & mito_frag_qc & tss_qc & nucleosome_qc
  threshold_rows <- c('Number of RNA UMIs', 'Number of detected genes','UMIs in mitochondrial genes (in percent)',
                      'Number of ATAC fragments in peaks', 
                      'FRIP (in percent)',
                      'Mitochondrial ATAC fragments (in percent)',
                      'TSS enrichment','Nucleosome signal')
  
  qc_list <- list(umi_df,gene_df,mito_gene_df,fragment_df,frip_df,mito_frag_df,tss_df,nucleosome_df)
  data_obj@meta.data$pass_qc <- ifelse(keep_idx,'Pass','Fail')

  
  # Remove TSS enrichment matrix as it is large and unused
  data_obj@assays$scATAC@positionEnrichment <- list()
  
  #Tell user how many cells passed QC
  subset_qc <- qc_df$barcode[keep_idx]
  pct_pass <- format(round(length(subset_qc)/nrow(qc_df) * 100,2),nsmall=2)
  message(paste0(filename,': ',length(subset_qc),' (',pct_pass,'%) cells passed QC'))
  
  # Make a summary table of what thresholds were used
  qc_thresholds <- do.call('rbind',qc_list)
  colnames(qc_thresholds) <- c('Median','Number of MADs for outlier detection','Upper threshold','Lower threshold')
  rownames(qc_thresholds) <- threshold_rows
  
  # Subset to selected cells
  data_obj <- subset(data_obj, cells = subset_qc)
  data_obj <- NormalizeData(data_obj,assay='scRNA',normalization.method = 'LogNormalize',scale.factor = 10000) #Defaults
  data_obj <- RunTFIDF(data_obj, assay='scATAC',method = tfidf_method)
  data_obj@misc$scATAC_tfidf_method <- tfidf_method
  data_obj <- FindVariableFeatures(data_obj, selection.method = rna_var_method, assay='scRNA', nfeatures=rna_nfeatures)
  data_obj@misc$rna_var_method <- rna_var_method
  data_obj <- FindTopFeatures(data_obj, assay = 'scATAC', min.cutoff = min_cutoff)
  data_obj@misc$atac_var_percentage <- scatac_percent_variable
  data_obj@misc$atac_min_cutoff <- min_cutoff

  saveRDS(data_obj, file = file.path(rds_dir,paste0(filename,'.rds')))
}
