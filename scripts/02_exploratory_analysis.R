# =============================================================================
# 02_exploratory_analysis.R
#Script 2 of 4
# Exploratory analysis of the tumor/normal and PAM50 data set: 
#   * gene-clinical correlations (age, days to death, initial weight)
#   * co-expression modules of the 500 most variable genes + GO enrichment
#   * GO enrichment of the most vs least variable genes
#   * PCA 
# Outputs: results/02_eda/
# =============================================================================


suppressPackageStartupMessages({
  library(clusterProfiler)
  library(pheatmap)
  library(dynamicTreeCut)
  library(WGCNA)
  library(SummarizedExperiment)
  library(DESeq2)
  library(ggplot2)
  library(patchwork)
  library(rlang)
  library(tidyr)
  library(readr)
  library(org.Hs.eg.db)
  library(msigdbr)
  library(RNAseqQC)
})


results_directory <- 'results'
exploratory_directory <- 'results/02_eda'

if (!dir.exists(results_directory)) {
  dir.create(results_directory, recursive = TRUE)
}

if (!dir.exists(exploratory_directory)) {
  dir.create(exploratory_directory, recursive = TRUE)
}


################################## Functions ##################################
save_plot <- function(plot, file, width, height) {
  ggsave(file, plot, width = width, height = height, dpi = 300, bg = "white")
  invisible(file) 
}

#pearson cor for linear relationship
cor_fun <- function(gene_exp, feature) {
  cor.test(gene_exp, feature, method = 'pearson')
}
correlation_results <- function(gene_exp, feature) {
  c <- apply(gene_exp, 1, cor_fun, feature = feature)
  pvals <- sapply(c, function(x) x$p.value)
  r <- sapply(c, function(x) x$estimate)
  results <- data.frame(p_val = pvals, cor = r)
  results$adjp_val <- p.adjust(results$p_val, method="BH")
  results$gene <- rownames(results) #add gene column
  #order by adj.pval
  results <- results[order(results$adjp_val),]
  #subset for adj.pval
  results <- results[results$adjp_val < 0.05,]
  #add column for correlation strength
  results$direction <- ifelse(results$cor > 0, 'positive', 'negative')
  results$strength <- ifelse(abs(results$cor) > 0.8, 'very strong',
                             ifelse(abs(results$cor) > 0.6, 'strong',
                                    ifelse(abs(results$cor) > 0.4, 'moderate',
                                           ifelse(abs(results$cor) > 0.2, 'weak',
                                                  'negligible'))))
  if (nrow(results) > 0) {
    return(results)
  }
  else {
    print(feature, ' has no significant gene correlations')
  }
  
}

#plot function
plot_fun <- function(X, Y, plotting_mat, cor_res){
  #X is the gene and Y is the feature
  ggplot(plotting_mat, aes(x = .data[[X]], y = .data[[Y]])) +
    geom_point() +
    geom_smooth(method = "lm", se = F, colour = 'red') +
    theme_minimal() +
    ggtitle(paste0(X,' ', gene_meta$gene_name[gene_meta$gene_id == X])) + 
    labs(subtitle = paste0("Pearson r = ", round(cor_res$cor[cor_res$gene==X], 3)))
}

#plotting matrix function
plotting_matrix <- function(mat, feature){
  plotting_mat <- as.data.frame(t(mat))
  plotting_mat$feature <- feature
  return(plotting_mat)
}


matrix_subset <- function(mat, feature){
  keep <- !is.na(feature) #returns true/false
  m <- mat[,keep, drop = F]
  return(m)
}

feature_subset <- function(feature){
  keep <- !is.na(feature)
  f <- feature[keep]
  return(f)
}

#heatmap function 
module_heatmap <- function(mods, order, title) {
  pheatmap(gene_corr[order, order],
           cluster_rows = F,
           cluster_cols = F,
           color  = colorRampPalette(c("blue", "white", "red"))(100),
           breaks = seq(-1, 1, length.out = 101),
           show_rownames = FALSE, show_colnames = FALSE,
           annotation_col = data.frame(module = factor(mods[order]), 
                                       row.names = colnames(gene_corr)[order]),
           main = title, width = 8, height = 7)
}
####################### Create DESeq2 object and process ######################
se   <- readRDS("data/processed/tumor_normal.rds")
se$tissue_type <- factor(se$tissue_type, levels = c('Tumor', 'Normal'))
meta <- as.data.frame(colData(se))
gene_meta <- as.data.frame(rowData(se)) 

dds <- DESeqDataSetFromMatrix(
  countData = assay(se, "unstranded"),
  colData   = colData(se),
  design    = ~ tissue_type
)
dim(dds) #19962 x 1212

# examine library size, complexity, and gene detection
save_plot(wrap_plots(c(plot_total_counts(dds), plot_library_complexity(dds), 
                       plot_gene_detection(dds)), ncol = 3), 
                       file.path(exploratory_directory, "QC_metrics.png"), 
                       width = 15, height = 6 )

# filter counts
smallestGroupSize <- min(table(dds$tissue_type))
keep <- rowSums(counts(dds) >= 10) >= smallestGroupSize
dds <- dds[keep, ]
rm(keep)
dim(dds) #16894 x 1212
dds <- DESeq(dds)

png(file = file.path(exploratory_directory, "dispersion_estimates.png"), 
    height = 5, width = 7, units = "in", res = 300)
plotDispEsts(dds)
dev.off()

#retrieve variance stabilized counts
vsd     <- vst(dds, blind = FALSE)
vsd_mat <- assay(vsd)

#ensure metadata rows and count columns are in the same order
stopifnot(all(colnames(vsd_mat) == rownames(meta)))

#if false, perform below
#meta <- meta[match(colnames(vsd_mat), rownames(meta))]

################## Gene - Meta data correlations #############################

age <- feature_subset(meta$age_at_diagnosis)
age_mat <- matrix_subset(vsd_mat, meta$age_at_diagnosis)
age_cor <- correlation_results(age_mat, age)

weight <- feature_subset(meta$initial_weight)
weight_mat <- matrix_subset(vsd_mat, meta$initial_weight)
weight_cor <- correlation_results(weight_mat, weight)

death <- feature_subset(meta$days_to_death)
death_mat <- matrix_subset(vsd_mat, meta$days_to_death)
death_cor <- correlation_results(death_mat, death)

## if there were correlated genes to plot:
#age_genes <- age_cor$gene[age_cor$strength %in% c('moderate','strong')]
#age_plot_mat <- plotting_matrix(age_mat, age)
#age_plots <- lapply(age_genes, function(x) plot_fun(X = x, Y = 'feature', 
#plotting_mat = age_plot_mat, cor_res = age_cor))
#save_plot(wrap_plots(age_plots, ncol = 2), file.path(exploratory_directory, 
#"age_correlated_genes.png"),
#width = 9, height = 3 * ceiling(length(age_plots) / 2))

message("There are no moderate or strong correlations between age of patient, 
        initial weight of sample, or days to death, and gene expression")

################## Gene Co-expression Modules ################################

gene_vars <- rowVars(vsd_mat)
top500    <- rownames(vsd_mat)[order(gene_vars, decreasing = TRUE)[1:500]]
bottom500 <- rownames(vsd_mat)[order(gene_vars, decreasing = FALSE)[1:500]]

#top 500 most variable genes used for analysis
top500_genes <- order(rowVars(vsd_mat), decreasing = T)[1:500] 
expr500 <- vsd_mat_500_t <- as.data.frame(t(vsd_mat[top500_genes,]))

#switch from ensembl ids to gene symbol for graphics
gi_top <- gene_meta[gene_meta$gene_id %in% colnames(expr500),] #subset gene metadata
gi_top <- gi_top[match(colnames(expr500), gi_top$gene_id),]

stopifnot(all(rownames(gi_top) == colnames(expr500)))

colnames(expr500) <- make.unique(gi_top$gene_name) 

gene_corr <- cor(expr500)
distance <- as.dist(1 - gene_corr)
gene_htree <- hclust(distance)

#save dendrogram 
png(file.path(exploratory_directory, "top500_gene_dendrogram.png"), width = 14, 
    height = 6, units = "in", res = 300)
plot(gene_htree, cex = 0.3, main = "Top 500 variable genes")
dev.off()

#determine gene modules
modules <- cutreeDynamic(gene_htree, distM = as.matrix(distance), 
                         deepSplit = 1, minClusterSize = 20) 
merged  <- mergeCloseModules(expr500, colors = modules, 
                             cutHeight = 0.25)  # merge eigengenes with r > 0.75
new_modules <- set_names(merged$colors, colnames(expr500)) 

module_results <- tibble(gene_symbol = names(new_modules),
                         initial_module = modules,
                         new_module = new_modules)
#save results
write_csv(module_results, file.path(exploratory_directory, "top500_gene_modules.csv"))

#create heatmaps for original and new modules
ord = gene_htree$order

orig_modules_pm <- module_heatmap(modules, ord, 'Original Modules')

merged_modules_pm <- module_heatmap(new_modules, ord, 'Merged Modules')

#save heatmaps
save_plot(orig_modules_pm, 
          file.path(exploratory_directory, "Original_Modules_top500.png"), 
          width = 7, height = 5)

save_plot(merged_modules_pm, 
          file.path(exploratory_directory, "Merged_Modules_top500.png"), 
          width = 7, height = 5)

#perform enrichment analyses per module
#GO BP ontology 
module_genes <- split(names(new_modules), new_modules) 

#cluster profiler for comparing the function of these modules
module_go <- compareCluster(module_genes, fun = "enrichGO",
                            OrgDb = org.Hs.eg.db, keyType = "SYMBOL",
                            ont = "BP")
module_go <- clusterProfiler::simplify(module_go)
save_plot(dotplot(module_go, showCategory = 3), 
          file.path(exploratory_directory, "GO_BP_modules_dotplot.png"),
          width = 9, height = 7)

#save results
write_csv(as_tibble(module_go),file.path(exploratory_directory, "GO_BP_modules.csv"))

#repeat with msigdbr data base to examine oncogenic signatures
onco <- msigdbr(species = "Homo sapiens", collection = "C6")[, c("gs_name", "gene_symbol")]
module_c6 <- compareCluster(module_genes, fun = "enricher", TERM2GENE = onco)
save_plot(dotplot(module_c6, showCategory = 3, title = 'Msigdb Oncogenic signature'), 
          file.path(exploratory_directory, "Msigdb_Oncogenic_modules_dotplot.png"),
          width = 9, height = 7)
write_csv(as_tibble(module_c6), 
          file.path(exploratory_directory, "Msigdb_Oncogenic_modules.csv"))

#repeat with msigdbr data base to examine hallmark signatures
hallmark <- msigdbr(species = "Homo sapiens", collection = "H")[, c("gs_name", "gene_symbol")]
module_h <- compareCluster(module_genes, fun = "enricher", TERM2GENE = hallmark)
save_plot(dotplot(module_h, showCategory = 4, title = 'Msigdb Hallmark'), 
          file.path(exploratory_directory, "Msigdb_hallmark_modules_dotplot.png"),
          width = 9, height = 7)
write_csv(as_tibble(module_h),file.path(exploratory_directory, "Msigdb_hallmark_modules.csv"))

################################# PCA #########################################

vars <- c("tissue_type", "race", "ajcc_pathologic_stage",
          "vital_status", "paper_BRCA_Subtype_PAM50")
plots <- list()
for (var in vars) {
  p <- plotPCA(vsd, intgroup = var) + ggtitle(var)
  p$layers[[1]]$aes_params$size <- 1   # smaller dots; try 0.5–2
  plots[[var]] <- p
}
save_plot(wrap_plots(plots, ncol = 2), 
          file.path(exploratory_directory, "PCA_tumor_normal.png"),
          width = 20, height = 3 * ceiling(length(plots) / 2))


############### Create DESeq2 object and process PAM50 data set ###############
se_pam   <- readRDS("data/processed/tumor_pam50.rds")
se_pam$paper_BRCA_Subtype_PAM50 <- factor(se_pam$paper_BRCA_Subtype_PAM50)

dds_pam <- DESeqDataSetFromMatrix(
  countData = assay(se_pam, "unstranded"),
  colData   = colData(se_pam),
  design    = ~ paper_BRCA_Subtype_PAM50
)

dim(dds_pam) #19962 x 1053
smallestGroupSize <- min(table(dds_pam$paper_BRCA_Subtype_PAM50))
keep <- rowSums(counts(dds_pam) >= 10) >= smallestGroupSize
dds_pam <- dds_pam[keep, ]
rm(keep)
dim(dds_pam) #16966 x 1053
dds_pam <- DESeq(dds_pam)

png(file = file.path(exploratory_directory, "dispersion_estimates_PAM50.png"), 
    height = 5, width = 7, units = "in", res = 300)
plotDispEsts(dds)
dev.off()

############################## PCA PAM50 ######################################
plots_pam50 <- list()
vsd_pam <- vst(dds_pam, blind = FALSE)
for (var in vars) {
  p <- plotPCA(vsd_pam, intgroup = var) + ggtitle(var)
  p$layers[[1]]$aes_params$size <- 1   # smaller dots; try 0.5–2
  plots[[var]] <- p
}
save_plot(wrap_plots(plots, ncol = 2), 
          file.path(exploratory_directory, "PCA_PAM50.png"),
          width = 20, height = 3 * ceiling(length(plots) / 2))



