# ============================================================================
#01_download_clean.R
#Script 1 of 4
#Download TCGA-BRCA bulk RNA-seq data
#Create two data sets:
#     tumor and normal: data/processed/tumor_normal.rds
#     tumor, PAM50 subtypes: data/processed/tumor_pam50.rds
# Outputs: data/processed/
# ===========================================================================

suppressPackageStartupMessages({
  library(TCGAbiolinks)
  library(SummarizedExperiment)
  library(DESeq2)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  })

output_directory <- 'data'
gcd_directory <- 'data/raw'
processed_directory <- 'data/processed'

if (!dir.exists(output_directory)) {
  dir.create(output_directory, recursive = TRUE)
}

if (!dir.exists(gcd_directory)) {
  dir.create(gcd_directory, recursive = TRUE)
}

if (!dir.exists(processed_directory)) {
  dir.create(processed_directory, recursive = TRUE)
}

#record GDC information from download
gdc_info <- getGDCInfo()
writeLines(c(paste("Downloaded:", Sys.Date()),
             paste("GDC data release:", gdc_info$data_release),
             paste("TCGAbiolinks version:", packageVersion("TCGAbiolinks"))),
           file.path(gcd_directory, "gdc_release.txt"))


####################### Query case and clinical info ##########################

query <- GDCquery(project = "TCGA-BRCA", 
                 data.category = "Transcriptome Profiling", 
                 data.type = "Gene Expression Quantification",
                 workflow.type = "STAR - Counts")
case_info <- getResults(query)
clin <- GDCquery_clinic("TCGA-BRCA", type = "clinical")

######################## Download entire data set #############################
data <- GDCquery(project = "TCGA-BRCA",
                        data.category = "Transcriptome Profiling",
                        data.type = "Gene Expression Quantification",
                        workflow.type = "STAR - Counts",
                        barcode = clin$bcr_patient_barcode)
GDCdownload(data, directory = gcd_directory, files.per.chunk = 50)
all <- GDCprepare(query, directory = gcd_directory)

#################### Subset and update clinical information ###################
all <- all[,!is.na(all$sample_type)]

#remove male samples
all <- all[,!is.na(all$sex_at_birth)]
all <- all[ ,all$sex_at_birth =='female']

#remove duplicate samples
all <- all[,!duplicated(all$bcr_patient_barcode)]

#update primary diagnosis and pathological stage to match clinical data
#match order of all patients to clinical
idx <- match(all$patient, clin$bcr_patient_barcode)
all$primary_diagnosis <- clin$primary_diagnosis[idx]
all$ajcc_pathologic_stage <-clin$ajcc_pathologic_stage[idx]

#keep protein coding genes only
all <- all[rowData(all)$gene_type == "protein_coding",]

######################### Save tumor vs normal data set #######################
saveRDS(all, 'data/processed/tumor_normal.rds')

message("Tumor/normal data set contains ", ncol(all[, all$tissue_type == 'Tumor']), 
        ' tumor samples and ', ncol(all[, all$tissue_type == 'Normal']), ' normal samples')


############################# Save PAM50 data set ############################
tumor <- all[,all$tissue_type =='Tumor']

#remove samples missing PAM50 subtype
tumor <- tumor[, !is.na(tumor$paper_BRCA_Subtype_PAM50)]

#remove normal samples
tumor <- tumor[, tumor$paper_BRCA_Subtype_PAM50 != 'Normal']

saveRDS(tumor, 'data/processed/tumor_pam50.rds')

message("PAM50 data set contains ", ncol(tumor), ' tumor samples')




