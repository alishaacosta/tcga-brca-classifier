# =============================================================================
# 04_pam50_classifier.R
# Predict PAM50 subtype (Basal, Her2, LumA, LumB) from the Bulk RNA expression
# of the 50 PAM50 genes. 
#Script 4 of 4
#   * comparison of 6 tidymodels
#       * logistic regression
#       * neural net
#       * random forest
#       * SVM radial, polynomial, linear
# Outputs: results/04_PAM50/
# =============================================================================


#libraries
suppressPackageStartupMessages({
  library(tidymodels)
  library(rsample)
  library(SummarizedExperiment)
  library(glmnet)
  library(kernlab)
  library(nnet)
  library(ranger)
  library(DESeq2)
  library(tibble)
  library(readr)
  library(finetune)
  library(patchwork)
  library(tidyposterior)
  library(org.Hs.eg.db)
  library(dplyr)
  library(tidyr)
})

results_dir <- 'results/04_PAM50'

if (!dir.exists(results_dir)) {
  dir.create(results_dir, recursive = TRUE)
}


########################### Functions #######################################
save_plot <- function(plot, file, width, height) {
  ggsave(file, plot, width = width, height = height, dpi = 300, bg = "white")
  invisible(file) #see if we really need the invsisible 
}
###################### Prepare data for models ###############################
#read in data
se <- readRDS("data/processed/tumor_pam50.rds")
meta <- as_tibble(colData(se))
meta <- meta[, c('barcode', 'patient', 'paper_BRCA_Subtype_PAM50')]
gene_info <- as.data.frame(rowData(se)) 

#read in pam50 gene set
p50 <-load("data/reference/pam50.rda")
pam50_symbol <- pam50[["centroids.map"]][["probe"]]

#fix the dependencies between gene symbols
gene_info$ENSEMBL <- sub("\\..*", "", gene_info$gene_id)
pam50_entrez <-  as.character(pam50[["centroids.map"]][["EntrezGene.ID"]])
pam50_ensembl <- mapIds(x = org.Hs.eg.db,
                        keys = pam50_entrez,
                        column = 'ENSEMBL',
                        keytype = 'ENTREZID',
                        multiVals = 'first')
stopifnot(rownames(se) == rownames(gene_info))

#change to ensembl without version number
rownames(se) <- gene_info$ENSEMBL

#split data by tissue type 75/25 % split
set.seed(123)
split_ids <- initial_split(meta, prop = 0.75, strata = paper_BRCA_Subtype_PAM50)
train_ids <- training(split_ids)$barcode
test_ids  <- testing(split_ids)$barcode
stopifnot(!any(train_ids %in% test_ids)) 

#save a table of patient assignments 
t <- as_tibble_col(c(train_ids, test_ids), column_name = 'barcode')
t$group <- ifelse(t$barcode %in% test_ids, 'test', 'train')
write_csv(t, file.path(results_dir, "train_test_split_PAM50.csv"))

#split our summarized experiment
train <- se[,train_ids]
test <- se[,test_ids]

train$paper_BRCA_Subtype_PAM50 <- factor(train$paper_BRCA_Subtype_PAM50)
test$paper_BRCA_Subtype_PAM50 <- factor(test$paper_BRCA_Subtype_PAM50)

#process the train and test data sets separately 

dds_train <- DESeqDataSetFromMatrix(countData = assay(train, "unstranded"),
                                    colData   = colData(train),
                                    design    = ~ paper_BRCA_Subtype_PAM50)

smallestGroupSize <- min(table(dds_train$paper_BRCA_Subtype_PAM50)) 
keep <- rowSums(counts(dds_train) >= 10) >= smallestGroupSize
dds_train <- dds_train[keep, ]
dds_train <- estimateSizeFactors(dds_train)
dds_train <- estimateDispersions(dds_train)
vst_train <- varianceStabilizingTransformation(dds_train, blind = FALSE)
vst_train <- assay(vst_train)

dds_test <- DESeqDataSetFromMatrix(countData = assay(test[rownames(dds_train),], "unstranded"),
                                   colData   = colData(test),
                                   design    = ~1)#not specifying PAM50 subtype
dds_test <- estimateSizeFactors(dds_test) 
dispersionFunction(dds_test) <- dispersionFunction(dds_train)
vst_test <- varianceStabilizingTransformation(dds_test, blind = FALSE)
vst_test <- assay(vst_test)

#subset each expression matrix, transpose, add feature 
train_f <- as.data.frame(t(vst_train[pam50_ensembl,]))
stopifnot(all(rownames(train_f) == colnames(dds_train)))
train_f$PAM50 <- dds_train$paper_BRCA_Subtype_PAM50

test_f <- as.data.frame(t(vst_test[pam50_ensembl,]))
stopifnot(all(rownames(test_f) == colnames(dds_test)))
test_f$PAM50 <- dds_test$paper_BRCA_Subtype_PAM50

#create object with train and test for easier processing 
split_exp <- make_splits(x = train_f, assessment = test_f)


########################## Define model parameters ###########################

#recipe
rec <- recipe(PAM50 ~ ., data = train_f)

#model specifications 
models <- list(
  multi_linear = multinom_reg() |> set_engine("nnet") |>  set_mode("classification"),
  
  svm_linear = svm_linear(cost = tune()) |> set_engine("kernlab") |> set_mode("classification"),
  
  svm_poly = svm_poly(cost = tune(), degree = tune(), scale_factor = tune()) |>
    set_engine("kernlab") |> set_mode("classification"),
  
  svm_rbf = svm_rbf(cost = tune(), rbf_sigma = tune()) |>
    set_engine("kernlab") |> set_mode("classification"),
  
  neural_net = mlp(hidden_units = tune(), penalty = tune(), epochs = 500) |>
    set_engine("nnet", MaxNWts = 10000) |> set_mode("classification"),
  
  random_forest = rand_forest(mtry = tune(), min_n = tune(), trees = 1000) |>
    set_engine("ranger", importance = "permutation") |> set_mode("classification")
)

#resampling approach
set.seed(123)
folds <- vfold_cv(train_f, v = 5, repeats = 1, strata = PAM50) #lowered due to lower sample sizes

#metrics
model_metrics <- metric_set(
  roc_auc, #should be first so tune race uses this parameter
  accuracy,
  yardstick::sensitivity,
  yardstick::specificity,
  f_meas
)

#define all workflows
all_workflows <- workflow_set(
  preproc = list("formula"  = PAM50 ~ .), #for naming
  models = models,
)

####################### Tune and Test Models ##################################
tuned_workflows <- workflow_map(
  all_workflows, "tune_race_anova",
  resamples = folds, grid = 10, metrics = model_metrics,
  seed = 123, verbose = TRUE,
  control = control_race(save_pred = FALSE, parallel_over = "everything")
)


#create plots of metrics for the best models 
vars <- c("roc_auc", "accuracy", "sensitivity",
          "specificity", "f_meas")
plots <- list()
for (var in vars) {
  P <- autoplot(
    tuned_workflows,
    rank_metric = var,  
    metric = var,       
    select_best = TRUE    
  ) + theme_bw() + ggtitle('Metric: ', var)
  plots[[var]] <- P
}


save_plot(wrap_plots(plots, ncol = 2), file.path(results_dir, "PAM50_Metric_plots.png"),
          width = 10, height = 3 * ceiling(length(plots) / 2))


#Bayesian analysis of resampling stats - chose best model based on roc_auc
roc_model <- perf_mod(tuned_workflows, metric = "roc_auc", iter = 3000, seed = 123)

#estimated performance of each model, with uncertainty
save_plot(autoplot(roc_model) + theme_bw() + ggtitle('Final workflows, roc_auc'), 
          file.path(results_dir, "PAM50_Final_Workflows.png"),
          width = 6, height = 3 * ceiling(1/2))

#compare against the top model; size = 2% effect size
save_plot(autoplot(roc_model, type = "ROPE", size = 0.02) + ggtitle('Practical equivalence') + theme_bw(), 
          file.path(results_dir, "PAM50_Final_Practical_equivalence.png"),
          width = 6, height = 3 * ceiling(1 / 2))


#retrieve metrics for best model for each model type
training_results <- rank_results(tuned_workflows, rank_metric = 'roc_auc', select_best = TRUE)
training_results <- training_results |>
  pivot_wider(id_cols = c(model,rank),
              names_from = .metric,
              names_glue = "{.metric}_{.value}",
              values_from = c(mean, std_err))

#save as csv
write_csv(training_results, file.path(results_dir, "PAM50_Training_Model_Metrics.csv"))

####################### Retrieve and Test Best Model ###########################
NN_results <- extract_workflow_set_result(tuned_workflows,'formula_neural_net')
NN_best <- select_best(NN_results, metric = 'roc_auc')
NN_final <- extract_workflow(tuned_workflows, 'formula_neural_net') |>
  finalize_workflow(NN_best) |>
  last_fit(split = split_exp, metrics = model_metrics)

NN_test_metrics <- collect_metrics(NN_final)
NN_predictions <- collect_predictions(NN_final)
#save metrics and predictions
write_csv(NN_test_metrics, file.path(results_dir, "NN_Test_Metrics.csv"))
write_csv(NN_predictions, file.path(results_dir, "NN_Test_Predictions.csv"))

#create confusion matrix plot
cm <- NN_predictions |>
  conf_mat(PAM50, .pred_class)

save_plot(autoplot(cm, type = "heatmap") +
            scale_fill_distiller(palette = "Blues", direction = 1) +
            geom_label(aes(label = Freq), fill = "white") +
            ggtitle('PAM50 test set predictions'), 
          file.path(results_dir, "PAM50_CM.png"),
          width = 4, height = 3 * ceiling(1 / 2))

#save model to use later
NN_model <- extract_workflow(NN_final)
saveRDS(NN_model, file.path(results_dir, 'NN_model.rds'))



