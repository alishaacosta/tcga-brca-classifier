# =============================================================================
# 03_tumor_normal_classifier.R
#Script 3 of 4
# Classification of tumor vs normal samples from bulk RNA-seq expression
#   * comparison of 6 tidymodels
#       * logistic regression
#       * neural net
#       * random forest
#       * SVM radial, polynomial, linear
# Outputs: results/03_tumor_normal/
# =============================================================================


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
  })

results_dir <- 'results/03_tumor_normal'

if (!dir.exists(results_dir)) {
  dir.create(results_dir, recursive = TRUE)
}


################################ Functions ###################################
save_plot <- function(plot, file, width, height) {
  ggsave(file, plot, width = width, height = height, dpi = 300, bg = "white")
  invisible(file) #see if we really need the invsisible 
}

###################### Prepare data for models ###############################
se <- readRDS("data/processed/tumor_normal.rds")
meta <- as_tibble(colData(se))
meta <- meta[, c('barcode', 'patient', 'tissue_type')]

#split data by tissue type 75/25 % split
set.seed(123)
split_ids <- initial_split(meta, prop = 0.75, strata = tissue_type)
train_ids <- training(split_ids)$barcode
test_ids  <- testing(split_ids)$barcode
stopifnot(!any(train_ids %in% test_ids)) 

#save a table of patient assignments 
t <- as_tibble_col(c(train_ids, test_ids), column_name = 'barcode')
t$group <- ifelse(t$barcode %in% test_ids, 'test', 'train')
write_csv(t, file.path(results_dir, "train_test_split.csv"))

#split summarized experiment object
train <- se[,train_ids]
test <- se[,test_ids]

#tumor is first/positive class
train$tissue_type <- factor(train$tissue_type, levels = c('Tumor', 'Normal'))
test$tissue_type <- factor(test$tissue_type, levels = c('Tumor', 'Normal'))

#process the train and test data sets separately 
dds_train <- DESeqDataSetFromMatrix(countData = assay(train, "unstranded"),
                          colData   = colData(train),
                          design    = ~ tissue_type)
smallestGroupSize <- min(table(dds_train$tissue_type))
keep <- rowSums(counts(dds_train) >= 10) >= smallestGroupSize
dds_train <- dds_train[keep, ]
dds_train <- estimateSizeFactors(dds_train)
dds_train <- estimateDispersions(dds_train)
dds_train <- nbinomWaldTest(dds_train) #dge
vst_train <- varianceStabilizingTransformation(dds_train, blind = FALSE)
vst_train <- assay(vst_train)

dds_test <- DESeqDataSetFromMatrix(countData = assay(test[rownames(dds_train),], "unstranded"),
                                    colData   = colData(test),
                                    design    = ~1)#not specifying tissue type
dds_test <- estimateSizeFactors(dds_test) 
dispersionFunction(dds_test) <- dispersionFunction(dds_train)
vst_test <- varianceStabilizingTransformation(dds_test, blind = FALSE)
vst_test <- assay(vst_test)

#determine the top 10 most variable genes to use in the model
genes <- rownames(vst_train)[order(rowVars(vst_train), decreasing = TRUE)[1:10]]

#subset each expression matrix, transpose, add feature 
train_f <- as.data.frame(t(vst_train[genes,]))
stopifnot(all(rownames(train_f) == colnames(dds_train)))
train_f$tissue_type <- dds_train$tissue_type

test_f <- as.data.frame(t(vst_test[genes,]))
stopifnot(all(rownames(test_f) == colnames(dds_test)))
test_f$tissue_type <- dds_test$tissue_type

#create object with train and test for easier processing 
split_exp <- make_splits(x = train_f, assessment = test_f) 

#combine gene info with DEG info and save 
gene_info <- as_tibble(rowData(train))
gene_info <- gene_info[gene_info$gene_id %in% genes,]
degs <- as_tibble(results(dds_train), rownames = 'gene_id')
gene_info <- merge(gene_info, degs, by = 'gene_id', all = FALSE)
write_csv(gene_info, file.path(results_dir, "model_genes.csv"))

########################## Define model parameters ###########################

#recipe
rec <- recipe(tissue_type ~ ., data = train_f)

#model specifications 
models <- list(
linear = logistic_reg() |> set_engine("glm"),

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

#resampling approach cross validation folds
set.seed(123)
folds <- vfold_cv(train_f, v = 10, repeats = 5, strata = tissue_type)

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
  preproc = list("formula"  = tissue_type ~ .), #for naming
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

save_plot(wrap_plots(plots, ncol = 2), file.path(results_dir, "Tumor_Normal_Metric_plots.png"),
          width = 10, height = 3 * ceiling(length(plots) / 2))


#bayesian analysis of resampling stats - chose best model based on roc_auc
roc_model <- perf_mod(tuned_workflows, metric = "roc_auc", iter = 3000, seed = 123)

#estimated performance of each model
save_plot(autoplot(roc_model) + theme_bw() + ggtitle('Final workflows, roc_auc'), 
          file.path(results_dir, "Tumor_Normal_Final_Workflows.png"),
          width = 6, height = 3 * ceiling(1/ 2))

#compare against the top mode, size = 2% effect size
save_plot(autoplot(roc_model, type = "ROPE", size = 0.02) + ggtitle('Practical equivalence') + theme_bw(), 
          file.path(results_dir, "Tumor_Normal_Final_Practical_equivalence.png"),
          width = 6, height = 3 * ceiling(1/ 2))
 

#retrieve metrics for best model for each model type
training_results <- rank_results(tuned_workflows, rank_metric = 'roc_auc', select_best = TRUE)
training_results <- training_results |>
  pivot_wider(id_cols = c(model,rank),
              names_from = .metric,
              names_glue = "{.metric}_{.value}",
              values_from = c(mean, std_err))
#save as csv
write_csv(training_results, file.path(results_dir, "Tumor_Normal_Training_Model_Metrics.csv"))

####################### Retrieve and Test Best Model ###########################
RF_results <- extract_workflow_set_result(tuned_workflows,'formula_random_forest')
RF_best <- select_best(RF_results, metric = 'roc_auc')
RF_final <- extract_workflow(tuned_workflows, "formula_random_forest") |>
  finalize_workflow(RF_best) |>
  last_fit(split = split_exp, metrics = model_metrics)

RF_test_metrics <- collect_metrics(RF_final)
RF_predictions <- collect_predictions(RF_final)

#save metrics and predictions
write_csv(RF_test_metrics, file.path(results_dir, "RF_Test_Metrics.csv"))
write_csv(RF_predictions, file.path(results_dir, "RF_Test_Predictions.csv"))

#plot confusion matrix
cm <- RF_predictions |>
  conf_mat(tissue_type, .pred_class)
save_plot(autoplot(cm, type = "heatmap") +
            scale_fill_distiller(palette = "Blues", direction = 1) +
            geom_label(aes(label = Freq), fill = "white") +
            ggtitle('Tumor/Normal test set predictions'), 
          file.path(results_dir, "Tumor_normal_CM.png"),
          width = 4, height = 3 * ceiling(1 / 2))


#save model to use later
RF_model <- extract_workflow(RF_final)
saveRDS(RF_model, file.path(results_dir, 'RF_model.rds'))


