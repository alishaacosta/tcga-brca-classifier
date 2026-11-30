# Machine learning classifiers for TCGA- BRCA

Classification of tissue as **tumor or normal** and tumor subtype into **PAM50 intrinsic subtypes** (Basal, Her2, LumA, LumB)


## Dataset
The Cancer Genome Atlas Breast Invasive Carcinoma Collection, bulk RNA-seq gene-expression

### Train/Test Splits

**Tumor vs Normal**

| Dataset  | Samples | Tumor | Normal |
| -------- | ------: | ----: | -----: |
| Training |     909 |   821 |     88 |
| Test     |     303 |   279 |     24 |


**PAM50 Subtype**  
               
| Dataset  | Samples | Basal |  Her2  |  LumA |  LumB  |
| -------- | ------: | ----: | -----: | ----: | -----: |
| Training |     788 |   146 |   58   |  429  |   155  |
| Test     |     265 |   49  |   24   |  138  |   54   |

## Final Model Results

| Analysis | Features | Best model | Test ROC AUC | Test accuracy |
| -------- | ------:  | ---------: | -----------: | ------------: | 
| Tumor vs normal | 10 most variable genes | Random Forest | 0.991 | 0.970 |
| PAM50 subtype | 50 PAM50 genes | Neural Network |  0.993 | 0.932 |

Full tables are in `results/03_tumor_normal/` and `results/04_PAM50/`
## Confusion Matricies
![Tumor vs normal confusion matrix](results/03_tumor_normal/Tumor_normal_CM.png)

![PAM50 confusion matrix](results/04_PAM50/PAM50_CM.png)

## Repository structure

```
├── scripts/
│   ├── 01_download_clean.R          # GDC download, sample selection, cleaning
│   ├── 02_exploratory_analysis.R    # correlations, co-expression modules, GO, PCA
│   ├── 03_tumor_normal_classifier.R # binary classifier
│   └── 04_pam50_classifier.R        # multiclass classifier
├── data/
│   ├── reference/pam50.rda          # PAM50 gene list 
│   ├── raw/                         # GDC downloads (not committed)
│   └── processed/                   # cleaned SummarizedExperiments (not committed)
├── results/                         # tables and plots from each script
│   ├── 02_eda/ 
│   ├── 03_tumor_normal/ 
│   ├── 04_PAM50/
├── run_all.R                        # runs the pipeline
└── renv.lock                        # package versions
```

## Reproducing the analysis

The first run downloads about 1,200 RNA-seq count files (several GB) from the GDC.


### Option 1: renv using local machine
**1. Clone the repository**
```bash
git clone https://github.com/alishaacosta/tcga-brca-classifier.git
cd tcga-brca-classifier
```

**2. Restore the environment**
```r
# in R, from the project folder
install.packages("renv")
renv::restore()
```
**3. Run the pipeline**
```r
source("run_all.R")
```

### Option 2: Docker 

Coming soon

## Methods

**Data.** TCGA-BRCA STAR gene counts and clinical data from the GDC via TCGAbiolinks. 
The GDC data release used is recorded in `data/raw/gdc_release.txt`.

- *Tumor vs normal:* 1212 total samples, 1100 tumor and 112 normal,  protein-coding genes only
- *PAM50:* all tumors with a published PAM50 subtype, excluding Normal-like samples, protein-coding genes only

**Normalization without leakage.** Low-count filtering, DESeq2 size factors and 
dispersion trend for the variance stabilizing transformation are all estimated on 
the training set and then applied to the test set

**Models.** Logistic/multinomial regression, Support Vector Machine(linear, polynomial, radial),
neural network and a random forest. Every model uses the same recipe
and is tuned using a 10-fold cross-validation with 5 repeats for tumor/normal and 5-fold cross-validation with 1 repeat
for PAM50. The models were compared using Bayesian analysis and Region of Practical Equivalence (ROPE) 
plots used to compare models using a 2% margin, showing no meaningful differences between most models. 
The best model was selected using ROC AUC only and was tested on the held out test set. 


