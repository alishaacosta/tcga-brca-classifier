# run all 4 scripts

source("scripts/01_download_clean.R", echo = TRUE, local = new.env())
source("scripts/02_exploratory_analysis.R", echo = TRUE, local = new.env())
source("scripts/03_tumor_normal_classifier.R", echo = TRUE, local = new.env())
source("scripts/04_pam50_classifier.R", echo = TRUE, local = new.env())