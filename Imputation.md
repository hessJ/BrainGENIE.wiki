Example for how to run LR-PCA imputation with BrainGENIE:

```

source("~/Documents/BrainGENIE/braingenie_pca.R")

# --- Load blood transcriptome for new sample that you want to impute brain region transcriptome
new_dat = data.frame(fread("blood_transcriptome_data.txt"))

# --- BrainGENIE functions
load_counts(path_to_counts = "~/Downloads/GTEx_Analysis_2016-01-15_v7_RNASeQCv1.1.8_gene_reads.gct")


phenotypes = load_sample_factors(path_to_attributes = "~/Downloads/GTEx_v7_Annotations_SampleAttributesDS.txt",
                    path_to_phenotypes = "~/Downloads/GTEx_v7_phenotypes_deidentified.xlsx")


load_covariates(path_to_blood_covariates = "~/Downloads/GTEx_Analysis_v7_eQTL_covariates/brain/Brain_Amygdala.v7.covariates.txt", 
                path_to_brain_covariates = "~/Do Downloads/GTEx_Analysis_v7_eQTL_covariates/blood/Whole_Blood.v7.covariates.txt")

paired_donor_ids(phens = phenotypes)

gtf_table = load_gtf_file(path = "~/Documents/BrainGENIE/gtf/gencode.v19.annotation.gtf.gz", filter_type = "gene")

# Indices for brain regions (follows order of common_ids list)
# AMY = 1, ACC = 2, CAUD = 3, CH = 4, CB = 5, CTx = 6, FCx = 7, HIPP = 8, HYPO = 9, NAcc= 10, PT = 11, SN = 12
# --- Normalize read counts for paired blood and amygdala samples in GTEx
normalize_read_counts(brain_region_index = 1, 
                      min_counts = 5, 
                      min_samples = 10, 
                      phenotypes = phenotypes, 
                      counts = rnaseq.counts, 
                      gtf_table = gtf_table)

# --- PCA of normalized GTEx blood counts (feature reduction for LR model)
gtex_blood_pca = fit_pca(varExplained = 0.8, gene_list = colnames(new_dat)) # will automatically fit a PCA to the normalized blood counts

# --- Derive PCA scores in new samples following weights derived from GTEx
new_dat_blood_pca = predict_pca(dat = new_dat, model = gtex_blood_pca)

# --- Load summary stats for genes that were significantly imputed using LR-PCA based on 5-fold CV of GTEx:
cv_performance = load_cv_performance(path_to_cv_txt = "~/Documents/git_repo/BrainGENIE/trained_models/gtex_v7/pca/braigenie.pca.cv.performance.txt")

# --- Train imputation model using GTEx blood PCA as features
fitted_model = fit_gtex_weights(counts = rnaseq.counts, pca_model = gtex_blood_pca, cv_performance = cv_performance, index = 1,cor = 0.1, pval =  0.05)

# --- Use fitted weights from GTEx to impute amygdala expression from blood PCs in new samples
imputed = predict_brain_gxp(predicted_pca_in_new_samples = new_dat_blood_pca, gtex_model = fitted_model, scale = T)
```