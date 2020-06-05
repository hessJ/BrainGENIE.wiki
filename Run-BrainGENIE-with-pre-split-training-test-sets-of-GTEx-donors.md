```
source("braingenie_v8_cv_defined_train_test_splits.R")

# load pre-defined training/test splits
splits_for_model_training = readRDS("GTEx_v8_defined_split_train_test_sets.Rdata")
names(splits_for_model_training$training) # brain region identifiers

# -- set number of PCs to be included in the prediction models
comps = c(5,10,20,40); 

# -- loop over k-comps, train and evaluate models via cross-validation & via held-out test set
stats_comps = list();
for(n_comps in 1:length(comps)){
  
  final_perf_iter = list()
  for(x in 1:12){
    
    message("Working on brain region: ", names(splits_for_model_training$training)[[x]])
    
    # set global parameters for braingenie commands:
    set_brain_structure = names(splits_for_model_training$training)[[x]]
    set_n_folds = 5
    repeats = 3
    set_comps = comps[[n_comps]]
    
    # select training samples for specific brain region
    training_set = splits_for_model_training$training
    training_set = training_set[names(training_set) %in% set_brain_structure][[1]]
    
    
    # load expression data for paired blood-brain samples 
    expr_split_for_train_test(brain_structure = set_brain_structure, 
                              training_ids = training_set, 
                              test_set_ids = splits_for_model_training$testing)
    
    # train LM regression to predict brain-region-specific gene expression from PCs of peripheral blood-based gene expression 
    run_repeated_cv(nfolds = set_n_folds,
                    mode = "lm", 
                    n_repeats = repeats, 
                    use_n_comps = set_comps) # will generate a list object called 'save_performance_cv'
    
    # gather cross-validation performance over repeats
    calc_mean_cv_performance(nfolds = set_n_folds) # munges the cross-validation performance metrics (no effect if 'n_repeats' for run_repeated_cv is set to 1)
    
    # filter for genes that were reliably imputed via cross-validation (min. R^2 >= 0.01, FDRp < 0.05)
    filter_cv = which(sum_z_out$fdr < 0.05 & sum_z_out$out_sample_cv_cor >= 0.1)
    sum_z_out = sum_z_out[filter_cv, ]
    
    # Re-train LM regression on full GTEx training set (no cross-validation), then apply models to test set to evaluate generalizability
    apply_models_to_test_set(use_n_comps = set_comps, sig_gene_list = sum_z_out$gene)
    
    # remove genes whose predictions did not generalize with a minimum R^2 > 0.01
    filter_test = which(final_performance_stats$test_cor >= 0.1)
    
    # save performance metrics to data.frame
    final_performance_stats = final_performance_stats[filter_test, ]
    final_performance_stats$tissue = set_brain_structure
    final_perf_iter[[x]] = final_performance_stats # save each brain region summary stats to list object
  }
  ngenes = unlist(lapply(final_perf_iter, nrow))
  rsq = unlist(lapply(final_perf_iter, function(x) mean(x$test_cor^2)))
  df = data.frame(tissue = names(splits_for_model_training$training), ngenes, rsq)
  df$comps = comps[[n_comps]]
  stats_comps[[n_comps]] = df
}

```