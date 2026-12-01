R
run_data_v3_cc.R: too few latent components (ignore these results)
run_data_v3C_ccx.R: v3C, C as in 100, number of latent components
	run_data_v3C_cc.R: folds 1-17 (18 duplicated)
	run_data_v3C_cc2.R: folds 18-25	
The "alt" R, Rout, and Rdata files are better implementations of
    random forest, so use those results for RF.
	-- also includes more robust versions of knn and ridge, but do not
	   have different results.

LLR (which isn't LOESS)
loess_v3_cc_final.txt: shows code and results for
first pass, testing 3 bandwidth values (loess_v3_cc.py)
second pass, testing 2 smaller bandwidth values (loess_v3_cc2.py), to ensure a minimum CV SSE has been found

This is a challenging data set to find optimal bandwidth due to its size.
Used 50-fold CV to get optimal bandwidth using five carefully chosen values
    between .1 and .3.

results shown in: 
loess_v3_final_cc1.csv (1 denotes all values used: sep=1, x[start:end:sep])
loess_v3_cc_results.xlsx

GMM
MATLAB output in:
gmm_cc_results_1st.rtf: 35 was an insufficient number of mixtures components (ignore these results)
gmm_cc_results_2nd.rtf: more mixtures components (these are the results I report)
MATLAB code:
run_datasets_v3cc.m: used max of 35 components (ignore)
run_datasets_v3cc2.m: results I use, up to 100 components with early stopping rule
	v3cc2 (final version) implementation details:
	This file uses CV function getcv1err_v3.m, which only uses the cvid == 1 fold (so is not CV, 
	but instead a validation set). The cvid is assigned on lines 41-42:
        rng(seedno);  % reset RNG
        cvid = randsample(1:cvfolds,ntr,true);  % i-fold CV ids
	with cvfolds=4, meaning I use a 25% validation set for tuning the number of mixture components.
Results files:
res_gmm_cc.csv: insufficient number of components (ignore)
res_gmm_FINALcc.csv: final results file
