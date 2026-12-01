BM: only using the 10 circumferential measurements in the data (excluding age, weight, height)

R
run_data_v3_bm.R: mixture prior, Standard Bayes results
	output in bm.Rout, see FINALbm.Rout for prediction values
run_data_v3_bm_alt.R: better routines for random forest, ridge
	output in bm_alt.Rout, see FINALbm_alt.Rout for prediction values

LLR (which isn't LOESS)
loess_v3_bm.py
results shown in: 
loess_v3_final_bm1.csv (1 denotes all values used: sep=1, x[start:end:sep])

GMM
MATLAB output in:
gmm_output.txt (no results as optimum number of groups is 1, too much data)
