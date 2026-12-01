R
run_data_v3_wq.R, .Rout, .Rdata: run file and results
.Rdata file has seven columns: truth, RF, LM-ridge, kNN, LM-glmnet, MPDPM, DPMG
(Even though R file regenerates the data sets itself, I've confirmed the produced
  train and test data frames are the same as those in the csvfiles directory
  used by the LLR and GMM methods.)
The "alt" R, Rout, and Rdata files are better implementations of
    random forest, so use those results for RF.
	-- also includes more robust versions of knn and ridge, but do not
	   have different results.
  
LLR (which isn't LOESS)
.py runfile, .txt iPython console output file, .csv results

GMM
MATLAB code, console output, results
