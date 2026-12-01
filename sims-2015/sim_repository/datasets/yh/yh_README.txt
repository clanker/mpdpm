This data set is structured by Froude number, column 2. 
Each of 22 hulls have the same Froude series of measurements.

R
run_data_v3_cs.R, .Rout, .Rdata: run file and results
(for help with .Rdata file, see CH analysis)
-Note: to implement MPDPM, I tuned the value of c, maximum number of clusters for mclust.
        To do this, I used 7-fold CV (just as GMM does) within hull replicates.
run_data_v3_yh2.R: tunes c up to 16, but this isn't enough for a few folds
run_data_v3_yh2b.R: sees if c up to 25 yields better CV error, if so, I use these results
		in tabulating the MPDPM error.
The "yh2_alt" .R and .Rout, and "yh_alt" Rdata files are better implementations of
    random forest, so use those results for RF.
	-- also includes more robust versions of knn and ridge, but do not
	   have different results.
  
LLR (which isn't LOESS)
.py runfile, .txt iPython console output file, .csv results
loess_v3_final_yh1.csv: a lot of results here, final results are the last 22 lines.

GMM
MATLAB code, console output, results
7-fold CV within the hull replicates (21 hulls remain after 1 removed for test set)
