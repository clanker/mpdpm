README: R.
See v3_plots_v2.R for explanation on meaning of results files.
	- saved results in v3results.Rdata, see variables 'p8' and 'p16'

Important:
Though all files call mclust function run.mclust_v2, this function is now 
	run.mclust_old in the file kmixfun_v37.R.
	run.mclust_v2 was since modified for the real data sets analysis
		in datasets_v3

Generation files:
testgen_v3.R: creates tc_v3 data sets (train, test) for cases 1:2, 5:10
	as cases 3 & 4 were draws from Gamma(2,1)
testgen_v3B.R: creates tc_v3 data sets (train, test) for cases 3 & 4 
	with correct M.V.t dsn, draws from Gamma(4,4)

run_knnstats_v3.R: new KNN function (at beginning of file), don't remember why
	this rerun was necessary, I think this version searches a wider range of k values 
	and have more confidence in the results
	- associated .Rout file, results in results_knnv3.csv
	
Versions:
	v34 (May 25), first version, thus kmixfun_v34.R contains code for all versions.
		- dim=8, case 1:2, 5:10, no DPMG (no 3:4 as the gamma draw was not correct,
			and it's not a M.V.t dsn)
		- method parameters: (for mclust) cmax=30, sampsize=2000;
			(for MPDPM, odd cases) Burn=5000, Thin=10, M=40, J=1000;
			(for MPDPM, even cases) Burn=2500, Thin=5, M=40, J=1000
	v34B (May 31), dim=8, has correct M.V.t dsn for cases 3:4, no DPMG
	v38C (May 31), dim=8, all seeds, DPMG results
	
	due to computation, broke dim=16 into two files:
	v35 (May 25), dim=16, case 1:2, 5:6, no DPMG (but no 3:4 as not M.V.t)
	v36 (May 25), dim=16, case 7:10 (fixed M.V.t), no DPMG
	v35B (May 31), dim=16, case 3:4 has corrected M.V.t dsn, no DPMG
	v39C (May 31), dim=16, all seeds DPMG results
	
	v37 (May 26): an attempt at a new regeneration method, but did not work
	    and all work is superceded by the May 31 v34B/v35B/v38C/v39C collection
		with corrected M.V.t test sets for cases 3 & 4
		Data generation function datagen_v3() is used instead.
		
	run_mpdpm_v34BM.R (July 23): runs on ISU cluster, dim-8 seeds 1-12, dim-16 seeds 1-8
		- This is an extension of the MCMC on all cases for some of the seeds
		  to see if running the chain longer improves results.
		- Same test cases as the v34/35/36/38/39 above
		- associated .Rout and .csv files
	
	The corrected M.V.t files in tc_v3 (8_3, 8_4, 16_3, 16_4) were created the morning
		of May 31. The old files had directory names suffixed with _old.

results_v34.csv: dim=8, all cases, no DPMG (but cases 3 & 4 are replaced by v34B)
results_v34B.csv: dim=8, cases 3:4, no DPMG
results_v35.csv: dim=16, cases 1,2,5,6, no DPMG
results_v36.csv: dim=16, cases 7:10 (ignore cases 3,4 that are superceded with v35B.csv), no DPMG
	- also includes the cases 1:2, seeds 1:10 from run_mpdpm_v37.R (don't know why,
	  the v37 program uses datagen_v37 for data generation), ignore these embedded case 1,2 results
results_v35B.csv: replaces cases 3,4 results for dim=16, no DPMG
results_v38C.csv: DPMG results for dim=8, all cases, all seeds
results_v39C.csv: DPMG results for dim=16, all cases, all seeds
results_v34BM.csv: results from run_mpdpm_v34BM.R (July 23) as explained above.


README: GMM.
For d=16, results resfinal16B.csv and resfinal16C.csv replace 
	the bad case=4 results in resfinal16.csv (for seeds 1-8).
For d=8, similarly results resfinal8B and 8C replace bad case=4 results
	for seeds 1-16.
See v3matlab_output_150612.txt for MATLAB console output.
Notekeeping: Time stamps for files are six months after listed, in order to get around potential
	license issues on my '08 MacBook.

README for LLR analysis for Simulation Study
loess_ana.R, loess_ana2.R:
	I did not look at the residuals for the predicted values in the MPDPM, RF, kNN, etc.
	So I use the Gaussian kernel LLR, save predicted values, and look at residuals.
	In general, the residuals look fine and results are not dominated by a few points.

I believe ana2.R is the final version. Some invalid lines must be removed from the d8, err8 files,
		and once this is done, you have loess1a_d8copy.csv.
		See these lines at start of loess_ana2.R:
			ref <- read.csv('loess1a2_d8.csv', header=F)
			dat <- read.csv('loess1a2_err8.csv', header=F)
			# must remove lines of these files
			ref <- ref[-1,]
			dat <- dat[-1,]
			ref <- ref[-(122:213),]
			dat <- dat[-(122:213),]
			
loess1a2.py uses loess1a.py optimal bandwidth results.

loess1b.py is for dim=16.

The directory "tc attempt" implements tricube kernel, which does not work well for high-dim data.
The limited support causes problems on the test set (I could have just used the overall mean, but
	did not do this.)


