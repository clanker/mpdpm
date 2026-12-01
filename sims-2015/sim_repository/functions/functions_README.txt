kmixfun_v34.R has many of the functions used
	run.mclust_old: former run.mclust_v2 for simulation study
	run.mclust_v2: for datasets_v3 analyses on real data sets
	run.mclust_v2B: for later simulations, a simpler version
		- this function is the difference between this file and _oldfile version
		- simpler implementation of clustering used for all real data sets except Yacht
	MPDPM: Mixture prior Bayes predictions
	DPMG: Standard Bayes implementation
	various other functions
	DO NOT USE:
	anything KMix (former method files)
	BMix (former standard Bayes, DPMG is a better, truer implementation)
	various Init files used to study how the MCMC initialized
kmixfun_v34_oldfile.R was used for most simulations except for those calling run.mclust_v2B (see above)
	
otherfun.R: I don't think any of these functions are used anymore.
	- I did use the random forest code for the final simulations for real data sets.
	- Old file from May 2015 is renamed otherfun_oldfile.R

directory "code" contains the C code files for the mpdpm.so and dpmg2.so functions.
	- I kept the directory name "code" as this is the way it appears in the 
	  analysis files.