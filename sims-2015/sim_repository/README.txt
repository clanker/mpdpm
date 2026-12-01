Running simulations for real data sets results for Paper 1.
Cory Lanker, 11-03-2015
Directory "sim_repository": contains duplicate files to show 
  1. how csv files were made
  2. code that ran prediction methods
  3. result files (see individual data set directories for more information, including README file)

GUIDE TO METHODS:
MPDPM: Mixture Prior for Dirichlet Process Model (using Gaussian Mixture)
DPMG: Dirichlet Process Mixture of Gaussians (or standard Bayesian implementation of GMMs)
GMM: Frequentist implementation of Gaussian Mixture Model
LLR: Local linear regression (This is not LOESS, even when it may be named as such.)
	-- This method uses a Gaussian kernel for smoothing, other kernels with interval support
	   do not work well on this high-dimensional data.
RF: Random forest
kNN: k-nearest neighbors
LM: ridge regression (globally linear model)

BRIEF GUIDE TO DATA SETS (see functions/csv_creation.R for elaborate descriptions):
Directories in "datasets" represent the real data sets from UCI/StatLib/other:
BM: Bodyfat Modified. 
	[THIS DATA SET HAS BEEN EXCLUDED FROM THE PAPER.]
		Using all 13 variables led to situation where global linearity 
		was superior to mixture model.
		This modified data set removes age, weight, height, leaving only the 10 circumferential measurement
		columns. Strangely all methods yield better predictions with the three columns removed
		excepting random forest that has RMSE of 5.04 with all columns.
		[CV SEARCH FOR c REQUIRED, THE OPTIMAL MAXIMUM NUMBER OF mclust CLUSTERS.]
CC: Combined Cycle data set.
CH: California Housing data set.
CS: Concrete Slag data set.
WQ: Wine Quality data set, Quality is removed because it is integer valued, and instead use all variables
	to predict alcohol content.
YH: Yacht Hydrodynamics data set. Hydrodynamic measurements of 22 hulls for a range of Froude numbers
	(14 measurements at Froude value .125 to .450 in .025 increments) when there is only one
	hull value for all 14 measurements (that must be jittered -- but these WERE NOT jittered though). 
	[CV SEARCH FOR c REQUIRED, THE OPTIMAL MAXIMUM NUMBER OF mclust CLUSTERS.]

1. Creation of data sets
See directory "functions" for:
"csv_creation.R": these are the commands that create the csv files in directory "csvfiles"
"creation_fxns.R": multivariate user functions called in csv_creation.R
In general, the data sets are either 10 or 25 folds of the data (22 folds for YH).
The folds are assigned sequentially (1 through 10 or 25, 1 through 10 or 25, etc.).
The training data are the 9/10 or 24/25 portions, standardized. 
	All training data columns have zero mean and s.d. 1.
The test data are standardized according to the mean, s.d. of the training data.
	The response column of test data is in raw units (not standardized).

2. Analysis files.
In their own data set directories. Method files in general:
The methods are run in R from a single file in this order, 
	see .R file for code and .Rout for output:
	1. mean value prediction (within-fold SST)
	2. RF, 1200-2000 trees, that are always enough, using default values for 
		splitting variables to try (p/3) and nodesize (5)
	3. LM-ridge, grid for lambda is 0 (LM), 4.5e-5 through 7.4 (~ constant), 122 points in total
	4. kNN
	5. LM glmnet (ignored, used lm.ridge instead)
	6. MPDPM
	7. DPMG
Other two methods:
	GMM. Run in MATLAB using the associated .m file.
		Note: For BM, the optimal number of components was 1, implying a global linear model,
		so this method was not run.
	LLR. Run in Python using the associated .py file.

3. Advanced analyses.
After initial analysis: 2 significant re-analyses:
(1) The mixture prior method was rerun with more latent components.
	- These files end in D5 (or D5A, D5B, ...).
	- The standard Bayes (DPMG) method is also rerun if it gave decent initial results.
		- For example, for CH, standard Bayes was already 16% larger RMSE, and was not rerun,
		  and for CC standard Bayes was 15% larger RMSE, also not rerun.
		- For WQ and CS, the D5 analyses included rerunning DPMG.
		- Not sure how to tune the kappa parameter that scales the covariance prior for DPMG.
	- For the BM data set:
		Given small data set, number of components tuning is done for mixture prior.
		And kappa tuning is done for DPMG.
		Kappa of between 1 and 2 appears best, and this agrees with what I noticed
		for the simulation study.
		Based on the BM results, I think that the Kappa=1 is a good choice for the data sets analysis.
(2) The random forest results rerun with tuning of splitting variables and minimum nodesize parameters.
	- These files end in altC5 (or such suffix)
	- Also reran kNN and Ridge Regression, but RMSE did not change.

Directory "functions" contains the R and C code used in the MPDPM and DPMG analysis.

