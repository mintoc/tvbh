# tvbh
Code to accompany the paper

Minto, C., Bell, R.J., Silvar-Viladomiu, P., Batts, L., Marshall, R.C., Spencer, P.D., and Collie, J.S. (in press). Minding the p's and the q's: Time-varying parameters in the Beverton-Holt model. *Ecology*

"R" folder contains R and C++ code needed to run the analyses. 

Main files to run the analyses are:

+ **0_simulations_run.R** - runs the simulations
+ **1_simulations_analyze.R** - analyzes the simulations
+ **2_case_studies.R** - runs and analyzes the case studies

These files load or link to these files:

+ **utils.R** - code for: extended Kalman filter, smoother, R code to compile TMB models, deviance and DIC calculations for bssm, and obtain starting values for a fit.
+ **ppm_bssm.cpp** - C++ code for fitting time-varying parameter Beverton-Holt and Ricker models in the R package bssm.