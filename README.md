# tvbh
Code to accompany the paper

Minto, C., Bell, R.J., Silvar-Viladomiu, P., Batts, L., Marshall, R.C., Spencer, P.D., and Collie, J.S. (in press). Minding the p's and the q's: Time-varying parameters in the Beverton-Holt model. *Ecology*

"R" folder contains R and C++ code needed to run the analyses. 

Main files to run the analyses are:

+ **0_simulations_run.R** - R code to run the simulations.
+ **1_simulations_analyze.R** - R code to analyze the simulations.
+ **2_case_studies.R** - R code to run and analyze the case studies.

These files load or link to these files:

+ **utils.R** - R code to: implement extended Kalman filter, smoother, compile TMB models, calculate deviance and DIC for bssm, and obtain starting values for a fit. This file compiles the following C++ code
  - **bh_static.cpp** TMB static parameter Beverton-Holt model.
  - **tvbh_qvary.cpp** TMB q-varying Beverton-Holt model.
  - **tvbh_pvary.cpp** TMB p-varying Beverton-Holt model.
  - **ricker_static.cpp** TMB static parameter Ricker model.
  - **tvricker_qvary.cpp** TMB q-varying Ricker model.
  - **tvricker_pvary.cpp** TMB p-varying Ricker model.
  - **ppm_bssm.cpp** - C++ code for fitting time-varying parameter Beverton-Holt and Ricker models in the R package bssm.

Data files:

+ **case_studies_data.csv** spawning stock biomass and recruitment data for 150 populations from which the six case studies are taken. Has the following columns

| Column name | Data type | Description | Interpretation |
| --- | --- | --- | --- |
| ID | Categorical| Population ID | Shortened label for population|
| ComName | Categorical | Common name in English| |
| Year | Numeric | Cohort year | Year the recruits were spawned|
| SSB | Numeric | Spawning stock biomass| Biomass of spawning adults in units of tonnes or thosands of tonnes|
| Recruits | Numeric | Number of young fish| Number of young fish typically in thousands|
| Region | Categorical|  Geographic region| Geographic region assigned in original papers|
