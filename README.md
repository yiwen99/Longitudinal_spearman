# Longitudinal_spearman
### Repository Overview
This repository contains R code for the manuscript "Regression-based Modeling of Spearman's Rho for Longitudinal Metabolomics and Mental Wellness in Breast Cancer Patients." This manuscript develops a regression framework for modeling Spearman's Rho in longitudinal settings. The proposed method enables modeling of time-varying correlations across multiple timepoints while adjusting for potential covariates, allowing inferences on temporal changes in the correlation structure and on the associations between explanatory variables and the correlation measure. 

### Repository Structure
There are two parts to this repository
1. simulations: \
   The simulations folder contains the code for the simulation study under settings: \
   (1) complete longitudinal data (3 timepoints) with no time trend  \
   (2) complete longitudinal complete data (3 timepoints) with linear time trend  \
   (3) longitudinal data with monotone missing pattern (3 timepoints) with no time trend (target observation rate 85% at t=2 and 75% at t=3) \

2. real_data:   
   The real_data folder contains the code for applying the regression-based Spearman's rho method on a dataset recording various metabolic measures and anxiety level throughout 4 timepoints.
