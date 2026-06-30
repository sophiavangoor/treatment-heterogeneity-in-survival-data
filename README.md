# treatment-heterogeneity-in-survival-data
Using Hierarchical Lasso-reguralised Cox models **(HL-Cox)** and Causal Survival Forest **(CSF)** to estimate Conditional Average Treatment Effects **(CATEs)** in survival data.

### Reference
This repository accompanies the paper "Lasso-regularized Cox models versus causal survival forests for heterogeneous treatment effect estimation: a secondary analysis of the EE2012 trial" (under review). A full citation will be added upon publication.

### Data availability
We analyzed the Euro Ewing 2012 (EE2012) clinical trial. This data is not publicly available due to confidentiality and privacy restrictions. As an alternative, we provide a toy dataset so that the code is reproducible.

### How to run
Set your working directory to the repository root, then run `run_all.R` to reproduce the full pipeline on the toy data. The complete pipeline takes ~40 minutes.

## Description
* `./0 Data/`
  * `toy_data.Rdata` is a toy dataset to put through the pipeline.
  * `variable_legend.txt` shows the variables in the data and their clinical meaning.

* `./1 Pre-processing/`
  * `high_corr_pairs.R` *(Section 3.3)* searches for highly correlated variable
    pairs via Pearson (numeric-numeric), Eta-squared (numeric-categorical), or
    Cramér's V (categorical-categorical).

* `./2 HL-Cox/`
  * `1_impute_data.R` *(Section 2.3.1 | step 1)* imputes data 20-fold.
  * `2_hl_var_selection.R` *(Section 2.3 | step 2)* uses Hierarchical Lasso (HL) to select important variables.
  * `3_fit_cox.R` *(Section 2.3.1 | step 3)* fits a marginal structural Cox model
    with effect modification on each imputed dataset, adjusted for the HL-selected
    variables.
  * `4_cox_cates.R` *(Section 2.3.1 | step 4)* computes counterfactual survival curves, then CATEs and the ATE.
  * `5_bootstrap_ci.R` *(Section 2.3.1 | step 5)* computes bootstrap 95% Confidence Intervals (CIs) for the CATEs and ATE.

* `./3 CSF/`
  * `1_rsf_var_selection.R` *(Section 2.4.1 | step 2)* uses a Random Survival Forest (RSF) to select important variables.
  * `2_fit_csf.R` *(Section 2.4.1 | step 3+4+5)* builds a CSF with the RSF-selected
    variables to obtain Variable Importance (VI), CATEs and the ATE, and their 95\% CIs.

* `./4 Plotting/`
  * `kaplan_meier.R` *(Section 3.2 | Figure 2)* treatment-adjusted Kaplan-Meier curves with 95% CIs.
  * `cate_hist.R` *(Section 4 | Figures 3+4+7+8)* CATE distribution histograms.
  * `cox_trajectories.R` *(Section 4.1 | Figure 5)* Cox CATEs over horizon h.
  * `csf_trajectories.R` *(Section 4.2 | Figure 9)* CSF CATEs over horizon h.
  * `csf_vi.R` *(Section 4.2 | Figure 6)* CSF VI rankings at h = 1, 3, 5 years.

* `./5 Results/` gives results from running the code on the toy data (not the
    real results).
  
* `run_all.R` reproduces the full pipeline on the toy data.

## Software

Analyses were run in R 4.6.0 on macOS. The following R packages were used:
* `mice` 3.19.0
* `survival` 3.8-6
* `glmnet` 5.0
* `grf` 2.6.1
* `dplyr` 1.2.1
* `ggplot2` 4.0.3
* `ggsurvfit` 1.2.0
* `patchwork` 1.3.2

(Last update: 30 June 2026)