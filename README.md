# BMI Trajectories During Adolescence: Associations with Brain Maturation and DNA Methylation

[![Publication](https://img.shields.io/badge/Publication-2026-blue)](https://www.sciencedirect.com/science/article/pii/S2667174326001333)
![R](https://img.shields.io/badge/Language-R-276DC3?logo=r)
![MATLAB](https://img.shields.io/badge/Language-MATLAB-orange)
![Research](https://img.shields.io/badge/Research-Neuroimaging%20%26%20Epigenetics-teal)

This repository contains the analysis scripts accompanying our published study investigating the behavioural, neuroanatomical and epigenetic correlates of longitudinal body mass index (BMI) trajectories from adolescence to early adulthood.

**[Read the published article on ScienceDirect](https://www.sciencedirect.com/science/article/pii/S2667174326001333)**

## Study Overview

This study integrates longitudinal behavioural, structural neuroimaging and DNA methylation data to investigate the biological and behavioural characteristics associated with distinct BMI trajectories during adolescence.

Using data from the IMAGEN and STRATIFY cohorts, the study examines:

- Longitudinal BMI trajectories from adolescence to early adulthood.
- Associations between BMI trajectories and disordered eating behaviours.
- Longitudinal changes in grey matter volume, cortical thickness and sulcal depth.
- Epigenome-wide associations between BMI and peripheral DNA methylation.
- Functional annotation and chromatin-state enrichment of BMI-associated DNA methylation sites.
- Development and external validation of a BMI-related DNA methylation risk score (bmiMRS).

## Analytical Framework

```mermaid
flowchart TD
    A[IMAGEN longitudinal cohort] --> B[BMI trajectories]
    A --> C[DNA methylation]
    B --> D[Disordered eating behaviours]
    B --> E[Structural brain maturation]
    C --> F[Epigenome-wide association analysis]
    F --> G[Functional and chromatin-state enrichment]
    C --> H[LASSO-based methylation risk score]
    H --> I[External validation in STRATIFY]
    H --> J[Associations with brain and behavioural phenotypes]
```

## Repository Contents

### 1. BMI and Disordered Eating Behaviours

| Script | Description |
|---|---|
| [CDC_BMI_calculator.R](CDC_BMI_calculator.R) | Calculation of age- and sex-specific BMI measures using CDC growth references. |
| [Linear mixed models for DEBs.R](Linear%20mixed%20models%20for%20DEBs.R) | Longitudinal mixed-effects models examining disordered eating behaviours across BMI trajectory groups. |
| [plot_different_class.R](plot_different_class.R) | Visualisation of BMI trajectory groups and associated characteristics. |

### 2. Structural Neuroimaging

#### Longitudinal MRI Processing and Voxel-Based Morphometry

| Script | Description |
|---|---|
| [x_SPM_Pairwise_Longitudinal_Registration.m](x_SPM_Pairwise_Longitudinal_Registration.m) | Pairwise longitudinal registration of structural MRI scans. |
| [x_SPM_VBM_Step1.m](x_SPM_VBM_Step1.m) | Voxel-based morphometry processing: Step 1. |
| [x_SPM_VBM_Step2.m](x_SPM_VBM_Step2.m) | Voxel-based morphometry processing: Step 2. |
| [x_SPM_VBM_Step3.m](x_SPM_VBM_Step3.m) | Voxel-based morphometry processing: Step 3. |
| [x_SPM_VBM_Step4.m](x_SPM_VBM_Step4.m) | Voxel-based morphometry processing: Step 4. |
| [x_SPM_VBM_TIV.m](x_SPM_VBM_TIV.m) | Estimation of total intracranial volume (TIV). |

#### Regional Brain Morphology and Visualisation

| Script | Description |
|---|---|
| [analyse_CT.R](analyse_CT.R) | Longitudinal analysis of regional cortical thickness. |
| [analyse_SD.R](analyse_SD.R) | Longitudinal analysis of regional sulcal depth. |
| [plot_GMV_violins](plot_GMV_violins) | Visualisation of grey matter volume differences. |

### 3. Epigenome-Wide Association Analysis and Functional Annotation

| Script | Description |
|---|---|
| [try_ComBat.R](try_ComBat.R) | ComBat batch correction and EWAS sensitivity analysis. |
| [Chromatin state enrichment: Core 15-state model.R](Chromatin%20state%20enrichment%3A%20Core%2015-state%20model.R) | Chromatin-state enrichment analysis using the core 15-state chromatin model. |
| [Plot FUMA enrichment results.R](Plot%20FUMA%20enrichment%20results.R) | Visualisation of functional enrichment results obtained from FUMA. |

### 4. BMI-Related DNA Methylation Risk Score (bmiMRS)

| Script | Description |
|---|---|
| [MRS1_regress_out_covariates.R](MRS1_regress_out_covariates.R) | Covariate adjustment and phenotype residualisation. |
| [MRS2_lasso-MRS_main.R](MRS2_lasso-MRS_main.R) | Development of the BMI-related DNA methylation risk score using cross-validated LASSO regression. |
| [MRS3_STRATIFY_validation.R](MRS3_STRATIFY_validation.R) | External evaluation of the methylation risk score in the independent STRATIFY cohort. |
