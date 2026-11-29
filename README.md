# BioH2-economic-sensitivity-analysis
Techno‑Economic Analysis of Biohydrogen Production with ANN‑based NPV Classification for Sensitivity Analysis


README — Technical & Methodological Notes for any reader:

This repository contains the full workflow for a techno‑economic analysis (TEA) and machine‑learning‑based interpretability pipeline applied to BioH₂ production via dark fermentation. The project integrates:

Latin Hypercube Sampling (LHS) for parameter generation

Artificial Neural Networks (ANNs) for NPV classification

Optuna for hyperparameter optimization

SHAP (SHapley Additive exPlanations) for model interpretability

A structured TEA framework implemented in Python

This section outlines critical considerations for anyone reviewing, using, or extending the codebase.

1. Parameter Sources — Important Disclaimer
Several parameters used in the TEA model (stream compositions, reaction conditions, utility temperatures, flow rates, etc.) are sourced directly from publicly available online literature, vendor datasheets, and published reports.

-These values were not calibrated against experimental data.

-They are used as‑is, without fitting or regression.

-This affects the absolute magnitude of NPV values, which may appear unrealistically low.

-Results indicate relative trends and should not be used for investment decisions.
-The purpose of the ANN is classification, not regression to real‑world economics.

 2. Data Generation & Scaling

-The TEA input parameters (npv_params) and binary outputs (npv_data) are generated using Latin Hypercube Sampling (LHS).

Important notes:

-All ANN models require consistent scaling using the same scaler objects (npv_X_scaler).

-These scalers must be loaded before running SHAP or any inference.

-Input arrays must preserve column order and shape.

3. SHAP Analysis — Usage Notes

The SHAP analysis function:

-scales input parameters

-splits data into train/test sets

-trains a fresh ANN model using best_params

-computes SHAP values using DeepExplainer

-generates a SHAP summary plot

Important care points:

-SHAP requires a background dataset (500 random samples from training data).

-DeepExplainer is sensitive to model architecture; ensure consistency with Optuna‑optimized parameters.

-The function does not return SHAP values; it only produces a plot.

4. Interpretation of Results
External reviewers should note:

-NPV classification is robust, with an accuracy F1 metric calculated at 95%, but depends on TEA assumptions.

-SHAP plots reveal relative feature importance, not absolute economic sensitivity.

-ANN outputs should be interpreted as classification probabilities, not economic predictions.

