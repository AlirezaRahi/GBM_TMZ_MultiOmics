# Beyond MGMT Promoter Methylation: An Interpretable Multi-Omics Machine Learning Framework for Understanding Temozolomide Resistance in Glioblastoma

## Overview

This repository contains an integrative multi-omics computational framework designed to investigate the molecular mechanisms driving Temozolomide (TMZ) resistance in Glioblastoma (GBM).

The study addresses a critical clinical paradox: although **MGMT promoter methylation** is an established predictive biomarker for TMZ response, a significant subset of patients with methylated MGMT still experience rapid disease progression. This suggests that TMZ resistance may be driven by a complex molecular network involving mechanisms beyond a single gene.

To investigate this phenomenon, the proposed pipeline integrates clinical, epigenetic, and transcriptomic information with interpretable machine learning and explainable AI techniques.

The framework combines:

1. **Multi-Omics Data Integration:** Integration of clinical parameters (age and treatment), DNA methylation profiles, and DNA repair gene signatures, including Mismatch Repair (MMR), Base Excision Repair (BER), and DNA Damage Response (DDR).
2. **Interpretable Machine Learning:** Application of Elastic Net regularized logistic regression, designed for small-sample, high-dimensional datasets.
3. **Explainable AI (SHAP):** Identification and interpretation of molecular features associated with rapid disease progression, including candidate methylation probes such as `cg26374823` and `cg11126247`.
4. **Clinical Utility Assessment:** Evaluation of predictive performance, calibration, and potential clinical net benefit using Decision Curve Analysis (DCA).

---

## Who Should Use This Repository?

This repository is intended for:

- Bioinformatics researchers working in neuro-oncology and cancer epigenetics.
- Data scientists developing machine learning models for high-dimensional biological datasets.
- Researchers interested in Explainable AI (SHAP) and interpretable clinical prediction models.
- Cancer researchers investigating molecular biomarkers beyond conventional clinical predictors.
- Researchers studying DNA repair mechanisms and treatment resistance in glioblastoma.

---

## Key Features

- **Targeted Feature Engineering:** Extraction and filtering of 623 methylation probes associated with DNA damage response and epigenetic regulation pathways.
- **Regularized Machine Learning:** Implementation of Elastic Net (L1/L2) logistic regression.
- **Cross-Validation:** Stratified 5-fold cross-validation to evaluate model generalizability.
- **Explainable AI:** SHAP-based interpretation of feature contributions and identification of candidate molecular biomarkers.
- **Clinical Validation:** Evaluation using ROC curves, calibration curves, and Decision Curve Analysis.
- **Reproducible Pipeline:** End-to-end computational workflow, from GEO data processing to publication-ready visualizations.

---

## Performance Results

### Multi-Omics Prediction and Interpretability

The Elastic Net model, trained using the GSE104293 cohort, achieved a cross-validated Area Under the ROC Curve (AUC) of **0.621**.

SHAP-based interpretation identified several candidate methylation probes with potentially important contributions to model predictions, including `cg26374823`.

These findings suggest that epigenetic features beyond MGMT status may contribute to the prediction of rapid disease progression.

### Figure 1. SHAP Summary Plot

The SHAP summary plot illustrates the contribution and distribution of individual features in the model predictions.

![SHAP Summary Plot](figures/SHAP_Summary_Plot.png)

### Figure 2. Top 10 Features Driving Model Predictions

Feature importance based on logistic regression coefficients, highlighting the relative contributions of selected epigenetic and clinical variables.

![Feature Importance](figures/Feature_Importance.png)

### Figure 3. ROC Curve: Multi-Omics Model vs. Baseline

Comparison of the proposed multi-omics model with the MGMT-only clinical baseline.

![ROC Curve](figures/ROC_ElasticNet_Final.png)

### Figure 4. Clinical Utility Assessment

Decision Curve Analysis (DCA) and calibration assessment of the proposed predictive model.

**Left:** Decision Curve Analysis showing net benefit across different threshold probabilities.

**Right:** Calibration curve comparing predicted probabilities with observed outcomes.

![DCA Curve](figures/DCA_Curve.png)

![Calibration Curve](figures/Calibration_Curve.png)

---

## Quick Start

### Prerequisites

- Python 3.10 or higher
- 8 GB RAM minimum
- 16 GB RAM recommended for processing raw methylation datasets
- Internet connection for downloading GEO datasets

### 1. Clone the Repository

```bash
git clone https://github.com/AlirezaRahi/GBM_TMZ_MultiOmics.git
cd GBM_TMZ_MultiOmics
```

### 2. Create a Virtual Environment

**Windows:**

```bash
python -m venv venv
venv\Scripts\activate
```

**Linux / macOS:**

```bash
python -m venv venv
source venv/bin/activate
```

### 3. Install Dependencies

```bash
pip install -r requirements.txt
```

### Requirements

The main Python dependencies include:

```text
pandas>=1.5.0
numpy>=1.23.0
scikit-learn>=1.2.0
xgboost<2.0.0
shap>=0.41.0
matplotlib>=3.6.0
seaborn>=0.12.0
mygene>=3.2.2
```

---

## Dataset Setup

### GEO Data Preparation

Download the required datasets from the NCBI Gene Expression Omnibus (GEO) database and place them in the `data/` directory.

| Dataset | Description |
|---|---|
| GSE104293 | Primary clinical and methylation validation cohort |
| GSE143843 | GBM discovery cohort for epigenetic probes |
| GSE263890 | Transcriptomic data |
| GSE232173 | Transcriptomic data |

### Dataset Directory Structure

Organize the downloaded files as follows:

```text
data/
├── GSE104293_series_matrix.txt.gz
├── GSE104293_Matrix_signal_intensities_BADY.csv.gz
├── GSE143843-GPL13534_series_matrix.txt.gz
├── GSE143843_RAW.tar
├── GSE263890_gene_counts_raw.csv.gz
└── GSE232173_count_data_24_cells.txt.gz
```

**Note:** Dataset filenames should match the names expected by the corresponding preprocessing scripts.

---

## Usage Instructions

The computational workflow is organized into three main stages.

### Stage 1. Data Preprocessing and Feature Extraction

Run the following scripts sequentially to inspect the datasets, extract transcriptomic information, filter methylation probes, and retrieve clinical and survival variables.

```bash
python scripts/01_inspect_data.py
python scripts/03_extract_expression.py
python scripts/05_filter_methylation.py
python scripts/06_extract_survival_clinical.py
```

This stage includes:

- Initial dataset inspection.
- Ensembl ID to Gene Symbol mapping.
- Methylation probe filtering.
- Clinical and survival data extraction.
- Preparation of molecular features for downstream analysis.

### Stage 2. Multi-Omics Data Integration and SHAP Analysis

Execute the following scripts to extract methylation features from GSE104293, integrate the available variables, and train the interpretable multi-omics model.

```bash
python scripts/12_extract_gse104293_meth.py
python scripts/13_train_multiomics_shap.py
```

This stage generates SHAP values and evaluates the contribution of individual features to model predictions.

### Stage 3. Final Model Optimization and Figure Generation

Run the final Elastic Net optimization and visualization scripts.

```bash
python scripts/17_final_elastic_net.py
python scripts/18_final_paper_figures.py
```

The generated outputs include:

- ROC curves.
- Feature importance plots.
- SHAP visualizations.
- Decision Curve Analysis.
- Calibration curves.

---

## Model Architecture

### Elastic Net Logistic Regression

The final predictive model uses Elastic Net regularized logistic regression.

**Input Features**

- Clinical variables: Age, MGMT status, and treatment information.
- Selected methylation features: Top 15 methylation probes.

**Preprocessing**

StandardScaler is applied to normalize numerical input features.

**Feature Selection**

SelectKBest using the ANOVA F-value is employed to select the top 15 features.

**Classifier**

Elastic Net Logistic Regression with the following hyperparameters:

```python
l1_ratio = 0.5
C = 0.5
```

**Validation Strategy**

Stratified 5-fold cross-validation is used to evaluate model performance and reduce the risk of overfitting.

---

## Citation

If you use this repository in your research, please cite the following work:

**Title:** Beyond MGMT Promoter Methylation: An Interpretable Multi-Omics Machine Learning Framework for Understanding Temozolomide Resistance in Glioblastoma

**Authors:** Alireza Rahi

**DOI:** https://doi.org/10.21203/rs.3.rs-12006401/v1

**Publication Status:** Under Review / To be updated.

---

## Publication Information

| Field | Information |
|---|---|
| Research Title | Beyond MGMT Promoter Methylation: An Interpretable Multi-Omics Machine Learning Framework for Understanding Temozolomide Resistance in Glioblastoma |
| Journal | Under Review / To be updated |
| DOI | To be updated |
| GitHub Release | v1.0.0 |
| Version | 1.0.0 |

---

## License

This repository is licensed under the **Creative Commons Attribution-NonCommercial-NoDerivatives 4.0 International License (CC BY-NC-ND 4.0)**.

Commercial use, redistribution, or derivative works are subject to the terms of this license.

For commercial licensing or research collaboration inquiries, please contact the author directly.

---

## Frequently Asked Questions (FAQ)

### Q1. Why was Elastic Net selected instead of XGBoost?

Clinical datasets with relatively small sample sizes and high-dimensional feature spaces are particularly vulnerable to overfitting.

In this study, the dataset contains approximately 132 samples and 623 candidate methylation probes.

Elastic Net combines L1 and L2 regularization, providing a mechanism for feature selection and controlling model complexity. It also offers interpretable coefficients, making it suitable for exploratory analysis in small-sample biomedical datasets.

### Q2. Why is the AUC approximately 0.62?

The cross-validated AUC of 0.621 indicates modest predictive discrimination.

Glioblastoma is a biologically heterogeneous disease, and treatment resistance is influenced by multiple molecular and clinical mechanisms.

The observed performance highlights the difficulty of predicting rapid disease progression using a relatively small cohort. However, an AUC of 0.62 does not by itself establish generalizability or clinical validity. Independent external validation is required.

### Q3. What is the main finding of this study?

SHAP analysis identified candidate methylation probes, including `cg26374823`, that contributed to model predictions beyond conventional MGMT status.

These findings support further investigation of epigenetic features and DNA repair-related pathways as potential contributors to TMZ resistance.

Importantly, feature importance in a predictive model does not establish a causal biological mechanism or prove that a candidate biomarker is clinically superior to MGMT.

### Q4. How can SHAP/XGBoost compatibility errors be resolved?

If you encounter compatibility issues, particularly errors involving SHAP and XGBoost, verify that the installed versions are compatible.

For environments requiring an XGBoost version below 2.0.0, use:

```bash
pip install "xgboost<2.0.0"
```

---

## Troubleshooting

### Issue 1. Python crashes when reading the 2 GB methylation file.

**Solution:**

The raw GSE143843 methylation beta-value file can require substantial memory.

The script `05_filter_methylation.py` processes the file in chunks using:

```python
chunksize = 50000
```

This reduces memory consumption during methylation probe filtering.

At least 8 GB of RAM is recommended, with 16 GB preferred.

### Issue 2. ImportError: cannot import name 'interp' from 'scipy'

**Solution:**

Newer versions of SciPy no longer expose the deprecated `interp` function.

Use NumPy interpolation instead:

```python
np.interp()
```

This approach is compatible with current NumPy versions.

---

## Contact

**Alireza Rahi**

- Email: alireza.rahi@outlook.com
- LinkedIn: [Alireza Rahi](https://www.linkedin.com/in/alireza-rahi-6938b4154/)
- GitHub: [AlirezaRahi](https://github.com/AlirezaRahi)
- Google Scholar: [Alireza Rahi](https://scholar.google.com/citations?user=I2ASqS0AAAAJ)

---

## Disclaimer

This repository is intended for research and educational purposes only.

The computational models and predictive outputs presented here are not intended to replace professional medical judgment, clinical assessment, or established treatment guidelines.

Clinical decisions should not be made solely on the basis of this software without independent validation and assessment by qualified healthcare professionals.

---

**Last Updated:** December 2026

**Version:** 1.0.0
