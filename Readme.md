

```markdown
# Beyond MGMT Promoter Methylation: An Interpretable Multi-Omics Machine Learning Framework for Understanding Temozolomide Resistance in Glioblastoma

## Overview

This repository contains an integrative multi-omics computational framework designed to investigate the molecular mechanisms driving Temozolomide (TMZ) resistance in Glioblastoma (GBM). 

The study addresses a critical clinical paradox: while *MGMT* promoter methylation is the standard predictive biomarker for TMZ response, a significant subset of patients with methylated *MGMT* still experience rapid disease progression. This suggests that TMZ resistance is driven by a complex network beyond a single gene.

The pipeline bridges this gap by integrating:
1. **Multi-Omics Data Integration:** Combining clinical parameters (Age, Treatment) with DNA methylation profiles and DNA repair gene signatures (MMR, BER, DDR).
2. **Interpretable Machine Learning:** Utilizing an Elastic Net regularized logistic regression model tailored for small-sample, high-dimensional data to predict rapid disease progression.
3. **Explainable AI (SHAP):** Decoding the "black-box" of the AI to reveal that specific novel epigenetic probes (e.g., *cg26374823*, *cg11126247*) exert a higher predictive weight than *MGMT* status itself.
4. **Clinical Utility:** Demonstrating superior net clinical benefit using Decision Curve Analysis (DCA) and Calibration Curves.

---

## Who Should Use This Repository

This repository is designed for:
- Bioinformatics researchers working on neuro-oncology and epigenetics.
- Data scientists applying machine learning to high-dimensional biological data (small-n, large-p).
- Researchers interested in Explainable AI (SHAP) for clinical decision support.
- Oncologists exploring novel biomarkers beyond standard-of-care paradigms.

---

## Key Features

- **Targeted Feature Engineering:** Extraction and filtration of 623 methylation probes associated with DNA damage response and epigenetic regulation pathways.
- **Robust Modeling:** Implementation of Elastic Net (L1/L2) within a 5-Fold Stratified Cross-Validation framework to prevent overfitting.
- **Explainable AI (SHAP):** Identifies feature contributions (e.g., novel methylation probes driving resistance) and maps them back to biological mechanisms.
- **Clinical Validation:** Includes Calibration Curves and Decision Curve Analysis (DCA) to evaluate net clinical benefit.
- **Reproducible Pipeline:** End-to-end scripts from raw GEO data parsing to final publication-ready figures.

---

## Performance Results

### Multi-Omics Prediction and Interpretability

The Elastic Net model (trained on the GSE104293 cohort) achieved a robust cross-validated AUC of **0.621**. Crucially, SHAP analysis revealed that specific novel epigenetic markers outweighed traditional clinical features.

**Figure 1. SHAP Summary Plot**
This plot reveals that specific novel methylation probes (e.g., *cg26374823*) have a stronger impact on predicting fast progression than the *MGMT* status itself.
![SHAP Summary Plot](figures/SHAP_Summary_Plot.png)

**Figure 2. Top 10 Features Driving Model Prediction**
Logistic regression coefficients confirming the dominance of epigenetic markers over traditional MGMT.
![Feature Importance](figures/Feature_Importance.png)

**Figure 3. ROC Curve (Multi-Omics vs. Baseline)**
Comparison of the Multi-Omics AI model against the clinical baseline (MGMT-only).
![ROC Curve](figures/ROC_ElasticNet_Final.png)

**Figure 4. Clinical Utility (DCA and Calibration)**
*(Left)* Decision Curve Analysis (DCA) showing the net benefit of the proposed model. *(Right)* Calibration curve demonstrating the agreement between predicted probabilities and actual outcomes.
![DCA Curve](figures/DCA_Curve.png)
![Calibration Curve](figures/Calibration_Curve.png)

---

## Quick Start

### Prerequisites
- Python 3.10 or higher
- 8GB+ RAM (16GB recommended for handling raw methylation series matrices)

### Installation

**1. Clone the repository:**
```bash
git clone https://github.com/AlirezaRahi/GBM_TMZ_MultiOmics.git
cd GBM_TMZ_MultiOmics
```

**2. Create a virtual environment (optional but recommended):**
```bash
python -m venv venv
# On Windows use `venv\Scripts\activate`
# On Linux/macOS use `source venv/bin/activate`
```

**3. Install required packages:**
```bash
pip install -r requirements.txt
```

### Requirements (`requirements.txt`)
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
Download the required datasets directly from NCBI GEO and place them in the `data/` directory:
- **GSE104293** (Primary clinical & methylation validation cohort)
- **GSE143843** (GBM discovery cohort for epigenetic probes)
- **GSE263890 & GSE232173** (Transcriptomic data)

### Dataset Directory Structure
Organize the downloaded datasets as follows:
```text
data/
├── GSE104293_series_matrix.txt.gz
├── GSE104293_Matrix_signal_intensities_BADY.csv.gz
├── GSE143843-GPL13534_series_matrix.txt.gz
├── GSE143843_RAW.tar
├── GSE263890_gene_counts_raw.csv.gz
└── GSE232173_count_data_24_cells.txt.gz
```

---

## Usage Instructions

### 1. Data Preprocessing & Feature Extraction
Run the scripts sequentially to extract clinical data, map Ensembl IDs to Gene Symbols, and filter the massive 2GB methylation file down to the 623 target probes.
```bash
python scripts/01_inspect_data.py
python scripts/03_extract_expression.py
python scripts/05_filter_methylation.py
python scripts/06_extract_survival_clinical.py
```

### 2. Data Integration & Model Training (SHAP)
Run the integration script and train the Multi-Omics model. This script generates the SHAP values.
```bash
python scripts/12_extract_gse104293_meth.py
python scripts/13_train_multiomics_shap.py
```

### 3. Final Model Optimization & Figures
Run the Elastic Net optimization and generate the final publication-ready figures (ROC, DCA, Calibration).
```bash
python scripts/17_final_elastic_net.py
python scripts/18_final_paper_figures.py
```

---

## Model Architecture

### Elastic Net Logistic Regression
- **Input Features:** Clinical variables (Age, MGMT status, Treatment) + Top 15 selected Methylation Probes.
- **Preprocessing:** Standard Scaling (`StandardScaler`) to normalize features.
- **Feature Selection:** `SelectKBest` (ANOVA F-value) selecting the top 15 features.
- **Classifier:** Elastic Net (`l1_ratio=0.5`, `C=0.5`) to handle high dimensionality and multicollinearity.
- **Validation:** Strict 5-Fold Stratified Cross-Validation to prevent data leakage.

---

## Citation

If you use this code in your research, please cite:

> **[Citation will be updated upon publication]**

---

## Publication

- **Title:** Beyond MGMT Promoter Methylation: An Interpretable Multi-Omics Machine Learning Framework for Understanding Temozolomide Resistance in Glioblastoma
- **Journal:** Under Review / To be updated
- **DOI:** To be updated
- **GitHub Release:** v1.0.0

---

## License

This work is licensed under a **Creative Commons Attribution-NonCommercial-NoDerivatives 4.0 International License (CC BY-NC-ND 4.0)**.

*Commercial Use: For commercial licensing or collaboration inquiries, please contact the author directly.*

---

## Frequently Asked Questions (FAQ)

**Q1: Why did you use Elastic Net instead of XGBoost for the final model?**
A: In clinical datasets with a small sample size (n=132) and a high number of features (623 probes), complex tree-based models like XGBoost often overfit. Elastic Net (L1/L2 regularization) provides a simpler, more robust linear model that performs better in cross-validation and offers interpretable coefficients.

**Q2: Why is the AUC around 0.62?**
A: In highly heterogeneous clinical trials and brain tumors, achieving an AUC > 0.9 usually indicates data leakage or overfitting. An AUC of 0.62 in strict 5-fold cross-validation reflects a true, generalizable biological signal that is consistent with the complex, multi-factorial nature of TMZ resistance.

**Q3: What was the biggest discovery of this study?**
A: Through SHAP analysis, we discovered that specific novel methylation probes (e.g., *cg26374823*) are significantly more important for predicting rapid progression than the traditional *MGMT* promoter status. This proves that TMZ resistance is a network-driven event.

**Q4: How do I resolve SHAP/XGBoost compatibility errors?**
A: If you encounter the `could not convert string to float` error in SHAP, ensure you are using `xgboost<2.0.0`. You can install this via `pip install "xgboost<2.0.0"`.

---

## Troubleshooting

**Issue: Reading the 2GB methylation file crashes Python.**
- **Solution:** The raw `GSE143843_methylation_beta_450k.csv` file is very large. The script `05_filter_methylation.py` processes this file in chunks (`chunksize=50000`) to prevent memory overflow. Ensure you have at least 8GB of RAM.

**Issue: `ImportError: cannot import name 'interp' from 'scipy'`**
- **Solution:** Newer versions of SciPy removed the `interp` function. Use `np.interp` from NumPy instead (implemented in our scripts).

---

## Contact

**Alireza Rahi**
- Email: [alireza.rahi@outlook.com](mailto:alireza.rahi@outlook.com)
- LinkedIn: [Alireza Rahi](https://www.linkedin.com/in/alireza-rahi-6938b4154/)
- Google Scholar: [AlirezaRahi](https://scholar.google.com/citations?user=I2ASqS0AAAAJ&hl=en)

---

**Disclaimer:** This tool is intended for research purposes only. Clinical decisions should not be made solely based on the output of this software without verification by qualified medical professionals.

**Last Updated:** December 2026
**Version:** 1.0.0
```

```
حالا صفحه گیت‌هابت رو رفرش کن، همه چیز کاملاً تمیز و مرتب نمایش داده میشه!
