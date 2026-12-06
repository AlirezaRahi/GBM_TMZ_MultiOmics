# scripts/18_final_paper_figures.py
import pandas as pd
import numpy as np
import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from sklearn.model_selection import train_test_split
from sklearn.metrics import roc_curve, auc
from sklearn.calibration import calibration_curve 
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import Pipeline
from sklearn.feature_selection import SelectKBest, f_classif
import warnings
warnings.filterwarnings('ignore')

OUT_DIR = r"C:\Alex\Projects\medai_env_py3.10\00-python_new_project\GBM_TMZ_MultiOmics\results"
FIG_DIR = r"C:\Alex\Projects\medai_env_py3.10\00-python_new_project\GBM_TMZ_MultiOmics\figures"
os.makedirs(FIG_DIR, exist_ok=True)

def prepare_data():
    clinical = pd.read_csv(os.path.join(OUT_DIR, "GSE104293_clinical.csv"), index_col=0)
    clinical['mgmt_binary'] = clinical['mgmt_status'].apply(lambda x: 1 if x == 'M' else 0)
    clinical['treatment_binary'] = clinical['treatment'].apply(lambda x: 1 if 'TMZ' in str(x).upper() else 0)
    clinical['age'] = pd.to_numeric(clinical['age'], errors='coerce')
    clinical['pfs'] = pd.to_numeric(clinical['pfs'], errors='coerce')
    
    median_pfs = clinical['pfs'].median()
    clinical['fast_progression'] = (clinical['pfs'] < median_pfs).astype(int)
    
    meth = pd.read_csv(os.path.join(OUT_DIR, "GSE104293_methylation_filtered_targets.csv"))
    meth = meth.set_index('ID_REF').T
    meth.columns = [col.replace('"', '').strip() for col in meth.columns]
    
    merged = clinical.join(meth, how='inner')
    return merged.dropna(subset=['age', 'pfs', 'fast_progression'])

def generate_paper_figures(df):
    y = df['fast_progression'].values
    clinical_cols = ['age', 'mgmt_binary', 'treatment_binary']
    meth_cols = [c for c in df.columns if c.startswith('cg')]
    
    X = df[clinical_cols + meth_cols].fillna(0).values
    
    X_train, X_test, y_train, y_test = train_test_split(X, y, test_size=0.25, random_state=42, stratify=y)
    
    pipe = Pipeline([
        ('scaler', StandardScaler()),
        ('selector', SelectKBest(f_classif, k=15)),
        ('clf', LogisticRegression(penalty='elasticnet', solver='saga', l1_ratio=0.5, C=0.5, max_iter=5000, random_state=42))
    ])
    pipe.fit(X_train, y_train)
    
    y_pred_proba = pipe.predict_proba(X_test)[:, 1]
    
   
    prob_true, prob_pred = calibration_curve(y_test, y_pred_proba, n_bins=5)
    plt.figure(figsize=(6, 5))
    plt.plot(prob_pred, prob_true, marker='o', label='Multi-Omics Model', color='crimson')
    plt.plot([0, 1], [0, 1], linestyle='--', color='gray', label='Perfectly Calibrated')
    plt.xlabel('Mean Predicted Probability')
    plt.ylabel('Fraction of Positives')
    plt.title('Calibration Curve')
    plt.legend()
    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "Calibration_Curve.png"), dpi=300)
    plt.close()
    print("✅ Calibration Curve saved.")

   
    thresholds = np.linspace(0.1, 0.9, 50)
    net_benefit_model = []
    net_benefit_all = []
    
    N = len(y_test)
    for thresh in thresholds:
        tp = np.sum((y_pred_proba >= thresh) & (y_test == 1))
        fp = np.sum((y_pred_proba >= thresh) & (y_test == 0))
        nb_model = (tp / N) - (fp / N) * (thresh / (1 - thresh))
        net_benefit_model.append(nb_model)
        
        prev = np.mean(y_test)
        nb_all = prev - (1 - prev) * (thresh / (1 - thresh))
        net_benefit_all.append(nb_all)

    plt.figure(figsize=(6, 5))
    plt.plot(thresholds, net_benefit_model, color='crimson', lw=2, label='Multi-Omics Model')
    plt.plot(thresholds, net_benefit_all, color='gray', linestyle='--', label='Treat All')
    plt.plot(thresholds, np.zeros_like(thresholds), color='black', linestyle=':', label='Treat None')
    plt.xlabel('Threshold Probability')
    plt.ylabel('Net Benefit')
    plt.title('Decision Curve Analysis (DCA)')
    plt.ylim(-0.1, 0.5)
    plt.legend()
    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "DCA_Curve.png"), dpi=300)
    plt.close()
    print("✅ DCA Curve saved.")

 
    selector = pipe.named_steps['selector']
    selected_features = np.array(clinical_cols + meth_cols)[selector.get_support()]
    coefficients = pipe.named_steps['clf'].coef_[0]
    
    indices = np.argsort(np.abs(coefficients))[::-1]
    top_features = selected_features[indices][:10]
    top_coeffs = coefficients[indices][:10]
    
    plt.figure(figsize=(8, 5))
    plt.barh(top_features[::-1], top_coeffs[::-1], color='teal')
    plt.xlabel('Logistic Regression Coefficient (Feature Importance)')
    plt.title('Top 10 Features Driving Model Prediction')
    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "Feature_Importance.png"), dpi=300)
    plt.close()
    print("✅ Feature Importance Plot saved.")

if __name__ == "__main__":
    df_merged = prepare_data()
    generate_paper_figures(df_merged)