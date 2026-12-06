# scripts/17_final_elastic_net.py
import pandas as pd
import numpy as np
import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import roc_curve, auc
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import Pipeline
from sklearn.feature_selection import SelectKBest, f_classif
import warnings
warnings.filterwarnings('ignore')

OUT_DIR = r"C:\Alex\Projects\medai_env_py3.10\00-python_new_project\GBM_TMZ_MultiOmics\results"
FIG_DIR = r"C:\Alex\Projects\medai_env_py3.10\00-python_new_project\GBM_TMZ_MultiOmics\figures"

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
    meth.index.name = 'Sample_ID'
    meth.columns = [col.replace('"', '').strip() for col in meth.columns]
    
    merged = clinical.join(meth, how='inner')
    return merged.dropna(subset=['age', 'pfs', 'fast_progression'])

def run_final_model(df):
    y = df['fast_progression'].values
    clinical_cols = ['age', 'mgmt_binary', 'treatment_binary']
    meth_cols = [c for c in df.columns if c.startswith('cg')]
    
    X_baseline = df[clinical_cols].values
    X_multiomics = df[clinical_cols + meth_cols].fillna(0).values
    
    cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    mean_fpr = np.linspace(0, 1, 100)
    
    tprs_b, aucs_b = [], []
    tprs_m, aucs_m = [], []
    
    print("Training Final Elastic Net Models (Optimal for small n, large p)...")
    
    for train_idx, test_idx in cv.split(X_multiomics, y):
        # Baseline Model
        pipe_b = Pipeline([
            ('scaler', StandardScaler()),
            ('clf', LogisticRegression(penalty='l2', C=0.1, max_iter=2000, random_state=42))
        ])
        pipe_b.fit(X_baseline[train_idx], y[train_idx])
        y_pred_b = pipe_b.predict_proba(X_baseline[test_idx])[:, 1]
        
        fpr_b, tpr_b, _ = roc_curve(y[test_idx], y_pred_b)
        tprs_b.append(np.interp(mean_fpr, fpr_b, tpr_b))
        tprs_b[-1][0] = 0.0
        aucs_b.append(auc(fpr_b, tpr_b))
        
        # Elastic Net Multi-Omics Model
        pipe_m = Pipeline([
            ('scaler', StandardScaler()),
            ('selector', SelectKBest(f_classif, k=20)), # انتخاب ۲۰ پروب
            ('clf', LogisticRegression(
                penalty='elasticnet', 
                solver='saga', 
                l1_ratio=0.5, 
                C=0.1,        
                max_iter=5000, 
                random_state=42
            ))
        ])
        pipe_m.fit(X_multiomics[train_idx], y[train_idx])
        y_pred_m = pipe_m.predict_proba(X_multiomics[test_idx])[:, 1]
        
        fpr_m, tpr_m, _ = roc_curve(y[test_idx], y_pred_m)
        tprs_m.append(np.interp(mean_fpr, fpr_m, tpr_m))
        tprs_m[-1][0] = 0.0
        aucs_m.append(auc(fpr_m, tpr_m))
        
    mean_auc_b = auc(mean_fpr, np.mean(tprs_b, axis=0))
    mean_auc_m = auc(mean_fpr, np.mean(tprs_m, axis=0))

    print("\n" + "="*40)
    print(f"Baseline AUC:    {mean_auc_b:.3f} (+/- {np.std(aucs_b):.3f})")
    print(f"Elastic Net Multi-Omics AUC: {mean_auc_m:.3f} (+/- {np.std(aucs_m):.3f})")
    print("="*40 + "\n")

    plt.figure(figsize=(8, 6))
    plt.plot(mean_fpr, np.mean(tprs_b, axis=0), color='gray', lw=2, linestyle='--', label=f'Baseline AUC = {mean_auc_b:.3f}')
    plt.plot(mean_fpr, np.mean(tprs_m, axis=0), color='crimson', lw=2, label=f'Elastic Net Multi-Omics AUC = {mean_auc_m:.3f}')
    plt.plot([0, 1], [0, 1], color='navy', lw=1, linestyle=':')
    plt.xlim([0.0, 1.0])
    plt.ylim([0.0, 1.05])
    plt.xlabel('False Positive Rate', fontsize=12)
    plt.ylabel('True Positive Rate', fontsize=12)
    plt.title('Elastic Net Model: Beyond MGMT', fontsize=14)
    plt.legend(loc="lower right")
    plt.tight_layout()
    
    fig_path = os.path.join(FIG_DIR, "ROC_ElasticNet_Final.png")
    plt.savefig(fig_path, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"✅ Plot saved to {fig_path}")

if __name__ == "__main__":
    df_merged = prepare_data()
    run_final_model(df_merged)