# scripts/13_train_multiomics_shap.py
import pandas as pd
import numpy as np
import os
import shap
import matplotlib.pyplot as plt
from sklearn.model_selection import train_test_split
from sklearn.metrics import roc_auc_score
from xgboost import XGBClassifier
from sklearn.feature_selection import SelectKBest, f_classif
import warnings
warnings.filterwarnings('ignore')

OUT_DIR = r"C:\Alex\Projects\medai_env_py3.10\00-python_new_project\GBM_TMZ_MultiOmics\results"
FIG_DIR = r"C:\Alex\Projects\medai_env_py3.10\00-python_new_project\GBM_TMZ_MultiOmics\figures"
os.makedirs(FIG_DIR, exist_ok=True)

def prepare_multiomics_data():
    print("Merging Clinical and Methylation data...")
    clinical = pd.read_csv(os.path.join(OUT_DIR, "GSE104293_clinical.csv"), index_col=0)
    
    clinical['pfs_event'] = clinical['pfsstatus'].apply(lambda x: 1 if 'PFS event' in str(x) and 'No' not in str(x) else 0)
    clinical['mgmt_binary'] = clinical['mgmt_status'].apply(lambda x: 1 if x == 'M' else 0)
    clinical['treatment_binary'] = clinical['treatment'].apply(lambda x: 1 if 'TMZ' in str(x).upper() else 0)
    clinical['gender_binary'] = clinical['gender'].map({'Male': 1, 'Female': 0})
    clinical['age'] = pd.to_numeric(clinical['age'], errors='coerce')
    
    meth = pd.read_csv(os.path.join(OUT_DIR, "GSE104293_methylation_filtered_targets.csv"))
    meth = meth.set_index('ID_REF').T
    meth.index.name = 'Sample_ID'
    meth.columns = [col.replace('"', '').strip() for col in meth.columns]
    
    merged = clinical.join(meth, how='inner')
    merged = merged.dropna(subset=['age', 'pfs_event'])
    return merged

def train_and_explain_multiomics(df):
    cols_to_drop = ['patient', 'batch', 'disease.state', 'mgmt_status', 'mgmt_score', 
                    'molecular_subtype', 'tissue_type', 'pfs', 'pfsstatus', 
                    'treatment', 'gender', 'pfs_event']
    
    X = df.drop(columns=cols_to_drop, errors='ignore')
    y = df['pfs_event']
    
    clinical_cols = ['age', 'mgmt_binary', 'treatment_binary', 'gender_binary']
    meth_cols = [c for c in X.columns if c not in clinical_cols]
    
    X_meth = X[meth_cols].apply(pd.to_numeric, errors='coerce').fillna(0)
    
    print("Performing Feature Selection on Methylation probes...")
    selector = SelectKBest(f_classif, k=10)
    X_meth_selected = selector.fit_transform(X_meth, y)
    selected_meth_names = X_meth.columns[selector.get_support()]
    
    X_opt = pd.concat([X[clinical_cols], pd.DataFrame(X_meth_selected, columns=selected_meth_names, index=X.index)], axis=1)
    
    X_train, X_test, y_train, y_test = train_test_split(X_opt, y, test_size=0.2, random_state=42, stratify=y)
    
    print("Training Multi-Omics XGBoost Model...")
    model = XGBClassifier(n_estimators=100, max_depth=3, learning_rate=0.05, eval_metric='logloss', random_state=42)
    model.fit(X_train, y_train)
    
    y_pred = model.predict_proba(X_test)[:, 1]
    auc = roc_auc_score(y_test, y_pred)
    print(f"Multi-Omics Model ROC-AUC: {auc:.3f}")

    print("Generating SHAP explanation plot...")
    explainer = shap.TreeExplainer(model)
    shap_values = explainer.shap_values(X_test)
    
    if isinstance(shap_values, list):
        shap_values = shap_values[1] 
    elif len(shap_values.shape) == 3:
        shap_values = shap_values[:, :, 1]
    
    plt.figure(figsize=(10, 6))
    shap.summary_plot(shap_values, X_test, show=False, max_display=15, plot_size=(10, 6))
    plt.title("SHAP Feature Importance: Multi-Omics TMZ Resistance Model", fontsize=14)
    plt.tight_layout()
    
    fig_path = os.path.join(FIG_DIR, "SHAP_Summary_Plot.png")
    plt.savefig(fig_path, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"✅ SHAP plot saved successfully to {fig_path}")

if __name__ == "__main__":
    df_merged = prepare_multiomics_data()
    if not df_merged.empty:
        train_and_explain_multiomics(df_merged)