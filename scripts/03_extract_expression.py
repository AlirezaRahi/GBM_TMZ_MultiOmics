# scripts/03_extract_expression.py
import pandas as pd
import os
import mygene
import warnings

warnings.filterwarnings('ignore')

BASE_PATH = r"C:\Alex\new_work2"
OUT_DIR = r"C:\Alex\Projects\medai_env_py3.10\00-python_new_project\GBM_TMZ_MultiOmics\results"

# لیست ژن‌های هدف ما
TARGET_GENES = [
    "MGMT", 
    "MSH2", "MSH6", "MLH1", "PMS2", 
    "PARP1", "XRCC1", "APEX1", "POLB", 
    "ATM", "ATR", "TP53", "RAD51", "BRCA1", 
    "METTL3", "METTL14", "FTO", "ALKBH5", "TUSC3"
]

def process_GSE263890():
    print("Processing GSE263890 (RNA-seq)...")
    file_path = os.path.join(BASE_PATH, "GSE263890_gene_counts_raw.csv.gz")
    
    if not os.path.exists(file_path):
        print(f"File not found: {file_path}")
        return
        
    df = pd.read_csv(file_path, compression='gzip')
    
    mg = mygene.MyGeneInfo()
    print("Mapping Ensembl IDs to Gene Symbols (this may take a minute)...")
    ensembl_ids = df['Ensembl_id'].tolist()
    
    results = mg.querymany(ensembl_ids, scopes='ensembl.gene', fields='symbol', species='human', as_dataframe=False)
    
    mapping = {res['query']: res.get('symbol') for res in results if 'symbol' in res}
    
    df['Gene_Symbol'] = df['Ensembl_id'].map(mapping)
    
    df_filtered = df[df['Gene_Symbol'].isin(TARGET_GENES)].copy()
    df_filtered = df_filtered.dropna(subset=['Gene_Symbol'])
    
    df_filtered = df_filtered.drop(columns=['Ensembl_id'])
    
    df_final = df_filtered.groupby('Gene_Symbol').mean(numeric_only=True).reset_index()
    
    print(f"Extracted {len(df_final)} target genes.")
    out_file = os.path.join(OUT_DIR, "GSE263890_expression_targets.csv")
    df_final.to_csv(out_file, index=False)
    print(f"Saved to {out_file}\n")

def process_GSE232173():
    print("Processing GSE232173 (RNA-seq)...")
    file_path = os.path.join(BASE_PATH, "GSE232173_count_data_24_cells.txt.gz")
    
    if not os.path.exists(file_path):
        print(f"File not found: {file_path}")
        return
        
    df = pd.read_csv(file_path, compression='gzip', sep='\t')
    
    df.columns = [c.replace('"', '') for c in df.columns]
    
    df_filtered = df[df['Gene_Symbol'].isin(TARGET_GENES)].copy()
    
    df_final = df_filtered.groupby('Gene_Symbol').mean(numeric_only=True).reset_index()
    
    print(f"Extracted {len(df_final)} target genes.")
    out_file = os.path.join(OUT_DIR, "GSE232173_expression_targets.csv")
    df_final.to_csv(out_file, index=False)
    print(f"Saved to {out_file}\n")

if __name__ == "__main__":
    if not os.path.exists(OUT_DIR):
        os.makedirs(OUT_DIR)
        
    process_GSE263890()
    process_GSE232173()