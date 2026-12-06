# scripts/06_extract_survival_clinical.py
import pandas as pd
import gzip
import os

BASE_PATH = r"C:\Alex\new_work2"
OUT_DIR = r"C:\Alex\Projects\medai_env_py3.10\00-python_new_project\GBM_TMZ_MultiOmics\results"

def extract_clinical_generic(file_name, dataset_name):
    print(f"Extracting clinical data from {dataset_name}...")
    file_path = os.path.join(BASE_PATH, file_name)
    
    if not os.path.exists(file_path):
        print(f"File not found: {file_path}")
        return None

    clinical_data = {}
    with gzip.open(file_path, 'rt', encoding='utf-8') as f:
        lines = f.readlines()
        
    sample_geo = [l.strip() for l in lines if l.startswith('!Sample_geo_accession')]
    if not sample_geo: return None
    samples = [s.replace('"', '') for s in sample_geo[0].split('\t')[1:]]
    
    char_lines = [l.strip() for l in lines if l.startswith('!Sample_characteristics_ch1')]
    
    for i, line in enumerate(char_lines):
        values = line.split('\t')[1:]
        col_name = values[0].split(':')[0].replace('"', '').strip()
        if not col_name:
            col_name = f"char_{i}"
            
        clean_values = [v.split(':')[-1].replace('"', '').strip() for v in values]
        clinical_data[col_name] = clean_values

    df = pd.DataFrame(clinical_data, index=samples)
    print(f"Extracted columns: {df.columns.tolist()}")
    
    out_file = os.path.join(OUT_DIR, f"{dataset_name}_clinical.csv")
    df.to_csv(out_file)
    print(f"Saved to {out_file}\n")
    return df

if __name__ == "__main__":
    extract_clinical_generic("GSE207426_series_matrix.txt.gz", "GSE207426")
    
    extract_clinical_generic("GSE104293_series_matrix.txt.gz", "GSE104293")