# scripts/12_extract_gse104293_meth.py
import pandas as pd
import gzip
import os

BASE_PATH = r"C:\Alex\new_work2"
OUT_DIR = r"C:\Alex\Projects\medai_env_py3.10\00-python_new_project\GBM_TMZ_MultiOmics\results"

def extract_target_probes_from_104293():
    print("Loading target probes from GSE143843 filtered data...")
    target_df = pd.read_csv(os.path.join(OUT_DIR, "GSE143843_methylation_filtered_targets.csv"), usecols=['ID_REF'])
    target_probes = set(target_df['ID_REF'].str.replace('"', ''))
    print(f"Total target probes to look for: {len(target_probes)}")

    print("Parsing GSE104293 series matrix (this may take a minute)...")
    file_path = os.path.join(BASE_PATH, "GSE104293_series_matrix.txt.gz")
    
    table_start = False
    header = []
    filtered_data = []
    
    with gzip.open(file_path, 'rt', encoding='utf-8') as f:
        for line in f:
            if line.startswith('!series_matrix_table_begin'):
                table_start = True
                continue
            if line.startswith('!series_matrix_table_end'):
                break
            if table_start:
                parts = line.strip().split('\t')
                if not header:
                    header = [p.replace('"', '') for p in parts]
                else:
                    probe_id = parts[0].replace('"', '')
                    if probe_id in target_probes:
                        filtered_data.append(parts)
                        
    print(f"Found {len(filtered_data)} matching probes in GSE104293.")
    
    if filtered_data:
        df = pd.DataFrame(filtered_data, columns=header)
        out_file = os.path.join(OUT_DIR, "GSE104293_methylation_filtered_targets.csv")
        df.to_csv(out_file, index=False)
        print(f"Saved to {out_file}. Shape: {df.shape}")

if __name__ == "__main__":
    extract_target_probes_from_104293()