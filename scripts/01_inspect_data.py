# scripts/01_inspect_data.py
import pandas as pd
import gzip
import os
import tarfile

BASE_PATH = r"C:\Alex\new_work2"

def inspect_series_matrix(file_name, dataset_name):
    print(f"\n{'='*50}")
    print(f"Inspecting {dataset_name} - {file_name}")
    print(f"{'='*50}")
    file_path = os.path.join(BASE_PATH, file_name)
    
    if not os.path.exists(file_path):
        print(f"File not found: {file_path}")
        return

    try:
        with gzip.open(file_path, 'rt', encoding='utf-8') as f:
            lines = f.readlines()
            
        sample_titles = [l.strip() for l in lines if l.startswith('!Sample_title')]
        sample_geo = [l.strip() for l in lines if l.startswith('!Sample_geo_accession')]
        
        print(f"Number of samples: {len(sample_geo[0].split()) - 1 if sample_geo else 'Unknown'}")
        if sample_titles:
            print(f"Sample Titles (first 3): {sample_titles[0].split()[1:4]}")
            
        char_lines = [l.strip() for l in lines if l.startswith('!Sample_characteristics_ch1')]
        print(f"Number of clinical characteristic columns: {len(char_lines)}")
        for i, line in enumerate(char_lines[:5]): 
            print(f"  Char {i+1}: {line.split()[1:4]}")
            
    except Exception as e:
        print(f"Error reading: {e}")

def inspect_expression_csv(file_name, dataset_name):
    print(f"\n{'='*50}")
    print(f"Inspecting {dataset_name} - {file_name}")
    print(f"{'='*50}")
    file_path = os.path.join(BASE_PATH, file_name)
    
    if not os.path.exists(file_path):
        print(f"File not found: {file_path}")
        return
        
    try:
        df = pd.read_csv(file_path, compression='gzip', nrows=5)
        print(f"Shape (first 5 rows): {df.shape}")
        print(f"Columns: {df.columns.tolist()[:10]}")
        print("Head:\n", df.head())
    except Exception as e:
        print(f"Error reading: {e}")

def inspect_tar(file_name):
    print(f"\n{'='*50}")
    print(f"Inspecting TAR: {file_name}")
    print(f"{'='*50}")
    file_path = os.path.join(BASE_PATH, file_name)
    if os.path.exists(file_path):
        with tarfile.open(file_path, "r") as tar:
            members = tar.getnames()
            print(f"Total files in tar: {len(members)}")
            print(f"First 5 files: {members[:5]}")

if __name__ == "__main__":
    inspect_expression_csv("GSE263890_gene_counts_raw.csv.gz", "GSE263890")
    inspect_expression_csv("GSE263890_norm_counts_FPKM_GRCh38.p13_NCBI.tsv.gz", "GSE263890")
    inspect_expression_csv("GSE232173_count_data_24_cells.txt.gz", "GSE232173")
    
    inspect_series_matrix("GSE143843-GPL13534_series_matrix.txt.gz", "GSE143843 (450k)")
    inspect_series_matrix("GSE143843-GPL21145_series_matrix.txt.gz", "GSE143843 (EPIC)")
    
    inspect_tar("GSE143843_RAW.tar")
    inspect_tar("GSE207426_RAW.tar")