# scripts/05_filter_methylation.py
import pandas as pd
import os
import tarfile
import gzip

BASE_PATH = r"C:\Alex\new_work2"
OUT_DIR = r"C:\Alex\Projects\medai_env_py3.10\00-python_new_project\GBM_TMZ_MultiOmics\results"

TARGET_GENES = [
    "MGMT", "MSH2", "MSH6", "MLH1", "PMS2", 
    "PARP1", "XRCC1", "APEX1", "POLB", 
    "ATM", "ATR", "TP53", "RAD51", "BRCA1", 
    "METTL3", "METTL14", "FTO", "ALKBH5", "TUSC3"
]

def extract_manifest_from_tar():
    print("Extracting manifest from RAW.tar...")
    tar_path = os.path.join(BASE_PATH, "GSE143843_RAW.tar")
    manifest_name = "GPL13534_HumanMethylation450_15017482_v.1.1.csv.gz"
    out_manifest = os.path.join(BASE_PATH, manifest_name)
    
    if not os.path.exists(out_manifest):
        with tarfile.open(tar_path, "r") as tar:
            member = tar.getmember(manifest_name)
            tar.extract(member, path=BASE_PATH)
            print(f"Manifest extracted to {out_manifest}")
    else:
        print("Manifest already exists.")
    return out_manifest

def get_target_probes(manifest_path):
    print("Reading manifest to find probes for target genes...")
    
    skip_rows = 0
    with gzip.open(manifest_path, 'rt', encoding='utf-8') as f:
        for i in range(15):
            line = f.readline()
            if 'IlmnID' in line or 'ID' in line:
                skip_rows = i
                break
                
    df_head = pd.read_csv(manifest_path, compression='gzip', skiprows=skip_rows, nrows=1)
    cols = df_head.columns.tolist()
    
    probe_col = 'IlmnID' if 'IlmnID' in cols else 'ID'
    gene_col = 'UCSC_RefGene_Name'
    
    print(f"Using probe column: '{probe_col}', gene column: '{gene_col}'")
    
    chunks = pd.read_csv(manifest_path, compression='gzip', skiprows=skip_rows, 
                         usecols=[probe_col, gene_col], chunksize=100000)
    
    target_probes = set()
    for chunk in chunks:
        for idx, row in chunk.iterrows():
            if pd.notna(row[gene_col]):
                genes = str(row[gene_col]).split(';')
                if any(g in TARGET_GENES for g in genes):
                    target_probes.add(row[probe_col])
                    
    print(f"Found {len(target_probes)} target probes.")
    return target_probes

def filter_big_methylation_file(target_probes):
    print("Filtering the methylation file (this takes a few minutes)...")
    in_file = os.path.join(OUT_DIR, "GSE143843_methylation_beta_450k.csv")
    out_file = os.path.join(OUT_DIR, "GSE143843_methylation_filtered_targets.csv")
    
    if not os.path.exists(in_file):
        print(f"File not found: {in_file}")
        return
        
    filtered_chunks = []
    chunks = pd.read_csv(in_file, chunksize=50000)
    for chunk in chunks:
        p_col = 'ID_REF' if 'ID_REF' in chunk.columns else chunk.columns[0]
        
        chunk[p_col] = chunk[p_col].astype(str).str.replace('"', '')
            
        filtered = chunk[chunk[p_col].isin(target_probes)]
        if not filtered.empty:
            filtered_chunks.append(filtered)
            
    if not filtered_chunks:
        print("No target probes found in the methylation file.")
        return
        
    final_df = pd.concat(filtered_chunks, ignore_index=True)
    print(f"Filtered shape: {final_df.shape}")
    final_df.to_csv(out_file, index=False)
    print(f"Saved filtered methylation to {out_file}\n")

if __name__ == "__main__":
    manifest_path = extract_manifest_from_tar()
    probes = get_target_probes(manifest_path)
    if probes:
        filter_big_methylation_file(probes)