# written with gemini flash 3 free tier 11 Nov 2026
### Prompt:
# You are a bioinformatician. Please write a script to take as input a fasta file and a table that maps 'aa_ids' to 'entry_ids'. Split the fasta file writing each sequence to a file specified by the mapping of the sequence id to the entry_id
###
# Edited Ben Grodner


import os
import argparse
import pandas as pd
from Bio import SeqIO

def split_fasta_by_mapping(fasta_file, mapping_file, output_dir, id_col='aa_id', entry_col='entry_id'):
    """
    Splits a FASTA file into individual files based on a mapping table.
    """
    # Create output directory if it doesn't exist
    os.makedirs(output_dir, exist_ok=True)
    
    # Load mapping table (supports CSV or TSV automatically based on extension)
    sep = '\t' if mapping_file.endswith('.tsv') else ','
    print(f"Loading mapping table from {mapping_file}...")
    df = pd.read_csv(mapping_file, sep=sep)
    
    # Validate columns exist
    if id_col not in df.columns or entry_col not in df.columns:
        raise ValueError(f"Columns '{id_col}' and/or '{entry_col}' not found in mapping file. Available columns: {list(df.columns)}")
    
    # Create a dictionary for O(1) lookup: aa_id -> entry_id
    id_mapping = dict(zip(df[id_col].astype(str), df[entry_col].astype(str)))
    
    matched = 0
    unmatched = 0
    
    print(f"Processing FASTA file: {fasta_file}...")
    for record in SeqIO.parse(fasta_file, "fasta"):
        seq_id = record.id
        
        if seq_id in id_mapping:
            entry_id = id_mapping[seq_id]
            out_path = os.path.join(output_dir, f"{entry_id}.fasta")
            
            # Using append mode ('a') in case multiple aa_ids map to the same entry_id
            with open(out_path, "a") as out_handle:
                SeqIO.write(record, out_handle, "fasta")
            matched += 1
        else:
            unmatched += 1
            print(f"Warning: Sequence ID '{seq_id}' not found in mapping table.")
            
    print("\n--- Summary ---")
    print(f"Successfully mapped and written: {matched} sequences")
    print(f"Unmapped sequences skipped: {unmatched}")
    print(f"Output directory: {os.path.abspath(output_dir)}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Split a FASTA file using an aa_id to entry_id mapping table.")
    parser.add_argument("-f", "--fasta", required=True, help="Input FASTA file path")
    parser.add_argument("-m", "--mapping", required=True, help="Mapping table path (CSV or TSV)")
    parser.add_argument("-o", "--output", default="./split_fastas", help="Output directory for split files")
    parser.add_argument("--id-col", default="aa_id", help="Column name for amino acid IDs in the table (default: 'aa_id')")
    parser.add_argument("--entry-col", default="entry_id", help="Column name for entry IDs in the table (default: 'entry_id')")
    
    args = parser.parse_args()
    split_fasta_by_mapping(args.fasta, args.mapping, args.output, args.id_col, args.entry_col)