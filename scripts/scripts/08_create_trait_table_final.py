#!/usr/bin/env python3
"""
Create Final Trait Table - Optimized for 1000 Genomes
Uses only genes present in the filtered 1000 genomes
Author: Jojy Joseph
"""

from __future__ import print_function
import pandas as pd
import numpy as np
from collections import defaultdict
import glob
import sys

print("="*80)
print("Creating Final Trait Table for Top 1000 Genomes")
print("="*80)

# ============================================================================
# STEP 1: Load filtered genome list
# ============================================================================
print("\n[1/5] Loading filtered genome list...")

try:
    with open('genomes_final_filtered_list.txt', 'r') as f:
        filtered_genomes = [line.strip() for line in f if line.strip() and line.strip() != 'genome_accession']
    print(f"  ✓ Loaded {len(filtered_genomes)} filtered genomes")
except:
    print("  ✗ ERROR: genomes_final_filtered_list.txt not found")
    print("  Run 04_filter_by_mapping.py first")
    sys.exit(1)

# ============================================================================
# STEP 2: Load gene-to-genome mapping (chunked)
# ============================================================================
print("\n[2/5] Loading gene-to-genome mapping for filtered genomes only...")

mapping_file = "genome_reps_filt_annot.tsv.gz"
mapping_cols = ['genome_name', 'annotation']

uniref_to_genome = {}
chunk_size = 100000
total_rows = 0
filtered_set = set(filtered_genomes)

print(f"  Reading mapping file in chunks...")

for i, chunk in enumerate(pd.read_csv(
    mapping_file,
    sep='\t',
    usecols=mapping_cols,
    chunksize=chunk_size,
    compression='gzip',
    low_memory=False
)):
    total_rows += len(chunk)
    
    # Filter for UniRef annotations AND filtered genomes
    uniref_mask = (
        chunk['annotation'].notna() & 
        chunk['annotation'].str.startswith('UniRef', na=False) &
        chunk['genome_name'].isin(filtered_set)
    )
    
    uniref_chunk = chunk[uniref_mask]
    
    for _, row in uniref_chunk.iterrows():
        uniref_id = row['annotation']
        genome = row['genome_name']
        uniref_to_genome[uniref_id] = genome
    
    if (i + 1) % 10 == 0:
        print(f"    ... processed {total_rows:,} rows, found {len(uniref_to_genome):,} genes in filtered genomes")

print(f"  ✓ Found {len(uniref_to_genome):,} genes in the {len(filtered_genomes)} filtered genomes")

# ============================================================================
# STEP 3: Load detected genes from HUMAnN3 files
# ============================================================================
print("\n[3/5] Loading detected genes from HUMAnN3 files...")

genefam_files = glob.glob("*_genefamilies.tsv")
all_detected_unirefs = set()

print(f"  Processing {len(genefam_files)} gene family files...")

for i, file in enumerate(genefam_files, 1):
    try:
        df = pd.read_csv(file, sep='\t', comment='#', header=0)
        df.columns = ['gene_family', 'abundance']
        
        uniref_rows = df[df['gene_family'].str.startswith('UniRef', na=False)]
        uniref_rows_clean = uniref_rows['gene_family'].str.split('|').str[0]
        
        # Only keep genes that are in our filtered genomes
        for uniref in uniref_rows_clean:
            if uniref in uniref_to_genome:
                all_detected_unirefs.add(uniref)
        
        if i % 10 == 0:
            print(f"    Processed {i}/{len(genefam_files)} files...")
    except:
        continue

print(f"  ✓ Detected {len(all_detected_unirefs):,} genes in filtered genomes")

# ============================================================================
# STEP 4: Build genome-gene matrix
# ============================================================================
print("\n[4/5] Building genome × gene matrix...")

genome_genes = defaultdict(set)
for uniref in all_detected_unirefs:
    genome = uniref_to_genome[uniref]
    genome_genes[genome].add(uniref)

# Check matrix size
n_genomes = len(filtered_genomes)
n_genes = len(all_detected_unirefs)
n_cells = n_genomes * n_genes

print(f"  Matrix dimensions: {n_genomes:,} genomes × {n_genes:,} genes")
print(f"  Total cells: {n_cells:,}")
print(f"  Estimated size: ~{n_cells * 4 / 1e9:.2f} GB")

if n_cells > 100_000_000:  # 100M cells
    print(f"\n  ⚠ Warning: Matrix is large ({n_cells:,} cells)")
    print(f"  This will take some time and memory...")
    response = input("  Continue? (yes/no): ")
    if response.lower() != 'yes':
        print("  Aborted.")
        sys.exit(0)

# ============================================================================
# STEP 5: Write trait table (streaming)
# ============================================================================
print("\n[5/5] Writing trait table to disk (streaming)...")

sorted_genomes = sorted(filtered_genomes)
sorted_genes = sorted(all_detected_unirefs)

output_file = 'trait_table_final_1000genomes.tsv'

with open(output_file, 'w') as f:
    # Header
    f.write('genome\t' + '\t'.join(sorted_genes) + '\n')
    
    # Rows
    for i, genome in enumerate(sorted_genomes, 1):
        if i % 50 == 0:
            print(f"    Written {i}/{n_genomes} genomes ({100*i/n_genomes:.1f}%)...")
        
        row_data = [genome]
        genome_gene_set = genome_genes[genome]
        
        for gene in sorted_genes:
            row_data.append('1' if gene in genome_gene_set else '0')
        
        f.write('\t'.join(row_data) + '\n')

print(f"\n  ✓ Trait table written: {output_file}")

# Save genome statistics
with open('trait_table_info.txt', 'w') as f:
    f.write("Final Trait Table Information\n")
    f.write("="*60 + "\n\n")
    f.write(f"Genomes: {n_genomes}\n")
    f.write(f"Genes: {n_genes:,}\n")
    f.write(f"Matrix size: {n_genomes} × {n_genes:,}\n")
    f.write(f"Total cells: {n_cells:,}\n")
    f.write(f"File: {output_file}\n\n")
    
    f.write("Genes per genome:\n")
    for genome in sorted_genomes[:10]:
        f.write(f"  {genome}: {len(genome_genes[genome]):,} genes\n")

print(f"  ✓ Saved: trait_table_info.txt")

print("\n" + "="*80)
print("TRAIT TABLE COMPLETE!")
print("="*80)
print(f"\nFinal trait table:")
print(f"  Genomes: {n_genomes}")
print(f"  Genes: {n_genes:,}")
print(f"  File: {output_file}")
print(f"  Size: ~{n_cells * 4 / 1e9:.2f} GB")

print(f"\nYou now have:")
print(f"  1. genome_abundance_table_final_filtered.tsv - Abundance data")
print(f"  2. {output_file} - Gene presence/absence")
print(f"\nReady for functional redundancy analysis!")
print("="*80)
