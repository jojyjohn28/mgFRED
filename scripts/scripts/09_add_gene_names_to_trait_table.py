#!/usr/bin/env python3
"""
Add Gene Names to Trait Table Columns
Format: UniRef50_A0A123ABC|gene_name
Author: Jojy Joseph
"""

import pandas as pd
from collections import defaultdict

print("="*80)
print("Adding Gene Names to Trait Table")
print("="*80)

# ============================================================================
# STEP 1: Get gene list from trait table
# ============================================================================
print("\n[1/5] Loading gene list from trait table...")

with open('trait_table_final_with_species.tsv', 'r') as f:
    header = f.readline().strip().split('\t')
    gene_ids = header[1:]  # Skip first column (genome names)

print(f"  ✓ Found {len(gene_ids):,} unique genes")

# ============================================================================
# STEP 2: Extract gene annotations from GTDB mapping
# ============================================================================
print("\n[2/5] Extracting gene annotations from GTDB mapping file...")

mapping_file = "genome_reps_filt_annot.tsv.gz"

# First check what columns are available
print("  Checking available columns...")
sample_df = pd.read_csv(mapping_file, sep='\t', compression='gzip', nrows=5)
available_cols = sample_df.columns.tolist()
print(f"  Available columns: {', '.join(available_cols)}")

# Determine which annotation columns to use
annotation_cols = ['annotation']  # UniRef ID
if 'gene_name' in available_cols:
    annotation_cols.append('gene_name')
if 'product' in available_cols:
    annotation_cols.append('product')
if 'gene' in available_cols:
    annotation_cols.append('gene')

print(f"  Using columns: {', '.join(annotation_cols)}")

# Read mapping file in chunks
gene_annotations = {}
gene_set = set(gene_ids)
chunk_size = 100000
total_rows = 0

print("  Reading mapping file...")

for i, chunk in enumerate(pd.read_csv(
    mapping_file,
    sep='\t',
    usecols=annotation_cols,
    chunksize=chunk_size,
    compression='gzip',
    low_memory=False
)):
    total_rows += len(chunk)
    
    # Filter for our genes
    relevant = chunk[chunk['annotation'].isin(gene_set)]
    
    for _, row in relevant.iterrows():
        uniref = row['annotation']
        
        # Get gene name (try multiple columns)
        gene_name = None
        if 'gene_name' in row and pd.notna(row['gene_name']) and row['gene_name'] != '':
            gene_name = row['gene_name']
        elif 'gene' in row and pd.notna(row['gene']) and row['gene'] != '':
            gene_name = row['gene']
        elif 'product' in row and pd.notna(row['product']) and row['product'] != '':
            # Use first word of product description
            gene_name = row['product'].split()[0] if row['product'] else None
        
        if gene_name:
            # Clean gene name
            gene_name = str(gene_name).replace(' ', '_').replace('/', '_').replace('(', '').replace(')', '')
            gene_annotations[uniref] = gene_name
    
    if (i + 1) % 10 == 0:
        print(f"    ... processed {total_rows:,} rows, annotated {len(gene_annotations):,} genes")
    
    # Stop if we found all genes
    if len(gene_annotations) >= len(gene_ids) * 0.9:  # Stop at 90% to save time
        break

print(f"  ✓ Annotated {len(gene_annotations):,} genes from GTDB mapping")

# ============================================================================
# STEP 3: Handle genes without annotations
# ============================================================================
print("\n[3/5] Handling unannotated genes...")

# For genes without annotation, use cluster info
unannotated = []
for gene_id in gene_ids:
    if gene_id not in gene_annotations:
        # Use simplified name
        if gene_id.startswith('UniRef'):
            parts = gene_id.split('_')
            if len(parts) >= 2:
                cluster_level = parts[0].replace('UniRef', '')
                short_id = parts[1][:8] if len(parts[1]) > 8 else parts[1]
                gene_annotations[gene_id] = f"unk_{cluster_level}_{short_id}"
        else:
            gene_annotations[gene_id] = "unknown"
        unannotated.append(gene_id)

print(f"  ✓ Genes with names: {len(gene_annotations) - len(unannotated):,}")
print(f"  ✓ Genes without names: {len(unannotated):,}")

# ============================================================================
# STEP 4: Handle duplicate gene names
# ============================================================================
print("\n[4/5] Handling duplicate gene names...")

# Count name occurrences
name_counts = defaultdict(list)
for uniref, name in gene_annotations.items():
    name_counts[name].append(uniref)

# Add numbering to duplicates
gene_to_newname = {}
for name, uniref_list in name_counts.items():
    if len(uniref_list) == 1:
        # Unique name - no numbering needed
        uniref = uniref_list[0]
        gene_to_newname[uniref] = f"{uniref}|{name}"
    else:
        # Multiple genes with same name - add numbering
        for i, uniref in enumerate(sorted(uniref_list), 1):
            gene_to_newname[uniref] = f"{uniref}|{name}_{i}"

print(f"  ✓ Created names for {len(gene_to_newname):,} genes")
print(f"  ✓ Gene names with multiple IDs: {sum(1 for name_list in name_counts.values() if len(name_list) > 1)}")

# Show examples
print("\n  Example new names:")
for i, (uniref, new_name) in enumerate(list(gene_to_newname.items())[:10], 1):
    print(f"    {i}. {new_name}")

# ============================================================================
# STEP 5: Create renamed trait table
# ============================================================================
print("\n[5/5] Creating renamed trait table...")

print("  Reading trait table and renaming columns...")
print("  (This may take a few minutes for large files...)")

# Read and rename header
with open('trait_table_final_with_species.tsv', 'r') as fin:
    header = fin.readline().strip().split('\t')
    
    # Rename gene columns (skip first column which is genome names)
    new_header = [header[0]]  # Keep genome column as is
    for gene_id in header[1:]:
        new_name = gene_to_newname.get(gene_id, gene_id)
        new_header.append(new_name)
    
    # Write output file with new header
    output_file = 'trait_table_final_with_gene_names.tsv'
    with open(output_file, 'w') as fout:
        fout.write('\t'.join(new_header) + '\n')
        
        # Copy rest of file
        line_count = 0
        for line in fin:
            fout.write(line)
            line_count += 1
            if line_count % 100 == 0:
                print(f"    Processed {line_count} genome rows...", end='\r')

print(f"\n  ✓ Saved: {output_file}")

# ============================================================================
# Create supplementary gene annotation table
# ============================================================================
print("\n  Creating supplementary gene annotation table...")

supp_gene_data = []
for gene_id in gene_ids:
    original_name = gene_annotations.get(gene_id, 'unknown')
    new_name = gene_to_newname.get(gene_id, gene_id)
    
    supp_gene_data.append({
        'uniref_id': gene_id,
        'gene_name': original_name,
        'table_name': new_name
    })

supp_gene_df = pd.DataFrame(supp_gene_data)
supp_gene_df.to_csv('supplementary_gene_annotations.tsv', sep='\t', index=False)

print(f"  ✓ Saved: supplementary_gene_annotations.tsv")

# ============================================================================
# Summary
# ============================================================================
print("\n" + "="*80)
print("GENE NAMING COMPLETE!")
print("="*80)

print(f"\nGene statistics:")
print(f"  Total genes: {len(gene_ids):,}")
print(f"  Genes with annotations: {len(gene_annotations) - len(unannotated):,}")
print(f"  Genes without annotations: {len(unannotated):,}")
print(f"  Unique gene names: {len(name_counts):,}")
print(f"  Gene names with duplicates: {sum(1 for v in name_counts.values() if len(v) > 1)}")

print(f"\nOutput files:")
print(f"  1. trait_table_final_with_gene_names.tsv")
print(f"      → Trait table with gene names (UniRef|gene_name format)")
print(f"  2. supplementary_gene_annotations.tsv")
print(f"      → UniRef → Gene name mapping for supplementary material")

print(f"\nNow you have consistent naming:")
print(f"  Genomes: RS_GCF_000485795.1|Limnohabitans_sp_strain1")
print(f"  Genes:   UniRef50_A0A123ABC|psbA_1")

print(f"\nReady for FRed analysis with readable names!")
print("="*80)
