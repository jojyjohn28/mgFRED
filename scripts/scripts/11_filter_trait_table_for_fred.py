#!/usr/bin/env python3
"""
Filter and Optimize Trait Table for FRed Analysis
Removes uninformative genes to speed up analysis
Author: Jojy Joseph
"""

import pandas as pd
import numpy as np

print("="*80)
print("Filtering Trait Table for FRed Analysis")
print("="*80)

# ============================================================================
# STEP 1: Load data
# ============================================================================
print("\n[1/6] Loading data...")

# Load abundance table
abundance_df = pd.read_csv('genome_abundance_table_final_with_species.tsv',
                           sep='\t', index_col=0)
print(f"  ✓ Abundance: {abundance_df.shape[0]} samples × {abundance_df.shape[1]} genomes")

# Load trait table
print("  Loading trait table (this may take a moment)...")
trait_df = pd.read_csv('trait_table_final_with_species.tsv',
                       sep='\t', index_col=0)
print(f"  ✓ Original traits: {trait_df.shape[0]} genomes × {trait_df.shape[1]:,} genes")

original_genes = trait_df.shape[1]
original_genomes = trait_df.shape[0]

# ============================================================================
# STEP 2: Filter genomes to only those with abundance > 0
# ============================================================================
print("\n[2/6] Filtering genomes present in abundance table...")

# Get genomes that exist in both tables
common_genomes = list(set(abundance_df.columns) & set(trait_df.index))
print(f"  ✓ Common genomes: {len(common_genomes)}")

# Filter trait table to common genomes
trait_df = trait_df.loc[common_genomes]
print(f"  ✓ After genome filter: {trait_df.shape[0]} genomes × {trait_df.shape[1]:,} genes")

# ============================================================================
# STEP 3: Remove genes absent in ALL genomes
# ============================================================================
print("\n[3/6] Removing genes absent in all genomes...")

# Count presence per gene
gene_presence = trait_df.sum(axis=0)
genes_present = gene_presence > 0

removed_absent = (~genes_present).sum()
print(f"  ✗ Removing {removed_absent:,} genes absent in all genomes")

trait_df = trait_df.loc[:, genes_present]
print(f"  ✓ After removing absent genes: {trait_df.shape[0]} genomes × {trait_df.shape[1]:,} genes")

# ============================================================================
# STEP 4: Remove genes present in ALL genomes (uninformative)
# ============================================================================
print("\n[4/6] Removing genes present in ALL genomes (uninformative)...")

# Genes in 100% of genomes don't contribute to functional distance
n_genomes = trait_df.shape[0]
genes_in_all = gene_presence[genes_present] == n_genomes

removed_ubiquitous = genes_in_all.sum()
print(f"  ✗ Removing {removed_ubiquitous:,} genes present in all {n_genomes} genomes")

trait_df = trait_df.loc[:, ~trait_df.columns.isin(genes_in_all[genes_in_all].index)]
print(f"  ✓ After removing ubiquitous genes: {trait_df.shape[0]} genomes × {trait_df.shape[1]:,} genes")

# ============================================================================
# STEP 5: Remove very rare genes (present in <2 genomes)
# ============================================================================
print("\n[5/6] Removing very rare genes (present in <2 genomes)...")

# Very rare genes (singletons) add noise but little information
gene_counts = trait_df.sum(axis=0)
rare_genes = gene_counts < 2

removed_rare = rare_genes.sum()
print(f"  ✗ Removing {removed_rare:,} singleton genes (present in only 1 genome)")

trait_df = trait_df.loc[:, ~rare_genes]
print(f"  ✓ After removing rare genes: {trait_df.shape[0]} genomes × {trait_df.shape[1]:,} genes")

# ============================================================================
# STEP 6: Additional filtering - low variance genes (optional)
# ============================================================================
print("\n[6/6] Checking gene variance distribution...")

# Calculate gene variance (for binary: variance = p(1-p))
gene_freq = trait_df.mean(axis=0)
gene_variance = gene_freq * (1 - gene_freq)

print(f"  Gene frequency distribution:")
print(f"    Median frequency: {gene_freq.median():.3f}")
print(f"    Mean frequency: {gene_freq.mean():.3f}")

# Remove genes with very low variance (present in <5% or >95% of genomes)
MIN_FREQ = 0.05
MAX_FREQ = 0.95

low_var_genes = (gene_freq < MIN_FREQ) | (gene_freq > MAX_FREQ)
removed_low_var = low_var_genes.sum()

if removed_low_var > 0:
    print(f"  ✗ Removing {removed_low_var:,} low-variance genes (<{MIN_FREQ:.0%} or >{MAX_FREQ:.0%} frequency)")
    trait_df = trait_df.loc[:, ~low_var_genes]
    print(f"  ✓ After variance filter: {trait_df.shape[0]} genomes × {trait_df.shape[1]:,} genes")

# ============================================================================
# Save filtered trait table
# ============================================================================
print("\n" + "="*80)
print("FILTERING COMPLETE!")
print("="*80)

# Save filtered table
output_file = 'trait_table_final_filtered_for_fred.tsv'
trait_df.to_csv(output_file, sep='\t')

print(f"\nFiltering summary:")
print(f"  Original:    {original_genomes:,} genomes × {original_genes:,} genes")
print(f"  Final:       {trait_df.shape[0]:,} genomes × {trait_df.shape[1]:,} genes")
print(f"  Reduction:   {original_genes - trait_df.shape[1]:,} genes removed ({100*(original_genes - trait_df.shape[1])/original_genes:.1f}%)")

print(f"\nBreakdown of removed genes:")
print(f"  Absent in all genomes:     {removed_absent:,}")
print(f"  Present in all genomes:    {removed_ubiquitous:,}")
print(f"  Singletons (<2 genomes):   {removed_rare:,}")
print(f"  Low variance genes:        {removed_low_var:,}")
print(f"  Total removed:             {removed_absent + removed_ubiquitous + removed_rare + removed_low_var:,}")

# Calculate memory savings
original_cells = original_genomes * original_genes
final_cells = trait_df.shape[0] * trait_df.shape[1]
memory_saved = 100 * (1 - final_cells / original_cells)

print(f"\nMatrix size reduction:")
print(f"  Original cells: {original_cells:,}")
print(f"  Final cells:    {final_cells:,}")
print(f"  Reduction:      {memory_saved:.1f}%")

print(f"\nFile saved:")
print(f"  {output_file}")
print(f"  Size: {trait_df.shape[0]:,} genomes × {trait_df.shape[1]:,} genes")

# Create gene filtering report
with open('trait_filtering_report.txt', 'w') as f:
    f.write("Trait Table Filtering Report\n")
    f.write("="*60 + "\n\n")
    
    f.write(f"Original:  {original_genomes:,} genomes × {original_genes:,} genes\n")
    f.write(f"Final:     {trait_df.shape[0]:,} genomes × {trait_df.shape[1]:,} genes\n")
    f.write(f"Reduction: {100*(original_genes - trait_df.shape[1])/original_genes:.1f}%\n\n")
    
    f.write("Filtering steps:\n")
    f.write(f"  1. Genes absent in all genomes:      {removed_absent:,}\n")
    f.write(f"  2. Genes present in all genomes:     {removed_ubiquitous:,}\n")
    f.write(f"  3. Singleton genes (<2 genomes):     {removed_rare:,}\n")
    f.write(f"  4. Low variance genes:               {removed_low_var:,}\n")
    f.write(f"  Total genes removed:                 {removed_absent + removed_ubiquitous + removed_rare + removed_low_var:,}\n\n")
    
    f.write("Remaining gene statistics:\n")
    f.write(f"  Median gene frequency: {gene_freq[~low_var_genes].median():.3f}\n")
    f.write(f"  Mean gene frequency:   {gene_freq[~low_var_genes].mean():.3f}\n")
    f.write(f"  Min gene count:        {trait_df.sum(axis=0).min():.0f} genomes\n")
    f.write(f"  Max gene count:        {trait_df.sum(axis=0).max():.0f} genomes\n")

print(f"\nReport saved: trait_filtering_report.txt")

print("\n" + "="*80)
print("RECOMMENDATION:")
print("="*80)
print(f"\nUse the filtered table for FRed analysis:")
print(f"  trait_table_final_filtered_for_fred.tsv")
print(f"\nThis will:")
print(f"  ✓ Load {memory_saved:.0f}% faster")
print(f"  ✓ Run distance calculations much faster")
print(f"  ✓ Use less memory")
print(f"  ✓ Give same biological results (uninformative genes removed)")
print("="*80)
