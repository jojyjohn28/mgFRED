#!/usr/bin/env python3
"""
Filter Genomes by Mapping Abundance - Final Selection
Takes Bowtie2 mapping results and selects top N genomes by coverage
Author: Jojy Joseph
"""

import pandas as pd
import numpy as np
import glob
import os
import sys

print("="*80)
print("Filter Genomes by True Mapping Coverage")
print("="*80)

# ============================================================================
# Configuration
# ============================================================================
MIN_COVERAGE = 1.0  # Minimum average coverage
MIN_PREVALENCE = 0.1  # Present in at least 10% of samples
TOP_N = 1000  # Keep top N genomes

print(f"\nConfiguration:")
print(f"  Min coverage: {MIN_COVERAGE}x")
print(f"  Min prevalence: {MIN_PREVALENCE:.0%}")
print(f"  Top N to keep: {TOP_N}")

# ============================================================================
# STEP 1: Load Approach B abundance table (from mapping)
# ============================================================================
print(f"\n[1/4] Loading mapping-based abundance...")

try:
    mapping_df = pd.read_csv('mapping_results/genome_abundance_table_approachB_fixed.tsv', 
                             sep='\t', index_col=0)
    print(f"  ✓ Loaded: {mapping_df.shape[0]} samples × {mapping_df.shape[1]} genomes")
except:
    print("  ✗ ERROR: Could not load mapping results")
    print("  Run fix_genome_abundance.py first")
    sys.exit(1)

# ============================================================================
# STEP 2: Calculate genome statistics from mapping
# ============================================================================
print(f"\n[2/4] Calculating genome statistics from mapping data...")

genome_stats = []
for genome in mapping_df.columns:
    coverages = mapping_df[genome].values
    
    stats = {
        'genome': genome,
        'mean_coverage': coverages.mean(),
        'median_coverage': np.median(coverages),
        'max_coverage': coverages.max(),
        'total_coverage': coverages.sum(),
        'samples_present': (coverages >= MIN_COVERAGE).sum(),
        'prevalence': (coverages >= MIN_COVERAGE).sum() / len(coverages)
    }
    genome_stats.append(stats)

stats_df = pd.DataFrame(genome_stats)
stats_df = stats_df.sort_values('total_coverage', ascending=False)

print(f"  ✓ Calculated statistics for {len(stats_df)} genomes")

# ============================================================================
# STEP 3: Apply filters
# ============================================================================
print(f"\n[3/4] Applying abundance filters...")

# Filter 1: Minimum coverage
filtered = stats_df[stats_df['mean_coverage'] >= MIN_COVERAGE]
print(f"  After min coverage (≥{MIN_COVERAGE}x): {len(filtered)} genomes")

# Filter 2: Prevalence
filtered = filtered[filtered['prevalence'] >= MIN_PREVALENCE]
print(f"  After prevalence (≥{MIN_PREVALENCE:.0%}): {len(filtered)} genomes")

# Filter 3: Top N
if len(filtered) > TOP_N:
    final_genomes = filtered.head(TOP_N)
    print(f"  Taking top {TOP_N} most abundant: {len(final_genomes)} genomes")
else:
    final_genomes = filtered
    print(f"  Keeping all {len(filtered)} genomes (less than {TOP_N})")

# ============================================================================
# STEP 4: Save filtered results
# ============================================================================
print(f"\n[4/4] Saving filtered genome lists...")

# Save full statistics
stats_df.to_csv('genome_mapping_statistics_full.tsv', sep='\t', index=False)
print(f"  ✓ Saved: genome_mapping_statistics_full.tsv (all genomes)")

# Save filtered statistics
final_genomes.to_csv('genome_mapping_statistics_filtered.tsv', sep='\t', index=False)
print(f"  ✓ Saved: genome_mapping_statistics_filtered.tsv ({len(final_genomes)} genomes)")

# Save simple list for trait table creation
with open('genomes_final_filtered_list.txt', 'w') as f:
    f.write("genome_accession\n")
    for genome in final_genomes['genome']:
        f.write(f"{genome}\n")

print(f"  ✓ Saved: genomes_final_filtered_list.txt ({len(final_genomes)} genomes)")

# Create filtered abundance table
filtered_abundance = mapping_df[final_genomes['genome'].tolist()]
filtered_abundance.to_csv('genome_abundance_table_final_filtered.tsv', sep='\t')
print(f"  ✓ Saved: genome_abundance_table_final_filtered.tsv")

# ============================================================================
# Summary
# ============================================================================
print("\n" + "="*80)
print("FILTERING COMPLETE!")
print("="*80)

print(f"\nFiltering cascade:")
print(f"  Original genomes (mapped): {len(stats_df):,}")
print(f"  After coverage filter: {len(stats_df[stats_df['mean_coverage'] >= MIN_COVERAGE]):,}")
print(f"  After prevalence filter: {len(filtered):,}")
print(f"  Final selection (top {TOP_N}): {len(final_genomes):,}")

print(f"\nFinal genome statistics:")
print(f"  Mean coverage range: {final_genomes['mean_coverage'].min():.1f}x - {final_genomes['mean_coverage'].max():.1f}x")
print(f"  Prevalence range: {final_genomes['prevalence'].min():.1%} - {final_genomes['prevalence'].max():.1%}")

print(f"\nTop 10 genomes by coverage:")
for i, row in final_genomes.head(10).iterrows():
    print(f"  {i+1}. {row['genome']:<20} {row['mean_coverage']:>6.1f}x coverage, {row['prevalence']:>5.1%} prevalence")

print(f"\nOutput files:")
print(f"  1. genomes_final_filtered_list.txt - {len(final_genomes)} genome accessions")
print(f"  2. genome_mapping_statistics_filtered.tsv - Statistics for filtered genomes")
print(f"  3. genome_abundance_table_final_filtered.tsv - Filtered abundance matrix")

print(f"\nTrait table estimate:")
n_genes_estimate = len(final_genomes) * 2500  # Rough estimate
print(f"  Estimated matrix size: {len(final_genomes):,} genomes × ~{n_genes_estimate:,} genes")
print(f"  Estimated cells: ~{len(final_genomes) * n_genes_estimate:,}")
print(f"  Should be manageable for trait table creation!")

print(f"\nNext step:")
print(f"  python3 05_create_trait_table_final.py")
print("="*80)
