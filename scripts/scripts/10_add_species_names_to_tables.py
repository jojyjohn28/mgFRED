#!/usr/bin/env python3
"""
Add Species Names to Abundance and Trait Tables
Format: ACCESSION|Species_name_strainN
Author: Jojy Joseph
"""

import pandas as pd
from collections import defaultdict

print("="*80)
print("Adding Species Names to Tables")
print("="*80)

# ============================================================================
# STEP 1: Get species names for all 1000 genomes
# ============================================================================
print("\n[1/5] Loading genome-to-species mapping...")

# Load filtered genomes
with open('genomes_final_filtered_list.txt', 'r') as f:
    filtered_genomes = [line.strip() for line in f if line.strip() and line.strip() != 'genome_accession']

print(f"  ✓ Loaded {len(filtered_genomes)} genomes")

# Get species names from GTDB mapping
mapping_file = "genome_reps_filt_annot.tsv.gz"
mapping_cols = ['genome_name', 'species']

genome_to_species = {}
chunk_size = 100000
total_rows = 0
filtered_set = set(filtered_genomes)

print(f"  Reading GTDB mapping file...")

for i, chunk in enumerate(pd.read_csv(
    mapping_file,
    sep='\t',
    usecols=mapping_cols,
    chunksize=chunk_size,
    compression='gzip',
    low_memory=False
)):
    total_rows += len(chunk)
    
    relevant = chunk[chunk['genome_name'].isin(filtered_set)]
    
    for _, row in relevant.iterrows():
        genome_to_species[row['genome_name']] = row['species']
    
    if (i + 1) % 10 == 0:
        print(f"    ... processed {total_rows:,} rows")
    
    if len(genome_to_species) >= len(filtered_genomes):
        break

print(f"  ✓ Found species for {len(genome_to_species)} genomes")

# ============================================================================
# STEP 2: Create strain numbering for duplicate species
# ============================================================================
print("\n[2/5] Creating strain numbering...")

# Count species occurrences
species_counts = defaultdict(list)
for genome in filtered_genomes:
    species = genome_to_species.get(genome, 'Unknown_species')
    # Clean species name for filename safety
    species_clean = species.replace(' ', '_').replace('/', '_').replace('(', '').replace(')', '')
    species_counts[species_clean].append(genome)

# Create new names with strain numbers
genome_to_newname = {}
for species, genome_list in species_counts.items():
    if len(genome_list) == 1:
        # Only one genome for this species - no strain number needed
        genome = genome_list[0]
        genome_to_newname[genome] = f"{genome}|{species}"
    else:
        # Multiple genomes - add strain numbers
        for i, genome in enumerate(sorted(genome_list), 1):
            genome_to_newname[genome] = f"{genome}|{species}_strain{i}"

print(f"  ✓ Created names for {len(genome_to_newname)} genomes")

# Count species with multiple strains
multi_strain = sum(1 for sp_list in species_counts.values() if len(sp_list) > 1)
print(f"  ✓ Species with multiple strains: {multi_strain}")
print(f"  ✓ Unique species: {len(species_counts)}")

# ============================================================================
# STEP 3: Update abundance table
# ============================================================================
print("\n[3/5] Updating abundance table with species names...")

abundance_file = 'genome_abundance_table_final_filtered.tsv'
df_abundance = pd.read_csv(abundance_file, sep='\t', index_col=0)

print(f"  Original: {df_abundance.shape[0]} samples × {df_abundance.shape[1]} genomes")

# Rename columns
new_columns = []
for genome in df_abundance.columns:
    new_name = genome_to_newname.get(genome, genome)
    new_columns.append(new_name)

df_abundance.columns = new_columns

# Save
output_abundance = 'genome_abundance_table_final_with_species.tsv'
df_abundance.to_csv(output_abundance, sep='\t')

print(f"  ✓ Saved: {output_abundance}")
print(f"  New format: {df_abundance.shape[0]} samples × {df_abundance.shape[1]} genomes")

# ============================================================================
# STEP 4: Update trait table
# ============================================================================
print("\n[4/5] Updating trait table with species names...")

trait_file = 'trait_table_final_1000genomes.tsv'

print(f"  Reading trait table (this may take a moment)...")

# Read just the first column to get genome names
trait_genomes = []
with open(trait_file, 'r') as f:
    header = f.readline()  # Skip header
    for line in f:
        genome = line.split('\t')[0]
        trait_genomes.append(genome)

print(f"  Original trait table: {len(trait_genomes)} genomes")

# Create renamed trait table (streaming to save memory)
output_trait = 'trait_table_final_with_species.tsv'

print(f"  Writing renamed trait table...")

with open(trait_file, 'r') as fin, open(output_trait, 'w') as fout:
    # Copy header as-is
    header = fin.readline()
    fout.write(header)
    
    # Rename genome column for each row
    for i, line in enumerate(fin, 1):
        parts = line.split('\t', 1)  # Split only on first tab
        genome = parts[0]
        rest = parts[1] if len(parts) > 1 else '\n'
        
        new_name = genome_to_newname.get(genome, genome)
        fout.write(new_name + '\t' + rest)
        
        if i % 100 == 0:
            print(f"    Processed {i}/{len(trait_genomes)} genomes...", end='\r')

print(f"\n  ✓ Saved: {output_trait}")

# ============================================================================
# STEP 5: Create supplementary mapping table
# ============================================================================
print("\n[5/5] Creating supplementary mapping table...")

supp_data = []
for genome in filtered_genomes:
    species = genome_to_species.get(genome, 'Unknown_species')
    new_name = genome_to_newname[genome]
    
    supp_data.append({
        'genome_accession': genome,
        'species_name': species,
        'table_name': new_name
    })

supp_df = pd.DataFrame(supp_data)
supp_df.to_csv('supplementary_genome_mapping.tsv', sep='\t', index=False)

print(f"  ✓ Saved: supplementary_genome_mapping.tsv")

# ============================================================================
# Summary
# ============================================================================
print("\n" + "="*80)
print("RENAMING COMPLETE!")
print("="*80)

print(f"\nGenome statistics:")
print(f"  Total genomes: {len(filtered_genomes)}")
print(f"  Unique species: {len(species_counts)}")
print(f"  Species with multiple strains: {multi_strain}")

print(f"\nExample names:")
for i, (genome, new_name) in enumerate(list(genome_to_newname.items())[:10], 1):
    print(f"  {i}. {new_name}")

print(f"\nOutput files:")
print(f"  1. {output_abundance}")
print(f"      → Abundance table with species names")
print(f"  2. {output_trait}")
print(f"      → Trait table with species names")
print(f"  3. supplementary_genome_mapping.tsv")
print(f"      → Accession → Species mapping for supplementary material")

print(f"\nReady for functional redundancy analysis!")
print("="*80)

# Show species with most strains
print(f"\nTop 10 species with most strains:")
top_species = sorted(species_counts.items(), key=lambda x: len(x[1]), reverse=True)[:10]
for species, genomes in top_species:
    print(f"  {species}: {len(genomes)} strains")

print("="*80)
