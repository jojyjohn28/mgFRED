# Input & Output File Formats

This document specifies the exact input and output format for **every stage** of mgFRed, from the raw genome database through the final functional redundancy results. Stage numbers match the numbered scripts in `scripts/` (see `scripts/SCRIPTS.md`).

---

## Stage 0: Custom GTDB Genome Database (pre-existing, built via STRUO2)

**Inputs**
- Raw GTDB genome assemblies (from NCBI/GTDB mirror)
- GTDB-Tk taxonomy release (e.g., release 220)

**Outputs**

| File / directory | Format | Description |
|---|---|---|
| `release220/skani/database/GCA/000/008/085/...` | nested directories of `.fna`/`.fna.gz` | one genome per accession, GTDB nested-path layout |
| `genome_reps_filt_annot.tsv.gz` | gzipped TSV | columns: `genome_name`, `species`, `taxid`, `annotation` (UniRef IDs) |
| `protein_database/uniref50_YYYYMM.dmnd` | DIAMOND database | protein reference DB used by HUMAnN3 |

---

## Stage 1: HUMAnN3 Gene Family Quantification

**Inputs**

| Input | Format |
|---|---|
| `sample_R1.fastq.gz`, `sample_R2.fastq.gz` | paired-end FASTQ |
| `uniref50_*.dmnd` | DIAMOND protein database |
| custom ChocoPhlAn nucleotide database | HUMAnN3 nucleotide DB directory |

**Command**

```bash
humann --input sample.fastq --output humann_output \
       --threads 32 \
       --protein-database uniref50.dmnd \
       --nucleotide-database custom_chocophlan
```

**Outputs** (per sample)

| File | Format | Contents |
|---|---|---|
| `sample_genefamilies.tsv` | TSV | UniRef gene family abundances, with species-stratified rows |
| `sample_pathabundance.tsv` | TSV | MetaCyc pathway abundances |
| `sample_pathcoverage.tsv` | TSV | pathway coverage (presence confidence) |

`sample_genefamilies.tsv` row format:
```text
# Gene Family    sample_Abundance-RPKs
UniRef50_XXXXXX                    12.4
UniRef50_XXXXXX|g__Genus.s__Species__TaxID    8.1
```

---

## Stage 2 — `01_extract_genomes_from_humann3.sh`: Extract Genomes from HUMAnN3 Output

**Input**

| Input | Format |
|---|---|
| All `*_genefamilies.tsv` (one per sample) | TSV, HUMAnN3 species-stratified rows |

**Process:** parse species-stratified entries, resolve genome IDs, sum abundance per genome per sample.

**Output**

| File | Format | Shape |
|---|---|---|
| `genome_list_all.txt` | one genome accession per line | N genomes |
| `genome_abundance_table_raw.tsv` | TSV, samples x genomes | rows = SampleID, columns = genome accessions |

```text
SampleID    GCA_000010565.1    GCA_000017645.1    GCA_000018825.1
Sample01    25.4                0.0                1.2
Sample02    13.7                2.1                0.0
```

---

## Stage 3 — `02_download_genomes_from_gtdbtk_final.sh`: Download Genome FASTAs

**Input**

| Input | Format |
|---|---|
| `genome_list_all.txt` | genome accession list (Stage 2 output) |
| GTDB genome mirror | nested-directory FASTA archive (Stage 0) |

**Output**

| File | Format |
|---|---|
| `genomes_fasta/*.fna` | one FASTA file per successfully downloaded genome |
| download log (missing accessions, if any) | text |

**Note:** genomes missing at this stage are almost always from a different GTDB release than the local mirror — check the release version first (see Common Problems in the main README).

---

## Stage 4 — `03_build_top10000_unique_index.slurm`: Build Bowtie2 Index

**Input**

| Input | Format |
|---|---|
| `genomes_fasta/*.fna` | individual genome FASTAs (Stage 3) |

**Process:** deduplicate to unique genomes, concatenate into a single FASTA (up to ~10,000 genomes), tag each contig header with its genome accession, build a large-format Bowtie2 index.

Contig header convention (required for downstream contig-to-genome mapping):
```text
>GCA_000010565.1_contig_001
```
or
```text
>GCA_000010565.1|contig_001
```

**Output**

| File | Format |
|---|---|
| `selected_genomes_top10000.fna` | concatenated multi-genome FASTA |
| `bowtie2_index/*.bt2l` (6 files) | large-format Bowtie2 index |

---

## Stage 5 — `04_run_bowtie2_mapping_top10000.slurm`: Map Reads to Genome Catalog

**Input**

| Input | Format |
|---|---|
| `sample_R1.fastq.gz`, `sample_R2.fastq.gz` | paired-end FASTQ |
| `bowtie2_index/*` | Bowtie2 index (Stage 4) |

**Command chain:** `bowtie2 --very-sensitive --no-unal` -> `samtools view` -> `samtools sort` -> `samtools index` -> `samtools depth`

**Output** (per sample)

| File | Format |
|---|---|
| `Sample01.sorted.bam` + `.bai` | sorted, indexed BAM |
| `Sample01_coverage.tsv` | per-contig depth (from `samtools depth`) |

`*_coverage.tsv` format:
```text
contig                    position    depth
GCA_000010565.1_contig_001    1        12
GCA_000010565.1_contig_001    2        14
```

---

## Stage 6 — `05_filter_by_mapping.py`: Aggregate Coverage & Filter Genomes

**Input**

| Input | Format |
|---|---|
| `mapping_results/*_coverage.tsv` | per-sample, per-contig coverage (Stage 5) |
| `selected_genomes_top10000.fna` | concatenated FASTA (for contig -> genome mapping) |
| `metadata.tsv` | sample metadata |

**Process:** sum per-contig coverage into per-genome coverage per sample; apply coverage and prevalence filters (overall and/or per metadata group — see `genome_selection_strategy.md`).

**Output**

| File | Format | Shape |
|---|---|---|
| `genome_abundance_table.tsv` | TSV | samples x genomes (coverage values, not yet normalized) |
| `genome_selection_statistics.tsv` | TSV | per-genome abundance, coverage, prevalence, `keep_reason` |
| `mapping_summary.txt` | text | mean coverage, detection rate per sample |

```text
SampleID    GCA_000010565.1    GCA_000017645.1    GCA_000018825.1
Sample01    48.2                0.0                3.8
Sample02    41.6                2.4                0.0
```

---

## Stage 7 — `06_create_abundance_plots.py`: Rank-Abundance / QC Plots

**Input:** `genome_abundance_table.tsv` (Stage 6)

**Output**

| File | Type |
|---|---|
| `rank_abundance_curves.png` | overall + per-sample rank-abundance plot |
| `rarefaction_curves.png` | rarefaction / cumulative abundance |
| `genome_abundance_summary_stats.txt` | text summary (totals, prevalence ranges) |

These plots are the evidence used to justify the final catalog size in Stage 8.

---

## Stage 8 — `07_extract_1k_abundance_and_classify.py`: Final Selection, Normalization & Classification

**Input**

| Input | Format |
|---|---|
| `genome_abundance_table.tsv` | samples x genomes coverage (Stage 6) |
| `metadata.tsv` | sample metadata |

**Process:**
1. Select the final genome catalog (top ~1,000 by abundance, or per the rule chosen in `genome_selection_strategy.md`).
2. Convert coverage to relative abundance via Total Sum Scaling (TSS): `relative_abundance = genome_coverage / total_coverage_per_sample`.
3. Classify each retained genome as `core` / `common` / `<group>_specific` / `rare_exploratory`.

**Output**

| File | Format |
|---|---|
| `genome_relative_abundance.tsv` | TSV, samples x genomes, rows sum to 1.0 |
| `genomes_final_filtered_list.txt` | final genome accession list |
| `genome_classification.tsv` | genome_accession, keep_reason/classification |

**Validation:** `rowSums(genome_relative_abundance.tsv)` must equal 1.0 for every sample.

---

## Stage 9 — `08_create_trait_table_final.py`: KEGG Trait Table Generation

**Input**

| Input | Format |
|---|---|
| `map_ko_uniref90.txt` | multi-column TSV, `KO_ID  UniRef90_A  UniRef90_B ...` |
| `*_genefamilies.tsv` (all samples) | HUMAnN3 output (Stage 1) |
| `genomes_final_filtered_list.txt` | final genome catalog (Stage 8) |

**Process:** auto-convert UniRef90 -> UniRef50 (to match HUMAnN3's UniRef50 output), match species-stratified HUMAnN3 entries to the genome catalog, map UniRef IDs -> KO IDs, binarize.

**Output**

| File | Format | Shape |
|---|---|---|
| `trait_table_KEGG.tsv` | TSV, binary | genomes x KO IDs (1 = present, 0 = absent) |
| `kegg_trait_table_stats.txt` | text | KO count, matrix sparsity, mapping rate |

```text
genome_accession        KO:K00001    KO:K00002    KO:K00003
GCA_000010565.1          1            0            1
GCA_000017645.1          0            1            1
```

**Important:** rows must be genomes, columns must be traits. A sample x KO table (rows = SampleID) is **not** valid input for genome-level functional redundancy — see Common Problems in the main README.

---

## Stage 10 — `09_add_gene_names_to_trait_table.py`: Gene Name Annotation

**Input**

| Input | Format |
|---|---|
| `trait_table_KEGG.tsv` (KO IDs) | genome x KO binary matrix (Stage 9) |
| KEGG REST API: `http://rest.kegg.jp/get/{KO_ID}` | live query, rate-limited to 1 req/sec |

**Output**

| File | Format |
|---|---|
| `kegg_gene_annotations.tsv` | columns: `KO_ID`, `Gene_Name`, `Definition`, `Pathways` |
| `trait_table_KEGG_with_names.tsv` | trait table annotated with gene names |

---

## Stage 11 — `10_add_species_names_to_tables.py`: Species Naming

**Input**

| Input | Format |
|---|---|
| `genomes_final_filtered_list.txt` | final genome accession list |
| `genome_reps_filt_annot.tsv.gz` | GTDB species mapping (Stage 0) |

**Naming convention:** `ACCESSION|Species_name` (append `_strainN` for genomes sharing a species).

**Output**

| File | Format |
|---|---|
| `genome_abundance_table_final_with_species.tsv` | genome IDs renamed with species tag |
| `supplementary_genome_mapping.tsv` | accession -> species/strain lookup table, for publication |

**Note:** this step runs *after* the trait table steps intentionally — the plain accession stays the join key through Stages 8-11 so nothing breaks if a species name contains special characters; the readable name is added only for reporting.

---

## Stage 12 — `11_filter_trait_table_for_fred.py`: Filter Trait Table for Functional Redundancy

**Input**

| Input | Format |
|---|---|
| `trait_table_KEGG_with_names.tsv` | genome x KO matrix (Stage 10) |
| `genome_relative_abundance.tsv` | samples x genomes abundance table (Stage 8) |

**Process:** restrict both tables to the intersection of genome IDs.

**Output**

| File | Format |
|---|---|
| `trait_table_KEGG_filtered.tsv` | genome x KO matrix, genome IDs identical to the abundance table |

---

## Stage 13 — `functional_redundancy_analysis.R`: Functional Redundancy Analysis

**Input**

| Input | Format |
|---|---|
| `genome_relative_abundance.tsv` | samples x genomes |
| `trait_table_KEGG_filtered.tsv` | genomes x KO (binary) |
| `metadata.tsv` | SampleID + grouping variables (Bay, Season, Fraction, Salinity_Group) |

**Output**

| File | Format |
|---|---|
| `functional_redundancy_results_R.tsv` | per-sample (or per-group) redundancy metric values |
| `fred_*.png` | comparison plots (fraction, season, bay, salinity) |

---

## Metadata File Format (used from Stage 6 onward)

```text
SampleID          Bay          Season    Fraction    Salinity_Group
CPBay_Spr01G08     Chesapeake   Spring    FL          Low
CPBay_Spr01L08     Chesapeake   Spring    PA          Low
```

`SampleID` values must exactly match the row names/index used in `genome_relative_abundance.tsv`.

---

## Format Rules Summary

- Genome accession is the join key across every table from Stage 2 through Stage 12 — keep it consistent (plain accession, not the species-tagged form, until Stage 11).
- Abundance tables: **rows = samples, columns = genomes.**
- Trait tables: **rows = genomes, columns = traits.** (Opposite orientation from abundance tables — a common source of bugs.)
- Relative abundance tables must sum to 1.0 per sample row.
- Trait tables must be strictly binary (0/1).