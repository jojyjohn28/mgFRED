# mgFRed: Metagenome-based Functional Redundancy Pipeline

**mgFRed** is a genome-resolved workflow for quantifying functional redundancy in metagenomic communities. It links **metagenome-derived genome abundance** with **binary functional trait tables** (KEGG Orthology, CAZymes, transporters, or custom trait matrices) to ask how many different genomes carry the same function, and how that changes across ecological gradients.

This pipeline was developed and validated on a size-fractionated, seasonal estuarine metagenome dataset (Chesapeake Bay and Delaware Bay, Spring/Summer/Fall, Free-Living vs. Particle-Attached), but it is written to generalize to any study where genome abundance and genome-level functional traits can be derived.

---

## Overview

mgFRed has four major stages:

1. **Genome selection** — detect genomes from HUMAnN3/GTDB-stratified output, rank by abundance, and select a genome catalog for read mapping.
2. **Genome abundance quantification** — build a Bowtie2 index from the selected genome catalog, map metagenomic reads, aggregate contig-level coverage to genome level, and convert to relative abundance.
3. **Trait table generation** — build a genome × trait (e.g., genome × KEGG KO) binary matrix, with optional gene-name annotation.
4. **Functional redundancy analysis** — combine genome abundance with the trait table and compute redundancy metrics (R, `adiv`), then compare across metadata groups.

Ecological comparisons this pipeline is built to support:

- Free-Living vs. Particle-Attached size fraction
- Season (Spring / Summer / Fall)
- Bay / site (e.g., Chesapeake vs. Delaware)
- Salinity group (Low / Medium / High)

---

## Repository Structure

```text
mgFRed/
├── README.md
├── LICENSE
├── .gitignore
├── docs/
│   ├── genome_selection_strategy.md      # detailed genome selection logic (legacy + expanded)
│   └── input_file_formats.md             # input/output format spec for every stage
├── scripts/
│   ├── SCRIPTS.md                              # inventory of all scripts, purpose, I/O
│   ├── 01_extract_genomes_from_humann3.sh
│   ├── 02_download_genomes_from_gtdbtk_final.sh
│   ├── 03_build_top10000_unique_index.slurm
│   ├── 04_run_bowtie2_mapping_top10000.slurm
│   ├── 05_filter_by_mapping.py
│   ├── 06_create_abundance_plots.py
│   ├── 07_extract_1k_abundance_and_classify.py
│   ├── 08_create_trait_table_final.py
│   ├── 09_add_gene_names_to_trait_table.py
│   ├── 10_add_species_names_to_tables.py
│   └── 11_filter_trait_table_for_fred.py
├── R/
│   └── functional_redundancy_analysis.R
├── examples/
├── results/
└── workflow_notes/
    └── MgFRed.md
```

> Script filenames above match the actual `scripts/` directory. `scripts/SCRIPTS.md` documents what each script does and its expected inputs/outputs.

---

## Reference Run (Manuscript Analysis)

The numbers below are from the completed estuarine analysis and are kept here as a concrete, worked example of the pipeline end-to-end (see `docs/genome_selection_strategy.md` for how this compares to the expanded/recommended strategy).

| Stage | Result |
|---|---|
| Custom GTDB database (STRUO2, GTDB-Tk r220) | 113,104 bacterial + archaeal genomes |
| Metagenome samples | 36 (CPBay & DEBay, Spring/Summer/Fall) |
| HUMAnN3 gene families detected | 335,121 unique UniRef IDs |
| Genomes detected from HUMAnN3 stratification | 25,838 |
| Genomes extracted for mapping (top 2,000 targeted) | 1,824 (91.2% extraction success) |
| Mean Bowtie2 mapping coverage | 76.77x |
| Genomes after coverage + prevalence filtering | 1,821 |
| **Final genome catalog for functional redundancy** | **1,000 genomes** |
| Coverage range (final catalog) | 19.7x – 8,226.4x |
| Prevalence range (final catalog) | 61.1% – 100.0% of samples |
| KEGG KO trait table | 1,000 genomes × ~5,000–15,000 KOs (85–95% sparsity) |

Database used: `/project/bcampb7/camplab/AL_JJ_oct23/struo2_jan20/gtdb_h3/gtdb_for_humann3/uniref50/`

---

## Installation

Clone the repository:

```bash
git clone https://github.com/<your-username>/mgFRed.git
cd mgFRed
```

Create a conda environment:

```bash
conda create -n mgfred python=3.10 pandas numpy scipy matplotlib seaborn biopython -y
conda activate mgfred
```

Install mapping/profiling tools:

```bash
conda install -c bioconda bowtie2 samtools coverm humann -y
```

Install R dependencies:

```r
install.packages(c(
  "tidyverse",
  "vegan",
  "adiv",
  "parallelDist",
  "ggplot2",
  "pheatmap"
))
```

**Tested software versions:** STRUO2 (GTDB-Tk r220), HUMAnN3 3.x, Bowtie2 2.5.4, SAMtools 1.21, Python 3.9+, R 4.x.

---

## Quick-Start Workflow

Full input/output detail for every stage is in [`docs/input_file_formats.md`](docs/input_file_formats.md). Genome selection logic is in [`docs/genome_selection_strategy.md`](docs/genome_selection_strategy.md).

**1. Run HUMAnN3 per sample**

```bash
humann \
  --input sample.fastq.gz \
  --output humann_output/ \
  --threads 32 \
  --protein-database /path/to/uniref50.dmnd \
  --nucleotide-database /path/to/custom_chocophlan
```

**2. Extract detected genomes from HUMAnN3 output**

```bash
bash scripts/01_extract_genomes_from_humann3.sh \
  --humann-dir humann_output/ \
  --out genome_abundance_table_raw.tsv
```

**3. Download genome FASTAs from GTDB-Tk for the detected genomes**

```bash
bash scripts/02_download_genomes_from_gtdbtk_final.sh \
  --genome-list genome_list_all.txt \
  --gtdb-db /path/to/gtdb_release220 \
  --outdir genomes_fasta/
```

**4. Build the Bowtie2 index (top ~10,000 unique genomes)**

```bash
sbatch scripts/03_build_top10000_unique_index.slurm \
  --genomes-dir genomes_fasta/ \
  --out bowtie2_index/mgfred_top10000
```

**5. Map reads to the genome catalog**

```bash
sbatch scripts/04_run_bowtie2_mapping_top10000.slurm \
  --index bowtie2_index/mgfred_top10000 \
  --r1 sample_R1.fastq.gz \
  --r2 sample_R2.fastq.gz \
  --sample Sample01 \
  --outdir mapping_results/
```

**6. Aggregate coverage and filter genomes by mapping quality**

```bash
python scripts/05_filter_by_mapping.py \
  --mapping-dir mapping_results/ \
  --metadata metadata.tsv \
  --outdir results/genome_selection/
```

**7. Rank-abundance / QC plots**

```bash
python scripts/06_create_abundance_plots.py \
  --abundance results/genome_selection/genome_abundance_table.tsv \
  --outdir results/rank_abundance/
```

**8. Select the final ~1,000-genome catalog, convert to relative abundance, and classify (core/common/condition-specific/rare)**

```bash
python scripts/07_extract_1k_abundance_and_classify.py \
  --abundance results/genome_selection/genome_abundance_table.tsv \
  --metadata metadata.tsv \
  --out genome_relative_abundance.tsv
```

**9. Build the KEGG trait table**

```bash
python scripts/08_create_trait_table_final.py \
  --genefamilies humann_output/ \
  --genomes genomes_final_list.txt \
  --mapping map_ko_uniref90.txt \
  --out trait_table_KEGG.tsv
```

**10. Add gene names, then species names**

```bash
python scripts/09_add_gene_names_to_trait_table.py \
  --trait-table trait_table_KEGG.tsv \
  --out trait_table_KEGG_with_names.tsv

python scripts/10_add_species_names_to_tables.py \
  --genomes genomes_final_list.txt \
  --annotation genome_reps_filt_annot.tsv.gz \
  --out genome_abundance_table_final_with_species.tsv
```

**11. Filter the trait table to match the abundance table, then run functional redundancy**

```bash
python scripts/11_filter_trait_table_for_fred.py \
  --trait-table trait_table_KEGG_with_names.tsv \
  --abundance genome_relative_abundance.tsv \
  --out trait_table_KEGG_filtered.tsv
```

```r
source("R/functional_redundancy_analysis.R")
```

---

## Functional Redundancy Analysis

```r
library(tidyverse)
library(adiv)
library(vegan)

abund <- read.delim("genome_relative_abundance.tsv", row.names = 1, check.names = FALSE)
traits <- read.delim("trait_table_KEGG_filtered.tsv", row.names = 1, check.names = FALSE)
metadata <- read.delim("metadata.tsv")

common_genomes <- intersect(colnames(abund), rownames(traits))
abund  <- abund[, common_genomes]
traits <- traits[common_genomes, ]

# Compute functional redundancy metric(s) with adiv here, then compare
# across Fraction / Season / Bay / Salinity_Group with PERMANOVA or
# equivalent group comparisons.
```

Recommended comparisons:

- Fraction: Free-Living vs. Particle-Attached
- Season: Spring vs. Summer vs. Fall
- Bay: Chesapeake vs. Delaware
- Salinity group: Low vs. Medium vs. High

---

## Quality Control Checklist

**Genome abundance QC**
- [ ] Bowtie2 mapping rate checked for every sample
- [ ] BAM files sorted and indexed
- [ ] Contig-to-genome mapping verified
- [ ] Genome-level coverage matrix generated
- [ ] Relative abundance table sums to 1 per sample
- [ ] Low-support genomes flagged
- [ ] Rank-abundance curve saved
- [ ] Prevalence-by-group table saved

**Trait table QC**
- [ ] Rows are genomes, columns are traits
- [ ] Values are binary (0/1)
- [ ] Genome IDs match the abundance table exactly
- [ ] No duplicate genome rows
- [ ] No sample names present as trait table rows
- [ ] Optional gene names added

**Functional redundancy QC**
- [ ] Abundance and trait tables have matching genome sets
- [ ] Metadata sample IDs match abundance table rows
- [ ] Group sizes checked before statistics
- [ ] PERMANOVA/comparison models checked for factors with ≥2 levels
- [ ] Final plots inspected manually

---

## Common Problems

| Problem | Fix |
|---|---|
| Trait table is sample × KO instead of genome × KO | Functional redundancy needs genome-level traits — rebuild with `08_create_trait_table_final.py`, rows must be genome accessions. |
| Too few genomes after filtering | Don't apply a strict prevalence cutoff before mapping; increase `--top-n` to 5,000–10,000; use group-level prevalence instead of overall prevalence; confirm genome accession formatting matches across files. |
| High coverage but low prevalence | Likely a condition-specific genome (fraction/season/bay/salinity-specific) — classify it rather than discard it; see `docs/genome_selection_strategy.md`. |
| Bowtie2 index too large / build fails | Use a high-memory node, split the catalog into batches, map with CoverM instead, reduce catalog size, or drop highly fragmented genomes. |
| Genomes missing from extraction (e.g., 176 of 2,000 not found) | Usually genomes from a different GTDB release than the local genome mirror — confirm the GTDB release version matches. |

---

## Software & Versions

- **STRUO2** — custom database builder (GTDB-Tk release 220)
- **HUMAnN3** 3.x — gene family profiling
- **Bowtie2** 2.5.4 — read mapping
- **SAMtools** 1.21 — BAM processing
- **Python** 3.9+ (pandas, numpy, requests, biopython)
- **R** 4.x (tidyverse, adiv, vegan, parallelDist, ggplot2, pheatmap)

---

## Citations & References

**Methods**
- GTDB-Tk: Chaumeil et al. (2019) *Bioinformatics*
- STRUO2: Roosaare et al. (2023) *Bioinformatics*
- HUMAnN3: Beghini et al. (2021) *eLife*
- Bowtie2: Langmead & Salzberg (2012) *Nature Methods*
- Functional redundancy: Ricotta et al. (2016) *Ecology*; Pavoine & Ricotta (2019) *Theoretical Ecology*
- R package `adiv`: Pavoine (2020) *Methods in Ecology and Evolution*

**Databases**
- GTDB: Parks et al. (2022) *Nucleic Acids Research*
- KEGG: Kanehisa et al. (2023) *Nucleic Acids Research*
- UniRef: Suzek et al. (2015) *Bioinformatics*

If you use this workflow, please cite the GitHub repository and associated DOI once archived on Zenodo:

```text
John, J. mgFRed: Metagenome-based Functional Redundancy Pipeline. GitHub/Zenodo. DOI: <add DOI here>
```

---

## Author

**Jojy John**
Postdoctoral Researcher, Clemson University
Present address: University of Maryland School of Medicine

---

## License

MIT License for code, CC BY 4.0 for documentation. See `LICENSE`.