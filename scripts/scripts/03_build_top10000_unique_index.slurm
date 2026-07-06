#!/bin/bash
#SBATCH --job-name=bt2_10k_unique
#SBATCH --partition=camplab
#SBATCH --nodes=1
#SBATCH --cpus-per-task=24
#SBATCH --mem=350G
#SBATCH --time=72:00:00
#SBATCH -o /project/bcampb7/camplab/Jojy/Fl_vs_PA_2026_Jojy/struo2_jan20/humann3_genome_analysis/logs/build_10k_unique_%j.out
#SBATCH -e /project/bcampb7/camplab/Jojy/Fl_vs_PA_2026_Jojy/struo2_jan20/humann3_genome_analysis/logs/build_10k_unique_%j.err
set -euo pipefail

module load bowtie2/2.5.4

BASE=/project/bcampb7/camplab/Jojy/Fl_vs_PA_2026_Jojy/struo2_jan20/humann3_genome_analysis

OUTDIR=${BASE}/genomes_top10000_combined_unique
FASTA=${OUTDIR}/top10000_combined_unique.fna
INDEXDIR=${OUTDIR}/bowtie2_index
INDEX=${INDEXDIR}/top10000_combined_unique

mkdir -p ${INDEXDIR} ${BASE}/logs

echo "Building Bowtie2 index from UNIQUE contig FASTA"
date

echo "FASTA:"
ls -lh ${FASTA}

echo "Genome count:"
cut -f2 ${OUTDIR}/contig_to_genome_map.tsv | tail -n +2 | sort -u | wc -l

echo "Contig count:"
grep -c "^>" ${FASTA}

echo "Index prefix:"
echo ${INDEX}

bowtie2-build \
  --threads 24 \
  ${FASTA} \
  ${INDEX}

echo "Bowtie2 index complete"
date

ls -lh ${INDEXDIR}
