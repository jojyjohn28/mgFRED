#!/bin/bash
#SBATCH --job-name=bt2_map_10k_unique
#SBATCH --partition=camplab
#SBATCH --nodes=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=750G
#SBATCH --time=336:00:00
#SBATCH --output=/project/bcampb7/camplab/Jojy/Fl_vs_PA_2026_Jojy/struo2_jan20/humann3_genome_analysis/logs/mapping_top10000_unique_%j.out
#SBATCH --error=/project/bcampb7/camplab/Jojy/Fl_vs_PA_2026_Jojy/struo2_jan20/humann3_genome_analysis/logs/mapping_top10000_unique_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=jojyj@clemson.edu

set -euo pipefail

module load bowtie2/2.5.4
module load samtools/1.21

BASE=/project/bcampb7/camplab/Jojy/Fl_vs_PA_2026_Jojy/struo2_jan20/humann3_genome_analysis
READS_DIR=/project/bcampb7/camplab/0_Raw_Data/Metagenome_estury/Kaiju_classified_reads/R1_R2_bac_ar

INDEX_DIR=${BASE}/genomes_top10000_combined_unique/bowtie2_index
INDEX_NAME=top10000_combined_unique
INDEX_PATH=${INDEX_DIR}/${INDEX_NAME}

OUTPUT_DIR=${BASE}/mapping_results_top10000_unique
THREADS=${SLURM_CPUS_PER_TASK}

mkdir -p ${OUTPUT_DIR}/{bam,logs,coverage}
mkdir -p ${BASE}/logs

echo "================================================================================"
echo "Bowtie2 Mapping to Top10000 UNIQUE Genome Database"
echo "================================================================================"
echo "Job ID: ${SLURM_JOB_ID}"
echo "Node: ${SLURM_NODELIST}"
echo "CPUs: ${THREADS}"
echo "Start time: $(date)"
echo "Index: ${INDEX_PATH}"
echo "Output: ${OUTPUT_DIR}"
echo "================================================================================"

if [ -f "${INDEX_PATH}.1.bt2l" ]; then
    echo "Found large Bowtie2 index"
elif [ -f "${INDEX_PATH}.1.bt2" ]; then
    echo "Found standard Bowtie2 index"
else
    echo "ERROR: Bowtie2 index not found: ${INDEX_PATH}"
    exit 1
fi

N_R1=$(ls ${READS_DIR}/*_R1.fastq 2>/dev/null | wc -l)
N_R2=$(ls ${READS_DIR}/*_R2.fastq 2>/dev/null | wc -l)

echo "R1 files: ${N_R1}"
echo "R2 files: ${N_R2}"

if [ "${N_R1}" -eq 0 ] || [ "${N_R2}" -eq 0 ]; then
    echo "ERROR: Missing read files"
    exit 1
fi

echo -e "Sample\tRaw_R1_reads\tMapped_reads_in_BAM\tBowtie2_alignment_rate_percent" > ${OUTPUT_DIR}/sample_mapping_stats_top10000_unique.tsv

SAMPLES=$(ls ${READS_DIR}/*_R1.fastq | sed 's|.*/||; s/_R1\.fastq$//' | sort)
N_SAMPLES=$(echo "${SAMPLES}" | wc -l)

sample_num=0
failed_samples=0

for sample in ${SAMPLES}
do
    sample_num=$((sample_num + 1))

    echo "================================================================================"
    echo "[${sample_num}/${N_SAMPLES}] Processing ${sample}"
    echo "Time: $(date)"
    echo "================================================================================"

    R1=${READS_DIR}/${sample}_R1.fastq
    R2=${READS_DIR}/${sample}_R2.fastq

    if [ ! -s "${R1}" ] || [ ! -s "${R2}" ]; then
        echo "WARNING: Missing reads for ${sample}, skipping"
        failed_samples=$((failed_samples + 1))
        continue
    fi

    R1_READS=$(awk 'END{print NR/4}' ${R1})
    echo "R1 reads: ${R1_READS}"

    SAM=${OUTPUT_DIR}/bam/${sample}.sam
    BAM=${OUTPUT_DIR}/bam/${sample}.sorted.bam
    LOG=${OUTPUT_DIR}/logs/${sample}_bowtie2.log

    echo "Mapping with Bowtie2"

    bowtie2 \
        -x ${INDEX_PATH} \
        -1 ${R1} \
        -2 ${R2} \
        -S ${SAM} \
        -p ${THREADS} \
        --very-sensitive \
        --no-unal \
        2> ${LOG}

    echo "Converting SAM to sorted BAM"

    samtools view -@ ${THREADS} -bS ${SAM} | \
        samtools sort -@ ${THREADS} -o ${BAM}

    samtools index ${BAM}
    rm -f ${SAM}

    echo "Calculating genome-level coverage"

    samtools depth ${BAM} | \
        awk '{
            genome=$1
            if (match(genome, /genome_id=([^ ]+)/, arr)) {
                genome=arr[1]
            } else if (match(genome, /^([^_]+_[^_]+_[^_]+)__contig_/, arr)) {
                genome=arr[1]
            }
            sum[genome] += $3
            count[genome]++
        }
        END {
            for (g in sum) {
                print g "\t" sum[g]/count[g]
            }
        }' > ${OUTPUT_DIR}/coverage/${sample}_coverage.txt

    MAPPED=$(samtools view -c -F 4 ${BAM})
    ALIGN_RATE=$(grep "overall alignment rate" ${LOG} | awk '{gsub("%","",$1); print $1}')

    echo "Bowtie2 alignment rate: ${ALIGN_RATE}%"
    echo "Mapped alignments in BAM: ${MAPPED}"

    echo -e "${sample}\t${R1_READS}\t${MAPPED}\t${ALIGN_RATE}" >> ${OUTPUT_DIR}/sample_mapping_stats_top10000_unique.tsv

    echo ""
done

echo "================================================================================"
echo "Mapping finished"
echo "Successfully processed: $((sample_num - failed_samples))"
echo "Failed/skipped: ${failed_samples}"
echo "Time: $(date)"
echo "================================================================================"

echo "Creating genome abundance table"

python3 << EOF
import pandas as pd
import glob
import os
from collections import defaultdict

output_dir = "${OUTPUT_DIR}"
coverage_dir = f"{output_dir}/coverage"

coverage_files = glob.glob(f"{coverage_dir}/*_coverage.txt")
print(f"Processing {len(coverage_files)} coverage files")

abundance_data = defaultdict(dict)

for i, cov_file in enumerate(coverage_files, 1):
    sample = os.path.basename(cov_file).replace("_coverage.txt", "")

    if i % 5 == 0:
        print(f"Processed {i}/{len(coverage_files)} coverage files")

    with open(cov_file) as f:
        for line in f:
            parts = line.strip().split("\\t")
            if len(parts) == 2:
                genome, coverage = parts
                try:
                    abundance_data[sample][genome] = float(coverage)
                except Exception:
                    pass

df = pd.DataFrame(abundance_data).T
df = df.fillna(0)

out_table = f"{output_dir}/genome_abundance_table_top10000_unique.tsv"
df.to_csv(out_table, sep="\\t")

summary = {
    "samples": df.shape[0],
    "genomes": df.shape[1],
    "mean_genomes_per_sample": (df > 0).sum(axis=1).mean(),
    "median_genomes_per_sample": (df > 0).sum(axis=1).median(),
    "mean_coverage": df[df > 0].mean().mean() if (df > 0).sum().sum() > 0 else 0,
    "median_coverage": df[df > 0].median().median() if (df > 0).sum().sum() > 0 else 0
}

with open(f"{output_dir}/mapping_summary_top10000_unique.txt", "w") as f:
    f.write("Genome Mapping Summary - Top10000 Unique Combined\\n")
    f.write("="*60 + "\\n\\n")
    f.write(f"Samples mapped: {summary['samples']}\\n")
    f.write(f"Genomes detected: {summary['genomes']}\\n")
    f.write(f"Avg genomes per sample: {summary['mean_genomes_per_sample']:.1f}\\n")
    f.write(f"Median genomes per sample: {summary['median_genomes_per_sample']:.1f}\\n")
    f.write(f"Mean coverage: {summary['mean_coverage']:.2f}x\\n")
    f.write(f"Median coverage: {summary['median_coverage']:.2f}x\\n")

print("Saved:", out_table)
print("Samples:", summary["samples"])
print("Genomes detected:", summary["genomes"])
print("Avg genomes/sample:", round(summary["mean_genomes_per_sample"], 1))
print("Mean coverage:", round(summary["mean_coverage"], 2))
EOF

echo "================================================================================"
echo "TOP10000 UNIQUE MAPPING COMPLETE"
echo "================================================================================"
echo "Output:"
echo "  ${OUTPUT_DIR}/sample_mapping_stats_top10000_unique.tsv"
echo "  ${OUTPUT_DIR}/genome_abundance_table_top10000_unique.tsv"
echo "  ${OUTPUT_DIR}/mapping_summary_top10000_unique.txt"
echo "  ${OUTPUT_DIR}/logs/*_bowtie2.log"
echo "================================================================================"