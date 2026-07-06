#!/bin/bash
# Download Genomes from GTDB-Tk Database (Updated for skani structure)
# Uses your existing GTDB-Tk installation
# Author: Jojy Joseph

set -e

echo "================================================================================"
echo "Extract Genomes from GTDB-Tk Database"
echo "================================================================================"

# ============================================================================
# Configuration
# ============================================================================
GENOME_LIST="genomes_to_download_top5000.txt"  # Change as needed
OUTPUT_DIR="genomes_downloaded"

# GTDB-Tk database location (from your system)
GTDBTK_DATA="/project/bcampb7/camplab/Jojy/MTM2_RoL/gtdbtk_may24/share/gtdbtk-2.4.0/release220"
GTDB_GENOMES_DIR="$GTDBTK_DATA/skani/database"

echo ""
echo "Configuration:"
echo "  Genome list: $GENOME_LIST"
echo "  GTDB data: $GTDBTK_DATA"
echo "  Genomes directory: $GTDB_GENOMES_DIR"
echo "  Output directory: $OUTPUT_DIR"
echo ""

# ============================================================================
# STEP 1: Verify paths
# ============================================================================
echo "[1/4] Verifying GTDB database..."

if [ ! -d "$GTDB_GENOMES_DIR" ]; then
    echo "ERROR: GTDB genomes directory not found: $GTDB_GENOMES_DIR"
    exit 1
fi

# Count available genomes
N_AVAILABLE=$(find "$GTDB_GENOMES_DIR" -name "*.fna.gz" 2>/dev/null | wc -l)
echo "  ✓ GTDB database found"
echo "  ✓ Available genome files: $N_AVAILABLE"
echo ""

# ============================================================================
# STEP 2: Load genome accession list
# ============================================================================
echo "[2/4] Loading genome accession list..."

if [ ! -f "$GENOME_LIST" ]; then
    echo "ERROR: Genome list not found: $GENOME_LIST"
    exit 1
fi

N_GENOMES=$(tail -n +2 "$GENOME_LIST" | wc -l)
echo "  ✓ Genomes to retrieve: $N_GENOMES"

mkdir -p "$OUTPUT_DIR"
cd "$OUTPUT_DIR"

tail -n +2 "../$GENOME_LIST" | cut -f1 > accession_list.txt

echo "  First 5 accessions:"
head -5 accession_list.txt | sed 's/^/    /'
echo ""

# ============================================================================
# STEP 3: Extract genomes from GTDB database
# ============================================================================
echo "[3/4] Extracting genomes from GTDB database..."
echo "  Note: Genomes are in nested subdirectories (GCA/000/008/085/)"
echo ""

mkdir -p genomes_fasta
found=0
missing=0

# Process each accession
while IFS= read -r accession; do
    # Extract the prefix for directory structure
    # GCA_000008085.1 -> GCA/000/008/085/
    prefix=$(echo "$accession" | sed 's/\(GC[AF]\)_\(...\)\(...\)\(...\).*/\1\/\2\/\3\/\4/')
    
    # Full path to genome file
    genome_file="$GTDB_GENOMES_DIR/$prefix/${accession}_genomic.fna.gz"
    
    if [ -f "$genome_file" ]; then
        # Decompress and copy
        gunzip -c "$genome_file" > "genomes_fasta/${accession}.fna"
        found=$((found + 1))
        
        if [ $((found % 100)) -eq 0 ]; then
            echo "    Extracted $found/$N_GENOMES genomes..."
        fi
    else
        # Try alternative locations/naming
        alt_found=false
        
        # Try without version number
        accession_noversion=$(echo "$accession" | sed 's/\.[0-9]*$//')
        prefix_alt=$(echo "$accession_noversion" | sed 's/\(GC[AF]\)_\(...\)\(...\)\(...\).*/\1\/\2\/\3\/\4/')
        genome_file_alt="$GTDB_GENOMES_DIR/$prefix_alt/${accession_noversion}*_genomic.fna.gz"
        
        for file in $genome_file_alt; do
            if [ -f "$file" ]; then
                gunzip -c "$file" > "genomes_fasta/${accession}.fna"
                found=$((found + 1))
                alt_found=true
                break
            fi
        done
        
        if [ "$alt_found" = false ]; then
            # Try searching directly
            search_result=$(find "$GTDB_GENOMES_DIR" -name "${accession}*genomic.fna.gz" 2>/dev/null | head -1)
            if [ -n "$search_result" ] && [ -f "$search_result" ]; then
                gunzip -c "$search_result" > "genomes_fasta/${accession}.fna"
                found=$((found + 1))
            else
                echo "$accession" >> missing_local.txt
                missing=$((missing + 1))
            fi
        fi
    fi
    
done < accession_list.txt

echo ""
echo "  ✓ Successfully extracted: $found genomes"
if [ $missing -gt 0 ]; then
    echo "  ⚠ Missing from GTDB: $missing genomes"
fi
echo ""

# ============================================================================
# STEP 4: Download missing genomes from NCBI (if needed)
# ============================================================================
if [ $missing -gt 0 ] && [ -f missing_local.txt ]; then
    echo "[4/4] Downloading missing genomes from NCBI..."
    echo ""
    
    read -p "Download $missing missing genomes from NCBI? (yes/no): " response
    
    if [ "$response" = "yes" ]; then
        # Check for NCBI datasets
        if ! command -v datasets &> /dev/null; then
            echo "  Installing NCBI datasets tool..."
            wget -q https://ftp.ncbi.nlm.nih.gov/pub/datasets/command-line/v2/linux-amd64/datasets
            chmod +x datasets
            export PATH="$PWD:$PATH"
        fi
        
        # Download in batches
        BATCH_SIZE=500
        N_MISSING=$(wc -l < missing_local.txt)
        TOTAL_BATCHES=$(( (N_MISSING + BATCH_SIZE - 1) / BATCH_SIZE ))
        
        mkdir -p ncbi_batches
        
        for i in $(seq 1 $TOTAL_BATCHES); do
            START=$(( (i - 1) * BATCH_SIZE + 1 ))
            END=$(( i * BATCH_SIZE ))
            [ $END -gt $N_MISSING ] && END=$N_MISSING
            
            BATCH_FILE="ncbi_batches/batch_${i}.txt"
            sed -n "${START},${END}p" missing_local.txt > "$BATCH_FILE"
            
            echo "  [Batch $i/$TOTAL_BATCHES] Downloading genomes $START-$END from NCBI..."
            
            datasets download genome accession \
                --inputfile "$BATCH_FILE" \
                --filename "ncbi_batch_${i}.zip" \
                --include genome 2>&1 | grep -v "^Collecting"
            
            if [ -f "ncbi_batch_${i}.zip" ]; then
                unzip -q "ncbi_batch_${i}.zip" -d "ncbi_batch_${i}_data"
                
                # Extract genomes
                find "ncbi_batch_${i}_data" -name "*.fna" -type f | while read fasta; do
                    acc=$(basename $(dirname "$fasta"))
                    cp "$fasta" "genomes_fasta/${acc}.fna"
                done
                
                rm -rf "ncbi_batch_${i}.zip" "ncbi_batch_${i}_data"
            fi
        done
        
        # Recount
        found=$(ls genomes_fasta/*.fna 2>/dev/null | wc -l)
        missing=$((N_GENOMES - found))
        
        echo ""
        echo "  After NCBI download:"
        echo "    Total retrieved: $found genomes"
        echo "    Still missing: $missing genomes"
        echo ""
    else
        echo "  Skipping NCBI download. Proceeding with $found genomes."
    fi
else
    echo "[4/4] All genomes found in GTDB database - no NCBI download needed!"
    echo ""
fi

# ============================================================================
# Create summary
# ============================================================================
echo "Creating download summary..."

cat > download_summary.txt << EOF
GTDB Genome Extraction Summary
$(date)
================================================================================

Input:
  Genome list: $GENOME_LIST
  Requested genomes: $N_GENOMES

Source:
  GTDB database: $GTDBTK_DATA
  Genome directory: $GTDB_GENOMES_DIR

Output:
  Successfully retrieved: $found genomes
  Missing: $missing genomes
  Success rate: $(echo "scale=1; 100 * $found / $N_GENOMES" | bc)%
  Output directory: genomes_fasta/

Next steps:
  1. Build Bowtie2 index: ./02_build_bowtie2_index.sh
  2. Map reads: ./03_map_reads_bowtie2.sh

EOF

cat download_summary.txt

# Create list of downloaded genomes
ls genomes_fasta/*.fna 2>/dev/null | sed 's|genomes_fasta/||; s|.fna$||' > downloaded_accessions.txt

# Find truly missing genomes
if [ -f missing_local.txt ]; then
    comm -23 <(sort missing_local.txt) <(sort downloaded_accessions.txt) > missing_accessions.txt
fi

echo ""
echo "================================================================================"
echo "EXTRACTION COMPLETE!"
echo "================================================================================"
echo "  Retrieved: $found genomes"
echo "  Missing: $missing genomes"
echo "  Location: $OUTPUT_DIR/genomes_fasta/"
echo ""

if [ $missing -gt 0 ]; then
    echo "Missing genomes saved to: missing_accessions.txt"
    echo "These may be from different GTDB releases or unavailable"
fi

echo ""
echo "Next: Build Bowtie2 index with 02_build_bowtie2_index.sh"
echo "================================================================================"
