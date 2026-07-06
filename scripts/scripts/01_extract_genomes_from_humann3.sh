#!/bin/bash
# Simple sequential genome extraction
# No parallel, just straightforward extraction
# Author: Jojy Joseph

set -e

echo "================================================================================"
echo "Simple Genome Extraction - Top 2000"
echo "================================================================================"

# Configuration
N_GENOMES=2000
GTDB_DIR="/project/bcampb7/camplab/Jojy/MTM2_RoL/gtdbtk_may24/share/gtdbtk-2.4.0/release220/skani/database"
OUTPUT_DIR="genomes_top${N_GENOMES}"

echo ""
echo "Configuration:"
echo "  Genomes to extract: $N_GENOMES"
echo "  GTDB database: $GTDB_DIR"
echo "  Output: $OUTPUT_DIR"
echo ""

# Check if list exists
if [ ! -f "genomes_top${N_GENOMES}_list.txt" ]; then
    echo "ERROR: genomes_top${N_GENOMES}_list.txt not found"
    echo "Run the filtering step first or use the full script"
    exit 1
fi

# Create output directory
mkdir -p "$OUTPUT_DIR/genomes_fasta"
cd "$OUTPUT_DIR"

# Get accession list
tail -n +2 "../genomes_top${N_GENOMES}_list.txt" | cut -f1 > accession_list.txt
N_TO_EXTRACT=$(wc -l < accession_list.txt)

echo "Starting extraction of $N_TO_EXTRACT genomes..."
echo ""

# Initialize counters
found=0
missing=0
total=0

# Extract each genome
while IFS= read -r accession; do
    total=$((total + 1))
    
    # Remove GTDB prefix (GB_ or RS_)
    clean_acc=$(echo "$accession" | sed 's/^GB_//; s/^RS_//')
    
    # Parse into directory structure: GCA_123456789.1 -> GCA/123/456/789
    if [[ $clean_acc =~ ^(GC[AF])_([0-9]{3})([0-9]{3})([0-9]{3}) ]]; then
        prefix="${BASH_REMATCH[1]}/${BASH_REMATCH[2]}/${BASH_REMATCH[3]}/${BASH_REMATCH[4]}"
        genome_file="$GTDB_DIR/$prefix/${clean_acc}_genomic.fna.gz"
        
        if [ -f "$genome_file" ]; then
            gunzip -c "$genome_file" > "genomes_fasta/${accession}.fna"
            found=$((found + 1))
            
            # Progress update
            if [ $((found % 50)) -eq 0 ]; then
                echo "  Progress: $found/$N_TO_EXTRACT genomes extracted..."
            fi
        else
            # Try to find it with a wildcard search
            search_result=$(find "$GTDB_DIR" -name "${clean_acc}*_genomic.fna.gz" 2>/dev/null | head -1)
            
            if [ -n "$search_result" ] && [ -f "$search_result" ]; then
                gunzip -c "$search_result" > "genomes_fasta/${accession}.fna"
                found=$((found + 1))
                
                if [ $((found % 50)) -eq 0 ]; then
                    echo "  Progress: $found/$N_TO_EXTRACT genomes extracted..."
                fi
            else
                echo "$accession" >> missing.txt
                missing=$((missing + 1))
            fi
        fi
    else
        echo "  ⚠ Could not parse accession: $accession"
        echo "$accession" >> missing.txt
        missing=$((missing + 1))
    fi
    
done < accession_list.txt

echo ""
echo "================================================================================"
echo "EXTRACTION COMPLETE!"
echo "================================================================================"
echo "  Total processed: $total"
echo "  Successfully extracted: $found"
echo "  Missing: $missing"
echo ""

if [ $missing -gt 0 ]; then
    echo "Missing genomes saved to: missing.txt"
fi

# Create summary
cat > extraction_summary.txt << EOF
Genome Extraction Summary
$(date)
================================================================================

Results:
  Requested: $N_TO_EXTRACT genomes
  Extracted: $found genomes
  Missing: $missing genomes
  Success rate: $(echo "scale=1; 100 * $found / $N_TO_EXTRACT" | bc)%

Output:
  Location: genomes_fasta/
  Size: $(du -sh genomes_fasta 2>/dev/null | cut -f1)

Next steps:
  cd ..
  ./02_build_bowtie2_index.sh

EOF

cat extraction_summary.txt

echo ""
echo "Location: $OUTPUT_DIR/genomes_fasta/"
echo "Next: Build Bowtie2 index"
echo "================================================================================"
