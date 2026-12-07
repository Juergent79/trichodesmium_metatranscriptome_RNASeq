#!/bin/bash

# Folder for the raw and processed data
raw_path=/home/aap/mnt/Transcriptomes/Futing/half_ficus/raw/half_ficus/
base_processed=/home/aap/mnt/Transcriptomes/Futing/half_ficus/processed_filtered
ref_path=/home/aap/mnt/Transcriptomes/Futing/half_ficus/metagenome/

#### 1. Mapping + Counting ####

for bt2file in ${ref_path}/*.rev.1.bt2; do
    bt2idx="${bt2file%.rev.1.bt2}"   # strip .rev.1.bt2 → index prefix
    genome=$(basename "$bt2idx" _index)
    
    # Define matching GFF file (same basename as fasta)
    gff=${ref_path}/${genome}_cleaned.gff
    
    if [[ ! -f "$gff" ]]; then
        echo "⚠️  No GFF file found for $genome, skipping featureCounts"
    fi
    
    # Create output folder
    experiment_path=$base_processed/$genome
    mkdir -p "$experiment_path"
    
    echo "=== Mapping reads to $genome ==="
    
    # Loop through all FASTQ files
    for file in ${raw_path}*.fastq.gz; do
        fbase=$(basename "$file")
        
        # Output filenames
        samfile=$experiment_path/${fbase%.fastq.gz}.sam
        bamfile=$experiment_path/${fbase%.fastq.gz}.bam
        bt2log=$experiment_path/${fbase%.fastq.gz}.log
        sorted_bamfile=${bamfile%.bam}_sorted.bam

        echo "Processing $fbase -> $sorted_bamfile"

        # Bowtie2 mapping
        bowtie2 -p 9 --local --no-unal --fr -x "$bt2idx" --interleaved "$file" > "$samfile" 2> "$bt2log"
        
        # Convert SAM → BAM
        samtools view -b -o "$bamfile" "$samfile"
        
        # Sort and index
        samtools sort -o "$sorted_bamfile" "$bamfile"
        samtools index "$sorted_bamfile"
        
        # Clean up intermediates
        rm "$bamfile" "$samfile"

        # --- FeatureCounts step ---
        if [[ -f "$gff" ]]; then
            echo "Running featureCounts for $fbase against $genome"
            featureCounts -p -s 2 -F GTF -t CDS,rRNA,tRNA,tmRNA -g ID -M -O --fraction \
                -a "$gff" \
                -o ${sorted_bamfile%_sorted.bam}_counts.txt "$sorted_bamfile"
        fi
    done
done
