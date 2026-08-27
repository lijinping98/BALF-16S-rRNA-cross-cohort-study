#!/bin/bash

THREADS=16        
QUALITY_THRESHOLD=20
MIN_LENGTH=100    

mkdir -p fastp_reports cleaned_fastq processing_logs

LOG_FILE="processing_logs/fastp_16S_$(date +%Y%m%d_%H%M%S).log"
SUMMARY_FILE="processing_logs/summary_16S_$(date +%Y%m%d_%H%M%S).csv"

echo "Sample,Input_Reads,Output_Reads,Survival_Rate,GC_Content,Status" > "$SUMMARY_FILE"

{
  echo "========================================"
  echo "FASTP 16S paired-end QC started"
  echo "Time: $(date)"
  echo "========================================"
} | tee "$LOG_FILE"

for R1 in fastq_out/SRR5563312_1.fastq; do

  [ ! -f "$R1" ] && echo "No matching _1.fastq file found" && break
  R2="${R1/_1.fastq/_2.fastq}"

  if [ ! -f "$R2" ]; then
    echo "WARNING: corresponding R2 file not found: $R2, skipping" | tee -a "$LOG_FILE"
    continue
  fi

  SAMPLE=$(basename "$R1" _1.fastq)

  echo "--- Processing sample: $SAMPLE ---" | tee -a "$LOG_FILE"

  fastp \
    -i "$R1" -I "$R2" \
    -o "cleaned_fastq/${SAMPLE}_R1.cleaned.fastq.gz" \
    -O "cleaned_fastq/${SAMPLE}_R2.cleaned.fastq.gz" \
    --thread $THREADS \
    --qualified_quality_phred $QUALITY_THRESHOLD \
    --length_required $MIN_LENGTH \
    --detect_adapter_for_pe \
    --trim_poly_g \
    --html "fastp_reports/${SAMPLE}_report.html" \
    --json "fastp_reports/${SAMPLE}_report.json" \
    2>> "$LOG_FILE"

  if [ $? -eq 0 ]; then
    echo "SUCCESS: $SAMPLE" | tee -a "$LOG_FILE"

    JSON="fastp_reports/${SAMPLE}_report.json"
    if [ -f "$JSON" ]; then
      INPUT_READS=$(jq -r '.summary.before_filtering.total_reads' "$JSON")
      OUTPUT_READS=$(jq -r '.summary.after_filtering.total_reads' "$JSON")
      GC_CONTENT=$(jq -r '.summary.after_filtering.gc_content' "$JSON")
      SURVIVAL=$(echo "scale=2; $OUTPUT_READS*100/$INPUT_READS" | bc)
      echo "$SAMPLE,$INPUT_READS,$OUTPUT_READS,${SURVIVAL}%,$GC_CONTENT%,Success" >> "$SUMMARY_FILE"
    fi
  else
    echo "FAILED: $SAMPLE" | tee -a "$LOG_FILE"
    echo "$SAMPLE,N/A,N/A,N/A,N/A,Failed" >> "$SUMMARY_FILE"
  fi
done

