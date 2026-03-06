#!/usr/bin/env bash 
set -euo pipefail 

# Usage: # bash scripts/download_one.sh GCF_964194025.1 cmacro 
GENOME="${1:?Need genome accession (e.g., GCF_964194025.1)}" 
NAME="${2:?Need short name (e.g., cmacro)}" 
ACC_UNDER="${GENOME//./_}" 

echo "genome    : $GENOME"
echo "name      : $NAME"

########## create directories for data and logs 
OUTDIR="./data/${NAME}.${ACC_UNDER}" 
LOGDIR="./logs" 
mkdir -p "$OUTDIR" "$LOGDIR" 
LOGFILE="${LOGDIR}/download_${NAME}_${GENOME//./_}.log" 

########## check if datasets is installed 
if ! command -v datasets >/dev/null 2>&1; then 
    echo "[ERROR] 'datasets' command not found. Install NCBI datasets CLI first." >&2 
    exit 1 
fi 
########## download data 
ZIP="${OUTDIR}/${NAME}.${GENOME//./_}.ncbi.zip" 
echo "[INFO] Downloading ${NAME} (${GENOME}) -> ${ZIP}" | tee -a "$LOGFILE" 
datasets download genome accession $GENOME --include gff3,gtf,rna,cds,protein,genome,seq-report --filename "$ZIP" 2>&1 | tee -a "$LOGFILE" 

echo "[INFO] Unzipping..." | tee -a "$LOGFILE" 
unzip -q -o "$ZIP" -d "$OUTDIR" 2>&1 | tee -a "$LOGFILE" 

echo "[INFO] Done. Output dir: $OUTDIR" | tee -a "$LOGFILE" 

########## cleanup data directories 
echo "[INFO] Cleaning directory structure..." | tee -a "$LOGFILE" 

INNER="${OUTDIR}/ncbi_dataset/data/${GENOME}" 

# check nested directory exists 
if [[ ! -d "$INNER" ]]; then 
    echo "[ERROR] Expected directory not found: $INNER" | tee -a "$LOGFILE" >&2 
    exit 2 
fi 

# move actual dataset files 
mv "$INNER"/* "$OUTDIR/" 

# remove leftover 
rm -rf "$OUTDIR/ncbi_dataset" 
rm -f "$ZIP" 

echo "[INFO] Dataset cleaned: $OUTDIR" | tee -a "$LOGFILE"