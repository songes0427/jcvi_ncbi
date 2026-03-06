#!/usr/bin/env bash
set -euo pipefail

GFF="${1:?Usage: $0 <genomic.gff[.gz]> [out.tsv]}"
OUT="${2:-$(basename "${GFF%.gz}" .gff).XP_XM.tsv}"

# read command (gz or plain)
if [[ "$GFF" == *.gz ]]; then
  IN_CMD=(gzip -dc -- "$GFF")
else
  IN_CMD=(cat -- "$GFF")
fi

"${IN_CMD[@]}" | awk -F'\t' '
BEGIN{ OFS="\t" }
# skip comments / malformed
/^#/ { next }
NF < 9 { next }

$3=="CDS"{
  attr=$9
  n=split(attr, f, ";")
  xp=""; parent=""

  for(i=1;i<=n;i++){
    if(f[i] ~ /^protein_id=/){
      sub(/^protein_id=/, "", f[i]); xp=f[i]
    } else if(f[i] ~ /^Parent=/){
      sub(/^Parent=/, "", f[i]); parent=f[i]
    }
  }

  # If Parent has multiple entries, take first
  split(parent, p, ","); parent=p[1]

  # normalize Parent: rna-XM_... -> XM_...
  sub(/^rna-/, "", parent)

  if(xp!="" && parent!="") print xp, parent
}' | sort -u > "$OUT"

echo "[OK] wrote: $OUT" >&2