#!/usr/bin/env bash
set -euo pipefail

CDS="${1:?Usage: $0 <orig.cds> <XP_XM.tsv>}"
MAPS="${2:?Usage: $0 <orig.cds> <XP_XM.tsv>}"

OUT="${CDS/.orig/}"

echo "[INFO] input : $CDS"
echo "[INFO] map   : $MAPS"
echo "[INFO] output: $OUT"

awk '
BEGIN {
    FS = OFS = "\t"
}

# MAP file: XP \t XM
FNR == NR {
    xp = $1
    xm = $2
    sub(/^rna-/, "", xm)
    if (xp != "" && xm != "") {
        xp2xm[xp] = xm
    }
    next
}

/^>/ {
    line = substr($0, 2)

    # first token from original header
    split(line, a, /[ \t]+/)
    orig_id = a[1]

    # extract protein_id=XP_... from the bracket annotation
    xp = ""
    if (match(line, /\[protein_id=XP_[^]]+\]/)) {
        xp = substr(line, RSTART, RLENGTH)
        sub(/^\[protein_id=/, "", xp)
        sub(/\]$/, "", xp)
    }

    # if mapping exists, replace with XM id
    if (xp != "" && (xp in xp2xm)) {
        print ">" xp2xm[xp], orig_id
    } else if (xp != "") {
        # fallback: keep XP if not found in map
        print ">" xp, orig_id
    } else {
        # fallback: keep original first token if protein_id missing
        print ">" orig_id
    }
    next
}

{
    print
}
' "$MAPS" "$CDS" > "$OUT"