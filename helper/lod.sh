#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 1 ]]; then
    echo "Usage: $0 file.tsv [target_len] [panel_len_eff] [conf]"
    exit 1
fi

TSV="$1"
TARGET_LEN="${2:-33000}"
PANEL_LEN_EFF="${3:-110214}"
CONF="${4:-0.95}"

# Extract sample name from filename
# Expecting something like SAMPLE_mapped_features_summary.tsv
sample=$(basename "$TSV" | sed 's/_mapped_features_summary\.tsv$//')

# ---- spanning ruleout function ----
spanning_ruleout() {
    local target_len="$1"
    local panel_len_eff="$2"
    local conf="$3"

    awk -v target_len="$target_len" \
        -v panel_len_eff="$panel_len_eff" \
        -v conf="$conf" '
    {
        len = $1
        diff = len - target_len
        if (diff > 0) {
            p = diff / panel_len_eff
            log_nohit += log(1 - p)
        }
    }
    END {
        if (NR == 0) {
            prob = 0
        } else {
            prob = 1 - exp(log_nohit)
        }
        meets = (prob >= conf ? "TRUE" : "FALSE")
        printf "%s\t%.10g\t%s\n", sample, prob, meets
    }' sample="$sample"
}

count=$(awk -F'\t' '{ sub(/\r$/, "") }
NR==1 {
    # find column indexes
    for (i=1; i<=NF; i++) {
        if ($i == "MappedEstimatedCopies") c1 = i
        if ($i == "ReadLabel") c2 = i
    }
    next
}

{
    # count matches
    if (($c2 == "Complete 4qA") || ($c2 == "Partial distal 4qA" && $c1 != "" && $c1+0 >= 3)) {
        count++
    }
}

END {
    print count + 0   # ensure numeric output
}
' "${TSV}")

if [ "$count" -gt 0 ]; then
    # ---- Extract lengths and compute ----
    lod=$(
        awk -F'\t' 'NR > 1 && $8 == "4qA" { print $3 }' "$TSV" \
        | spanning_ruleout "$TARGET_LEN" "$PANEL_LEN_EFF" "$CONF"
    )

    OUTDIR=$(dirname "$TSV")
    echo $lod > "${OUTDIR}/${sample}_LOD.txt"

    echo "LOD: $lod"
    lod_prob=$(echo $lod | cut -f2 -d" ")
    #
    lod_status=$(echo $lod | cut -f3 -d" ")
    if [ "$lod_status" == "TRUE" ]; then
        echo "✅ Enough data to be $lod_prob confident of negative FSHD (≥ Threshold (0.95))"
    else
        echo "❌ LOD did not meet the threshold of >= 0.95 (Probability = $lod_prob)"
    fi
else
    echo "No 4qA rows with MappedEstimatedCopies > 3"
fi

