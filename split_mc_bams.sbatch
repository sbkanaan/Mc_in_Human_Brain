#!/usr/bin/env bash

#SBATCH --job-name=split_Mc_bams
#SBATCH --partition=campus-new
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --output=/fh/fast/nelson_l/Brain_SeqData/Weinstein_Nelson_BrainMMc/Hum_Prefrontal_gest_adult_cellector/split_bams/logs/%A_%a.out
#SBATCH --error=/fh/fast/nelson_l/Brain_SeqData/Weinstein_Nelson_BrainMMc/Hum_Prefrontal_gest_adult_cellector/split_bams/logs/%A_%a.err

set -euo pipefail


# ============================================================
# Configuration
# ============================================================

split_root="/fh/fast/nelson_l/Brain_SeqData/Weinstein_Nelson_BrainMMc/Hum_Prefrontal_gest_adult_cellector/split_bams"

manifest="${split_root}/Mc_positive_samples_manifest.tsv"


# ============================================================
# Load samtools
# ============================================================

ml SAMtools/1.11-GCC-10.2.0


# ============================================================
# Basic checks
# ============================================================

if [[ ! -s "$manifest" ]]; then
    echo "ERROR: manifest not found or empty:"
    echo "  $manifest"
    exit 1
fi

if [[ -z "${SLURM_ARRAY_TASK_ID:-}" ]]; then
    echo "ERROR: this script should be submitted as a SLURM array."
    exit 1
fi


# ============================================================
# Read the manifest row corresponding to this array task
#
# +1 because line 1 is the header
# ============================================================

line_number=$((SLURM_ARRAY_TASK_ID + 1))

line="$(
    awk -v n="$line_number" \
        'NR == n { print; exit }' \
        "$manifest"
)"

if [[ -z "$line" ]]; then
    echo "ERROR: no manifest row for array task ${SLURM_ARRAY_TASK_ID}"
    exit 1
fi


# ============================================================
# Parse manifest columns
#
# Column order must match the R-generated manifest:
#
# 1  obj
# 2  sample_id
# 3  xref
# 4  n_Mc_cells
# 5  n_host_cells
# 6  bam
# 7  Mc_barcodes
# 8  host_barcodes
# 9  all_barcodes
# 10 Mc_bam
# 11 host_bam
# ============================================================

IFS=$'\t' read -r \
    obj \
    sample_id \
    xref \
    n_Mc_cells \
    n_host_cells \
    bam \
    Mc_barcodes \
    host_barcodes \
    all_barcodes \
    Mc_bam \
    host_bam \
    <<< "$line"


# ============================================================
# Report
# ============================================================

echo "============================================================"
echo "Sample       : $sample_id"
echo "xref         : $xref"
echo "Object       : $obj"
echo "Mc cells     : $n_Mc_cells"
echo "Host cells   : $n_host_cells"
echo "Input BAM    : $bam"
echo "Mc BAM       : $Mc_bam"
echo "Host BAM     : $host_bam"
echo "============================================================"


# ============================================================
# Input checks
# ============================================================

for f in \
    "$bam" \
    "$Mc_barcodes" \
    "$host_barcodes" \
    "$all_barcodes"
do
    if [[ ! -s "$f" ]]; then
        echo "ERROR: missing or empty input:"
        echo "  $f"
        exit 1
    fi
done


# ============================================================
# Temporary outputs
# ============================================================

Mc_tmp="${Mc_bam%.bam}.tmp.bam"
host_tmp="${host_bam%.bam}.tmp.bam"

rm -f \
    "$Mc_tmp" \
    "$host_tmp" \
    "${Mc_tmp}.bai" \
    "${host_tmp}.bai"


# ============================================================
# Split BAM in ONE pass through the large source BAM
#
# Stage 1:
#   retain only cells classified by cellector as either
#   Mc or host
#
# Stage 2:
#   Mc barcodes       -> stdout / Mc_tmp
#   everything else  -> host_tmp
#
# Because Stage 1 contains only the union(Mc, host),
# the "-U" output in Stage 2 is exactly the host population.
# ============================================================

echo
echo "Splitting BAM by CB tag..."

samtools view \
    -u \
    -D "CB:${all_barcodes}" \
    "$bam" \
|
samtools view \
    -@ "${SLURM_CPUS_PER_TASK}" \
    -b \
    -D "CB:${Mc_barcodes}" \
    -U "$host_tmp" \
    -o "$Mc_tmp" \
    -


# ============================================================
# Validate BAM structure before committing outputs
# ============================================================

echo
echo "Running samtools quickcheck..."

samtools quickcheck -v \
    "$Mc_tmp" \
    "$host_tmp"


# ============================================================
# Move temporary BAMs into final names
# ============================================================

mv "$Mc_tmp" "$Mc_bam"
mv "$host_tmp" "$host_bam"


# ============================================================
# Index outputs
# ============================================================

echo
echo "Indexing outputs..."

samtools index \
    -@ "${SLURM_CPUS_PER_TASK}" \
    "$Mc_bam"

samtools index \
    -@ "${SLURM_CPUS_PER_TASK}" \
    "$host_bam"


# ============================================================
# Fast QC counts from BAM indexes
# ============================================================

Mc_records="$(
    samtools idxstats "$Mc_bam" |
    awk '{ n += $3 + $4 } END { print n + 0 }'
)"

host_records="$(
    samtools idxstats "$host_bam" |
    awk '{ n += $3 + $4 } END { print n + 0 }'
)"


# ============================================================
# Fail loudly if barcode matching produced an empty BAM
# ============================================================

if [[ "$Mc_records" -eq 0 ]]; then
    echo
    echo "ERROR: Mc BAM contains zero alignment records."
    echo "Likely causes:"
    echo "  - Seurat barcode formatting does not match BAM CB tags"
    echo "  - wrong BAM assigned to sample"
    echo "  - unexpected GEM-well suffix"
    exit 1
fi

if [[ "$host_records" -eq 0 ]]; then
    echo
    echo "ERROR: host BAM contains zero alignment records."
    echo "Likely causes:"
    echo "  - Seurat barcode formatting does not match BAM CB tags"
    echo "  - wrong BAM assigned to sample"
    echo "  - unexpected GEM-well suffix"
    exit 1
fi


# ============================================================
# Write sample-specific QC file
# ============================================================

qc_file="$(dirname "$Mc_bam")/${xref}_split_qc.tsv"

{
    printf "sample_id\txref\tobject\tn_Mc_cells\tn_host_cells\tMc_alignment_records\thost_alignment_records\tinput_bam\tMc_bam\thost_bam\n"

    printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
        "$sample_id" \
        "$xref" \
        "$obj" \
        "$n_Mc_cells" \
        "$n_host_cells" \
        "$Mc_records" \
        "$host_records" \
        "$bam" \
        "$Mc_bam" \
        "$host_bam"
} > "$qc_file"


# ============================================================
# Done
# ============================================================

echo
echo "SUCCESS"
echo "Mc alignment records   : $Mc_records"
echo "Host alignment records : $host_records"
echo "QC file                : $qc_file"
echo