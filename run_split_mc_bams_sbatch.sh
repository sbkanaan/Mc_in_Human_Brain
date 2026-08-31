#login
ssh skanaan@rhino02

MANIFEST="/fh/fast/nelson_l/Brain_SeqData/Weinstein_Nelson_BrainMMc/Hum_Prefrontal_gest_adult_cellector/split_bams/Mc_positive_samples_manifest.tsv"

N=$(( $(wc -l < "$MANIFEST") - 1 ))

echo "$N"


## resource specifications are already in the `.sbatch` script
## %4 means only four large BAMs are processed simultaneously
sbatch --array=1-"${N}"%4 /fh/fast/nelson_l/Brain_SeqData/Weinstein_Nelson_BrainMMc/Hum_Prefrontal_gest_adult_cellector/split_bams/split_mc_bams.sbatch

squeue -u skanaan