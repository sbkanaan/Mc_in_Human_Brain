#login
ssh skanaan@rhino02

cd ~/001_Projects/15_SeqData
###   if not already made:
#mkdir _CellRanger_Souporcell_OUTS
#mkdir _FASTQ_TAR/Nelson_Weinstein_collab   #transfer the illumina fastq files in .tar format into that dir
#mkdir _R_ANALYSES
#cd _R_ANALYSES
#mkdir rmd res data figs cds
#cd ..
cd ~/001_Projects/15_SeqData/_FASTQ_TAR/Nelson_Weinstein_collab
tar -xvf WeinsteinB4_5GEMX-12_23_42_51.tar          #CHANGE EVERY TIME


#change these variables depending on the run
export fq=~/001_Projects/15_SeqData/_FASTQ_TAR/Nelson_Weinstein_collab/WeinsteinB4_5GEMX-12_23_42_51_done/outs/fastq_path/H2222DRX5       #CHANGE EVERY TIME
#export fq2=/fh/scratch/delete90/furlan_s/demux/221104_VH00738_88_AAANCMLHV/AAANCMLHV/outs/fastq_path/AAANCMLHV  
export id=_CellRanger_Souporcell_OUTS                                                                                               #CHANGE EVERY TIME
export samps=(5JW12 5JW23 5JW42 5JW51)                                                                                 #CHANGE EVERY TIME
printf '%s\n' "${samps[@]}"
#ls -alh $fq #optionally check fastq folder
#ls -alh $fq2 #optionally check fastq folder

#change these depending on genome and protein usage
export transcriptome=/fh/fast/furlan_s/grp/refs/GRCh38/refdata-gex-GRCh38-2020-A
protein_run=false                    # true or false?
export featurefile=/fh/fast/furlan_s/grp/refs/totalseq/TSCv2/features.csv
export PROTtag="_TSCL"

#change this depending on the sample tag and desired merge name for souporcell
export GEXtag="_GEX"
export mergename="merge"

#prepare run
export wd=/home/skanaan/001_Projects/15_SeqData/${id}
mkdir $wd
cd $wd
#rm -R !("archive") #optionally clean folder

#setup environment
ml Python/3.8.6-GCCcore-10.2.0
ml SAMtools/1.11-GCC-10.2.0
ml Singularity/3.5.3

ml R/4.1.1-foss-2020b           # do not load if running souporcell
ml Perl/5.32.0-GCCcore-10.2.0   # do not load if running souporcell
ml CellRanger/8.0.0             # do not load if running souporcell


#####CELLRANGER######
export ALLCELLRANGERRUNS=()
export ALLCELLRANGERJOBS=()

for samp in ${samps[@]}; do
if [ "$protein_run" = true ]; then
  feature_ref_line="ref,${featurefile}"
  samp_CSP="${samp}${PROTtag}"
  antibody_capture_line="${samp_CSP},${fq},any,${samp_CSP},Antibody Capture,"
  antibody_capture_line2="${samp_CSP},${fq2},any,${samp_CSP},Antibody Capture,"
else
  feature_ref_line=""
  antibody_capture_line=""
fi
samp_GEX="${samp}${GEXtag}"
export csv="${wd}/samp_${samp}.csv"
export samp
cat > $csv << EOL
[gene-expression]
ref,$transcriptome
create-bam,true
expect-cells,20000
include-introns

[feature]
$feature_ref_line

[libraries]
fastq_id,fastqs,lanes,physical_library_id,feature_types,subsample_rate
$samp,$fq,any,$samp_GEX,Gene Expression,
$antibody_capture_line
EOL
RUNNUM=$(sbatch -n 1 -c 24 -p campus-new  --mem-per-cpu=21000MB --wrap='cellranger multi --id=$samp \
                   --csv=$csv --localcores=24 --localmem=480')
export ALLCELLRANGERRUNS+="$RUNNUM:"
done
##-M gizmo
squeue -u skanaan
#WORKS! (note, with CellRanger 8.0 create-bam <true or false> is now required in the csv file)#


#####SOUPORCELL######

export id=_CellRanger_Souporcell_OUTS 
export samps=(5JW12 5JW23 5JW42 5JW51) #CHANGE EVERY TIME
printf '%s\n' "${samps[@]}"

# make sure Singularity is module loaded:
for samp in ${samps[@]}; do
export REF=/shared/biodata/reference/iGenomes/Homo_sapiens/UCSC/hg38/Sequence/WholeGenomeFasta/genome.fa   #your reference genome
export VCF=/fh/fast/furlan_s/grp/refs/vcf/GRCh38/filtered_2p_1kgenomes_chr.vcf                             # a priori SNP list
export sif=/fh/fast/furlan_s/grp/lib/souporcell/souporcell_latest.sif
export SINGULARITY_BINDPATH="/fh/scratch,/fh/fast,/shared"
export BAM=/home/skanaan/001_Projects/15_SeqData/${id}/${samp}/outs/per_sample_outs/${samp}/count/sample_alignments.bam        # Bam files
export OUT=/home/skanaan/001_Projects/15_SeqData/${id}/${samp}                                                                 #project dir
export BC=/home/skanaan/001_Projects/15_SeqData/${id}/${samp}/outs/per_sample_outs/${samp}/count/sample_filtered_feature_bc_matrix/barcodes.tsv.gz     #cell-associated barcodes
export K=1                                                                               #some number of genotypes in your sample
export OUTDIR=$OUT/souporcell_${K}                                                       #souporcell run name
mkdir -p $OUTDIR
cd $OUT

echo $REF
echo $sif
echo $BAM
echo $OUT
echo $OUTDIR
sbatch -n 1 -c 35 -p campus-new --mem-per-cpu=16000MB --wrap='singularity exec $sif souporcell_pipeline.py \
                  -i $BAM -b $BC -f $REF --common_variants $VCF \
                  -t 35 -o $OUTDIR -k $K --ignore True --skip_remap True' 
done
squeue -u skanaan

# next, run this chunk:
for samp in ${samps[@]}; do
  export ks=(1 2 3 4 5 6 7 8)
  for k in ${ks[@]}; do
    export K=$k
    export BAM=/home/skanaan/001_Projects/15_SeqData/${id}/${samp}/outs/per_sample_outs/${samp}/count/sample_alignments.bam      # Bam files
    export REF=/shared/biodata/reference/iGenomes/Homo_sapiens/UCSC/hg38/Sequence/WholeGenomeFasta/genome.fa                     #your reference genome
    export VCF=/fh/fast/furlan_s/grp/refs/vcf/GRCh38/filtered_2p_1kgenomes_chr.vcf                                               # a priori SNP list
    export sif=/fh/fast/furlan_s/grp/lib/souporcell/souporcell_latest.sif
    export SINGULARITY_BINDPATH="/fh/scratch,/fh/fast,/shared"
    export BC=/home/skanaan/001_Projects/15_SeqData/${id}/${samp}/outs/per_sample_outs/${samp}/count/sample_filtered_feature_bc_matrix/barcodes.tsv.gz  #cell-associated barcodes
    export OUT=/home/skanaan/001_Projects/15_SeqData/${id}/${samp}                                                               #project dir
    export OUTDIR=${OUT}/souporcell_${K}
    mkdir -p $OUTDIR
    cd $OUT
    RUNNUM=$(sbatch -n 1 -c 35 -p campus-new --mem-per-cpu=16000MB --wrap='singularity exec $sif /opt/souporcell/souporcell/target/release/souporcell -a souporcell_1/alt.mtx -r souporcell_1/ref.mtx -b $BC --min_alt 2 --min_ref 2 -k $K -t 35 > $OUTDIR/clusters_tmp.tsv 2> $OUTDIR/log.tsv')
    LASTRUNTEMP="${RUNNUM//'Submitted batch job '}"
    export LASTRUN2="${LASTRUNTEMP//' on cluster gizmo'}"
    sbatch -n 1 -c 1 -p campus-new  --dependency=afterok:$LASTRUN2 --mem-per-cpu=16000MB --wrap='singularity exec $sif troublet -a souporcell_1/alt.mtx -r souporcell_1/ref.mtx --clusters $OUTDIR/clusters_tmp.tsv > $OUTDIR/clusters.tsv'
  done
done
squeue -u skanaan
#scancel -u skanaan

## to check if some files exist
if [ -f $REF ]; then
  echo "File exists."
fi
if [ -f $VCF ]; then
  echo "File exists."
fi
if [ -f $sif ]; then
  echo "File exists."
fi


#### DOWNLOAD CELLECTOR AND DEPENDENCIES #####

# install, do this once:
mkdir ~/develop/cellector
cd ~/develop/cellector
git clone https://github.com/wheaton5/cellector.git
cd cellector/cellector
cargo build --release
cd ..
cd combiner
cargo build --release
cd ..
./cellector_pipeline.py -h # test if it runs

#install vartrix dependency
cd ~/develop
git clone https://github.com/10XGenomics/vartrix.git
cd vartrix
cargo build --release
~/develop/vartrix/target/release/vartrix --version ## test if it runs
cp ~/develop/vartrix/target/release/vartrix ~/.local/bin
vartrix --version ## test if it runs

#install python dependencies
#pip install numpy
#pip install vartrix #not sure we need this


##### RUN CELLECTOR ######

export PATH=/home/skanaan/.local/bin:$PATH
#ml Python/3.9.6-GCCcore-11.2.0
ml SAMtools/1.15.1-GCC-11.2.0   # couldn't find a GCCcore-9.3.0 version of it on our cluster
ml pyfaidx/0.7.0-GCCcore-11.2.0  # couldn't find a GCCcore-9.3.0 version of it on our cluster
ml BEDTools/2.29.2-GCC-9.3.0
ml Python/3.8.2-GCCcore-9.3.0 #unfortunately, 3.8.2-GCCcore-9.3.0 is needed here to activate module 'numpy' intalled in /home/skanaan/.local/bin


export id=_CellRanger_Souporcell_OUTS 
export samps=(5JW12 5JW23 5JW42 5JW51 JW7 JW12 JW13 JW14 JW17 JW23 JW40 JW42 JW42b JW44 JW44b) #CHANGE EVERY TIME
printf '%s\n' "${samps[@]}"


for samp in ${samps[@]}; do
export REF=/shared/biodata/reference/iGenomes/Homo_sapiens/UCSC/hg38/Sequence/WholeGenomeFasta/genome.fa   #your reference genome
export VCF=/fh/fast/furlan_s/grp/refs/vcf/GRCh38/filtered_2p_1kgenomes_chr.vcf                             # a priori SNP list
#export sif=/fh/fast/furlan_s/grp/lib/souporcell/souporcell_latest.sif
export SINGULARITY_BINDPATH="/fh/scratch,/fh/fast,/shared"
export BAM=/home/skanaan/001_Projects/15_SeqData/${id}/${samp}/outs/per_sample_outs/${samp}/count/sample_alignments.bam        # Bam files
export OUT=/home/skanaan/001_Projects/15_SeqData/${id}/${samp}                                                                 #project dir
export BC=/home/skanaan/001_Projects/15_SeqData/${id}/${samp}/outs/per_sample_outs/${samp}/count/sample_filtered_feature_bc_matrix/barcodes.tsv.gz     #cell-associated barcodes
export cor=32
#export K=1                                                                               #some number of genotypes in your sample
export OUTDIR=$OUT/cellector                                                      #souporcell run name
mkdir -p $OUTDIR
cd $OUT
rm -R slurm*

sbatch -n 1 -c $cor -p campus-new --mem-per-cpu=16000MB --wrap='~/develop/cellector/cellector/cellector_pipeline.py \
                  -i $BAM -b $BC -f $REF --common_variants $VCF \
                  -t $cor -o $OUTDIR --ignore True --cellector_binary ~/develop/cellector/cellector/cellector/target/release/cellector --souporcell_binary /fh/fast/furlan_s/grp/lib/souporcell' 
done
squeue -u skanaan


### COPY CELLECTOR ASSIGNMENTS ###

export id=_CellRanger_Souporcell_OUTS 
export samps=(5JW12 5JW23 5JW42 5JW51 JW7 JW12 JW13 JW14 JW17 JW23 JW40 JW42 JW42b JW44 JW44b) #CHANGE EVERY TIME
printf '%s\n' "${samps[@]}"
export copydir=/home/skanaan/001_Projects/15_SeqData/_R_ANALYSES/data/cellector_assign
mkdir $copydir
cd $copydir

for samp in ${samps[@]}; do
  export CEL=/home/skanaan/001_Projects/15_SeqData/${id}/${samp}/cellector/cellector_assignments.tsv
  export CELCOPY=$copydir/${samp}_cellector_assignments.tsv
  sbatch -n 1 -c 1 -p campus-new --mem-per-cpu=16000MB --wrap='cp $CEL $CELCOPY'
done
squeue -u skanaan

rm -R slurm*

# copy full contents of cellector dirs intead:
export id=_CellRanger_Souporcell_OUTS 
export samps=(5JW12 5JW23 5JW42 5JW51 JW7 JW12 JW13 JW14 JW17 JW23 JW40 JW42 JW42b JW44 JW44b) #CHANGE EVERY TIME
printf '%s\n' "${samps[@]}"
export copydir=/home/skanaan/001_Projects/15_SeqData/CellectorData_to_Haynes
mkdir $copydir
cd $copydir

for samp in ${samps[@]}; do
  export CEL=/home/skanaan/001_Projects/15_SeqData/${id}/${samp}/cellector/
  export CELCOPY=$copydir/${samp}/
  mkdir -p $CELCOPY
  sbatch -n 1 -c 1 -p campus-new --mem-per-cpu=16000MB --wrap='cp -r $CEL $CELCOPY'
done
squeue -u skanaan

rm -R slurm*

#send them to Haynes via Furlan Lab's s3 bucket:
ml awscli/2.17.54-GCCcore-12.3.0
aws --version #(must be ≥ 2)

# assuming  --profile DataUserAccess-820470506291 has been created. if not do it in `aws configure sso`
aws sso login --profile DataUserAccess-820470506291
aws s3 ls --profile DataUserAccess-820470506291

# looking at files in the Furlan Lab S3 bucket
aws s3 ls s3://fh-pi-furlan-s-eco-public/ --profile DataUserAccess-820470506291
aws s3 ls s3://fh-pi-furlan-s-eco-public/furlanheaton/ --profile DataUserAccess-820470506291

# copying the files into a new directory in the s3 bucket 
cd $copydir
aws s3 sync . s3://fh-pi-furlan-s-eco-public/furlanheaton/Brain_Mc_project_cellector_files/ --profile DataUserAccess-820470506291
aws s3 ls s3://fh-pi-furlan-s-eco-public/furlanheaton/Brain_Mc_project_cellector_files/ --profile DataUserAccess-820470506291

# delete this copy directory to reduce data bloating
cd ..
rm -R $copydir
# done!
