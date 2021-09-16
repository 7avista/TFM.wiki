###################################
# CONCATENATE ROUNDS OF SEQUENCES #
###################################

# Create a list of first sequence files by round to concatenate

cd /dades/home/aredondo/Projects/HD/seqfiles1/
ls *.fastq.gz > ../fastq/list.txt


# Copy of seqfiles 1 & 2 folders

mkdir fastq
cp seqfiles1/*.gz fastq/
cp seqfiles2/*.gz fastq/
cd fastq/


# Concatenate

cd /dades/home/aredondo/Projects/HD/fastq/

cut -d '.' -f1 list.txt |\
while read f; do
   zcat "$f".fastq.gz "$f"_R1_001.fastq.gz | gzip > "$f".all.fastq.gz
done


#################################################
### CHECK INTEGRITY OF CONCATENATED SEQUENCES ###
#################################################

## Calculation on input sequences
# List initial files to concatenate

ls  -x -T2 -I "*.txt" -I  "*all*" -I "processed" > summary.ini.txt

# compute counts and length of decompressed input files without overwriting as sorted by ls

ls   -I "*.txt" -I  "*all*" -I "processed"|
while read filenames; do
     gzip -dc "$filenames" |
     awk 'NR%4==2{c++; l+=length($1)}
          END{
                print c;  print l
              }' >> summary.cl1.txt
done 


# for each file counts and length in the same line | sum counts and length of decompressed concatenated files

awk '{ if(NR % 2) { printf $0 " " } else { print $0 } }' summary.cl1.txt | 
awk 'NR%2 { split($0, a) ; next }
  { for (i=1; i<=NF; i++) printf " %d", a[i]+$i ; print "" }' | 
  sed -e 's/^[ \t]*//' > summary.cl2.txt


# merge files with both input filenames and their sum of counts and length 

paste -d \\n summary.ini.txt summary.cl2.txt > summary.initial.txt

#----------

## Calculation on output sequences
# List final files to concatenate

ls  *all*.gz > summary.fi.txt

# compute counts and length of decompressed output files without overwriting as sorted by ls

ls   *all*.gz |\
while read filenames; do
    gzip -dc "$filenames" |
     awk 'NR%4==2{c++; l+=length($0)}
          END{
                print c; print l
              }' >> summary.cl.end.txt
done


# for each file counts and length in the same line | sum counts and length of decompressed concatenated files

cat summary.cl.end.txt | awk '{ if(NR % 2) { printf $0 " " } else { print $0 } }' > summary.end.txt


# merge files with both output filenames and their joint sum of counts and length 

paste -d \\n summary.fi.txt summary.end.txt > summary.final.txt

#----------------

## Compute comparison
# Report differences between files [First check]

diff --suppress-common-lines summary.cl2.txt summary.end.txt 
### None


# Check if all bytes are identical [Second check]

chk1=`cksum summary.cl2.txt | awk -F" " '{print $1}'`
chk2=`cksum summary.end.txt | awk -F" " '{print $1}'`
if [ $chk1 -eq $chk2 ]
then
  echo "File is identical"
else
  echo "File is not identical"
fi

### FILE IS IDENTICAL


# Paste sum of inputs and visually compare to wc -cl of final "all" files [Third check: summary]

paste -d ' ' summary.initial.txt summary.final.txt > comparative.summary.txt


####################
# ADAPTER TRIMMING #
####################

mkdir fastq/processed

module load bcbio/1.2.5

###############
# construct loop to trim adapter from each sequence file
# using FastQC, the adapter found is RNA PCR Primer, index 1

ADAPTER=AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC

for i in $(\ls -d *all.fastq.gz)
 do
  cutadapt -O 8 -m 17 --adapter=$ADAPTER --untrimmed-output=processed/long_$i --too-short-output=processed/too_short_$I -o processed/short_$i $i
 done

 ### -------------------------------------------------------------------------
 ### Cutadapt removes adapter sequences from high-throughput sequencing reads.
 ###  -O 8 -m 17 : --overlap=MINLENGTH --minimum-length=LENGTH
 ### --untrimmed-output=FILE Write reads that do not contain any adapter to FILE
 ### --too-short-output=FILE Write reads that are too short (according to length
 ###                 specified by -m) to FILE. Default: discard reads
 ### -o output inside folder processed
 ### -------------------------------------------------------------------------


#######################
# SEQCLUSTER ANALYSIS #
#######################

cd /dades/home/aredondo/Projects/HD/fastq/processed/

for f in *fastq.gz; do
   mv -- "$f" "${f:0: -29}.fastq.gz"
done

### -------------------------------------------------------------------------
### -- backup[=CONTROL]
###        make a backup of each existing destination file
### --untrimmed-output=FILE Write reads that do not contain any adapter to FILE
### --too-short-output=FILE Write reads that are too short (according to length
###                 specified by -m) to FILE. Default: discard reads
### -o output inside folder processed
### -------------------------------------------------------------------------

module unload bcbio/1.2.5


###############
# collapse reads

### To reduce computational time, I recommend to collapse sequences, also it would help to apply filters based on abundances. 
### Like removing sequences that appear only once.
### The new quality values are the average of each of the sequence collapse.
### seqcluster collapse --help

module load Anaconda2
source activate seqcluster2018

for i in $(\ls -d short*)
 do
  seqcluster collapse -f $i -o collapse
 done

### -------------------------------------------------------------------------
### -f FASTQ, --fastq FASTQ (fastq file)
### -o output file
### -------------------------------------------------------------------------


###############
# prepare samples

cd /dades/home/aredondo/Projects/HD/fastq/processed/collapse

# For this project I have mannually constructed file_w_samples

# create the file_w_samples
for i in $(\ls -d *fastq)
 do
  FILENAME=$i
  AUXI1="${FILENAME//_trimmed.fastq}"
  echo -e "$i\t$AUXI1" >> file_w_samples
 done

### -------------------------------------------------------------------------
### echo -e: enable interpretation of backslash escapes
### list all filenames and asigns them variable i
### defines an auxiliar variable for which the part trimmed.fastq is substituted for nothing
### prints each filename and tabulation and the short auxiliar variable in a new file
### -------------------------------------------------------------------------
 
seqcluster prepare -c file_w_samples -o res --minl 17 --minc 2 --maxl 45 --min-shared 2

# INFO Creating matrix with unique sequences
# INFO Filtering: min counts 2, min size 17, max size 45, min shared 2
# INFO Total skipped due to --min-shared parameter (2) : 3357711
# INFO Finish preprocessing. Get a sorted BAM file of seqs.fa and run seqcluster cluster.

### -------------------------------------------------------------------------
### seqcluster prepare [-h] -c CONFIG -o OUT [-l MINL] [-u MAXL] [-e MINC]
###                    [--min-shared MIN_SHARED] [-d] [-vd]
### -c CONFIG, --conf CONFIG : file with config file:
###                     1st column:path_to_fasta_file ;
###                     2nd column:name
### -o OUT, --out OUT     output dir
### -l MINL, --minl MINL  minimum length
### -e MINC, --minc MINC  minimum counts
### -u MAXL, --maxl MAXL  maximum length
### --min-shared MIN_SHARED: minimum shamples with same sequences 
### short snRNAs are of 22 ntds approx, but here we are considering from 17 to 45
### at least 2 samples with same seq and with at least 2 counts
### it does create the folder res (results)
###
### Look at: cat stats_prepare.tsv; run.log, and trace.log when finished!!!!!
###          head seqs.fasq, seqs.ma 
### -------------------------------------------------------------------------

###############

# alignment

source deactivate seqcluster2018
module unload Anaconda2

module load bcbio

STAR --genomeDir /dades/easybuild/software/bcbio/1.2.5/genomes/Hsapiens/hg19/star --readFilesIn res/seqs.fastq --alignIntronMax 1  --outFilterMultimapNmax 1000 --outSAMattributes NH HI NM --outSAMtype BAM SortedByCoordinate

module unload bcbio

### -------------------------------------------------------------------------
### 3 Running mapping jobs.
### --genomeDir   : /path/to/genomeDir  
###                 specifies path to the genome directory where genome indices where generated
### --readFilesIn  : /path/to/read1 [/path/to/read2 ]
### --alignIntronMax 1 : maximum intron length             
### --outFilterMultimapNmax 1000     
###               max number of multiple alignments allowed for a read: 
###               if exceeded, the read is considered unmapped
### --outSAMattributes NH HI NM
###               have standard meaning as defined in the SAM format specifications.
###               NH: Number of reported alignments that contain the query in the current record 
###               HI: Query hit index
###               NM: Edit distance to the reference
### --outSAMtype BAM SortedByCoordinate
###               output sorted by coordinate Aligned.sortedByCoord.out.bam file, similar to samtools
###               sort command.
### 
### The output is: Aligned.sortedByCoord.out.bam
### -------------------------------------------------------------------------


###############
# clustering

mv Aligned.sortedByCoord.out.bam res/


module load bcbio
module load Anaconda2

/dades/easybuild/software/Anaconda2/5.3.0/envs/seqcluster2018/bin/seqcluster cluster -a res/Aligned.sortedByCoord.out.bam  -m res/seqs.ma -g /dades/easybuild/software/bcbio/1.2.5/genomes/Hsapiens/hg19/srnaseq/srna-transcripts.gtf,/dades/easybuild/software/bcbio/1.2.5/genomes/Hsapiens/hg19/srnaseq/mirbase.gff3 -o res/cluster -ref /dades/easybuild/software/bcbio/1.2.5/genomes/Hsapiens/hg19/seq/hg19.fa


### -------------------------------------------------------------------------
### seqcluster cluster
### seqcluster cluster [-h] -a AFILE -m FFILE [-g GTF] [-b BED] -o OUT
###                       [-ref REF] [--mask MASK] [-d] [-vd] [-s]
###                       [--non-un-gl] [--method {most-voted,split,bayes}]
###                       [--similar SIMILAR] [--min_seqs MIN_SEQS] [--db DB]
###                       [--feature_id FEATURE_ID]
###
### -a AFILE, --afile AFILE
###                       aligned file in bam format
### -m FFILE, --ma FFILE  matrix file with sequences and counts for each sample
### -g GTF, --gtf GTF     annotate with gtf_file. It will use the 3rd column as
###                       the tag to annotate chr1 source intergenic 1 11503 . + .
### -b BED, --bed BED     annotate with bed_file. It will use the 4rd column as
###                       the tag to annotate chr1 157783 157886 snRNA 0 -
### -o OUT, --out OUT     output dir
### -ref REF              reference fasta
### 
### The output is: Aligned.sortedByCoord.out.bam
### -------------------------------------------------------------------------

#............................................................................
    # Output info:
    # INFO Total genome with sequences: 0.00070471
    # INFO Parsing matrix file
    # INFO counts after: 173332370
    # INFO # sequences after: 1109317
    # INFO Cleaning bam file
    # INFO counts after: 68475961
    # INFO # sequences after: 325016
    # INFO Parsing aligned file
    # INFO Merging sequences
    # INFO Creating clusters
    # INFO 110490 Clusters read
    # INFO Creating meta-clusters based on shared sequences: 325016
    # INFO 2089 metaclusters from 192373 sequences
    # INFO 2089 clusters found
    # INFO counts after: 68475961
    # INFO # sequences after: 325016
    # INFO Solving multi-mapping events in the network of clusters
    # INFO Number of loci: 110490
    # INFO seqs in clusters 185772
    # INFO Clusters too long to be analized: 0
    # INFO Number of clusters removed because low number of reads: 915
    # INFO Number of clusters with conflicts: 483
    # INFO counts after: 60754275
    # INFO # sequences after: 185772
    # INFO Clusters up to 3126
    # INFO Creating bed file
    # INFO Annotating clusters
    # INFO Using /dades/easybuild/software/bcbio/1.2.5/genomes/Hsapiens/hg19/srnaseq/srna-transcripts.gtf
    # INFO Using /dades/easybuild/software/bcbio/1.2.5/genomes/Hsapiens/hg19/srnaseq/mirbase.gff3
    # INFO Creating json and count matrix
    # INFO Output file in: res/cluster
#................................................................................
    
###############

# interactive html report

cd res/cluster/

module unload bcbio
source activate seqcluster_devel
seqcluster report -j seqcluster.json -o report -r /dades/easybuild/software/bcbio/1.2.5/genomes/Hsapiens/hg19/seq/hg19.fa

source deactivate seqcluster_devel

### -------------------------------------------------------------------------
### seqcluster report [-h] -j JSON -o OUT -r REF [--razer] [-d] [-vd]
### -h, --help            show this help message and exit
### -j JSON, --json JSON  json file from seqcluster
### -o OUT, --out OUT     dir of output files
### -r REF, --reference REF
###                       reference fasta file with index
### -------------------------------------------------------------------------

################
 
######################
# SEQBUSTER ANALYSIS #
######################

# seqbuster

cd /dades/home/aredondo/Projects/HD/fastq/processed/collapse
mkdir seqbuster

module load SeqBuster

for i in $(\ls -d *fastq)
 do
  SeqBuster -sub 1 -trim 3 -add 3 -s hsa -i $i -db /dades/users/group/DB/seqbuster -o seqbuster/$i
 done

### -------------------------------------------------------------------------
### -sub
###    nt allowed for substitution processes
###    Default: 1
### -trim
###    nt allowed for trimming processes
###    Default: 3
### -add : nt allowed for addition processes  Default: 3
### -s :  three letter code for species
### -i : input
### -db : database
### -o : output
### -------------------------------------------------------------------------


#................................................................................
       # Output info:
       # species found
       # Go to mapping...
       # Mismatches: 1
       # Trimming: 3
       # Addition: 3
       # Species: hsa
       # Reading reads
       # INFO: Number of reads excluded because size: 0
       # INFO: Number of reads excluded because size: 0
       # INFO: Number of reads to be mapped: 1821726
       # INFO: Number of reads to be mapped: 1821726
       # INFO: Searching in precursors
       # INFO: Num reads annotated: 7947
       # May 15, 2021 12:06:09 PM miraligner.map readseq
#.................................................................................


### Final directory

mv fastq seqfiles

 
####################
# EXCERPT ANALYSIS #
####################


for i in $(\ls -d short*)
 do
  FILENAME=$i
  echo $FILENAME

  sudo docker run -v /dades/home/aredondo/Projects/PLASMA_PNK/seqfiles2/processed:/exceRptInput \
           -v /dades/home/aredondo/Projects/PLASMA_PNK/seqfiles2/process/excerpt:/exceRptOutput \
           -v /dades/home/aredondo/DB/excerpt/hg19:/exceRpt_DB/hg19 \
           -t rkitchen/excerpt \
           INPUT_FILE_PATH=/exceRptInput/$FILENAME \
           ADAPTER_SEQ=none \
           ENDOGENOUS_LIB_PRIORITY=miRNA,tRNA,piRNA,circRNA,gencode \
           N_THREADS=10 \
           JAVA_RAM=24G \
           MIN_READ_LENGTH=17 \
           MAIN_ORGANISM_GENOME_ID=hg19
 done


 Rscript /users/aredondo/tools/excerpt/mergePipelineRuns.R /users/aredondo/PROJECTS/PLASMA/seqfiles/TRIMMEDS/MERGED/excerpt

