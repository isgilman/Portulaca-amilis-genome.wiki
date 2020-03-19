**Background |** The two main sources of information we are using to investigate _Portulaca_'s C4+CAM system are 1) the _P. amilis_ genome and 2) transcripts from a CAM induction experiment. These data will be used separately to understand the genomic context of genes and patterns of transcript abundance, but the genome and transcripts will also pass information to each other to produce gene models and a reference transcriptome. In this wiki page I'll mostly stick to the differential transcript abundance analyses (which I'll often refer to as 'differential expression'), but there may be some crosstalk between this page and the [FUNannotate annotation](https://github.com/isgilman/finalproject/wiki/Genome-annotation-with-FUNannotate).

The general idea here will be to leverage the information in the genome to aid in the differential abundance analyses. I'll first combine reads across time points and experimental treatments to build a diverse set of reference reads. I'll then pass these to FUNannotate to reannotate the genome using

## 0. Installation and data
I'll be continuing with the [`super_funannotate`](https://github.com/isgilman/finalproject/wiki/Genome-annotation-with-FUNannotate#a21-conda-environment-super_funannotate) conda environment that I used during genome annotation and set up a new directory in `scratch`.

```bash
(base) [isg4@c19n09 scratch60]$ conda activate super_funannotate
(/gpfs/ysm/project/edwards/isg4/conda_envs/super_funannotate) [isg4@c19n09 scratch60]$ mkdir drought-diff-exp
(/gpfs/ysm/project/edwards/isg4/conda_envs/super_funannotate) [isg4@c19n09 scratch60]$ cd drought-diff-exp
```

I've already downloaded all of sequence data from the Yale Center for Genome Analysis serves into our shared storage space, so I'll make a working copy of those directories in a working `data` directory here.

```bash
(/gpfs/ysm/project/edwards/isg4/conda_envs/super_funannotate) [isg4@c19n09 scratch60]$ mkdir data
(/gpfs/ysm/project/edwards/isg4/conda_envs/super_funannotate) [isg4@c19n09 drought-diff-exp]$ cp -r /SAY/standard2/eje5-CC0522-FASEEB/shared/Portulaca/Drought_Exp-2019/P_amilis/* ./data/
(/gpfs/ysm/project/edwards/isg4/conda_envs/super_funannotate) [isg4@c19n09 data]$ rename Sample_ISG_ P-amilis_ *
(/gpfs/ysm/project/edwards/isg4/conda_envs/super_funannotate) [isg4@c19n09 drought-diff-exp]$ cp -r /SAY/standard2/eje5-CC0522-FASEEB/shared/Portulaca/Drought_Exp-2019/P_oleracea-Florida/ ./data/
(/gpfs/ysm/project/edwards/isg4/conda_envs/super_funannotate) [isg4@c19n09 data]$ rename Sample_ISG_ P-oleracea-F_ P_oleracea-Florida/*
(/gpfs/ysm/project/edwards/isg4/conda_envs/super_funannotate) [isg4@c19n09 data]$ mv P_oleracea-Florida/* .
```
## 1. Quality control and read trimming
The first things I'll first do with the raw reads are to look at a few quality metrics with [FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/) and do read trimming with  [Trimmomatic](). Then I'll try doing both together with [PRINSEQ](http://prinseq.sourceforge.net/manual.html#STANDALONE).

### 1.1 Quality control with FastQC
FastQC is a fairly standard QC program that analyses metrics like per base/sequence quality, GC content, N content, sequence length distribution, duplication levels, ad adapter content. It nicely summarizes these in `html` files with visuals to discern between low, moderate, and high quality data.

```bash
(/gpfs/ysm/project/edwards/isg4/conda_envs/super_funannotate) [isg4@c14n03 drought-diff-exp]$ mkdir -p quality_control/FastQC
(/gpfs/ysm/project/edwards/isg4/conda_envs/super_funannotate) [isg4@c14n03 drought-diff-exp]$ cd quality_control/
```

```bash
#!/bin/bash
#SBATCH --job-name=fastqc
#SBATCH --time=48:00:00
#SBATCH -c 20
#SBATCH -p pi_edwards
#SBATCH --mem=16G
#SBATCH --mail-type=ALL
#SBATCH --mail-user=ian.gilman@yale.edu
#SBATCH --output=fastqc-%j.out
#SBATCH --error=fastqc-%j.err
#SBATCH --ntasks-per-node=1

module load FastQC

fastqc -t 12 --outdir ./FastQC/ ../data/P-amilis_*/*.fastq.gz
```

I found that my forward (`_R1_`) reads frequently have poly-A as an over-represented sequence. To see if trimming (below) fixed this, I'm going to re-run `fastqc` on the trimmed, paired reads, using the batch file above but slightly amended.

```bash
fastqc -t 12 --outdir ./FastQC/trimmed/ ../data/P-amilis_*/trimmed/*.paired*
```

## 1.2 Read trimming with Trimmomatic
I used the following script (mostly written by Zach Lewis) to run `trimmomatic`.

```bash
#!/bin/bash
#SBATCH --job-name=trimmomatic
#SBATCH --time=4:00:00
#SBATCH -c 5
#SBATCH -p general
#SBATCH --mem=16G
#SBATCH --mail-type=ALL
#SBATCH --mail-user=ian.gilman@yale.edu
#SBATCH --output=trimmomatic-%j.out
#SBATCH --error=trimmomatic-%j.err
#SBATCH --ntasks-per-node=1


mkdir trimmed

trimmomatic PE -threads 20 -phred33 $1 $2 trimmed/${1}.paired.trimmed.fastq.gz trimmed/${1}.unpaired.trimmed.fastq.gz trimmed/${2}.paired.trimmed.fastq.gz trimmed/${2}.unpaired.trimmed.fastq.gz ILLUMINACLIP:/gpfs/ysm/project/isg4/conda_envs/super_funannotate/opt/trinity-2.5.1/trinity-plugins/Trimmomatic-0.36/adapters/TruSeq3-PE.fa:2:30:10 SLIDINGWINDOW:4:5 LEADING:5 TRAILING:5 MINLEN:25

#1 = R1
#2 = R2
```

```bash
#!/bin/bash
#SBATCH --job-name=trimmomatic
#SBATCH --time=4:00:00
#SBATCH -c 5
#SBATCH -p general
#SBATCH --mem=16G
#SBATCH --array=1-43
#SBATCH --ntasks-per-node=1
#SBATCH --mail-type=ALL
#SBATCH --mail-user=ian.gilman@yale.edu
#SBATCH --output=trimmomatic-%j.out
#SBATCH --error=trimmomatic-%j.err

sleep $((SLURM_ARRAY_TASK_ID*60))

DIRS=(
P-oleracea-F_005_138_055
P-oleracea-F_011_161_032
P-oleracea-F_013_137_056
...
)

CUR=${DIRS[$SLURM_ARRAY_TASK_ID-1]}

mkdir ./$CUR/trimmed

trimmomatic PE -threads 20 -phred33 $CUR/*_R1_001.fastq.gz $CUR/*_R2_001.fastq.gz $CUR/trimmed/${CUR}_R1_.paired.trimmed.fastq.gz $CUR/trimmed/${CUR}_R1_.unpaired.trimmed.fastq.gz $CUR/trimmed/${CUR}_R2_.paired.trimmed.fastq.gz $CUR/trimmed/${CUR}_R2_.unpaired.trimmed.fastq.gz ILLUMINACLIP:/gpfs/ysm/project/isg4/conda_envs/super_funannotate/opt/trinity-2.5.1/trinity-plugins/Trimmomatic-0.36/adapters/TruSeq3-PE.fa:2:30:10 SLIDINGWINDOW:4:5 LEADING:5 TRAILING:5 MINLEN:25
```

While the script above worked well, I should have paid more attention to what the output files look like, e.g.,

```bash
ISG_002_174_019_S18_L001_R1_001.fastq.gz.paired.trimmed.fastq.gz
ISG_002_174_019_S18_L001_R1_001.fastq.gz.unpaired.trimmed.fastq.gz
ISG_002_174_019_S18_L001_R2_001.fastq.gz.paired.trimmed.fastq.gz
ISG_002_174_019_S18_L001_R2_001.fastq.gz.unpaired.trimmed.fastq.gz
````

which are pretty unwieldy. So I'll use some `rename` functions to make these more use friendly.

```bash
(base) [isg4@c19n03 data]$ find . -iname "*_L001_R1_001.fastq.gz.paired.trimmed.fastq.gz" -exec rename _L001_R1_001.fastq.gz.paired.trimmed.fastq.gz _R1_.paired.fastq.gz '{}' \;
(base) [isg4@c19n03 data]$ find . -iname "*_L001_R1_001.fastq.gz.unpaired.trimmed.fastq.gz" -exec rename _L001_R1_001.fastq.gz.unpaired.trimmed.fastq.gz _R1_.unpaired.fastq.gz '{}' \;
(base) [isg4@c19n03 data]$ find . -iname "*_L001_R2_001.fastq.gz.paired.trimmed.fastq.gz" -exec rename _L001_R2_001.fastq.gz.paired.trimmed.fastq.gz _R2_.paired.fastq.gz '{}' \;
(base) [isg4@c19n03 data]$ find . -iname "*_L001_R2_001.fastq.gz.unpaired.trimmed.fastq.gz" -exec rename _L001_R2_001.fastq.gz.unpaired.trimmed.fastq.gz _R2_.unpaired.fastq.gz '{}' \;
(base) [isg4@c19n03 data]$ ls P-amilis_002_174_019/trimmed/
ISG_002_174_019_S18_R1_.paired.fastq.gz	ISG_002_174_019_S18_R1_.unpaired.fastq.gz  ISG_002_174_019_S18_R2_.paired.fastq.gz  ISG_002_174_019_S18_R2_.unpaired.fastq.gz
```

After trimming reads and re-evaluating them with FastQC, it looks like most of the poly-A tails are still present. The STAR aligner can apparently handle this but [alexdobin notes](https://github.com/alexdobin/STAR/issues/408#issuecomment-576366019) that it would be beneficial to remove them before aligning reads.  

### 1.3 QC and trimming with PRINSEQ
First, to try a test case, I'll work with one of the _P. oleracea_ files. Note that PRINSEQ cannot take zipped files as input, so I'll decompress them first.

```bash
(/gpfs/ysm/project/edwards/isg4/conda_envs/super_funannotate) [isg4@c14n09 drought-diff-exp]$ makdir -p quality_control/PRINSEQ/P-oleracea-F_001_186_007
(/gpfs/ysm/project/edwards/isg4/conda_envs/super_funannotate) [isg4@c14n09 drought-diff-exp]$ cd quality_control/PRINSEQ
(/gpfs/ysm/project/edwards/isg4/conda_envs/super_funannotate) [isg4@c14n09 PRINSEQ]$ for f in ../../data/P-oleracea-F_001_186_007/*.gz; do STEM=$(basename "${f}" .gz); echo $STEM; gunzip -c "${f}" > ./P-oleracea-F_001_186_007/"${STEM}";done
(/gpfs/ysm/project/edwards/isg4/conda_envs/super_funannotate) [isg4@c14n09 PRINSEQ]$ cd P-oleracea-F_001_186_007/
(/gpfs/ysm/project/edwards/isg4/conda_envs/super_funannotate) [isg4@c14n09 P-oleracea-F_001_186_007]$ prinseq-lite.pl -verbose -fastq ISG_001_186_007_S17_L001_R1_001.fastq -fastq2 ISG_001_186_007_S17_L001_R2_001.fastq -out_format 3 -min_qual_mean 25 -trim_tail_left 12 -trim_tail_right 12 -trim_qual_left 20 -trim_qual_right 20 -ns_max_p 1  -stats_all
```

Here is an explanation the flags:
- `min_qual_mean` 25 : filter sequences with mean Phred < 25
- `trim_tail_left`/`right` 12 : trim poly-A/T tails longer than 12bp
- `trim_qual_left`/`right` 20 : trim tails with Phred < 20
- `ns_max_p` 1 : filter out sequences with 1\% or more `N`s

This run ended up removing about 250,000 reads (~1\%) from this library because they were singletons, had low quality scores, or were too short after trimming. PRINSEQ did a better job removing the poly-A/T tails that were found in ~34,000 reads, so moving forward I'll just use the results of PRINSEQ. The remaining libraries were processed with the following batch file, which unzips `.fastq.gz` file, runs PRINSEQ, and then produces the related graphs based on the output

```bash
```bash
#!/bin/bash
#SBATCH --job-name=prinseq
#SBATCH --time=12:00:00
#SBATCH -c 5
#SBATCH -p general
#SBATCH --mem=24G
#SBATCH --array=1-92
#SBATCH --ntasks-per-node=1
#SBATCH --mail-type=ALL
#SBATCH --mail-user=ian.gilman@yale.edu
#SBATCH --output=prinseq-%A-%a.out
#SBATCH --error=prinseq-%A-%a.err

module load PRINSEQ

sleep $((SLURM_ARRAY_TASK_ID*60))

SAMPLES=(
P-oleracea-F_005_138_055
P-oleracea-F_011_161_032
P-oleracea-F_013_137_056
...
)

SAMPLE=${SAMPLES[$SLURM_ARRAY_TASK_ID-1]}
dt=$(date '+%d/%m/%Y %H:%M:%S')
echo [$dt] "Begin $SAMPLE"

mkdir -p ~/scratch60/drought-diff-exp/quality_control/PRINSEQ/${SAMPLE}

mkdir ~/scratch60/drought-diff-exp/quality_control/PRINSEQ/${SAMPLE}
cd ~/scratch60/drought-diff-exp/quality_control/PRINSEQ/${SAMPLE}

dt=$(date '+%d/%m/%Y %H:%M:%S')
echo [$dt] "Unzipping"

for f in ~/scratch60/drought-diff-exp/data/${SAMPLE}/*.gz
        do STEM=$(basename "${f}" .gz)
	echo $STEM
        gunzip -c "${f}" > ~/scratch60/drought-diff-exp/quality_control/PRINSEQ/${SAMPLE}/"${STEM}"
done

cd ~/scratch60/drought-diff-exp/quality_control/PRINSEQ/${SAMPLE}

dt=$(date '+%d/%m/%Y %H:%M:%S')
echo [$dt] "Begin PRINSEQ"

prinseq-lite.pl -verbose -fastq *_R1_001.fastq -fastq2 *_R2_001.fastq -out_good ${SAMPLE}.G -out_bad null -log ${SAMPLE}.log -graph_data ${SAMPLE}.gd -out_format 3 -min_qual_mean 25 -trim_tail_left 12 -trim_tail_right 12 -trim_qual_left 20 -trim_qual_right 20 -ns_max_p 1

dt=$(date '+%d/%m/%Y %H:%M:%S')
echo [$dt] "Finished PRINSEQ"

for g in ./*.gd
        do STEM2=$(basename "${g}" .gd)
        dt=$(date '+%d/%m/%Y %H:%M:%S')
	echo [$dt] "Begin graphing $STEM2"
	prinseq-graphs.pl -log -html_all -png_all -i ${STEM2}.gd -o ${STEM2}.gd
done

dt=$(date '+%d/%m/%Y %H:%M:%S')
echo [$dt] "Finished graphing"
```

An output from one of the runs includes

- Forwards and reverse "good" reads (i.e. that were trimmed and passed filtering criteria): `P-amilis_002_174_019.G_1.fastq` and `P-amilis_002_174_019.G_2.fastq`
- Forwards and reverse singleton reads: `P-amilis_002_174_019.G_1_singletons.fastq` and `P-amilis_002_174_019.G_2_singletons.fastq`
- The associated data for graphing: `P-amilis_002_174_019.gd`
- A bunch of `.png` graphs: e.g. `P-amilis_002_174_019.gd_cd.png`
- A log file: `P-amilis_002_174_019.log`

By setting `--out_bad null`, I prevented PRINSEQ from writing the bad reads (those that didn\'t pass filtering) to files to prevent unnecessary clutter.

## 2. Transcriptome assembly
The _P. amilis_ assembly took place during the annotation of the _P. amilis_ genome (see funannotate `train` section), but ultimately the _P. amilis_ reads will be mapped to the genome, and the transcriptome is primarily being used for annotation purposes. For _P. oleracea_, I\'ll assemble a _de novo_ transcriptome using `trinity`. I\'ll begin by creating concatenate read files of all of the _P. oleracea_ samples. This is probably overkill and we could probably just skim ~10M reads off the top of each file (instead of all ~20-25M), but greater read counts translates into greater k-mer counts, and in turn to an increased ability to call rare isoforms.

```bash
(/gpfs/ysm/project/edwards/isg4/conda_envs/funannotate) [isg4@c18n02 drought-diff-exp]$ mkdir  -p de-novo-assemby/P-oleracea-F
(/gpfs/ysm/project/edwards/isg4/conda_envs/funannotate) [isg4@c18n02 drought-diff-exp]$ cd quality_control/PRINSEQ/
(/gpfs/ysm/project/edwards/isg4/conda_envs/funannotate) [isg4@c18n02 PRINSEQ]$ cat ./*oleracea*/*G_1.fastq > P-oleracea-F-concat.G_1.fastq
(/gpfs/ysm/project/edwards/isg4/conda_envs/funannotate) [isg4@c18n02 PRINSEQ]$ tar -czvf P-oleracea-F-concat.G_1.fastq.gz P-oleracea-F-concat.G_1.fastq --remove-files
(/gpfs/ysm/project/edwards/isg4/conda_envs/funannotate) [isg4@c18n02 PRINSEQ]$ cat ./*oleracea*/*G_2.fastq > P-oleracea-F-concat.G_2.fastq
(/gpfs/ysm/project/edwards/isg4/conda_envs/funannotate) [isg4@c18n02 PRINSEQ]$ tar -czvf P-oleracea-F-concat.G_2.fastq.gz P-oleracea-F-concat.G_2.fastq --remove-files
```

Now we\'re ready to run `trinity`.



## 3. Aligning reads
There are a number of popular read aligners out there (e.g. TopHat, HISAT2, Bowtie), but after looking over a few papers, it looks like [STAR](https://github.com/alexdobin/STAR) performs relatively well when aligning RNAseq reads to a referene geneome ([Rapley _et al._ 2019](https://www.ncbi.nlm.nih.gov/pubmed/30987214)). STAR is a reference-based aligner that is splice aware. Rapley _et al._ (2019) found that STAR more precisely aligned reads and produced fewer mis-aligned reads than HITSAT2. Luckily for me, STAR is already available on our servers.

```bash
(/gpfs/ysm/project/edwards/isg4/conda_envs/super_funannotate) [isg4@c19n03 drought-diff-exp]$ module load STAR
```

### 3.1 Generating genome index files
As noted in the [STAR manual](https://github.com/alexdobin/STAR/blob/master/doc/STARmanual.pdf), STAR first takes in the reference genome `fasta` file and a set of annotations to build a set of genome indexes that will be used during mapping.

### 3.2 Mapping reads to the genome


## Comparative analysis
A big open question in the area of comparative -omics is how close relatives need to be for reference based assembly and read mapping. To address this in _Portulaca_ I will compare

1. assemblies
   a. _P. amilis_-genome-guided _P. amilis_ transcriptome
   b. _P. amilis_ _de novo_ transcriptome
   c. _P. amilis_-genome-guided _P. oleracea_ transcriptome
   d. _P. oleracea_ _de novo_ transcriptome

and

2. differential expression results of
   a. Mapping _P. amilis_ reads to _P. amilis_ genome
   b. Mapping _P. amilis_ reads to _P. amilis_-genome-guided _P. amilis_ transcriptome
   c. Mapping _P. amilis_ reads to _P. amilis_ _de novo_ transcriptome
   d. Mapping _P. oleracea_ reads to _P. amilis_ genome
   e. Mapping _P. oleracea_ reads to _P. amilis_-genome-guided _P. oleracea_ transcriptome
   f. Mapping _P. oleracea_ reads to _P. amilis_ _de novo_ transcriptome



## Scratch
Creating new funannoate env

```bash
(base) [isg4@c14n07 de-novo-assembly]$ conda create -n funannotate python=2
```

Then, to install `funannotate`, I had to run the install as a batch file because it was eating up too much memory.

```bash
conda install -y -c bioconda funannotate
```

Still a few loose ends like making setting up the databases.

```bash
(base) [isg4@c14n10 ~]$ cd project/conda_envs/funannotate/
(base) [isg4@c14n10 funannotate]$ mkdir funannotate_db
(base) [isg4@c14n10 funannotate]$ funannotate setup --install all -d ./funannotate_db
(base) [isg4@c14n10 funannotate]$ cd etc/conda/activate.d
(base) [isg4@c14n10 activate.d]$ echo "export FUNANNOTATE_DB=/gpfs/ysm/project/isg4/conda_envs/funannotate/funannotate_db" > funannotate_db.sh
(base) [isg4@c14n10 activate.d]$ echo "export GENEMARK_PATH=/gpfs/ysm/project/isg4/conda_envs/super_funannotate/funannotate_deps/gmes_petap" > gmes_petap.sh
(base) [isg4@c14n10 activate.d]$ cd ../deactivate.d
(base) [isg4@c14n10 activate.d]$ echo "unset FUNANNOTATE_DB" > funannotate_db.sh
(base) [isg4@c14n10 activate.d]$ echo "unset GENEMARK_PATH" > gmes_petap.sh
```

These last four commands create new activation files so that `FUNANNOTATE_DB` and `GENEMARK_PATH` will be set/unset upon activation/deactivation.
