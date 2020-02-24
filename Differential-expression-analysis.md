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
The first things I'll do with the raw reads are to look at a few quality metrics with [`FastQC`](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/) and do read trimming (`Trimmomatic` or `Skewer`?).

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

## 2. Aligning reads
There are a number of popular read aligners out there (e.g. TopHat, HISAT2, Bowtie), but after looking over a few papers, it looks like [STAR](https://github.com/alexdobin/STAR) performs relatively well when aligning RNAseq reads to a referene geneome ([Rapley _et al._ 2019](https://www.ncbi.nlm.nih.gov/pubmed/30987214)). STAR is a reference-based aligner that is splice aware. Rapley _et al._ (2019) found that STAR more precisely aligned reads and produced fewer mis-aligned reads than HITSAT2. Luckily for me, STAR is already available on our servers.

```bash
(/gpfs/ysm/project/edwards/isg4/conda_envs/super_funannotate) [isg4@c19n03 drought-diff-exp]$ module load STAR
```

### 2.1 Generating genome index files
As noted in the [STAR manual](https://github.com/alexdobin/STAR/blob/master/doc/STARmanual.pdf), STAR first takes in the reference genome `fasta` file and a set of annotations to build a set of genome indexes that will be used during mapping.

### 2.2 Mapping reads to the genome
