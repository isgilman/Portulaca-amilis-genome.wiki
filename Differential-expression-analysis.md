**Background |** The two main sources of information we are using to investigate _Portulaca_'s C4+CAM system are 1) the _P. amilis_ genome and 2) transcripts from a CAM induction experiment. These data will be used separately to understand the genomic context of genes and patterns of transcript abundance, but the genome and transcripts will also pass information to each other to produce gene models and a reference transcriptome. In this wiki page I'll mostly stick to the differential transcript abundance analyses (which I'll often refer to as 'differential expression'), but there may be some crosstalk between this page and the [FUNannotate annotation](https://github.com/isgilman/finalproject/wiki/Genome-annotation-with-FUNannotate).

I've found [this review](https://reader.elsevier.com/reader/sd/pii/S2001037019300625?token=530E541585A058B3434A2B7B0EA48CF2AC12C7CB3681D7FF1237BCC02E81A75EEAFF65E6334F13B947901A0311EA30BA) by Babarinde et al. (2019) to be very helpful in understanding the mechanics and design of RNAseq projects. References within that review, as well as [this paper]() by Wilhelmsson et al. (2019) highlight that there are trade offs between different methods, and that employing a few different methods or a consensus of results is best if possible. I will go ahead and use two methods for read quantification: an alignment based tool (RSEM), and an alignment-free tool (Kallisto). I'll pipe the results from each of those processes through three differential expression packages: [EdgeR](), [DESeq2](), and [NoiSEQ](). The final DEGs will be the consensus of those three packages, as in Wilhemsson et al. (2019). My work annotating the _P. amilis_ genome should speed this process up a little bit as many of the mapping files have already been created.

# 0. Installation and data
I'll be continuing with the [`super_funannotate`](https://github.com/isgilman/finalproject/wiki/Genome-annotation-with-FUNannotate#a21-conda-environment-super_funannotate) conda environment that I used during genome annotation and set up a new directory in `scratch`.

```bash
(base) [isg4@c19n09 scratch60]$ conda activate super_funannotate
(super_funannotate) [isg4@c19n09 scratch60]$ mkdir drought-diff-exp
(super_funannotate) [isg4@c19n09 scratch60]$ cd drought-diff-exp
```

I've already downloaded all of sequence data from the Yale Center for Genome Analysis serves into our shared storage space, so I'll make a working copy of those directories in a working `data` directory here.

```bash
(super_funannotate) [isg4@c19n09 scratch60]$ mkdir data
(super_funannotate) [isg4@c19n09 drought-diff-exp]$ cp -r /SAY/standard2/eje5-CC0522-FASEEB/shared/Portulaca/Drought_Exp-2019/P_amilis/* ./data/
(super_funannotate) [isg4@c19n09 data]$ rename Sample_ISG_ P-amilis_ *
(super_funannotate) [isg4@c19n09 drought-diff-exp]$ cp -r /SAY/standard2/eje5-CC0522-FASEEB/shared/Portulaca/Drought_Exp-2019/P_oleracea-Florida/ ./data/
(super_funannotate) [isg4@c19n09 data]$ rename Sample_ISG_ P-oleracea-F_ P_oleracea-Florida/*
(super_funannotate) [isg4@c19n09 data]$ mv P_oleracea-Florida/* .
```
# 1. Quality control and read trimming
The first things I'll first do with the raw reads are to look at a few quality metrics with [FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/) and do read trimming with  [Trimmomatic](). Then I'll try doing both together with [PRINSEQ](http://prinseq.sourceforge.net/manual.html#STANDALONE).

## 1.1 Quality control with FastQC
FastQC is a fairly standard QC program that analyses metrics like per base/sequence quality, GC content, N content, sequence length distribution, duplication levels, ad adapter content. It nicely summarizes these in `html` files with visuals to discern between low, moderate, and high quality data.

```bash
(super_funannotate) [isg4@c14n03 drought-diff-exp]$ mkdir -p quality_control/FastQC
(super_funannotate) [isg4@c14n03 drought-diff-exp]$ cd quality_control/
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

After trimming reads and re-evaluating them with FastQC, it looks like most of the poly-A tails are still present. I'll try another piece of software, PRINSEQ, to see if it can do a better job.

## 1.3 QC and trimming with PRINSEQ
First, to try a test case, I'll work with one of the _P. oleracea_ files. Note that PRINSEQ cannot take zipped files as input, so I'll decompress them first.

```bash
(super_funannotate) [isg4@c14n09 drought-diff-exp]$ makdir -p quality_control/PRINSEQ/P-oleracea-F_001_186_007
(super_funannotate) [isg4@c14n09 drought-diff-exp]$ cd quality_control/PRINSEQ
(super_funannotate) [isg4@c14n09 PRINSEQ]$ for f in ../../data/P-oleracea-F_001_186_007/*.gz; do STEM=$(basename "${f}" .gz); echo $STEM; gunzip -c "${f}" > ./P-oleracea-F_001_186_007/"${STEM}";done
(super_funannotate) [isg4@c14n09 PRINSEQ]$ cd P-oleracea-F_001_186_007/
(super_funannotate) [isg4@c14n09 P-oleracea-F_001_186_007]$ prinseq-lite.pl -verbose -fastq ISG_001_186_007_S17_L001_R1_001.fastq -fastq2 ISG_001_186_007_S17_L001_R2_001.fastq -out_format 3 -min_qual_mean 25 -trim_tail_left 12 -trim_tail_right 12 -trim_qual_left 20 -trim_qual_right 20 -ns_max_p 1  -stats_all
```

Here is an explanation the flags:
- `min_qual_mean` 25 : filter sequences with mean Phred < 25
- `trim_tail_left`/`right` 12 : trim poly-A/T tails longer than 12bp
- `trim_qual_left`/`right` 20 : trim tails with Phred < 20
- `ns_max_p` 1 : filter out sequences with 1\% or more `N`s

This run ended up removing about 250,000 reads (~1\%) from this library because they were singletons, had low quality scores, or were too short after trimming. PRINSEQ did a better job removing the poly-A/T tails that were found in ~34,000 reads, so moving forward I'll just use the results of PRINSEQ. The remaining libraries were processed with the following batch file, which unzips `.fastq.gz` file, runs PRINSEQ, and then produces the related graphs based on the output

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

By setting `--out_bad null`, I prevented PRINSEQ from writing the bad reads (those that didn\'t pass filtering) to files to prevent unnecessary clutter. The final concatenated files contained 1,578,176,416 reads! Looking over the output shows that we indeed removed the bulk of the poly-A/T tails.

# 2. Transcriptome assembly
The _P. amilis_ assembly took place during the annotation of the _P. amilis_ genome (see funannotate `train` section), but ultimately the _P. amilis_ reads will be mapped to the genome, and the transcriptome is primarily being used for annotation purposes. For _P. oleracea_, I'll assemble a _de novo_ transcriptome using `trinity`. I'll begin by creating concatenated read files of all of the _P. oleracea_ samples. This is probably overkill and we could probably just skim ~10M reads off the top of each file (instead of all ~20-25M), but greater read counts translates into greater k-mer counts, and in turn to an increased ability to call rare isoforms.

## 2.1 Removing rRNA
A general rule of thumb for Trinity is ~1Gb memory for each 1M read pairs. Given our roughly ~1.67B read pairs, we're asking for a lot! To reduce the work Trinity will need to do I'll first remove rRNA reads. I opted not to do this for the _P. amilis_ data for two reasons: 1) it isn't necessary and 2) I used a reference genome-based assembly. I'll use [SortMeRNA](https://github.com/biocore/sortmerna/blob/master/README.md) (Kopylova, 2012) to filter our rRNA.

There was an inconsistency with `etetoolkit` when I tried the initial `conda` install, so I hopped over to the `phlyo` environment to install SortMeRNA.

```bash
(/gpfs/ysm/project/edwards/isg4/conda_envs/super_funannotate) [isg4@p02r09n20 PRINSEQ]$ conda activate phylo
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@p02r09n20 PRINSEQ]$ conda install sortmerna
```

I can't find where (if?) the `conda` install placed the database files and I'm feeling lazy so I'll clone the repo and use those.

```bash
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@p02r09n20 drought-diff-exp]$ cd quality_control/
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@p02r09n20 quality_control]$ mkdir SortMeRNA
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@p02r09n20 quality_control]$ cd SortMeRNA/
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@p02r09n20 SortMeRNA]$ git clone https://github.com/biocore/sortmerna.git
```
Now that I've got the databases I'll do a test run with a single set of paired end reads.

```bash
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@p02r09n20 SortMeRNA]$ sortmerna -ref sortmerna/data/rRNA_databases/silva-euk-18s-id95.fasta -ref sortmerna/data/rRNA_databases/silva-euk-28s-id98.fasta -reads ../PRINSEQ/P-oleracea-F_001_186_007/P-oleracea-F_001_186_007.G_1.fastq ../PRINSEQ/P-oleracea-F_001_186_007/P-oleracea-F_001_186_007.G_2.fastq -workdir P-oleracea-F_001_186_007 -fastx -paired_in -other
```

Here's a brief explanation of the flags, and remember that the output `alignment` file is the one that contains the reads that have rRNA hits, and the `other` file is everything else (the one we care about).
- `ref`: Each of these contains a unique database to check. Strangely, these each get their own flag, unlead `reads`
- `reads`: The input reads, which here are two paired end files
- `workdir`: The directory for all outputs
- `fastx`: Write output in fasta/fastq format
- `paired_in`: Include **both** reads of a read pair in the `alignment` file, ever if only one has a hit back to an rRNA 
- `other`: Write an `other` file, instead of only an `alignment` file

The key results are as follows:
```bash
 Results:
    Total reads passing E-value threshold = 1667306 (6.41)
    Total reads failing E-value threshold = 24335005 (93.59)
    Minimum read length = 1
    Maximum read length = 101
    Mean read length    = 100

 Coverage by database:
    sortmerna/data/rRNA_databases/silva-euk-18s-id95.fasta              5.00
    sortmerna/data/rRNA_databases/silva-euk-28s-id98.fasta              1.41
```
So we've reduced the amount of data by ~7%, which is significant given the number of files we're working with. Unfortunately I forget to add the `-out2` flag that separates the paired end outputs into forward and reverse reads, but I'll add that in the batch script below.

```bash
!/bin/bash
#SBATCH --job-name=sortmerna
#SBATCH --time=12:00:00
#SBATCH -c 8
#SBATCH -p general
#SBATCH --mem=48G
#SBATCH --array=1-44
#SBATCH --ntasks-per-node=1
#SBATCH --mail-type=ALL
#SBATCH --mail-user=ian.gilman@yale.edu
#SBATCH --output=sortmerna-%A-%a.out
#SBATCH --error=sortmerna-%A-%a.err

sleep $((SLURM_ARRAY_TASK_ID*60))

SAMPLES=(
P-oleracea-F_001_186_007
P-oleracea-F_005_138_055
P-oleracea-F_011_161_032
...)


SAMPLE=${SAMPLES[$SLURM_ARRAY_TASK_ID-1]}
dt=$(date '+%d/%m/%Y %H:%M:%S')
echo [$dt] "Begin $SAMPLE"

sortmerna -ref /home/isg4/scratch60/drought-diff-exp/quality_control/SortMeRNA/sortmerna/data/rRNA_databases/silva-euk-18s-id95.fasta -ref /home/isg4/scratch60/drought-diff-exp/quality_control/SortMeRNA/sortmerna/data/rRNA_databases/silva-euk-28s-id98.fasta -reads /home/isg4/scratch60/drought-diff-exp/quality_control/PRINSEQ/${SAMPLE}/${SAMPLE}.G_1.fastq -reads /home/isg4/scratch60/drought-diff-exp/quality_control/PRINSEQ/${SAMPLE}/${SAMPLE}.G_2.fastq -workdir ${SAMPLE} -fastx -paired_in -other -out2

dt=$(date '+%d/%m/%Y %H:%M:%S')
echo [$dt] "Finished $SAMPLE"
```
For some reason a number of runs didn't finish but threw no errors. It look's like they just stopped after calculating some initital statistics. 

- P-oleracea-F_038_122_071
- P-oleracea-F_105_191_002
- P-oleracea-F_118_130_063
- P-oleracea-F_126_129_064
- P-oleracea-F_127_117_076
- P-oleracea-F_132_152_041
- P-oleracea-F_134_128_065
- P-oleracea-F_138_175_018
- P-oleracea-F_050_372_205
- P-oleracea-F_069_334_243
- P-oleracea-F_124_153_040
- P-oleracea-F_131_164_029
- P-oleracea-F_141_139_054

After running `P-oleracea-F_038_122_071` by itself I found that there's an error with a fastq header. Digging deeper into the input forward reads, I found that the number of lines beginning with `@` is 1 more than those beginning with `+`, so somewhere in that file a header was deleted. Digging further still into the original files I found that the forward and reverse reads differed in count, which they should not after going through PRINSEQ. The other failed samples look the same, so I think the best way forward here is to grab the raw files and rerun them through PRINSEQ.

First, initiate the transfer.
```bash
(base) [isg4@farnam1 PRINSEQ]$ tmux
(base) [isg4@farnam1 PRINSEQ]$ srun --pty --partition transfer --cpus-per-task=1 --time=6:00:00 bash
(base) [isg4@c22n01 PRINSEQ]$ cd /SAY/standard2/eje5-CC0522-FASEEB/shared/Portulaca/Drought_Exp-2019/P_oleracea-Florida/
(base) [isg4@c22n01 P_oleracea-Florida]$ rsync -avP Sample_ISG_038_122_071/ isg4@farnam.hpc.yale.edu:/home/isg4/scratch60/drought-diff-exp/quality_control/PRINSEQ/
## ctrl+b d
(base) [isg4@farnam1 PRINSEQ]$ mv P-oleracea-F_038_122_071/ mv P-oleracea-F_038_122_071-CORRUPT/
(base) [isg4@farnam1 PRINSEQ]$ mkdir P-oleracea-F_038_122_071/
(base) [isg4@farnam1 PRINSEQ]$ mv index.html P-oleracea-F_038_122_071/
(base) [isg4@farnam1 PRINSEQ]$ mv ISG_038_122_071_S42_L001_R* P-oleracea-F_038_122_071/
```

After I transfered all of the necessary files, I reran PRINSEQ exactly as before. All the above samples went through PRINSEQ without a hitch, except for `P-oleracea-F_038_122_071`, which didn't return equal number of forward and reverse reads and didn't create graphs.

Finally, after getting them all working, I renamed the sets of reads we're interested in. SortMeRNA puts all of the _off target_ reads, which _didn't_ match any rRNA sequences, into `other_fwd.fastq` and `other_rev.fastq`, which live in the `out` directory of each working directory.

```bash
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@p02r09n20 SortMeRNA]$ for d in P-oleracea-F_*/out/; do STEM=$(dirname $d); rename -v other_ ${STEM}. $d/*; done
```

After those finished I collected all of the result stats concerning the nummber of rRNA reads for analysis later.

```bash
(base) [isg4@farnam1 drought-diff-exp]$ grep "Results" P-oleracea-*/out/aligned.log -A 5 > SortMeRNA-summary.log
```

After a quick scroll through the results it looks samples varied from ~5-20% rRNA, which is not unusual. 

## 2.2 Trinity
### 2.2.1 _de novo P. oleracea_ assembly
Now I'll concatenate the non-rRNA reads for input into Trinity as a _de novo_ assembly.

```bash
(phylo) [isg4@p02r09n20 drought-diff-exp]$ mkdir -p de-novo-assembly/P-oleracea-F
(phylo) [isg4@p02r09n20 drought-diff-exp]$ cd de-novo-assembly/P-oleracea-F
(phylo) [isg4@c18n02 PRINSEQ]$ cat ~/scratch60/drought-diff-exp/quality_control/SortMeRNA/P-oleracea-F_*/out/*.fwd.* > P-oleracea-F-concat.fwd.fastq
(phylo) [isg4@c18n02 PRINSEQ]$ tar -czvf P-oleracea-F-concat.fwd.fastq.gz P-oleracea-F-concat.fwd.fastq --remove-files
(phylo) [isg4@c18n02 PRINSEQ]$ cat ~/scratch60/drought-diff-exp/quality_control/SortMeRNA/P-oleracea-F_*/out/*.rev.* > P-oleracea-F-concat.rev.fastq
(phylo) [isg4@c18n02 PRINSEQ]$ tar -czvf P-oleracea-F-concat.rev.fastq.gz P-oleracea-F-concat.rev.fastq --remove-files
```

The first step is _in silico_ read normalization. To do this, I recycled a batch file from [genome annotation]():

```bash
#!/bin/bash
#SBATCH --job-name=normalize
#SBATCH --time=3-00:00:00
#SBATCH -c 20
#SBATCH -p bigmem
#SBATCH --mem=512G
#SBATCH --mail-type=ALL
#SBATCH --mail-user=ian.gilman@yale.edu
#SBATCH --output=normalize-%j.out
#SBATCH --error=normalize-%j.err
#SBATCH --ntasks-per-node=1

/gpfs/ysm/project/edwards/isg4/conda_envs/phylo/opt/TRINITY_HOME.c~/util/insilico_read_normalization.pl --PARALLEL_STATS --JM 500G --max_cov 50 --seqType fq --output ./normalize/ --CPU 20 --pairs_together --left P-oleracea-F-concat.fwd.fastq.gz --right P-oleracea-F-concat.rev.fastq.gz
```

That crashed with an error related to the `nbkc_normalize.pl` stats script. See [this issue](https://github.com/trinityrnaseq/trinityrnaseq/issues/796). Brian Haas suggested using the new normalization  scripts, so I clone the latest repo from Git, and I'll use copy the patched normalization script into the conda one I'm using.

```bash
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@p02r09n20 ~]$ cd ~/project/apps/
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@p02r09n20 apps]$ git clone https://github.com/trinityrnaseq/trinityrnaseq.git
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@p02r09n20 apps]$ cp trinityrnaseq/util/support_scripts/nbkc_normalize.pl /gpfs/ysm/project/edwards/isg4/conda_envs/phylo/opt/TRINITY_HOME.c~/util/support_scripts/nbkc_normalize.pl
```

After patching the normalize script, I ran into a threading error. As far as I could tell, there was no solution to this in the GitHub issues but others who had hit this problem had solved it by running the latest version in a container. I'm going to try setting up a Singularity container following the [Yale Singularity Guide](https://docs.ycrc.yale.edu/clusters-at-yale/guides/singularity/). I haven't used Singularity before, so I'll download the Trinity image and create some test files to figure it out.

```bash
(base) [isg4@p02r09n19 ~]$ cd scratch60/drought-diff-exp/de-novo-assembly/
(base) [isg4@p02r09n19 de-novo-assembly]$ curl -O https://data.broadinstitute.org/Trinity/TRINITY_SINGULARITY/trinityrnaseq.v2.11.0.simg
(base) [isg4@p02r09n19 de-novo-assembly]$ zcat P-oleracea-F/P-oleracea-F-concat.fwd.fastq.gz | head -n 40000 > foo.R1.fastq
(base) [isg4@p02r09n19 de-novo-assembly]$ zcat P-oleracea-F/P-oleracea-F-concat.rev.fastq.gz | head -n 40000 > foo.R2.fastq
```

The first entry of those fastqs has to be removed because the header contains some junk from piping the commands. After removing them I entered Singularity.

```bash
(base) [isg4@p02r09n19 de-novo-assembly]$ singularity shell trinityrnaseq.v2.11.0.simg
Singularity> /usr/local/bin/trinityrnaseq/util/insilico_read_normalization.pl --PARALLEL_STATS --JM 16G --max_cov 50 --seqType fq --output ./foobar/ --CPU 4 --pairs_together --left foo.R1.fastq --right foo.R2.fastq
```

This ran to completion in under a minute so it looks like everything it working! Now to submit the batch file.

```bash
#!/bin/bash
#SBATCH --job-name=singularity-normalize
#SBATCH --time=3-00:00:00
#SBATCH -c 20
#SBATCH -p bigmem
#SBATCH --mem=512G
#SBATCH --mail-type=ALL
#SBATCH --mail-user=ian.gilman@yale.edu
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err
#SBATCH --ntasks-per-node=1

dt=$(date '+%d/%m/%Y %H:%M:%S')
echo [$dt] "Begin normalize..."

singularity exec -e trinityrnaseq.v2.11.0.simg /usr/local/bin/trinityrnaseq/util/insilico_read_normalization.pl --PARALLEL_STATS --JM 500G --max_cov 50 --seqType fq --output ./P-oleracea-F/normalize/ --CPU 20 --pairs_together --left ./P-oleracea-F/P-oleracea-F-concat.fwd.fastq.gz --right ./P-oleracea-F/P-oleracea-F-concat.rev.fastq.gz

dt=$(date '+%d/%m/%Y %H:%M:%S')
echo [$dt] "Finished normalize"
```

Normalize kept failing with a thread issue, so I tried running Trinity, in full, via the singularity image and it finished very quickly. Here is the batch file:

```bash
#!/bin/bash
#SBATCH --job-name=singularity-trinity
#SBATCH --time=3-00:00:00
#SBATCH -c 20
#SBATCH -p bigmem
#SBATCH --mem=512G
#SBATCH --mail-type=ALL
#SBATCH --mail-user=ian.gilman@yale.edu
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err
#SBATCH --ntasks-per-node=1

dt=$(date '+%d/%m/%Y %H:%M:%S')
echo [$dt] "Begin Trinity..."

singularity exec -e trinityrnaseq.v2.11.0.simg Trinity --max_memory 500G --seqType fq --output ./P-oleracea-F/trinity --CPU 20 --trimmomatic --left ./P-oleracea-F/P-oleracea-F-concat.fwd.fastq --right ./P-oleracea-F/P-oleracea-F-concat.rev.fastq

dt=$(date '+%d/%m/%Y %H:%M:%S')
echo [$dt] "Finished Trinity"
```

We ended up with 50,495 assembled transcripts located at `/home/isg4/scratch60/drought-diff-exp/de-novo-assembly/P-oleracea-F/trinity/Trinity.fasta`. I also made a copy of this in `project` because it is at a relatively finished state.

```bash
(base) [isg4@p02r09n19 P-oleracea-F]$ mkdir -p ~/scratch60/drought-diff-exp/de-novo-assembly/P-oleracea-F
(base) [isg4@p02r09n19 P-oleracea-F]$ cp -r trinity/ ~/scratch60/drought-diff-exp/de-novo-assembly/P-oleracea-F
```

### 2.2.2 _P amilis_-genome guided _P. oleracea_ assembly
After running some quality assessments (below) on the _de novo_ assembly, I want to try a genome guided approach to see how the quality compares. I am not happy with on ~50% of BUSCOs being complete in the _de novo_ approach and can use [DETONATE](http://deweylab.biostat.wisc.edu/detonate/) downstream to compare the two.

```bash
(/gpfs/ysm/project/edwards/isg4/conda_envs/funannotate) [isg4@p02r09n20 de-novo-assembly]$ mkdir P-oleracea-F-gg
```

```bash
#!/bin/bash
#SBATCH --job-name=singularity-trinity
#SBATCH --time=10-00:00:00
#SBATCH -c 20
#SBATCH -p pi_edwards
#SBATCH --mem=120G
#SBATCH --mail-type=ALL
#SBATCH --mail-user=ian.gilman@yale.edu
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err
#SBATCH --ntasks-per-node=1

dt=$(date '+%d/%m/%Y %H:%M:%S')
echo [$dt] "Begin Trinity..."

singularity exec -e trinityrnaseq.v2.11.0.simg Trinity --genome_guided_bam /home/isg4/scratch60/drought-diff-exp/de-novo-assembly/P-oleracea-F/quality_assessment/kallisto-quant-output/pseudoalignments.bam --max_memory 110G --genome_guided_max_intron 10000 --output ./P-oleracea-F/trinity-gg --CPU 20

dt=$(date '+%d/%m/%Y %H:%M:%S')
echo [$dt] "Finished Trinity"
```

I initially tried to use the coord-sorted BAM of pseudoalignments generated by kallisto (below), but got some errors referring to the BAM headers. I couldn't dig up too much about it, so I'll try build a new BAM file with HISAT2 and see if that works. I already have the genome index files from a HISAT2 run that was part of the genome annnotation but some of my reads are too short for HISAT2, so I'll first have to do another round of filtering.

```bash
(base) [isg4@p02r09n20 P-oleracea-F-gg]$ module load PRINSEQ
(base) [isg4@p02r09n20 P-oleracea-F-gg]$ prinseq-lite.pl -verbose -fastq ../P-oleracea-F/P-oleracea-F-concat.fwd.fastq --fastq2 ../P-oleracea-F/P-oleracea-F-concat.rev.fastq -out_good P-oleracea.filtered -out_bad null -log P-oleracea.gd -out_format 3 -min_qual_mean 25 -min_len 50
```

Here are the stats associated with that run:

```
Input sequences (file 1): 1,253,424,557
Input bases (file 1): 126,308,645,327
Input mean length (file 1): 100.77
Input sequences (file 2): 1,253,424,557
Input bases (file 2): 126,308,933,308
Input mean length (file 2): 100.77
Good sequences (pairs): 1,250,815,226
Good bases (pairs): 252,447,579,292
Good mean length (pairs): 201.83
Good sequences (singletons file 1): 550,281 (0.04%)
Good bases (singletons file 1): 49,564,597
Good mean length (singletons file 1): 90.07
Good sequences (singletons file 2): 800,876 (0.06%)
Good bases (singletons file 2): 75,115,699
Good mean length (singletons file 2): 93.79
Bad sequences (file 1): 2,059,050 (0.16%)
Bad bases (file 1): 22,861,594
Bad mean length (file 1): 11.10
Bad sequences (file 2): 550,281 (0.04%)
Bad bases (file 2): 8,251,930
Bad mean length (file 2): 15.00
Sequences filtered by specified parameters:
min_len: 3867505
```

Then I ran the following commands to create a coord-sorted BAM:
```bash
(/gpfs/ysm/project/edwards/isg4/conda_envs/funannotate) [isg4@p02r09n20 P-oleracea-F-gg]$ hisat2 -x hisat2.genome -1 P-oleracea.filtered_1.fastq -2 P-oleracea.filtered_2.fastq --no-unal | samtools view -Sbh > hisat2_output.bam
(/gpfs/ysm/project/edwards/isg4/conda_envs/funannotate) [isg4@p02r09n20 P-oleracea-F-gg]$ samtools sort hisat2_output.bam -o P-oleracea.coordSorted.bam -O BAM
```

And finally ran Trinity within singularity:
```bash
#!/bin/bash
#SBATCH --job-name=singularity-trinity-gg
#SBATCH --time=10-00:00:00
#SBATCH -c 20
#SBATCH -p pi_edwards
#SBATCH --mem=120G
#SBATCH --mail-type=ALL
#SBATCH --mail-user=ian.gilman@yale.edu
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err
#SBATCH --ntasks-per-node=1

dt=$(date '+%d/%m/%Y %H:%M:%S')
echo [$dt] "Begin Trinity..."

singularity exec -e trinityrnaseq.v2.11.0.simg Trinity --genome_guided_bam ./P-oleracea-F-gg/P-oleracea.coordSorted.bam --max_memory 110G --genome_guided_max_intron 10000 --output ./P-oleracea-F-gg/trinity-gg --CPU 20

dt=$(date '+%d/%m/%Y %H:%M:%S')
echo [$dt] "Finished Trinity"
```

Yielding 20,304 transcripts which is **less than half** of the _de novo_ assembly.

### **2.2.3 _de novo_ assembly without rRNA filtering**
Based on quality assessments (below) the _de novo_ assembly (above) is much better than the genome guided assembly. However, the BUSCO scores were not good, and the only difference between the processing of these reads and the _P. amilis_ reads was the filtering of rRNA. I'm going to try another round of _de novo_ assembly using the reads that came out of PRINSEQ but before rRNA was filtered.

```bash
(/gpfs/ysm/project/edwards/isg4/conda_envs/funannotate) [isg4@p02r09n20 de-novo-assembly]$ mkdir P-oleracea-F-no-filter
```

Instead of concatenating reads into a single file (while has created some headaches in the past) I'm just going to give Trinity each set of reads separated by commas like

```bash
singularity exec -e trinityrnaseq.v2.11.0.simg Trinity --max_memory 500G --seqType fq --output ./P-oleracea-F-no-filter/trinity --CPU 20 --trimmomatic --left \
/home/isg4/scratch60/drought-diff-exp/quality_control/PRINSEQ/P-oleracea-F_001_186_007/P-oleracea-F_001_186_007.G_1.fastq,/home/isg4/scratch60/drought-diff-exp/quality_control/PRINSEQ/P-oleracea-F_005_138_055/P-oleracea-F_005_138_055.G_1.fastq,... \
--right \
/home/isg4/scratch60/drought-diff-exp/quality_control/PRINSEQ/P-oleracea-F_001_186_007/P-oleracea-F_001_186_007.G_2.fastq,/home/isg4/scratch60/drought-diff-exp/quality_control/PRINSEQ/P-oleracea-F_005_138_055/P-oleracea-F_005_138_055.G_2.fastq,...
```
inside of a batch file called `singularity-trinity-no-filter.slurm`.


**Take 2**
As noted below, the assembly directly above resulted in ~230k genes and >400k isoforms. I think it may have created assemblies for each sample, but I'll have to investigate that with some BLASTs. In the mean time I'm going to try one more assembly with reads concatenated.

```bash
(base) [isg4@p02r09n20 P-oleracea-F-no-filter]$ cat ~/scratch60/drought-diff-exp/quality_control/PRINSEQ/P-oleracea-F_*/*.G_1.fastq > ./P-oleracea-F.concat.G_1.fastq
(base) [isg4@p02r09n20 P-oleracea-F-no-filter]$ cat ~/scratch60/drought-diff-exp/quality_control/PRINSEQ/P-oleracea-F_*/*.G_2.fastq > ./P-oleracea-F.concat.G_2.fastq
```

I then ran the following singularity Trinity command in a similar batch file as above:
```bash
singularity exec -e ../trinityrnaseq.v2.11.0.simg Trinity --max_memory 500G --seqType fq --output ./trinity-concat --CPU 20 --trimmomatic --left ./P-oleracea-F.concat.G_1.fastq --right ./P-oleracea-F.concat.G_2.fastq
```

These methods produced nearly identical results, so I will only keep the first.

```bash
(base) [isg4@p02r09n20 P-oleracea-F-no-filter]$ rm -r trinity-concat/
```

## **2.3 Transcriptome quality assessment**
I'll follow many of the suggestions from the [Trinity quality assessment page](https://github.com/trinityrnaseq/trinityrnaseq/wiki/Transcriptome-Assembly-Quality-Assessment) before doing any read quantification for differential abundance. I began doing these analyses for both the _de novo_ and genome guided assemblies but quickly found out (based on size distribution and BUSCO stats) that the genome guided approach preformed very poorly, so I stopped wasting time running more analyses on it.

### 2.3.1 **Assessing read content**
I'll follow the idea from [RNAseq read representation](https://github.com/trinityrnaseq/trinityrnaseq/wiki/RNA-Seq-Read-Representation-by-Trinity-Assembly#assessing-the-read-content-of-the-transcriptome-assembly), but use Kallisto instead of Bowtie2.

#### **2.3.1.1 _de novo_**
```bash
(base) [isg4@p02r09n19 P-oleracea-F]$ mkdir quality_assessment
(base) [isg4@p02r09n19 P-oleracea-F]$ cd quality_assessment/
(/gpfs/ysm/project/edwards/isg4/conda_envs/funannotate) [isg4@p02r09n19 quality_assessment]$ kallisto index -i P-oleracea-transcripts.idx ../trinity/Trinity.fasta
(/gpfs/ysm/project/edwards/isg4/conda_envs/funannotate) [isg4@p02r09n19 quality_assessment]$ kallisto quant -i P-oleracea-transcripts.idx -o kallisto-quant-output -b 100 ../P-oleracea-F-concat.fwd.fastq ../P-oleracea-F-concat.rev.fastq
```

Checking the json output file, 88.9% of reads mapped back to the transcriptome, which is great! 

#### **2.3.1.2 Genome guided**
```bash
(/gpfs/ysm/project/edwards/isg4/conda_envs/funannotate) [isg4@p02r09n20 de-novo-assembly]$ cd P-oleracea-F-gg/quality_assessment/
(/gpfs/ysm/project/edwards/isg4/conda_envs/funannotate) [isg4@p02r09n20 quality_assessment]$ kallisto index -i P-oleracea-gg-transcripts.idx ../trinity-gg/Trinity-GG.fasta
```

**Did not continue**

### 2.3.2 **Counting full length transcripts**
We can use the _P. amilis_ genome as a reference for counting the number of full (or nearly full) length transcripts in our assembly following [here](https://github.com/trinityrnaseq/trinityrnaseq/wiki/Counting-Full-Length-Trinity-Transcripts).

#### **2.3.2.1 _de novo_ rRNA filtered**
```bash
(/gpfs/ysm/project/edwards/isg4/conda_envs/funannotate) [isg4@p02r09n19 quality_assessment]$ makeblastdb -in ~/scratch60/Pamilis_funannotate/TRAIN/Portulaca-amilis.v0-FA1.6.0/update_results/Portulaca_amilis.proteins.fa -dbtype prot -title P-amilis-prot-db -out P-amilis-prot-db
(/gpfs/ysm/project/edwards/isg4/conda_envs/funannotate) [isg4@p02r09n19 quality_assessment]$ blastx -query ../trinity/Trinity.fasta -db P-amilis-prot-db -out blastx.outfmt6 -evalue 1e-20 -num_threads 20 -max_target_seqs 1 -outfmt 6
```

Now I'll use the singularity image to compute the length stats.

```bash
(/gpfs/ysm/project/edwards/isg4/conda_envs/funannotate) [isg4@p02r09n20 quality_assessment]$ singularity exec -e ../../trinityrnaseq.v2.11.0.simg $TRINITY_HOME/util/analyze_blastPlus_topHit_coverage.pl blastx.outfmt6 ../trinity/Trinity.fasta ~/scratch60/Pamilis_funannotate/TRAIN/Portulaca-amilis.v0-FA1.6.0/update_results/Portulaca_amilis.proteins.fa

#hit_pct_cov_bin	count_in_bin	>bin_below
100	6577	6577
90	1143	7720
80	880	8600
70	926	9526
60	1050	10576
50	1169	11745
40	1272	13017
30	1459	14476
20	1403	15879
10	318	16197
```

So, what this is telling us is that there were only 16,197 _P. amilis_ proteins that matched our _P. oleracea_ transcripts at and e-value of 1e-20. Remember, from the [Trinity page](https://github.com/trinityrnaseq/trinityrnaseq/wiki/Counting-Full-Length-Trinity-Transcripts),
>Only the single best matching Trinity transcript is reported for each top matching database entry; in other words, target database entries are counted uniquely. If a target protein matches multiple Trinity transcripts as their best hits, that target protein is counted only once along with that Trinity transcript that provides the highest BLAST bit score and longest match length.

I'll also try grouping BLAST hits to improve sequence coverage.

```bash
(/gpfs/ysm/project/edwards/isg4/conda_envs/funannotate) [isg4@p02r09n20 quality_assessment]$ singularity exec -e ../../trinityrnaseq.v2.11.0.simg $TRINITY_HOME/util/misc/blast_outfmt6_group_segments.pl blastx.outfmt6 ../trinity/Trinity.fasta ~/scratch60/Pamilis_funannotate/TRAIN/Portulaca-amilis.v0-FA1.6.0/update_results/Portulaca_amilis.proteins.fa > blastx.outfmt6.grouped
(/gpfs/ysm/project/edwards/isg4/conda_envs/funannotate) [isg4@p02r09n20 quality_assessment]$ singularity exec -e ../../trinityrnaseq.v2.11.0.simg $TRINITY_HOME/util/misc/blast_outfmt6_group_segments.tophit_coverage.pl blastx.outfmt6.grouped

#hit_pct_cov_bin	count_in_bin	>bin_below
100	6659	6659
90	1198	7857
80	908	8765
70	897	9662
60	995	10657
50	1137	11794
40	1237	13031
30	1442	14473
20	1410	15883
10	314	16197
```

So only 8765 proteins have nearly full length coverage (>80% alignment) and only 16197 have even partial alignments.

#### **2.3.2.2 Genome guided**
```bash
(base) [isg4@farnam2 P-oleracea-F-gg]$ cd quality_assessment/
(base) [isg4@farnam2 quality_assessment]$ cp ../../P-oleracea-F/quality_assessment/P-amilis-prot-db* .
(/gpfs/ysm/project/edwards/isg4/conda_envs/funannotate) [isg4@farnam2 quality_assessment]$ blastx -query ../trinity-gg/Trinity-GG.fasta -db P-amilis-prot-db -out blastx.outfmt6 -evalue 1e-20 -num_threads 20 -max_target_seqs 1 -outfmt 6
```

**Did not continue**

#### **2.3.2.3 _de novo_ without rRNA filter**
```bash
(base) [isg4@p02r09n20 P-oleracea-F-no-filter]$ mkdir quality_assessment
(base) [isg4@p02r09n20 P-oleracea-F-no-filter]$ cd quality_assessment/
(base) [isg4@p02r09n20 quality_assessment]$ singularity run ../../trinityrnaseq.v2.11.0.simg
Singularity> TRINITY_HOME=/usr/local/bin/trinityrnaseq/
Singularity> cp ../../P-oleracea-F/quality_assessment/P-amilis-prot-db.p* .
Singularity> blastx -query ../trinity/Trinity.fasta -db P-amilis-prot-db -out blastx.outfmt6 -evalue 1e-20 -num_threads 20 -max_target_seqs 1 -outfmt 6
Singularity> $TRINITY_HOME/util/analyze_blastPlus_topHit_coverage.pl blastx.outfmt6 ../trinity/Trinity.fasta ~/scratch60/Pamilis_funannotate/TRAIN/Portulaca-amilis.v0-FA1.6.0/update_results/Portulaca_amilis.proteins.fa
#hit_pct_cov_bin        count_in_bin    >bin_below
100     13390   13390
90      2154    15544
80      1625    17169
70      1576    18745
60      1438    20183
50      1296    21479
40      1229    22708
30      1278    23986
20      1207    25193
10      381     25574
```
Despite the large number of transcripts, there are only 17169 proteins that are represented by nearly full-length transcripts (>80% alignment coverage). There are also only 25574 proteins that have even partial alignments. I'll again try grouping hits to improve coverage.

```bash
Singularity> $TRINITY_HOME/util/misc/blast_outfmt6_group_segments.pl blastx.outfmt6 ../trinity/Trinity.fasta ~/scratch60/Pamilis_funannotate/TRAIN/Portulaca-amilis.v0-FA1.6.0/update_results/Portulaca_amilis.proteins.fa > blastx.outfmt6.grouped
Singularity> $TRINITY_HOME/util/misc/blast_outfmt6_group_segments.tophit_coverage.pl blastx.outfmt6.grouped
#hit_pct_cov_bin        count_in_bin    >bin_below
100     13859   13859
90      2263    16122
80      1598    17720
70      1470    19190
60      1301    20491
50      1199    21690
40      1156    22846
30      1235    24081
20      1159    25240
10      336     25576
```

This moved the needle a _tiny_ bit, but not much.

### **2.3.3 Transcriptome Contig Nx and ExN50 stats**
#### **2.3.3.1 _de novo_ rRNA filter**
```bash
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@p02r09n20 quality_assessment]$ singularity run ../../trinityrnaseq.v2.11.0.simg
Singularity> TRINITY_HOME=/usr/local/bin/trinityrnaseq/
Singularity> $TRINITY_HOME/util/TrinityStats.pl ../trinity/Trinity.fasta
################################
## Counts of transcripts, etc.
################################
Total trinity 'genes':  34666
Total trinity transcripts:      50495
Percent GC: 44.89

########################################
Stats based on ALL transcript contigs:
########################################

        Contig N10: 3098
        Contig N20: 2434
        Contig N30: 2016
        Contig N40: 1718
        Contig N50: 1438

        Median contig length: 611
        Average contig: 914.74
        Total assembled bases: 46189551


#####################################################
## Stats based on ONLY LONGEST ISOFORM per 'GENE':
#####################################################

        Contig N10: 2877
        Contig N20: 2235
        Contig N30: 1849
        Contig N40: 1532
        Contig N50: 1241

        Median contig length: 442
        Average contig: 758.17
        Total assembled bases: 26282565
```

The next step is to create the transcript-expression matrix based on Kallisto results for each sample.

```bash
(base) [isg4@farnam2 quality_assessment]$ pwd
/home/isg4/scratch60/drought-diff-exp/de-novo-assembly/P-oleracea-F/quality_assessment
(base) [isg4@farnam2 quality_assessment]$ mkdir expr-matrices
(base) [isg4@farnam2 quality_assessment]$ cd expr-matrices/
(base) [isg4@p02r09n20 expr-matrices]$ singularity run ../../../trinityrnaseq.v2.11.0.simg
Singularity> TRINITY_HOME=/usr/local/bin/trinityrnaseq/
Singularity> $TRINITY_HOME/util/abundance_estimates_to_matrix.pl --est_method kallisto --gene_trans_map ../../trinity/Trinity.fasta.gene_trans_map --name_sample_by_basedir ~/scratch60/drought-diff-exp/Kallisto/P-oleracea/rRNA-filtered/P-oleracea-F_*/abundance.tsv
Singularity> $TRINITY_HOME/util/misc/contig_ExN50_statistic.pl kallisto.isoform.TMM.EXPR.matrix ../../trinity/Trinity.fasta | tee ExN50.isoform.stats
```

The `abundance_estimates_to_matrix.pl` script created the following files:
- kallisto.gene.TMM.EXPR.matrix
- kallisto.gene.TPM.not_cross_norm
- kallisto.gene.TPM.not_cross_norm.TMM_info.txt
- kallisto.gene.TPM.not_cross_norm.runTMM.R
- kallisto.gene.counts.matrix
- kallisto.isoform.TMM.EXPR.matrix
- kallisto.isoform.TPM.not_cross_norm
- kallisto.isoform.TPM.not_cross_norm.TMM_info.txt
- kallisto.isoform.TPM.not_cross_norm.runTMM.R
- kallisto.isoform.counts.matrix

But the `gene` related files don't work with `contig_ExN50_statistic.pl`. In order to get _gene_ based stats, I tried to run the following commands

```bash
Singularity> $TRINITY_HOME/util/abundance_estimates_to_matrix.pl --est_method kallisto --gene_trans_map none --name_sample_by_basedir ~/scratch60/drought-diff-exp/Kallisto/P-oleracea/rRNA-filtered/P-oleracea-F_*/abundance.tsv --out_prefix kallist.gene
```

with `--gene_trans_map none`. Then

```bash
Singularity> $TRINITY_HOME/util/misc/contig_ExN50_statistic.pl kallist.gene.isoform.TMM.EXPR.matrix ../../trinity/Trinity.fasta | tee ExN50.gene.stats
```
but I got identical results as the isoform level analysis. This isn't super important, and we can still learn a lot from the isoform level data. It looks like our ExN50 peaked around 75-80, and our Ex90N50 = 1454:
```bash
Singularity> tail -n 25 ExN50.isoform.stats
Ex      ExN50   num_genes
76      1559    6739
77      1562    7196
78      1559    7681
79      1562    8197
80      1561    8745
81      1562    9329
82      1554    9952
83      1551    10613
84      1542    11316
85      1534    12065
86      1523    12862
87      1506    13711
88      1491    14616
89      1474    15581
90      1454    16616
91      1436    17731
92      1422    18937
93      1394    20247
94      1364    21682
95      1331    23271
96      1296    25063
97      1259    27154
98      1211    29776
99      1126    34651
100     1126    34666
```
#### **2.3.3.2 Genome guided**
```bash
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@p02r09n20 de-novo-assembly]$ singularity run trinityrnaseq.v2.11.0.simg
Singularity> cd P-oleracea-F-gg/quality_assessment/
Singularity> TRINITY_HOME=/usr/local/bin/trinityrnaseq/
Singularity> $TRINITY_HOME/util/TrinityStats.pl ../trinity-gg/Trinity-GG.fasta
################################
## Counts of transcripts, etc.
################################
Total trinity 'genes':  17378
Total trinity transcripts:      20304
Percent GC: 44.01

########################################
Stats based on ALL transcript contigs:
########################################

        Contig N10: 953
        Contig N20: 698
        Contig N30: 558
        Contig N40: 466
        Contig N50: 396

        Median contig length: 306
        Average contig: 382.25
        Total assembled bases: 7761223


#####################################################
## Stats based on ONLY LONGEST ISOFORM per 'GENE':
#####################################################

        Contig N10: 930
        Contig N20: 682
        Contig N30: 545
        Contig N40: 458
        Contig N50: 389

        Median contig length: 302
        Average contig: 376.87
        Total assembled bases: 6549272
```
**Based on the length distributions above and the BUSCO scores below I will not continue to analyze the genome guided assembly due to it's poor quality**.

#### **2.3.3.3 _de novo_ no rRNA filtering**
```bash
(base) [isg4@p02r09n20 P-oleracea-F-no-filter]$ singularity run ../trinityrnaseq.v2.11.0.simg
Singularity> TRINITY_HOME=/usr/local/bin/trinityrnaseq/
Singularity> $TRINITY_HOME/util/TrinityStats.pl ./trinity/Trinity.fasta
################################
## Counts of transcripts, etc.
################################
Total trinity 'genes':	230895
Total trinity transcripts:	444307
Percent GC: 40.82

########################################
Stats based on ALL transcript contigs:
########################################

	Contig N10: 3922
	Contig N20: 2940
	Contig N30: 2360
	Contig N40: 1926
	Contig N50: 1544

	Median contig length: 544
	Average contig: 926.69
	Total assembled bases: 411733304


#####################################################
## Stats based on ONLY LONGEST ISOFORM per 'GENE':
#####################################################

	Contig N10: 3505
	Contig N20: 2519
	Contig N30: 1881
	Contig N40: 1383
	Contig N50: 1018

	Median contig length: 393
	Average contig: 683.27
	Total assembled bases: 157763070
```
Okay so that's an insane number of genes and isoforms. Something is not right here, and I have a feeling that trinity may have assembled contigs for each sample, which I do not want. I'll begrudgingly try one more assembly of concatenated reads.

```bash
################################
Total trinity 'genes':  230575
Total trinity transcripts:      444309
Percent GC: 40.82

########################################
Stats based on ALL transcript contigs:
########################################

        Contig N10: 3879
        Contig N20: 2916
        Contig N30: 2350
        Contig N40: 1920
        Contig N50: 1542

        Median contig length: 545
        Average contig: 925.41
        Total assembled bases: 411168554


#####################################################
## Stats based on ONLY LONGEST ISOFORM per 'GENE':
#####################################################

        Contig N10: 3503
        Contig N20: 2515
        Contig N30: 1877
        Contig N40: 1385
        Contig N50: 1017

        Median contig length: 394
        Average contig: 683.29
        Total assembled bases: 157550664
```
So the assemblies are almost identical regardless of the way the non-rRNA-filtered reads were given to Trinity. That is reassuring but I had hoped that we would not have so many short transcripts. I'll only work with the former below.

```bash
(base) [isg4@p02r09n20 ~]$ cd scratch60/drought-diff-exp/de-novo-assembly/P-oleracea-F-no-filter/quality_assessment/
(base) [isg4@p02r09n20 ~]$ singularity run ../trinityrnaseq.v2.11.0.simg
Singularity> mkdir expr-matrices
Singularity> cd expr-matrices/
Singularity> $TRINITY_HOME/util/abundance_estimates_to_matrix.pl --est_method kallisto --gene_trans_map ../../trinity/Trinity.fasta.gene_trans_map --name_sample_by_basedir ~/scratch60/drought-diff-exp/Kallisto/P-oleracea/no-filter/P-oleracea-F*/abundance.tsv
```

#### **2.3.3.4 Ferrari _et al._ (2019) _de novo_**
This _P. oleracea_ assembly was done by Jose. I want to see how my _de novo_ assembly stacks up against it and the LCM assembly (below).

First, I'll need to transfer the assemblies from `/SAY/standard2/eje5-CC0522-FASEEB/shared/jmv_oleracea_transcriptomes/` to two new directories in `drought--diff-exp/de-novo-assembly`.
```bash
(base) [isg4@farnam2 de-novo-assembly]$ mkdir P-oleracea-Ferrari2019 P-oleracea-LCM
(base) [isg4@farnam1 de-novo-assemmbly]$ tmux new -s transfer
(base) [isg4@farnam2 de-novo-assembly]$ srun --pty --partition transfer --cpus-per-task=1 --time=6:00:00 bash
(base) [isg4@c22n02 de-novo-assembly]$ cd /SAY/standard2/eje5-CC0522-FASEEB/shared/jmv_oleracea_transcriptomes/
(base) [isg4@c22n02 jmv_oleracea_transcriptomes]$ rsync -avP lcm_oleracea_Trinity.fasta isg4@farnam.hpc.yale.edu:/home/isg4/scratch60/drought-diff-exp/de-novo-assembly/P-oleracea-LCM/
(base) [isg4@c22n02 jmv_oleracea_transcriptomes]$ rsync -avP Renata_Fastas_unnanotated.fas isg4@farnam.hpc.yale.edu:/home/isg4/scratch60/drought-diff-exp/de-novo-assembly/P-oleracea-Ferrari2019/
```

Now to run the Trinity stats.
```bash
(base) [isg4@p02r09n20 P-oleracea-Ferrari2019]$ singularity run ../trinityrnaseq.v2.11.0.simg
Singularity> TRINITY_HOME=/usr/local/bin/trinityrnaseq/
(base) [isg4@p02r09n20 P-oleracea-Ferrari2019]$ singularity run ../trinityrnaseq.v2.11.0.simg
Singularity> TRINITY_HOME=/usr/local/bin/trinityrnaseq/
Singularity> $TRINITY_HOME/util/TrinityStats.pl Renata_Fastas_unnanotated.fas
################################
## Counts of transcripts, etc.
################################
Total trinity 'genes':	49401
Total trinity transcripts:	84494
Percent GC: 44.66

########################################
Stats based on ALL transcript contigs:
########################################

	Contig N10: 4354
	Contig N20: 3299
	Contig N30: 2676
	Contig N40: 2227
	Contig N50: 1851

	Median contig length: 1021
	Average contig: 1359.19
	Total assembled bases: 114843449


#####################################################
## Stats based on ONLY LONGEST ISOFORM per 'GENE':
#####################################################

	Contig N10: 5059
	Contig N20: 3814
	Contig N30: 3121
	Contig N40: 2608
	Contig N50: 2170

	Median contig length: 941
	Average contig: 1410.46
	Total assembled bases: 69678157
```

#### **2.3.3.5 _de novo_ LCM**
This assembly was also done by Jose from laser capture microdissection (LCM) experiments on _P. oleracea_.

Continuing in the singularity container above...
```bash
Singularity> cd ../P-oleracea-LCM/
Singularity> $TRINITY_HOME/util/TrinityStats.pl lcm_oleracea_Trinity.fasta
################################
## Counts of transcripts, etc.
################################
Total trinity 'genes':	76160
Total trinity transcripts:	134810
Percent GC: 42.46

########################################
Stats based on ALL transcript contigs:
########################################

	Contig N10: 3249
	Contig N20: 2574
	Contig N30: 2166
	Contig N40: 1855
	Contig N50: 1576

	Median contig length: 630
	Average contig: 970.71
	Total assembled bases: 130861245


#####################################################
## Stats based on ONLY LONGEST ISOFORM per 'GENE':
#####################################################

	Contig N10: 3078
	Contig N20: 2398
	Contig N30: 1972
	Contig N40: 1598
	Contig N50: 1240

	Median contig length: 383
	Average contig: 709.65
	Total assembled bases: 54046791
```
### **2.3.4 BUSCO**
#### **2.3.4.1 _de novo_ rRNA filter**
As with the _P. amilis_ data, I'll run BUSCO on our transcripts.

```bash
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@p02r09n19 quality_assessment]$ singularity run docker://ezlabgva/busco:v5.beta.1_cv1
Singularity> busco -i ../trinity/Trinity.fasta -o P-oleracea-BUCSO -m transcriptome -l embryophyta -c 20 --out_path ./BUSCO
...
...
...
	--------------------------------------------------
	|Results from dataset embryophyta_odb10           |
	--------------------------------------------------
	|C:48.8%[S:24.5%,D:24.3%],F:16.9%,M:34.3%,n:1614  |
	|789	Complete BUSCOs (C)                       |
	|396	Complete and single-copy BUSCOs (S)       |
	|393	Complete and duplicated BUSCOs (D)        |
	|272	Fragmented BUSCOs (F)                     |
	|553	Missing BUSCOs (M)                        |
	|1614	Total BUSCO groups searched               |
	--------------------------------------------------
INFO:	BUSCO analysis done. Total running time: 4403 seconds
INFO:	Results written in ./BUSCO/P-oleracea-BUCSO
```

Surprisingly, our BUSCO scores are not very good. Less than 50% complete and 34.3% missing. I'll have to look into this a bit more. I want to see how these numbers stack up against the genome guided Trinity assembly of the _P. amilis_ data.

```
(base) [isg4@p02r09n20 P-oleracea-F-gg]$ mkdir quality assessment
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@p02r09n20 P-oleracea-F-gg]$ singularity run docker://ezlabgva/busco:v5.beta.1_cv1
Singularity> busco -i ~/scratch60/Pamilis_funannotate/TRAIN/Portulaca-amilis.v0-FA1.6.0/training/trinity.fasta -o P-amilis-trinity-gg-BUSCO -m transcriptome -l embryophyta -c 20 --out_path ./BUSCO

...
...
        --------------------------------------------------
        |Results from dataset embryophyta_odb10           |
        --------------------------------------------------
        |C:90.3%[S:30.8%,D:59.5%],F:5.7%,M:4.0%,n:1614    |
        |1457   Complete BUSCOs (C)                       |
        |497    Complete and single-copy BUSCOs (S)       |
        |960    Complete and duplicated BUSCOs (D)        |
        |92     Fragmented BUSCOs (F)                     |
        |65     Missing BUSCOs (M)                        |
        |1614   Total BUSCO groups searched               |
        --------------------------------------------------
```

So the _P. amilis_ transcripts from the genome guided assembly are very complete. The _P. oleracea_ data should look similar, but are roughly half as complete.

#### **2.3.4.2 Genome guided**
```bash
Singularity> cd P-oleracea-F-gg/quality_assessment/
Singularity> busco -i ../trinity-gg/Trinity-GG.fasta -o P-oleracea-gg-BUSCO -m transcriptome -l embryophyta -c 20 --out_path ./BUSCO
...
...
        --------------------------------------------------
        |Results from dataset embryophyta_odb10           |
        --------------------------------------------------
        |C:4.7%[S:4.5%,D:0.2%],F:22.6%,M:72.7%,n:1614     |
        |76     Complete BUSCOs (C)                       |
        |72     Complete and single-copy BUSCOs (S)       |
        |4      Complete and duplicated BUSCOs (D)        |
        |365    Fragmented BUSCOs (F)                     |
        |1173   Missing BUSCOs (M)                        |
        |1614   Total BUSCO groups searched               |
        --------------------------------------------------
```

Okay, so these results are terrible. I'm nont sure what's going on. To explore the results a little further I set up a [gVolante run](https://gvolante.riken.jp/script/result.cgi?202101272357-W9KQD1R3WLM3BTB9). This showed similar results (base on BUSCO 2/3). So it doesn't seem like this is a good assembly. I'll have to stick with the _de novo_, but maybe there are ways to improve it.

#### **2.3.4.3 _de novo_ no rRNA filter**
```bash
(base) [isg4@p02r09n19 P-oleracea-F-no-filter]$ singularity exec -e docker://ezlabgva/busco:v5.beta.1_cv1 busco -i trinity/Trinity.fasta -o P-oleracea-F-no-filter -m transcriptome -l embryophyta -c 20 --out_path ./BUSCO

        --------------------------------------------------
        |Results from dataset embryophyta_odb10           |
        --------------------------------------------------
        |C:94.8%[S:10.0%,D:84.8%],F:3.1%,M:2.1%,n:1614    |
        |1530   Complete BUSCOs (C)                       |
        |162    Complete and single-copy BUSCOs (S)       |
        |1368   Complete and duplicated BUSCOs (D)        |
        |50     Fragmented BUSCOs (F)                     |
        |34     Missing BUSCOs (M)                        |
        |1614   Total BUSCO groups searched               |
        --------------------------------------------------
```

This next assembly was run by concatenating all of the non-rRNA filtered reads rather than giving each set of forward and reverse reads to Trinity.

```bash
(base) [isg4@p02r09n20 P-oleracea-F-no-filter]$ singularity exec -e docker://ezlabgva/busco:v5.beta.1_cv1 busco -i trinity-concat/Trinity.fasta -o P-oleracea-F-no-filter-concat -m transcriptome -l embryophyta -c 20 --out_path ./BUSCO/

***** Results: *****

	C:94.3%[S:10.7%,D:83.6%],F:3.7%,M:2.0%,n:1614
	1522	Complete BUSCOs (C)
	172	Complete and single-copy BUSCOs (S)
	1350	Complete and duplicated BUSCOs (D)
	59	Fragmented BUSCOs (F)
	33	Missing BUSCOs (M)
	1614	Total BUSCO groups searched
```

#### **2.3.4.4 Ferrari _et al._ (2019) _de novo_**
```bash
(base) [isg4@p02r09n20 P-oleracea-Ferrari2019]$ singularity exec -e docker://ezlabgva/busco:v5.beta.1_cv1 busco -i Renata_Fastas_unnanotated.fas -o P-oleracea-Ferrari2019-BUSCO -m transcriptome -l embryophyta -c 20 --out_path ./BUSCO
        ***** Results: *****

        C:77.1%[S:58.6%,D:18.5%],F:17.0%,M:5.9%,n:1614
        1243    Complete BUSCOs (C)
        945     Complete and single-copy BUSCOs (S)
        298     Complete and duplicated BUSCOs (D)
        275     Fragmented BUSCOs (F)
        96      Missing BUSCOs (M)
        1614    Total BUSCO groups searched
```
#### **2.3.3.5 _de novo_ LCM**
```bash
(base) [isg4@p02r09n20 P-oleracea-LCM]$ singularity exec -e docker://ezlabgva/busco:v5.beta.1_cv1 busco -i lcm_oleracea_Trinity.fasta -o P-oleracea-LCM-BUSCO -m transcriptome -l embryophyta -c 20 --out_path ./BUSCO
        ***** Results: *****

        C:77.5%[S:14.1%,D:63.4%],F:8.3%,M:14.2%,n:1614
        1251    Complete BUSCOs (C)
        227     Complete and single-copy BUSCOs (S)
        1024    Complete and duplicated BUSCOs (D)
        134     Fragmented BUSCOs (F)
        229     Missing BUSCOs (M)
        1614    Total BUSCO groups searched
```

### **2.3.5 Comparing assemblies with DETONATE**
I'll try using [DETONATE](http://deweylab.biostat.wisc.edu/detonate/) to compare the _de novo_ and genome guided assemblies.

```bash
(/gpfs/ysm/project/edwards/isg4/conda_envs/funannotate) [isg4@p02r09n20 quality_assessment]$ cd ~/project/apps/
(/gpfs/ysm/project/edwards/isg4/conda_envs/funannotate) [isg4@p02r09n20 apps]$ curl -O http://deweylab.biostat.wisc.edu/detonate/detonate-1.11-precompiled.tar.gz
(/gpfs/ysm/project/edwards/isg4/conda_envs/funannotate) [isg4@p02r09n20 apps]$ tar xvf detonate-1.11-precompiled.tar.gz
```

With the software available, now I need to compute the fragment length distributions of the reads and transcripts. The kallisto run (above) yielded and estimate fragment length of 201.209 for our reads. Because we don't have _true_ mRNA length distribution data for _P. oleracea_, I'll have to either estimate it from the assembly or use _P. amilis_ numbers as a proxy. Here is how to estimate the assembly stats with DETONATE tools.

```bash
(/gpfs/ysm/project/edwards/isg4/conda_envs/funannotate) [isg4@p02r09n20 detonate-1.11-precompiled]$ cd ~/scratch60/drought-diff-exp/de-novo-assembly/P-oleracea-F/quality_assessment
(/gpfs/ysm/project/edwards/isg4/conda_envs/funannotate) [isg4@p02r09n20 quality_assessment]$ ~/project/apps/detonate-1.11-precompiled/rsem-eval/rsem-eval-estimate-transcript-length-distribution ../trinity/Trinity.fasta P-oleracea-de-novo.dist
(/gpfs/ysm/project/edwards/isg4/conda_envs/funannotate) [isg4@p02r09n20 quality_assessment]$ cat P-oleracea-de-novo.dist
914.735142093277	819.804389781192
```
These numbers are mmuch lower than the 1355.1035809262573	+/- 1201.0626508651153 from the _P. amilis_ predicted mRNAs.

```bash
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@p02r09n20 quality_assessment]$ cat P-amilis-mrna-transcripts.dist
1355.1035809262573	1201.0626508651153
```

I'll use the _P. amilis_ numbers because they are likely closery to the true length of _P. oleracea_ mRNAs (which are in the file above). Now I'll use these data in the `rsem-eval-calc` run. DETONATE was being annoying about glibc stuff, so created a new environment for it.


```bash
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@p02r09n20 quality_assessment]$ conda install -c bioconda detonate
(base) [isg4@p02r09n20 quality_assessment]$ conda activate detonate
(/gpfs/ysm/project/edwards/isg4/conda_envs/detonate) [isg4@p02r09n20 quality_assessment]$ conda install bowtie=1
```

I also had to install bowtie (make sure it's version 1). Now to run the batch file.

```bash
#!/bin/bash
#SBATCH --job-name=rsem-eval-calc
#SBATCH --time=36:00:00
#SBATCH -c 20
#SBATCH -p pi_edwards
#SBATCH --mem=36G
#SBATCH --mail-type=ALL
#SBATCH --mail-user=ian.gilman@yale.edu
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err
#SBATCH --ntasks-per-node=1

dt=$(date '+%d/%m/%Y %H:%M:%S')
echo [$dt] "Begin rsem-eval-calc..."

mkdir rsem-eval

rsem-eval-calculate-score --paired-end ../P-oleracea-F-concat.fwd.fastq ../P-oleracea-F-concat.rev.fastq ../trinity/Trinity.fasta rsem-eval/P-oleracea-de-novo 201.209 --transcript-length-parameters P-amilis-mrna-transcripts.dist -p 20

dt=$(date '+%d/%m/%Y %H:%M:%S')
echo [$dt] "Finished rsem-eval-calc"
```

### **2.3.6 transrate**
[Transrate](http://hibberdlab.com/transrate/index.html) is another _de novo_ quality assessment tool. I'll try using a singularity container again.

```bash
(base) [isg4@p02r09n20 de-novo-assembly]$ singularity pull docker://macmaneslab/orp:2.2.6
(base) [isg4@p02r09n20 de-novo-assembly]$ singularity run docker://macmaneslab/orp:2.2.6
Singularity> cd ~/project/apps/
Singularity> git clone https://github.com/macmanes-lab/Oyster_River_Protocol.git
Singularity> cd Oyster_River_Protocol
Singularity> make
```

## **2.4 Transcript reduction**
I'll apply a couple of methods to reduce the number of redundant, low quality, and non-coding transcripts from the _de novo P. oleracea_ transcriptome without rRNA filtering.

### **2.4.1 CD-HIT**
[CD-HIT](http://weizhongli-lab.org/lab-wiki/doku.php?id=cd-hit-user-guide) clusters similar sequences for reducing redundant transcipts. I'll run CD-HIT according to the Trinity user guide.

```bash
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@p02r09n20 P-oleracea-F-no-filter]$ cd CD-HIT/
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@p02r09n20 CD-HIT]$ cd-hit-est -o Trinity.cluster98 -c 0.98 -i ../trinity/Trinity.fasta -p 1 -d 0 -b 3 -T 0
```

We reduced the number of transcripts from 444,307 to 413,658. So not a huge reduction. Trinity stats found
```bash
################################
Total trinity 'genes':  230086
Total trinity transcripts:      413658
Percent GC: 40.58

########################################
Stats based on ALL transcript contigs:
########################################

        Contig N10: 3757
        Contig N20: 2817
        Contig N30: 2251
        Contig N40: 1820
        Contig N50: 1446

        Median contig length: 520
        Average contig: 882.41
        Total assembled bases: 365016900


#####################################################
## Stats based on ONLY LONGEST ISOFORM per 'GENE':
#####################################################

        Contig N10: 3507
        Contig N20: 2521
        Contig N30: 1883
        Contig N40: 1385
        Contig N50: 1019

        Median contig length: 394
        Average contig: 684.43
        Total assembled bases: 157478620
```
So we removed isoforms almost exclusively using CD-HIT, as the the number of "genes" barely changed. The length statistics slightly decreased, meaning that we removed some longer transcripts.

**It's time to call it quits on refining this assembly. I will move this to the transfer node so Jose can use it**.

```bash
(base) [isg4@farnam2 CD-HIT]$ srun --pty --partition transfer --cpus-per-task=1 --time=6:00:00 bash
(base) [isg4@c22n01 CD-HIT]$ mkdir /SAY/standard2/eje5-CC0522-FASEEB/shared/Portulaca/Drought_Exp-2019/P_oleracea-Florida/Assembled-transcriptomes
(base) [isg4@c22n01 CD-HIT]$ cp ../trinity/Trinity.fasta /SAY/standard2/eje5-CC0522-FASEEB/shared/Portulaca/Drought_Exp-2019/P_oleracea-Florida/Assembled-transcriptomes
```
### **2.4.2 TransDecoder**
I'll also run [TransDecoder](https://github.com/TransDecoder/TransDecoder/wiki) to predict open reading frames.

```bash
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@p02r09n20 P-oleracea-F-no-filter]$ mkdir TransDecoder
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@p02r09n20 P-oleracea-F-no-filter]$ cd TransDecoder/
(/gpfs/ysm/project/edwards/isg4/conda_envs/funannotate) [isg4@p02r09n20 TransDecoder]$ TransDecoder.LongOrfs -t ../CD-HIT/Trinity.cluster98.fasta
```
This resulted in 198,026 predicted coding sequencing. Running the Trinity stats again found
```bash
################################
## Counts of transcripts, etc.
################################
Total trinity 'genes':  45285
Total trinity transcripts:      198026
Percent GC: 46.48

########################################
Stats based on ALL transcript contigs:
########################################

        Contig N10: 2490
        Contig N20: 1803
        Contig N30: 1413
        Contig N40: 1116
        Contig N50: 861

        Median contig length: 441
        Average contig: 685.31
        Total assembled bases: 135709041


#####################################################
## Stats based on ONLY LONGEST ISOFORM per 'GENE':
#####################################################

        Contig N10: 2952
        Contig N20: 2193
        Contig N30: 1740
        Contig N40: 1428
        Contig N50: 1149

        Median contig length: 471
        Average contig: 793.23
        Total assembled bases: 35921235
```
So we're down to ~45k genes
# 3. Read quantification
## 3.1 RSEM
I'll begin read quanitification with RSEM v1.3.0, which is an alignment-based program and is available on our cluster already.

```bash
(super_funannotate) [isg4@c15n07 drought-diff-exp]$ mkdir -p RSEM/Portulaca-amilis
(super_funannotate) [isg4@c15n07 drought-diff-exp]$ module load RSEM
(super_funannotate) [isg4@c15n07 RSEM]$ module load STAR
(super_funannotate) [isg4@c15n07 RSEM]$ cd RSEM/Portulaca-amilis
(super_funannotate) [isg4@c15n07 Portulaca-amilis]$ rsem-prepare-reference --gff3 ~/scratch60/Pamilis_funannotate/TRAIN/Portulaca-amilis.v0-FA1.6.0/update_results/Portulaca_amilis.gff3 --bowtie2 --star ~/project/Pamilis_funannotate/CLEAN/Pamilis_Final_HiRise.clean.sorted.fasta Portulaca-amilis
(super_funannotate) [isg4@c15n07 Portulaca-amilis]$ mkdir calculate-expression
```

Then I used an array job to run each sample.

```bash
#!/bin/bash
#SBATCH --job-name=rsem-ce
#SBATCH --time=4:00:00
#SBATCH -c 4
#SBATCH -p pi_edwards
#SBATCH --mem=8G
#SBATCH --array=1-46
#SBATCH --ntasks-per-node=1
#SBATCH --mail-type=ALL
#SBATCH --mail-user=ian.gilman@yale.edu
#SBATCH --output=rsem-ce-%A-%a.out
#SBATCH --error=rsem-ce-%A-%a.err

module load RSEM STAR

sleep $((SLURM_ARRAY_TASK_ID*60))

SAMPLES=(
P-amilis_002_174_019
P-amilis_004_150_043
...
)

SAMPLE=${SAMPLES[$SLURM_ARRAY_TASK_ID-1]}
dt=$(date '+%d/%m/%Y %H:%M:%S')
echo [$dt] "Begin bowtie2"

rsem-calculate-expression -p 4 --bowtie2 --paired-end ~/scratch60/drought-diff-exp/quality_control/PRINSEQ/${SAMPLE}/${SAMPLE}.G_1.fastq ~/scratch60/drought-diff-exp/quality_control/PRINSEQ/${SAMPLE}/${SAMPLE}.G_2.fastq Portulaca-amilis calculate-expression/${SAMPLE}.bowtie2

dt=$(date '+%d/%m/%Y %H:%M:%S')
echo [$dt] "Begin STAR"

rsem-calculate-expression -p 4 --star --paired-end ~/scratch60/drought-diff-exp/quality_control/PRINSEQ/${SAMPLE}/${SAMPLE}.G_1.fastq ~/scratch60/drought-diff-exp/quality_control/PRINSEQ/${SAMPLE}/${SAMPLE}.G_2.fastq Portulaca-amilis calculate-expression/${SAMPLE}.star

dt=$(date '+%d/%m/%Y %H:%M:%S')
echo [$dt] "Finished $SAMPLE"
```

I ended up going with Kallisto on all analyses (below) but compressed and saved the RSEM results in `project`.

```bash
(base) [isg4@farnam1 drought-diff-exp]$ mkdir -p ~/project/drought-diff-exp
(base) [isg4@farnam1 drought-diff-exp]$ tar -czvf RSEM.tar.gz RSEM/
(base) [isg4@farnam1 drought-diff-exp]$ mv RSEM.tar.gz ~/project/drought-diff-exp/
```

That archive is still 326G, so I'll probably want to delete it at some point. (**Deleted 17 December 2020**)

## 3.2 Kallisto
### **3.2.1 _P. amilis_**
I'll also try using Kallisto, an alignment-free program, already part of our `conda` environment.

```bash
(super_funannotate) [isg4@c15n07 drought-diff-exp]$ mkdir -p Kallisto/Portulaca-amilis
(super_funannotate) [isg4@c15n07 drought-diff-exp]$ cd Kallisto/Portulaca-amilis
(super_funannotate) [isg4@c15n07 Portulaca-amilis]$ kallisto index -i ./P-amilis-update-mRNA.index ~/scratch60/Pamilis_funannotate/TRAIN/Portulaca-amilis.v0-FA1.6.0/update_results/Portulaca_amilis.mrna-transcripts.fa > P-amilis-update-mRNA.index.log 2>&1
```

### **3.2.2 _P oleracea_**
#### **3.2.2.1 rRNA filtered reads**

```bash
(/gpfs/ysm/project/edwards/isg4/conda_envs/funannotate) [isg4@p02r09n20 drought-diff-exp]$ cd Kallisto/
(/gpfs/ysm/project/edwards/isg4/conda_envs/funannotate) [isg4@p02r09n20 drought-diff-exp]$ mkdir -p P-oleracea/rRNA-filtered P-oleracea/no-filter
(/gpfs/ysm/project/edwards/isg4/conda_envs/funannotate) [isg4@p02r09n20 drought-diff-exp]$ cd P-oleracea/rRNA-filtered/
```

I'll copy over the Kallisto index I already created during quality assessment and an array slurm script for running Kallisto on multiple samples from the _P. amilis_ work.

```bash
(/gpfs/ysm/project/edwards/isg4/conda_envs/funannotate) [isg4@p02r09n20 rRNA-filtered]$ cp ../../../de-novo-assembly/P-oleracea-F/quality_assessment/P-oleracea-transcripts.idx .
(/gpfs/ysm/project/edwards/isg4/conda_envs/funannotate) [isg4@p02r09n20 rRNA-filtered]$ cp ../../Portulaca-amilis/kallisto-array.slurm .
```

I editted the array job to work with the rRNA filtered data.

```bash
#!/bin/bash
#SBATCH --job-name=kallisto-array
#SBATCH --time=6:00:00
#SBATCH -c 20
#SBATCH -p general
#SBATCH --mem=24G
#SBATCH --array=1-44
#SBATCH --ntasks-per-node=1
#SBATCH --mail-type=ALL
#SBATCH --mail-user=ian.gilman@yale.edu
#SBATCH --output=%x-%A-%a.out
#SBATCH --error=%x-%A-%a.err

sleep $((SLURM_ARRAY_TASK_ID*60))

SAMPLES=(
P-oleracea-F_001_186_007
P-oleracea-F_005_138_055
...
P-oleracea-F_142_127_066
)

SAMPLE=${SAMPLES[$SLURM_ARRAY_TASK_ID-1]}
dt=$(date '+%d/%m/%Y %H:%M:%S')
echo [$dt] "Begin $SAMPLE"

kallisto quant -i P-oleracea-transcripts.idx -o $SAMPLE -b 100 --threads 20 ~/scratch60/drought-diff-exp/quality_control/SortMeRNA/${SAMPLE}/out/${SAMPLE}.fwd.fastq ~/scratch60/drought-diff-exp/quality_control/SortMeRNA/${SAMPLE}/out/${SAMPLE}.rev.fastq

dt=$(date '+%d/%m/%Y %H:%M:%S')
echo [$dt] "Finished $SAMPLE"
```


#### **3.2.2.2 non-rRNA-filtered reads**
```bash
(/gpfs/ysm/project/edwards/isg4/conda_envs/funannotate) [isg4@p02r09n20 no-filter]$ kallisto index -i P-oleracea-F-no-filter-transcript.idx ~/scratch60/drought-diff-exp/de-novo-assembly/P-oleracea-F-no-filter/trinity/Trinity.fasta
(/gpfs/ysm/project/edwards/isg4/conda_envs/funannotate) [isg4@p02r09n20 no-filter]$ cp ../rRNA-filtered/kallisto-array.slurm .
```

I then ran the same array job as before with this modified kallisto call.

```bash
kallisto quant -i P-oleracea-F-no-filter-transcript.idx -o $SAMPLE -b 100 --threads 20 /home/isg4/scratch60/drought-diff-exp/quality_control/PRINSEQ/${SAMPLE}/${SAMPLE}.G_1.fastq /home/isg4/scratch60/drought-diff-exp/quality_control/PRINSEQ/${SAMPLE}/${SAMPLE}.G_2.fastq
```
#### **3.2.2.2 non-rRNA-filtered reads 98% clustering**
This set of Kallisto runs is being done on the transcripts that passed through CD-HIT clustering at a 98% similarity threshold.

```bash
(/gpfs/ysm/project/edwards/isg4/conda_envs/funannotate) [isg4@p02r09n20 P-oleracea]$ mkdir no-filter-cluster98
(/gpfs/ysm/project/edwards/isg4/conda_envs/funannotate) [isg4@p02r09n20 P-oleracea]$ cd no-filter-cluster98/
```

I ran the index command through a batch file:
```bash
kallisto index -i P-oleracea-F-no-filter-cluster98-transcript.idx ~/scratch60/drought-diff-exp/de-novo-assembly/P-oleracea-F-no-filter/CD-HIT/Trinity.cluster98.fasta
```
and recycled the array quant jobs above.

```bash
kallisto quant -i P-oleracea-F-no-filter-cluster98-transcript.idx -o $SAMPLE -b 100 --threads 20 /home/isg4/scratch60/drought-diff-exp/quality_control/PRINSEQ/${SAMPLE}/${SAMPLE}.G_1.fastq /home/isg4/scratch60/drought-diff-exp/quality_control/PRINSEQ/${SAMPLE}/${SAMPLE}.G_2.fastq
```

# 4. DGE analyses with sleuth
## 4.1 **_Portulaca amilis_**
I'll be following this [vignette](https://pachterlab.github.io/sleuth_walkthroughs/pval_agg/analysis.html) and saving to `Drought-experiments/Drought_Experiment_3/Notebooks/DGE_sleuth.R`. What makes sleuth especially powerful compared to other DE programs is its ability to leverage the bootstrapping done in kallisto (Pimentel _et al._, 2017). Using kallisto + sleuth allows us to account for uncertainty from the very beginning of the analysis (pseuoaligning reads) and better partition biological and technical variance. These methods also maintain the compatibility between transcript- and gene-level counts through the use of a transcript-gene map and _p_-value aggregation. 

First, in order to associate genes with transcripts, I'll grab all of the CDS from the annotation.

```bash
(/gpfs/ysm/project/edwards/isg4/conda_envs/super_funannotate) [isg4@c14n08 update_results]$ grep ">" Portulaca_amilis.cds-transcripts.fa > transcript-gene-map.txt
(/gpfs/ysm/project/edwards/isg4/conda_envs/super_funannotate) [isg4@c14n08 update_results]$ sed -i -e 's/>//g' transcript-gene-map.txt

## LOCAL MACHINE
(base) ➜  farnam-drought-diff-exp git:(master) ✗ $ rsync -av isg4@farnam.hpc.yale.edu:/home/isg4/scratch60/Pamilis_funannotate/TRAIN/Portulaca-amilis.v0-FA1.6.0/update_results/transcript-gene-map.txt .
```

The heart of this analysis lies in the comparison between the fits of the full model (`counts ~ time_point + treatment`) and the reduced model (`counts ~ time_point`).

```R
## Time only
so = sleuth_fit(obj = so, formula = ~time_point, fit_name = 'reduced')
## Full model
so = sleuth_fit(obj = so, formula = ~time_point + treatment, fit_name = 'full')
## Compare
so = sleuth_lrt(obj = so, null_model = 'reduced', alt_model = 'full')
```

This likelihood ratio test identifies those genes who patterns of expression are better explained when accounting for the treatment (well-watered vs. drought-stressed).

I saved the data object containing all sleuth results to `Drought_Experiment_3/Data/Abundance_data/sleuth/P-amilis-sleuth-object`, so these analyses, while short, shouldn't need to be repeated. I also saved
- Differntially expressed genes: `Drought_Experiment_3/Data/Abundance_data/sleuth/P-amilis-sleuth-DEgenes.csv`
- Differentially expressed transcripts: `Drought_Experiment_3/Data/Abundance_data/sleuth/P-amilis-sleuth-DEtranscripts.csv`
- Normalized and filtered counts: `Drought_Experiment_3/Data/Abundance_data/sleuth/P-amils-sleuth-norm-filt.csv`

## 4.2 **_Portulaca oleracea_**
First I'll bring the data onto my local machine.

```bash
(phylo) ➜  Kallisto git:(master) ✗ $ pwd
/Users/iangilman/Dropbox/Drought-experiments/Drought_Experiment_3/farnam-drought-diff-exp/Kallisto
(phylo) ➜  Kallisto git:(master) ✗ $ rsync -zarv --prune-empty-dirs --include "*/" --include="abundance.tsv" --exclude="*" isg4@farnam.hpc.yale.edu:/home/isg4/scratch60/drought-diff-exp/Kallisto/P-oleracea/no-filter-cluster98 .
(phylo) ➜  Kallisto git:(master) ✗ $ cd Portulaca-oleracea/no-filter-cluster98
(phylo) ➜  no-filter-cluster98 git:(master) ✗ $ rsync -av isg4@farnam.hpc.yale.edu:/home/isg4/scratch60/drought-diff-exp/de-novo-assembly/P-oleracea-F-no-filter/trinity/Trinity.fasta.gene_trans_map .
```
# 5. Co-expression networks
## 5.1 WGCNA
### 5.1.2 P. amilis
Trying something new here. Going to break all our annotated genes into a few pathways and then examine the preservation of those modules between C4 and C4-CAM. Right now it seems like a decent idea to split them into to following pathways/modules
- Carbon fixation (KEGG [map00710](https://www.kegg.jp/dbget-bin/www_bget?map00710))
  - M00165: Reductive pentose phosphate cycle (Calvin cycle) [PATH:map00710]
  - M00166: Reductive pentose phosphate cycle, ribulose-5P => glyceraldehyde-3P [PATH:map00710]
  - M00167: Reductive pentose phosphate cycle, glyceraldehyde-3P => ribulose-5P [PATH:map00710]
  - M00168: CAM (Crassulacean acid metabolism), dark [PATH:map00710]
  - M00169: CAM (Crassulacean acid metabolism), light [PATH:map00710]
  - M00170: C4-dicarboxylic acid cycle, phosphoenolpyruvate carboxykinase type [PATH:map00710]
  - M00171: C4-dicarboxylic acid cycle, NAD - malic enzyme type [PATH:map00710]
  - M00172: C4-dicarboxylic acid cycle, NADP - malic enzyme type [PATH:map00710]
  - Remaining tonoplast transporters
  - Light response genes from Hendron and Kelly (2020)
    - I only found PHYA, PHYB, and a PHYC/D in Portulaca, meaning that it is missing PHYE?
  - Plant circadian rhythm (KEGG [map04712](https://www.kegg.jp/dbget-bin/www_bget?map04712))
    - Mclung (2006)
- Starch and sugar metabolism (KEGG [map00500](https://www.kegg.jp/kegg-bin/show_pathway?map00500))
  -  M00007: Pentose phosphate pathway, non-oxidative phase
  -  M00165: Reductive pentose phosphate cycle (Calvin cycle)
  -  M00003: Gluconeogenesis
  -  Remaining starch metabolism/transport genes
-  Photorespiration (KEGG [m00532](https://www.kegg.jp/dbget-bin/www_bget?md:M00532))
   -  Genes I annotated

### 5.1.2 P. oleracea
See Jupyter notebook mostly. But here are my commands on the cluster:
```bash
(base) [isg4@farnam2 ~]$ srun --pty -p pi_edwards -t 24:00:00 -J wgcna --cpus-per-task 4 --mem-per-cpu 36G bash
(base) [isg4@p02r09n20 ~]$ conda activate R
(R) [isg4@p02r09n20 ~]$ cd scratch60/drought-diff-exp/Network-analysis/WCGNA/
```
```R
> pkgs = c("WGCNA", "statmod", "stringr", "dplyr", "tidyr", "reshape2", "flastclust", "corrr")
> lapply(pkgs, require, character.only=TRUE)
# fastclust isn't available
> allowWGCNAThreads()
> options(stringsAsFactors = FALSE)
> load("P-oleracea-Expr.genes.RData")
# This should load Poleracea_metadata, sleuthData, wwExp, dExp
> wwSft=14
> dSft = 7
> wwNet = blockwiseModules(wwExp, checkMissingData = TRUE, maxBlockSize = 30000, power=wwSft, networkType = "signed", corType = "bicor", TOMType = "signed", deepSplit = 2, maxPOutliers = 0.05, mergeCutHeight = 0.25, saveTOMs = FALSE, numericLabels = TRUE, minModuleSize = 100)
> dNet = blockwiseModules(dExp, checkMissingData = TRUE, maxBlockSize = 30000, power=dSft, networkType = "signed",corType = "bicor", TOMType = "signed", deepSplit = 2, maxPOutliers = 0.05, mergeCutHeight = 0.25, saveTOMs = FALSE, numericLabels = TRUE, minModuleSize = 100)
> save(wwNet, dNet, file = "./P-oleracea-Nets.genes.Rdata")
> wwMergedColors = labels2colors(wwNet$colors)
> length(table(wwMergedColors))
[1] 29
> table(wwMergedColors)
wwMergedColors
        black          blue         brown          cyan     darkgreen
         3200          9568          6679          1115           423
     darkgrey    darkorange       darkred darkturquoise         green
          364           177           450           378          4754
  greenyellow          grey        grey60     lightcyan    lightgreen
         1514         12537           517           708           502
  lightyellow       magenta  midnightblue        orange          pink
          487          2174          1070           343          2745
       purple           red     royalblue        salmon       skyblue
         2112          4261           466          1175           118
          tan     turquoise         white        yellow
         1419         26089           133          5930
> dMergedColors = labels2colors(dNet$colors)
> length(table(dMergedColors))
[1] 20
> table(dMergedColors)
dMergedColors
       black         blue        brown         cyan        green  greenyellow
        1695        22087        11508          444         6163          663
        grey       grey60    lightcyan   lightgreen  lightyellow      magenta
       20317          233          332          174          137         1457
midnightblue         pink       purple          red       salmon          tan
         444         1576         1096         4612          445          662
   turquoise       yellow
       22905         8495
```

# 6. Orthology assignment
## TO DO
Need to use a less memory intensive alignment software like PASTA.

## 6.1 Building gene trees
For the genes that we're most interested in I want to do some in-depth orthology analyses so that we're sure which copies are being used when and where. To do this I'll use the set of genes that Ferrari et al. (2020) focused on, the associated transcripts and CDS Jose used during that work, and CDS from Phytyozome. I downloaded the CDS and annotation information from [Phytozome 13](https://genome.jgi.doe.gov/portal/pages/dynamicOrganismDownload.jsf?organism=Phytozome) for phylogenetically dispersed taxa (for anchoring relationships) and included taxa of interested (for example, CAM taxa and Portullugo members). Taxa not on Phytozome have links to their data.

- **Early diverging**
  - _Amborella trichopoda_
- **Eudicots**
  - **Ranunculales**
    - _Aquilegia coerulea_
  - **Pentapetalae**
    - **Saxifragales**
      - _Kalanchoe fedschenkoi_ (CAM)
      - _Kalanchoe laxiflora_ (CAM)
      - [_Sedum album_](https://genomevolution.org/CoGe/GenomeInfo.pl?gid=54539) (C3+CAM)
    - **Caryphyllales**
      - _Amaranthus hypochondriacus_ (C4)
      - _Beta vulgaris_
      - _Chenopodium quinoa_
     - **Asterids**
       - _Helianthus annuus_
       - _Solanum tuberosum_
    - **Rosids**
      - **Vitales**
        - _Vitis vinifera_
      - **Fabales**
        - _Glycine max_ Lee
      - **Rosales**
        - _Prunus persica_
    - **Malvids**
      - **Malpighiales**
        - _Populus trichocarpa_
      - **Brassicales-Malvales**
        - _Arabidopsis thaliana_
        - _Cleome violacea_
        - _Theobroma cacao_
- **Monocots**
  - **Asparagales**
    - _Asparagus officinalis_
    - [_Phaelenopsis equestris_](https://ftp.ncbi.nlm.nih.gov/genomes/refseq/plant/Phalaenopsis_equestris/latest_assembly_versions/GCF_001263595.1_ASM126359v1/) (C3+CAM)
  - **Poales**
    - _Ananas comosus_ (CAM)
    - **Poaceae**
      - _Brachypodium distachyon_
      - _Oryza sativa_
      - _Sorghum bicolor_ (C4)
      - _Zea mays_ (C4)

I spent a little time building a bash script that runs BLAST, extracts sequences, aligned them with PASTA, and finally creates gene trees with iqtree. I also went through all of the alignments from Jose and checked the _A. thaliana_ sequences (when available) on Uniprot to better identify the gene. I changed the sequence names to match the accepted abbreviation. A few genes with no easily cross-reference sequence remain:
- `glucose1.unaligned.fasta`
- `hexokinase.unaligned.fasta`
- `maltose.unaligned.fasta`
- `plastidic_glucose_transporter.unaligned.fasta`
- `plastidicglucose.unaligned.fasta`
- `starch_synthase.unaligned.fasta`
- `starch.unaligned.fasta`
- `sucrose.unaligned.fasta`

which all appear to be involved with sugar/starch metabolism. Once I get _A. thaliana_ BLAST hits I should be able to confirm their homology.

 I ran this with Jose's CDS to pull out the _P. amilis_ CDS for each gene, but now I need to extract CDS from the Phytozome sequences.

```bash
## LOCAL MACHINE
(phylo) ➜  InDepth-Annotation-Pipeline git:(master) ✗ $ rsync -av ~/Downloads/Phytozome_download.zip isg4@farnam.hpc.yale.edu:/home/isg4/scratch60/drought-diff-exp/InDepth-Annotation-Pipeline/
## FARNAM
(base) [isg4@farnam1 InDepth-Annotation-Pipeline]$ unzip Phytozome_download.zip
(base) [isg4@farnam1 InDepth-Annotation-Pipeline]$ cd Phytozome/PhytozomeV13/
(base) [isg4@farnam1 PhytozomeV13]$ for f  in ./*/*/annotation/*.gz; do gunzip $f; done
(base) [isg4@farnam1 PhytozomeV13]$ touch all_phytozome13_cds.fasta
(base) [isg4@farnam1 PhytozomeV13]$ for f  in ./*/*/annotation/*.fa; do cat $f >> all_phytozome13_cds.fasta; done
(base) [isg4@farnam1 PhytozomeV13]$ cd ..
```
I still need to add CDS for [_Sedum album_](https://genomevolution.org/CoGe/GenomeInfo.pl?gid=54539) and _Phaelenopsis equestris_.

```bash
## FARNAM
(base) [isg4@c15n12 InDepth-Annotation-Pipeline]$ mv Phytozome Reference-CDS

## LOCAL MACHINE
(phylo) ➜  ~ $ cd Downloads
(phylo) ➜  Downloads $ mkdir Salbum
(phylo) ➜  Downloads $ mv 54539-CDS.fasta Salbum/Salbum-cds.fasta
(phylo) ➜  Downloads $ rsync -av Salbum isg4@farnam.hpc.yale.edu:/home/isg4/scratch60/drought-diff-exp/InDepth-Annotation-Pipeline/Reference-CDS
(phylo) ➜  Downloads $ rsync -av GCF_001263595.1_ASM126359v1_cds_from_genomic.fna.gz isg4@farnam.hpc.yale.edu:/home/isg4/scratch60/drought-diff-exp/InDepth-Annotation-Pipeline/Reference-CDS

## FARNAM
(base) [isg4@c15n12 Reference-CDS]$ gunzip GCF_001263595.1_ASM126359v1_cds_from_genomic.fna.gz
(base) [isg4@c15n12 Reference-CDS]$ mkdir Pequestris
(base) [isg4@c15n12 Reference-CDS]$ mv GCF_001263595.1_ASM126359v1_cds_from_genomic.fna Pequestris/
(base) [isg4@c15n12 Reference-CDS]$ mv PhytozomeV13/all_phytozome13_cds.fasta all_phytozome13_cds.fasta all-reference-CDS.fasta
(base) [isg4@c15n12 Reference-CDS]$ cat Salbum/Salbum-cds.fasta >> all-reference-CDS.fasta
(base) [isg4@c15n12 Reference-CDS]$ cat Pequestris/GCF_001263595.1_ASM126359v1_cds_from_genomic.fna >> all-reference-CDS.fasta
```

Quick test using _ppc_.

```bash
(base) [isg4@farnam1 Phytozome]$ mkdir ppc1
(base) [isg4@farnam1 Phytozome]$ conda activate phylo
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@farnam1 Phytozome]$ python ~/scratch60/drought-diff-exp/InDepth-Annotation-Pipeline/Scripts/homology-finder.py --db_targets ../ppc1/ppc1.unaligned.fasta --query ./PhytozomeV13/all_phytozome13_cds.fasta --db_name ppc1 --output_dir ./ppc1/
```

Since I'm having trouble with the final annotation step of funannotate, I'll pull all of the annotations and work with that as sort of dictionary so that I get at least a preliminary sense of what the dynamics are. The file is `Portulaca-amilis.v0-FA1.6.0/annotate_misc/all.annotations.txt` and it looks like

```bash
FUN_007993-T1	note	CAZy:GT31
FUN_007993-T2	note	CAZy:GT31
FUN_007993-T3	note	CAZy:GT31
FUN_007994-T1	note	CAZy:GH152
FUN_008013-T1	note	CAZy:PL1_1
FUN_008013-T1	note	CAZy:PL1
FUN_008013-T1	note	CAZy:PL1_12
FUN_008013-T1	note	CAZy:PL1_6
FUN_008014-T1	note	CAZy:PL1_1
FUN_008014-T1	note	CAZy:PL1
```

```bash
### LOCAL MACHINE
(base) ➜  farnam-drought-diff-exp git:(master) ✗ $ rsync -av isg4@farnam.hpc.yale.edu:/home/isg4/scratch60/Pamilis_funannotate/TRAIN/Portulaca-amilis.v0-FA1.6.0/annotate_misc/all.annotations.txt .
```

In a jupyter notebook I combined these with the transcript gene map that is used in sleuth.

```python
# Read annotations
annots = pd.read_csv("/Users/iangilman/Dropbox/Drought-experiments/Drought_Experiment_3/farnam-drought-diff-exp/all.annotations.txt", sep="\t", header=None)
annots.columns = ["transcript", "note", "annotation"]
# Group by transcript and drop 'note' column
grouped = annots.groupby(by="transcript")
concat_annots = grouped.aggregate("; ".join).reset_index()
concat_annots = concat_annots[["transcript", "annotation"]]
# Read transcript to gene map
tgm = pd.read_csv("/Users/iangilman/Dropbox/Drought-experiments/Drought_Experiment_3/farnam-drought-diff-exp/transcript-gene-map.txt", header=None, sep=" ")
tgm.columns = ["transcript", "gene"]
# Merge dataframes and export
tgm = tgm.merge(right=concat_annots, right_on="transcript", left_on="transcript", how="outer")
tgm.to_csv("/Users/iangilman/Dropbox/Drought-experiments/Drought_Experiment_3/farnam-drought-diff-exp/annotated-transcript-gene-map.csv")
```

The final matrix looks like

 |index | transcript | gene | annotation
 -|-|-|-
0 | FUN_000001-T1 | FUN_000001 | NaN
1 | FUN_000002-T1 | FUN_000002 | NaN
2 | FUN_000003-T1 | FUN_000003 | NaN
3 | FUN_000004-T1 | FUN_000004 | InterPro:IPR019557; PFAM:PF10536
4 | FUN_000005-T1 | FUN_000005 | NaN
... | ... | ... | ...
58566 | FUN_053338-T3 | FUN_053338 | InterPro:IPR006564; InterPro:IPR018289; InterPro:IPR031052; InterPro:IPR007527; InterPro:IPR001878; InterPro:IPR036875; zinc ion binding|0008270||IEA; regulation of transcription, DNA-templated|0006355||IEA; nucleic acid binding|0003676||IEA; PFAM:PF10551
58567 | FUN_053339-T1 | FUN_053339 | InterPro:IPR003656; InterPro:IPR025525; InterPro:IPR008906; InterPro:IPR036236; InterPro:IPR012337; DNA binding|0003677||IEA; protein dimerization activity|0046983||IEA; PFAM:PF05699; PFAM:PF14372
58568 | FUN_053339-T2 | FUN_053339 | InterPro:IPR003656; InterPro:IPR025525; InterPro:IPR012337; InterPro:IPR036236; DNA binding|0003677||IEA; PFAM:PF14372
58569 | FUN_053340-T1 | FUN_053340 | InterPro:IPR027806; PFAM:PF13359
58570 | FUN_053341-T1 | FUN_053341 | NaN

Now to attach them to the protein and transcript sequences.

```bash
### LOCAL MACHINE
(phylo) ➜  farnam-drought-diff-exp git:(master) ✗ $ rsync -av isg4@farnam.hpc.yale.edu:/home/isg4/scratch60/Pamilis_funannotate/TRAIN/Portulaca-amilis.v0-FA1.6.0/annotate_misc/genome.proteins.fasta .
(phylo) ➜  farnam-drought-diff-exp git:(master) ✗ $ rsync -av isg4@farnam.hpc.yale.edu:/home/isg4/scratch60/Pamilis_funannotate/TRAIN/Portulaca-amilis.v0-FA1.6.0/annotate_misc/genome.transcripts.fasta .
```

**After phylogenetic analysis of _ppc1_ I found**
- FUN_029936 = PEPC-1E1c
- FUN_016990 = PEPC-1E1b
- FUN_020789 = split gene model of PPC-1E1a' (below)
- FUN_020790 = PPC-1E1a'
- FUN_046701 = PPC-1E2

 This means the gene to transcript map, above, should be modified to reflect that transcripts from `FUN_020789` should belong to gene `FUN_020790`.


## 6.2 Orthofinder
I'm going to try using Orthofinder to infer orthology. I'll be using some of their [tutorials](https://davidemms.github.io/menu/tutorials.html). 

### 6.2.1 Downloading the data
```bash
(base) [isg4@farnam2 ~]$ cd scratch60/drought-diff-exp/InDepth-Annotation-Pipeline/
(base) [isg4@farnam2 InDepth-Annotation-Pipeline]$ mkdir Reference-proteins
(base) [isg4@farnam2 InDepth-Annotation-Pipeline]$ cd Reference-proteins/
(base) [isg4@c21n06 Reference-proteins]$ curl --cookie jgi_session=/api/sessions/d78dcfb9e60decd737a156a70eb4a378 --output download.20200824.093934.zip -d '{"ids":["591103567ded5e1e49ffd1eb","591103567ded5e1e49ffd1ea","56901a500d878508e3d1fb68","56981cdc0d87851ee9727d1e","564bd7330d878531d71e63b1","564bd7330d878531d71e63ac","569335620d87851ee9726ac8","569335620d87851ee9726ac7","56aef01f0d878559e2870404","5854743e7ded5e78cff8c477","5a3972dc7ded5e35e94f8a0b","5a3972dc7ded5e35e94f8a0c","5e18c789e08d44553ef72280","5e18c789e08d44553ef72286","5e18c782e08d44553ef72207","5e18c782e08d44553ef72212","57bcd2927ded5e0c8712b081","57bcd2947ded5e0c8712b086","5f4058499a211ae42a1a2c48","5f4058499a211ae42a1a2c4a","5bfc629946d1e61e989e5708","5bfc629a46d1e61e989e570a","59cd36857ded5e2f18695ad4","59cd36847ded5e2f18695ad3","582caaed7ded5e2d305b2ad4","582caaec7ded5e2d305b2ad2","582caaf17ded5e2d305b2ae0","582caaf27ded5e2d305b2ae2","5693356b0d87851ee9726afe","5693356b0d87851ee9726af6","5d94dc9ec0d65a87debccfcb","5d94dc9ec0d65a87debccfcc","54ad8ddc0d8785565d4707c5","54ad8ddc0d8785565d4707c2","585473df7ded5e78cff8c43c","585473de7ded5e78cff8c43a","592f5bc37ded5e4e5bbb8e95","592f5bc37ded5e4e5bbb8e97","5cf9223dee2d26b76f024762","5cf9223fee2d26b76f024767","5bfddb7146d1e61e989e789b","5bfddb7046d1e61e989e7899","5c83121646d1e64ae3ba2bec","5c83121546d1e64ae3ba2be8"]}' -H "Content-Type: application/json" https://files.jgi.doe.gov/filedownload/
(base) [isg4@c21n06 Reference-proteins]$ unzip download.20200824.093934.zip
(base) [isg4@c21n06 Reference-proteins]$ mkdir -p Phalaenopsis_equestris/latest_assembly_versions/GCF_001263595.1_ASM126359v1/
(base) [isg4@c21n06 Reference-proteins]$ curl -0 https://ftp.ncbi.nlm.nih.gov/genomes/refseq/plant/Phalaenopsis_equestris/latest_assembly_versions/GCF_001263595.1_ASM126359v1/GCF_001263595.1_ASM126359v1_protein.faa.gz --output Phalaenopsis_equestris/latest_assembly_versions/GCF_001263595.1_ASM126359v1/GCF_001263595.1_ASM126359v1_protein.faa.gz
```

And I downloaded the [_Sedum album_] proteins (`54539-CDS-prot.fasta`) from [CoGe](https://genomevolution.org/CoGe/GenomeInfo.pl?gid=54539&ticket=ST-2159-CiqGXPsMqbwmOhdUdWQy-auth.iplantc.org).

```bash
## YALE FARNAM
(base) [isg4@c21n06 Reference-proteins]$ mkdir Sedum_album

## LOCAL MACHINE
(base) ➜  ~ $ rsync -av ~/Downloads/54539-CDS-prot.fasta isg4@farnam.hpc.yale.edu:/home/isg4/scratch60/drought-diff-exp/InDepth-Annotation-Pipeline/Reference-proteins/Sedum_album
```

Finally I'll make a directory of all of the primary proteins in unzipped format.

```bash
(base) [isg4@c21n06 Reference-proteins]$ mkdir Primary-proteins
(base) [isg4@c21n06 Reference-proteins]$ find . -name '*.gz' -exec gunzip {} \;
(base) [isg4@c21n06 Reference-proteins]$ mv */*/*/*/*.fa Primary-proteins/
(base) [isg4@c21n06 Reference-proteins]$ mv Phalaenopsis_equestris/latest_assembly_versions/GCF_001263595.1_ASM126359v1/GCF_001263595.1_ASM126359v1_protein.faa Primary-proteins/
(base) [isg4@c21n06 Reference-proteins]$ mv Sedum_album/54539-CDS-prot.fasta Primary-proteins/
(base) [isg4@c21n06 Reference-proteins]$ cp ~/scratch60/Pamilis_funannotate/TRAIN/Portulaca-amilis.v0-FA1.6.0/annotate_misc/genome.proteins.fasta ./Primary-proteins/
```

### 6.2.2 Running OrthoFinder
```bash
(base) [isg4@c21n06 InDepth-Annotation-Pipeline]$ conda activate phylo
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@c21n06 InDepth-Annotation-Pipeline]$ mkdir OrthoFinder
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@c21n06 InDepth-Annotation-Pipeline]$ cd OrthoFinder
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@c21n06 OrthoFinder]$ module load OrthoFinder
```

Then I ran the following batch file:
```bash
#!/bin/bash
#SBATCH --job-name=orthofinder
#SBATCH --time=24:00:00
#SBATCH -c 20
#SBATCH -p pi_edwards
#SBATCH --mem=48G
#SBATCH --mail-type=ALL
#SBATCH --mail-user=ian.gilman@yale.edu
#SBATCH --output=orthofinder-%A.out
#SBATCH --error=orthofinder-%A.err
#SBATCH --ntasks-per-node=1

orthofinder.py -f ../Reference-proteins/Primary-proteins/ -t 20 -M msa -T iqtree
```

This ran out of memory during gene tree creation, so I restarted it on `bigmem`. It didn't finnish their either so I'll use the results piecemeal.




**Even after ~2 weeks run time on `bigmem` with ~500 Gb memory, OrthoFinder couldn't finish.**. However, it failed while building gene trees, so our orthogroups are available for analysis. I think the best way forward are to build the gene trees for the genes of interest myself.

After finishing the _P. olercea_ transcriptome, I want to do a small OrthoFinder run with fewer species to put the _P. oleracea_ transcript into OrthoGroups. However, OrthoFinder was removed from Farnam, so I'll have to install it myself.

```bash
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@p02r09n20 OrthoFinder]$ conda install -c bioconda orthofinder
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@p02r09n20 OrthoFinder]$ mkdir -p OrthoFinder-reduced/Reference-proteins
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@p02r09n20 OrthoFinder]$ cd OrthoFinder-reduced/
```

Then I ammended the batch file above:
```bash
#!/bin/bash
#SBATCH --job-name=orthofinder
#SBATCH --time=3-00:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=15
#SBATCH -p bigmem
#SBATCH --mem=500G
#SBATCH --mail-type=ALL
#SBATCH --mail-user=ian.gilman@yale.edu
#SBATCH --output=orthofinder-%A.out
#SBATCH --error=orthofinder-%A.err

orthofinder.py -f ./Reference-proteins/ -t 15 -M msa -T iqtree
```

Within `OrthoFinder-reduced/Reference-proteins` I placed amminno acid sequences for
1. _A. comosus_
2. _A. hypochondriacus_
3. _A. thaliana_
4. _B. distachyon_
5. _H. annuus_
6. _K. fedtschenkoi_
7. _P. amilis_ (genome proteins)
8. _P. oleracea_ (TransDecoder longests ORFs)
9. _S. bicolor_
10. _V. vinifera_
11. _Z. mays_
    


### 6.3 Misc. gene tree notes
#### 6.3.1 ALAAT and ASPAT
[Schluter _et al._, (2019)](https://onlinelibrary.wiley.com/doi/full/10.1111/plb.12904) analyzed the ALAAT and ASPAT sequences of a number of C4 plants to understand which copies, and therefore which cellular components, were used in C4. I added the _P. amilis_ protein sequences to the sequences they give in their supplementary data S1, aligned with MUSCLE in AliView, and built a gene tree using iqtree.

```bash
(phylo) ➜  alaAT git:(master) ✗ $ iqtree -s Schluter_etal_2019-ALAAT-CDS.fasta -b 100 -nt AUTO
```
Both copies of ALAAT (`FUN_024067` and `FUN_050177`) are part of the AlaAT_E clade of Schluter *et al.* (2019), which contains mitochondrial and cytosolic activity. So it remains unclear from phylogenetic analysis where this enzyme is primarily active.


# 7. Expression profile analysis
The authors of JTK_CYCLE (Hughes _et al._, 2010) and it's successor, MetaCycle (Wu _et al._, 2016), have authored a [tutorial on analyzing rhythmic expression data](https://cran.r-project.org/web/packages/MetaCycle/vignettes/implementation.html). In our study we have

- 24 hour sampling period
- 4 time points (spaced every 6 hours)
- 6 biological replicates at each time point

Unfortuntely, this does not allow us to use the more complex rhythmic models, and the authors suggest using ANOVA instead. However, maSigPro (Nueda _et al._, 2014) has been used on _A. thaliana_ datasets with only four time points with low FDR, and has been used by Heyduk _et al._ (2019) for studying rhythmic patterns in CAM expression, albeit with six time points.

I'll take a two-step approach that leverages the robust quanitification by kallisto and sleuth to pare down the number of candidate genes and normalize counts before brining the data into maSigPro.

## 7.1 Identifying candidate genes
To identify genes that have expression levels that change throughout the day from those with simply noisy expression, I'll again use the likelihood ration test framework from above. This time I will separate and analyze the data slightly differently, in accordance with this [vignette by Valentine Svensson](http://www.nxn.se/valent/timecourse-analysis-with-sleuth). This gist of her walk-through is to create a reduced model that is linear and a full model that includes higher order polynomials (which are actually [natural splines](http://patsy.readthedocs.org/en/latest/spline-regression.html) in implementation).

After splitting the data into the first four and second four time points, I made the following comparison on the well-watered samples.

```R
w_full_design = model.matrix(formula(~ ns(w_time, df=3)))
w_time_so = sleuth_fit(w_time_so, formula = ~1, fit_name = "reduced")
w_time_so = sleuth_lrt(w_time_so, "reduced", "full")
```

Above, the full model is comprised of polynomials with three degrees of freedom (due to our four time points) and the reduced is a linear model (noise). The LRT in this case is finding those genes with expression better explained by higher order polynomials. I repeated this analysis for the drought-stressed samples and saved the following files:

- Well-watered rhythmic gene test stats: `Drought_Experiment_3/Data/Abundance_data/sleuth/P-amilis-sleuth-watered-rhythmic.csv`
- Well-watered rhythmic gene counts: `Drought_Experiment_3/Data/Abundance_data/sleuth/P-amils-sleuth-watered-rhythmic-norm-filt.csv`
- Drought rhythmic gene test stats: `Drought_Experiment_3/Data/Abundance_data/sleuth/P-amilis-sleuth-drought-rhythmic.csv`
- Drought rhythmic gene counts: `Drought_Experiment_3/Data/Abundance_data/sleuth/P-amils-sleuth-drought-rhythmic-norm-filt.csv`

## 7.2 maSigPro profile clustering
Although I've been calling the expression patterns "rhythmic", we really don't know that they are with certainty. Best practices for finding and studying rhythmic genes can be found in Hughes _et al._ (2017), and include 48 hour sample windows and minimum 4 hour (but preferably 2 hour) sampling intervals. What we're really after here are the various expression _profiles_. We'd like to know how the profiles of C4 and CAM genes change as photosynthetic mode switches. maSigPro will perform this profile analysis for us and then cluster genes with similar profiles.

I'll be using the output files from slueth, above, and conducting the analysis in `Drought_Experiment_3/Notebooks/Expression-profile-analysis.R`

After running the profile analysis, I saved profile cluster assignments to `Drought_Experiment_3/Data/Abundance_data/maSigPro/profile_assignments.csv`. This file contains **only the significantly differentially expressed** genes between treatments. I still need to figure out how to get all profiles.

## 7.3 K-means profile clustering
Rather than try to figure out a hacky way through the maSigPro analyses I want to do, I'll try using Python, and predominantly sklearn, to cluster the mean profiles with k-means clustering. I'll be working in a new notebook: `/Drought_Experiment_3/Notebooks/Profile-clustering.ipynb`. 

After having good initial success with k-means clustering in scikit-learn, I'm going to try an extension for time series data, [tslearn](https://tslearn.readthedocs.io/en/stable/index.html). I'll specifically be working with the [`TimeSeriesKMeans`](https://tslearn.readthedocs.io/en/stable/auto_examples/clustering/plot_kmeans.html#sphx-glr-auto-examples-clustering-plot-kmeans-py) function with soft dynamic time warping (DTW).

```bash
(python3) ➜  ~ $ conda install tslearn
```
Didn't have great results using the DTW fetures of `tslearn`. For the few time points we collected it doesn't appear that time warping is a good idea.

- Start thinking about gene magnitude, are all clusters' magnitudes equally reduced? increased?
- More precise labeling of orthologs in C4 and CAM
- 

## Some questions
So we need to figure out how best to quantify the changes we see between the sets of profiles. Here are a few ideas
- First we need to find each cluster's closest cluster in the other space (i.e. the C4 cluster that best matches a particular CAM cluster profile). It is likely best here to just find the distance between each cluster. Then we can see how many genes simply stay within their stay expression profile and how many change to what degree
- Do GO enrichment of each cell in the heatmap
  - Do particular functions maintain their profiles or change profiles?
- Pair this with WCGNA analysis to see if hub genes are changing profiles
- 

## 7.4 Other organisms
Now I'll try this _k_-means approach with data from other species. Specifically, _Sedum album_ and _Yucca gloriosa_.

### 7.4.1 _Sedum album_
I downloaded the [`Sedum_RNAseq_expression_table-V3`](https://de.cyverse.org/dl/d/F32BECC9-B3E8-48CF-83D0-837D817D449D/Sedum_RNAseq_expression_table-V3.txt), which contains

> This file contains the TPM expression matrix of RNAseq data algiend to Sedum album V3 genome. The TPM value of biological replicate are averaged and presented in this table. For sample name, for example, C3_8am means RNAseq sample collected at 8am of well-watered (C3) plants and CAM_8am means RNAseq sample collected at 8am of drought (CAM) treated plants.

I emailed Bob VanBuren about getting the V3 (diploidized) table instead of the V2 table, which references the tetraploid assembly. But for now I'll go ahead and work with this.

```bash
(phylo) ➜  Drought_Experiment_3 git:(master) ✗ $ mkdir Profile-analysis
(phylo) ➜  Drought_Experiment_3 git:(master) ✗ $ cd Profile-analysis
(phylo) ➜  Profile-analysis git:(master) ✗ $ mkdir Sedum_album
(phylo) ➜  Profile-analysis git:(master) ✗ $ cp ~/Downloads/Sedum_OrthoFinder_Orthogroups.txt Sedum_album
(phylo) ➜  Profile-analysis git:(master) ✗ $ cp ~/Downloads/Sedum_RNAseq_expression_table-V2.txt Sedum_album
```

## 7.5 GO analysis.
### 7.5.1 GOATOOLS
Working with GOATOOLS in `Notebooks/GO-analysis.ipynb` and following the example Jupyter Notebooks from [GOATOOLS GitHub](https://github.com/tanghaibao/goatools/blob/master/notebooks/). Installation was done with conda (`conda install goatools` in my `phylo` environment). For our analyses I need to create a background gene set of _A. thaliana_ protein coding genes. I'm following [`background_genes_ncbi` notebook](https://github.com/tanghaibao/goatools/blob/master/notebooks/backround_genes_ncbi.ipynb) and more details are given in my notebook. I downloaded the results of the search `"3702"[Taxonomy ID] AND genetype protein coding[Properties]` on [NCBI Gene](https://www.ncbi.nlm.nih.gov/gene) to `/Downloads/gene_result.txt`.

```bash
(phylo) ➜  Drought_Experiment_3 git:(master) ✗ $ mkdir -p GO-analysis/Data
(phylo) ➜  Drought_Experiment_3 git:(master) ✗ $ mv ~/Downloads/gene_result.txt GO-analysis/Data/A-thaliana.background-genes.txt
(phylo) ➜  Drought_Experiment_3 git:(master) ✗ $ cd GO-analysis/Data
(phylo) ➜  Data git:(master) ✗ $ ncbi_gene_results_to_python.py A-thaliana.background-genes.txt -o genes_ncbi_3702_proteincoding.py
>>> A-thaliana.background-genes.txt genes_ncbi_3702_proteincoding.py
>>>       27569 lines READ:  A-thaliana.background-genes.txt
>>>       27562 geneids WROTE: genes_ncbi_3702_proteincoding.py
```

I found the GOATOOLS package to be subpar, and seemingly only returned results for the highest level terms. I tried copying and pasting some of the same sets of genes I analyzed with GOATOOLS on http://geneontology.org, and got different results. I'm therefore going to switch to using TopGO, which many other authors have used.

### TopGO
I'll be following along with the TopGO [manual](https://bioconductor.org/packages/release/bioc/vignettes/topGO/inst/doc/topGO.pdf) and this [walkthrough](http://avrilomics.blogspot.com/2015/07/using-topgo-to-test-for-go-term.html) from Avril Coghlan, which explains many of the nuances of the mechanics of TopGO.

Before do any sort of enrichment, I'll first need to associate all of the _Portulaca_ peptide sequences with _Arabidopsis_ orthologs from OrthoFinder because the enrichment analysis will use _A. thaliana_ IDs. I'll navigate to the last set of OrthoFinder analyses, present in the most recent `Results` directory.

```bash
(base) [isg4@farnam2 ~]$ cd scratch60/drought-diff-exp/InDepth-Annotation-Pipeline/Reference-proteins/Primary-proteins/Results_Sep01/
(base) [isg4@farnam2 Results_Sep01]$ ls -lah *.csv
-rw-r--r-- 1 isg4 edwards  92M Sep 29 10:06 Orthogroups.csv
-rw-r--r-- 1 isg4 edwards 1.5M Sep 29 10:04 Orthogroups.GeneCount.csv
-rw-r--r-- 1 isg4 edwards 5.9K Sep 29 10:06 Orthogroups_SpeciesOverlaps.csv
-rw-r--r-- 1 isg4 edwards  22M Sep 29 10:11 Orthogroups_UnassignedGenes.csv
-rw-r--r-- 1 isg4 edwards 1.7K Sep 29 10:06 Statistics_Overall.csv
-rw-r--r-- 1 isg4 edwards  14K Sep 29 10:08 Statistics_PerSpecies.csv
```

I'll grab all of the `.csv`s that contain the orthogroups.

```bash
## LOCAL MACHINE
(base) ➜  Drought_Experiment_3 git:(master) ✗ $ mkdir OrthoFinder
(base) ➜  Drought_Experiment_3 git:(master) ✗ $ rsync -zarv --prune-empty-dirs --include "*/"  --include="*.csv" --exclude="*" isg4@farnam.hpc.yale.edu:/home/isg4/scratch60/drought-diff-exp/InDepth-Annotation-Pipeline/Reference-proteins/Primary-proteins/Results_Sep01 OrthoFinder
```

Now I'll go back to the `GO-analysis` notebook and do a little data wrangling. I saved a new `.csv` that looks like 

Pamilis-transcript | orthogroup | ATIDs | module
--|--|--|--
FUN_001688-T1 | OG0000000 | [AT1G04840.1, AT1G08070.1, AT1G09410.1, AT1G11... | NaN
FUN_001973-T1 | OG0000000 | [AT1G04840.1, AT1G08070.1, AT1G09410.1, AT1G11... | NaN
FUN_002630-T1 | OG0000000 | [AT1G04840.1, AT1G08070.1, AT1G09410.1, AT1G11... | NaN


at `/GO-analysis/Data/Pamilis-orthogroups-modules.csv`. I saved a simpler, but context dependent version of some of the data at `GO-analysis/Data/Pamilis-module-ATID.csv` that looks like

module | ATID
-|-
0 | AT1G23130
0 | AT3G10690
0	| AT2G30700
0	| AT2G03750

which just provides the _A. thaliana_ IDs associated with each WGCNA module. Finally, I saved a list of _all_ of the _A. thaliana_ IDs that had an OrthoFinder hit to _Portulaca_ so that it can be used as a background comparison (`/GO-analysis/Data/Pamilis-all-ATIDs.csv`).

**Notes on results**

### **C4 Module 0**
### Transcripts
C4 module 0 doesn't contain a set of phangs that present an obvious pattern. They are variously parts of photorespiration, starch processes, and two are parts of (de)carboxylation pathways (one isoform each of mt NAD-ME and  PEPC-1E1c). Relevant enriched GO terms:
- Sucrose transport
- Cellular reponse to heat
- Response to salt stress
### Genes
This module is characterized by a large increase from the morning to late afternoon, followed by a decrease to morning levels and a finally a slight uptick by the end of the morning period (think dampened oscillator)--as well as the anticorrelated pattern. This module contains three of the four glycine decarboxylase subunits (although the more lowly expressed T subunit), a handful of starch degradation genes, and some transports (mostly vacuolar, both proton and sucrose).
- Defense response
- Oxidation-reduction process

### **C4 module 1**
### Transcripts
C4 module 1 contains most of the photorespiratory and C4 pathways, including PEP generation and transporters. Relevant enriched GO terms:
- Circadian rhythm
- Photosynthesis
- Sucrose transport
- Trehalose biosynthetic process
- Chlorophyll biosynthetic process
- Photosystem II repair

### Genes
This module contains 112 annotate phangs. It includes two RBCS that are more C4-like (hockey stick shaped), and the entire C4 cycle (PEPC-1E1a', cp- ct- mt- and px-MDH, PP2A, ASP, PPA, cp- ct- and mt-ME, ADK2, PPDK2, RP, most of the photorespiratory genes, numerous starch synthesis and conversion genes (but few degradation ones), and many transporters (all PPTs, some sugar and starch transporters, and various proton pumps).
- Carbohydrate metabolic process
- Photosynthesis
- Circadian rhythm
- Chlorophyll biosynthetic process
- Cellular oxidant detoxificatiion
- Sucrose transport
- Pectin biosynthetic process

### **C4 module 2**
### Transcripts
This module contains most of the transitory starch pathway genes. Relevant enriched GO terms: none.

### Genes
This module is characterized by low, constant daytime expression followed by a peak in the early dark period. It contains mostly starch conversion/degradation and transport, but also cpNAD-MDH-2, DIT2-1, and SHM-3
- Defense response
- Glucose import
- Toxin catabolic process
- Plant-type hypersensitive response
- Proton export across the plasma membrane
- Oxidation-reduction process

### **C4 module 3**
### Transcripts
C4 module 3 contains PEPC-1E1c and a bunch of starch metabolic and transport genes. Relevant enriched GO terms:
- Defense response
  - Look into how much these are general stress reponses
- Plant-type hypersensitive response?
- ABA-activated signalling pathway
### Genes
This module of a few dozen genes is characterized by a peak in the late afternoon. It contains a BCA, pxNAD-MDH, and PCKA (which is very lowly expressed), but mostly starch processes.
- Oxidation-reduction process
- (1->3)-beta-D-glucan biosynthetic process
- Sucrose catabolic process
- Response to light stimulus

### **C4 module 4**
### Transcripts
This module contains a variety of functions, mainly starch metabolism, photorespiration, and transport of carbohydrates and protons. Relevant enriched Go terms:
- Response to salt stress
- ABA-activated signalling pathway
### Genes
This module is characterized by an increase in the morning to late afternoon and a decrease from early evening to the end of the park period, with either a slight decrease or increase in the light-dark transition. It includes a BCA, PEPC-1E1b and -1E1c, a few photoresp genes, some starch degradation genes, and a couple of starch synthesis and vacuolar transport genes each.
- Defense response

### **C4 module 5 enrichment**
### Transcripts
This module contains many genes involved with carboxylation (from CO2 to ASP/ALA), photorespiration, and some PEP generation and proton transport. Relevant enriched GO terms:
- Proton transmembrane transport
- Photosynthesis, light harvesting in photosynthesis
- ABA biosynthetic process
### Genes
This module of 12 genes is characterized by U-shaped expression where the maxima are roughly equal and occur in the early morning and late evening, while the day-night transition has relatively constant expression. It contains roughly half photoresp genes, and the other half are starch degradation and a few transporters.
- Response to salt stress
- ABA-activated signalling pathway
- Trehalose metabolism in response to stress
- Water transport

### **C4 module 6 enrichment**
### Transcripts
This module is mostly composed to starch metabolism and transport phangs. Relevant enriched GO terms: none.
### Genes
This module of 13 genes is parabolic with most extreme extression in the early light period. It contains a mixed bag of genes: the mtNAD-MDH, a lowly expressed PP2A, a PPA, a couple photoresp genes, a few starch conversion/degradation genes, and a few transporters (one ALMT, ERDL, SWEET, and VHA subunit).
- Defense response
  
### **C4 module 7 enrichment**
### Transcripts
This module is also primarily comprised of starch metabolism and transport genes. Relevant enriched GO terms: none.
### Genes
This module contains less than 5 annotated phangs.

### **C4 module 8 enrichment**
### Transcripts
This module contains many genes related to proton and sugar transport into and out of the tonoplast. Relevant enriched GO terms: 
- Regulation of pH
- Proton transmembrane transport
- Carbohydrate transmembrane transport
- Glucose import
### Genes
This module of 8 genes is characterized by a large increase over the light period that reaches and asymptote or finally slightly decreases by the end of the dark period to a level higher than early morning expression. It contains a mix of pathways; one ASP, DIT1, and a handful of starch processes.
- Glucose import

### **C4 module 9 enrichment**
### Transcripts
This module contains transcripts from AMY3, cytoplasmic NADP-ME, BASS5/6, and PGLP. Relevant enriched GO terms: None
### Genes
This module contains less than 5 annotated phangs

### **C4 module 10 ** 
### Transcripts
This module contains transcripts from GGAT, BAM9, and VHA-d. Relevant enriched GO terms:
- Proton export across plasma membrane
- Response to salt stress
- Cellular response to heat
- Regulation of intracellular pH
### Genes
This module of 10 genes is characterized by monotonic increases or decreases througout the measurement period. Many of the genes are very lowly expressed. This module contains a mix of genes, including a ctNADP-ME, two photoresp genes, a few lowly expressed transporters (starch, and NHD and BASS5/6, and a few vacuolar).
- Jasmonic acid metabolic process

### **C4 module 11** 
### Transcripts
This module contains transcripts from GLU, RBCS, CTIMC, PGLP, and PFK. Relevant enriched GO terms:
- Proton export across plasma membrane
- Regulation of intracellular pH
### Genes
This module of 7 genes is roughly characterized by a minimum in the afternoon followed by an increase slightly above the early morning expression level, and a plateau through the dark period. This is another grab bag of pathways, often with the more lowly expressed copies of genes; RBCL and RBCS, DIT2, GAPC, ALMT, SUC, SWEET, and VHA-E.
- Defense response

### **C4 module 12** 
### Transcripts
This module just contains ERDL and a BCA. It is not enriched in any relevant terms.
### Genes
This module contains less than 5 annotate phangs

### **C4 module 13** 
### Transcripts
This module contains a SWEET, a cpNAD-MDH, BAM5, AVP2, and a SUC. Relevant enriched GO terms:
- Sucrose transport
- Carbohydrate transmembrane transport
### Genes
This module contains less than 5 annotate phangs

### **C4 module 14** 
### Transcipts
This module contains just LSF1 and ERLD16. Relevant enriched GO terms: none.
### Genes
This module contains less than 5 annotate phangs

### **C4 module 15** 
### Transcripts
This module contains ERLD6, GLN, GLDP, and PP2A1/2. It is enriched in the following relevant GO terms:
- Proton export across plasma membrane
- Glutamine biosynthesis process
- Alternative respiration
### Genes
This module contains less than 5 annotate phangs

### **C4 module 16** 
### Transcripts
This module only contains an isoform of peroxisomal NAD-MDH. It is not enriched in anything interesting.
### Genes
This module contains 5 annotated phangs is characterized by low expression and I do not think it is worth exploring. 

### **C4 module 17** 
### Transcripts
This module contains pGlcT, VHA-c, FBA3, and LPD2. It is enriched in the following relevant GO terms:
- Trehalose metabolism in response to stress
- Trehalose biosynthetic process
- Glycolytic process
### Genes
This module contains 8 annotated phangs characterized by a subtle oscillation and many genes are lowly expressed. It includes a mix a pathways: pep generation (ADK2), photoresp (GDH1, GGAT), and starch/sugar processes.
- Regulation of pH
- (1->3)-beta-D-glucan biosynthetic process
- Proton export across plasma membrane
- Proton transmembrane transport
- Sucrome metabolic process
- Cell redoc homeostasis
- Pectin catabolic process
- Regulation of inntracellular pH

### **C4 module 18** 
### Transcripts
This module contains six subunits of the VHA-complex, as well as ERDL6. It is enriched in the following relevant GO terms:
- ATP hydrolysis coupled proton transport
- Alternative respiration
### Genes
This module contains less than 5 annotate phangs

### **C4 module 19** 
### Transcripts
This module does not contain any of my annotated phangs. However, is it enriched in
- Proton export across plasma membrane
- Detection of visible light
- Alternative respiration
### Genes
This module contains less than 5 annotate phangs

### **C4 module 20** 
### Transcripts
This module contains just SHM and VHA-A. It is enriched in the following relevant GO terms:
- Response to light stimulus
- Alternative respiration
### Genes
This module contains less than 5 annotate phangs

### **C4 module 25**
### Transcripts
There were less than 5 annotated phangs
### Genes
This module contains 11 annotated phangs characterized by an increase over the light period and a late dark period expression value less than the early morning. However, there is substantial heterogeneity among phangs, with some showing a distinct peak in the afternoon and steady decline, and others showing minnima early in the dark period. It contains an LPD2 and FBA6, but mostly VHA subunits and a couple starch transporters that are lowly expressed.
- Trehalose metabolism in response to stress
  
### **CAM module 0** 
### Transcripts
This module contains many of the VHA complex subunits and some other proton pumps (AVP2), as well as some genes involved in photorespiration (GLO and SHM) and carboxylation (pxNAD-MDH). It is enriched in the following relevant GO terms:
- Regulation of pH
- Proton transmembrane transport
- ATP hydrolysis couple proton transport
- Electron transport chain
### Genes
This module contains 8 annotated phangs and is characterized by a sharp decline over the light period followed by a rebound to roughly early morning expression and then a plateau to slight decline through the night. It could almost be viewed as relatively constand expression with a sharp dip in the late afternoon, and its anticorrelated pattern pops up in some genes. A few genes in here are too lowly expressed to consider evaluating (e.g., ctNAD-MDH-2, PPT3), but it does contain the highest expressed pxNAD-MDH, two GDC subunits, and a few transporters.
- Regulation of pH
- Oxidation-decution process
- Carbohydrate metabolic process
- (1->3)-beta-D-glucan biosynthetic process

### **CAM module 1** 
### Transcripts
This module contains 65 annotated phangs, including most of the transitory starch pathways, RBCS and many photorespiratory genes, and PEPC-1E1c (and 1E1b). Surprisingly, the only other member of the "core" CAM pathway in this module besides PEPC-1E1c is an isoform of BCA1/2, which is a difficult gene to say "surely" participates in CAM. The following relevant GO terms were enriched in this module:
- Cytoplasmic translation
- Proton export across chloroplast stroma
### Genes
This module contains 50 annotated phangs and is characterized by an expression pattern similar to CAM 0, but with the minimum (or maximum) occurring in the early dark period. In some genes the late evening rebounds to more extreme values than the day time expression. It contains numerous photoresp genes (specifically those concerning the movement between cp and px, and the conversion of the immediate products), part of the PPDK-PEP regen pathway, some starch degradatiion genes, and numerous VHA complex subunits.
- Defense response
- ABA-signalling pathway

### **CAM module 2** 
### Transcripts
This module contains a mix of everything except decarboxylation gene. It is enriched in the following relevant GO terms:
- Proton export across the plasma membrane
### Genes
This module contains 48 annotated phangs and is characterized by sort of a step function, where day time expression is high and relatively constant, it transitions to low expression during the day-night transition, and then it again remains relatively constant. It contains two cpASP, the major RP, a few photoresp genes, and many starch synthesis and transport genes.
- Proton transmembrane pump
- Regulation of pH
- Oxidation-reductionn process
- Sucrose transport
- Cell redox homeostasis

### *CAM module 3** 
### Transcripts
This module is similarly diverse, but contains two isforms of the decarboxylating protein ctNADP-ME. It is enriched in the following relevant GO terms:
- ABA-activated signalling pathway
- Proton transmembrane transport
- Trehalose biosynthetic process
- Proton export across plasma membrane
- Response to salt stress
### Genes
This large module contains 83 annnotate phangs, including most of the C4 cycle. It is characterized by C4-like expression, i.e., a backwards J, L, or hockey stick. Inn addition to the C4-cycle, it contains some photoresp genes (notably DIT1) but many are lowly expressed copies, and many starch/sugar conversion and transport genes but not the phosphorolytic starch degradation genes.
- Glycolytic process
- TCA cycle
- Toxin catabolic process
- Malate metabolic process
- Regulation of intracellular pH
- Reponse to salt stress
- Proton export across plasma mebrane
- Circadian rhythm
- Cellular response to heat

### **CAM module 4** 
### Transcripts
This module contains 114 annotated phangs, including most of the sugar/starch transporters and processors, and most of the C4 cycle (including PEP generation pathway, PEPC-1E1a', and cp-(de)carboxylation enzymes). It is enriched in the following relevant GO terms:
- Response to salt stress
- Glycolytic process
- Regulation of intracellular pH
- TCA cycle
- Cellular response to heat
- Pront export across plasma membrane
- Response to heat
- Carbohydrate metabolic process
- Mitochondrial electron transport, ubiquinol to cytochrome c
- Circadian rhythm
### Genes
This module contains 21 annotated phangs, including PEPC-1E1c, and is thus characterized by expression that is highest through the day-night transition like a trapezoid, but often with afternoon expression being slightly higher than early dark period. It contains both RBCL copies, two CAT and a few lowly expressed photoresp genes, a number of starch conversion and degradation genes (phosphorolytic and hydrolytic), and three sugar.starch transporters. It is notable that there are few transporters and none related to malate storage or proton pumps.
- Defense reponse
- Oxidation-reduction process

### **CAM module 5** 
### Transcripts
This module contains a smaller mix of annotated phang that represent every major process and various subcellular localizations. It is enriched in the following relevant GO terms:
- Regulation of intracellular pH
- Proton export across plasma membrane
### Genes
This module contains 10 annotate phangs and is characterized by a similar pattern as CAM 6, but with the early dark period expression higher than the afternoon. It contains a BCA, the main cpNAD-MDH, ctNADP-ME, and a few transporters (including the main AVP2). There are some other genes in here, like PCKA, which are expressed as insignificant levels.
- Defense response
- Trehalose biosynthetic pathway
- Oxidation-reduction process

### **CAM module 6** 
### Transcripts This module contains another mixed bag of proteins, many of which are involved in sugar/starch transport and metabolism. It is enriched in the following relevant GO terms:
- Regulation of pH
- Sucrose transport
- Photosynthesis, light harvesting in photosystem I
- Proton transmembrane transport
- Photosynthesis
### Genes
This module contains less than 5 annotate phangs

### **CAM module 7** 
### Transcripts
This module also contains a small (~a dozen) mixed bag of annotated phangs. It also contains an isoform of PEPC-1E1b and pxNADH-MDH, as well as some photorespiratory genes, which may link it to core metabolism. It is enriched in the following relevant GO terms:
- Proton transmembrane transport
### Genes
This module contains 14 annotated phangs that are characterized as having an upside-down trapezoidal expression pattern, where expression is lowest and relatively constant through the day-night transition and roughly equally high before and after. It contains the main PPA, the lowly expressed cpNAD-MDH, two PP2A, four of the fix cpNADP-ME, and a few lowly expressed photoresp and starch degradation genes, plus a single VHA subunit.
- Oxidation-reduction process
- Proton export across plasma membrane
- Trehalose biosynthetic process
- Defense response
- Regulation of intracellular pH

### **CAM module 8** 
### Transcripts
Another mixed bad with a PEPC-1E1b isoform. It is enriched in the following relevant GO terms:
- Proton export across plasma membrane
- TCA cycle
- Vacuolar acidification
- Regulation of intracellular pH
### Genes
This module contains less than 5 annotate phangs

### **CAM module 12** 
### Transcripts
Contains DIT2-1, PGMC, SHM-1, SUC-7, VHA-B-1. Enriched terms of interest:
- Sucrose transport
### Genes
This module contains less than 5 annotate phangs

### **CAM module 17** 
### Transcripts
Contains 10 transcripts, half of whith are VHA complex subunits, and the other half are photorespiratory. Enriched terms of interest:
- Glutamine biosynthetic process
- Response to salt stress
### Genes
This module contains less than 5 annotate phangs

### **CAM module 18**
### Transcripts
This module contains less than 5 annotate phangs
### Genes
this module contains 5 annotated phangs, but most are very lowly expressed. It does contain the main TMT, however.

### **CAM module 22**
### Transcripts
This module contains less than 5 annotate phangs
### Genes
This module contains 8 annotated phangs, but, again, most are very lowly exprssed.

### **CAM module 35**
### Transcripts
This module contains less than 5 annotate phangs
### Genes
This module contains 11 phangs, 9 of which are proton pumps of some sort, while there is also an mtNAD-ME and an SHM. These genes are characterized by an oscillation where the largest change in expression occurs during the light period, and subsequent changes are smaller.
- Proton export across plasma membrane
- ATP hydrolysis couples proton transport
- Oxidation-reduction process
- Regulation of intracellular pH
- Proton transmembrane transport
- Positive regulation of ABA-activated signaling pathway

### **Consensus module 0** 
### Transcripts
This module contains 89 annotated phang transcripts. It contains the much of the the photorespiratory pathway, transitory starch pathway, vacuole proton pumps, and what could be entire CAM pathway with mostly mitochondrial and peroxisomal (de)carboxylation--although many of the transcripts that are part of this module are from very lowly expressed genes and the major gene model transcripts are in other modules. This module is enriched in the following GO terms of interest:
- Sucrose transport
- Regulation of intracellular pH
- Regulation of pH
- Response to salt stress
### Genes


**Consensus module 2 |** Besides a minimally expressed DIT2-1, this module contains enntirely starch processes. It is enriched in the following relevant GO terms:
- Sucrose transport
- Glucose import
- Trehalose biosynthetic process

**Consensus module 4 |** This module contains three chloroplastic ASP transcripts, an SHM transcript, a TIM transcript, and two transporter transcripts (NDH-2, Na+/H+; SUC-5, sucrose/H+). It is enriched in the following relevant GO terms:
- Photosynthesis, light harvesting in photosystem I
- Response to far red light
- Chlorophyll biosynthetic process
- Sucrose transport
- Photosystem II assembly
- Photosynthesis

**Consensus module 10 |** This module contains two photorespiratory transcripts, two transcripts for two GAPB transporters, and an ERDL transporter. It is enriched in the following relevant GO terms:
- Glucos import

**Consensus module 14 |** This module contains the lowly expressed PPDK transcript, a cytoplasmic NaD-MDH, BCA5, GGAT-2, HXK1-3, and VHA-H-2. It is enriched in the following relevant GO terms:
- Galactose metabolic process
- Cellular glucose homeostasis

**Consensus module 30 |** This module contains three RBCS transcripts, two SHM, and GAPA and PGK (starch conversion). It is enriched in the following relevant GO terms:
- Pectin catabolic process
- Reductive pentose-phosphate cycle
- Xyloglucan biosynthetic process

**Consensus module 32 |** This module contains a GDCST and GLB (photoresp), two AVP2 (vac. proton pump), and a PPT. It is enriched in the following relevant GO terms:
- Sodium ion import across plasma membrane

**Consensus module 72 |** This module contains a number of starch process transcripts, a BCA, three CAT, and three sugar/starch transporters. It is enriched in the following relevant GO terms:
- Trehalose biosynthetic process
- Glucos import
- Trehalose metabolism in response to stress

**Consensus module 73 |** This module contains almost exclusively starch metabolism and transport genes, plus a GGAT (photoresp). It is enriched in the following relevant GO terms:
- (1->3)-beta-D-glucan biosynthetic process
- Starch catabolic process

**Consensus module 74 |** This module is similar to consensus module 73. It is enriched in the following relevant GO terms: none
  
**Consensus module 75 |** This module contains two regulators of PEPC (PP2A3/4), four photorespiratory transcripts, three starch related transcripts, and three transporters (one starch, two VHA subunits). It is enriched in the following relevant GO terms:
- Response to salt stress

**Consensus module 76 |** This module contains a single transcript from every major functional category (calvin cycle, carboxylation, photoresp, starch conversion, and transport). It is enriched in the following relevant GO terms:
- ABA signalling pathway
- Carbohydrate metabolic process

**Consensus module 80 |** This module contains mostly starch related transcripts but also one GLO-2 transcripts. It is enriched in the following relevant GO terms:
- Trhalose metabolism in response to stress
- Trehalose biosynthetic process
- Glycogen biosynthetic process
- Oxidative photosynthetic carbon pathway
- Starch biosynthesis process
- Glucan catabolic process

**Consensus module 94 |** This is the major C4 module. It contains over 70 transcripts that include a full C4 cycle except for BASS. Most of the copies in this module are chloroplastic (for those that have different localized paralogs). It also contains six photorespiratory genes (eight transcripts), and a number of starch synthesis and conversion genes. Finally, there are some sugar/starch transporters with associated vacuolar proton pumps. It is enriched in the following relevant GO terms:
- Regulation of intracellular pH
- Proton export across plasma membrane
- Gluconeogenesis
- Cellular response to heat
- Fructose 1,6-bisphosphate metabolic process
- Reponse to salt stress
- Malate metabolic process

**Consensus module 95 |** This module contains a mix of multiple functional categories. The main transcripts of interest here are three from chloroplastic NADP-ME and one from ADK2-4 (the most highly expressed paralog). It is enriched in the following relevant GO terms:
- Water transport
- Proton transmembrane transport
- Glutamine biosynthetic process
- Circadian rhythm

**Consensus module 124 |** This module exclusively contains five VHA subunits. It is enriched in the following relevant GO terms:
- Calcium mediated signalling
- Water transport

## 7.?? g:Profiler
Trying this out. the reference set I'm using are all of the ATIDs that made it through WGCNA


# 8. _cis_-element finding
Now that we've identified different expression profiles we can look back to the genome to see if there are any _cis_-regulatory elements upstream or in intronic regions that may be related to the expression profile recovered. I'll begin by creating a Python scripts that takes a set of genome scaffolds and an associated `gff` file and extracts the possible regulatory regions. For simplicity, I'll consider only 2000bp upstream, intronic regions, 5' UTRs, and 3'UTRs. After generating these sequence files I'll use the [MEME suite](http://meme-suite.org/index.html) to detect enriched elements of interest.

## 8.1 Regultory element extraction
In the Jupyter notebook `Regulatory-element-extractor` I used `gffutils` to parse `gff` and `tbl` files of genomic features and extract hypothetical regulatory elements from the genomic scaffolds. These include

- 26969 5'UTRs
- 208192 introns
- 25336 3'UTRs
- 57188 2kb upstream windows

which have all been created in the working directory `GitHub_repos/finalproject/scratch/Pamilis_funannotate/TRAIN/Portulaca-amilis.v0-FA1.6.0/update_results`. These files have the suffix `FIMO.fasta` because they were created with FIMO-recognizable fasta headed, for example

```bash
>scaffold_1:2298-2735 ID=FUN_000001-T1.exon4_1;Strand=(-);Source=gffutils_derived
```
 This header can be parsed by FIMO so that the resulting `gff` files have positions that are relative to the scaffolds instead of relative to the feature they are derived from. Unfortunately, as I'll show below, we lose some information in the FIMO output, but we can always recover this later.

## 8.2 Motif identification and enrichment
The MEME suite has many, somewhat overlapping tools, which can make it difficult to pick a particular analysis. Our goal is to first find if there are there CAM- and C4-module specific _cis_-elements, and second, if there are shared elements that may be linked to co-regulation. If there are co-regulated genes, it may be a sign of adaptive evoltuionn. However, it seems more plausible that many genes may simply be responding to environmental and intracellular conditions, i.e., that this cycle is regulated bottom up, largely in response to the abundance of malate, pyruvate, and oxaloacetate instead of top down C4 and CAM cues (light and circadian rhythm).

In order to test this I will first download an existing curated database of plant motifs, as well as create a _de novo_ set of _Portulaca_ motifs. The curated set of motifs comem from [JASPAR](http://jaspar2018.genereg.net) ([Khan _et al._ 2018](https://academic.oup.com/nar/article/46/D1/D260/4621338)). I'll also create a database of elements from the _Sedum_ paper by Wai _et al._ (2019). Finally, I'll use [MEME](http://meme-suite.org/tools/meme) to discover novel motifs in particular sets of _P. amilis_ genomic regions associated with photosynthesis.

Second, I'll test for differential enrichment in particular subsets of photosynthetic genes associated with C4 and CAM. Currently, I expect to test the following subsets:
- All C4/CAM module genes
- All C4/CAM module genes preserved across drought treatment
- All C4/CAM module genes gained during drought treatment

They will be tested against a background set of all genes.
## 8.2.1 Databases
I will first download the following _Arabidopsis_ [databases](http://meme-suite.org/doc/download.html) provided with MEME. I'll do a conda install and sync my local and remote copies of the `update_results` directories, as well as a copy of the _Arabidopsis_ databases.

```bash
(base) [isg4@c15n09 ~]$ conda activate genome
(/gpfs/ysm/project/edwards/isg4/conda_envs/genome) [isg4@c15n09 ~]$ conda install -c bioconda meme
(/gpfs/ysm/project/edwards/isg4/conda_envs/genome) [isg4@c15n09 update_results]$ mkdir -p ~/scratch60/drought-diff-exp/MEME
(/gpfs/ysm/project/edwards/isg4/conda_envs/genome) [isg4@c15n09 update_results]$ cd ~/scratch60/drought-diff-exp/MEME

## LOCAL MACHINE
(phylo) ➜  Portulaca-amilis.v0-FA1.6.0 git:(master) ✗ $ rsync -av update_results isg4@farnam.hpc.yale.edu:/home/isg4/scratch60/Pamilis_funannotate/TRAIN/Portulaca-amilis.v0-FA1.6.0/
(phylo) ➜  Portulaca-amilis.v0-FA1.6.0 git:(master) ✗ $ rsync -av ~/Downloads/motif_databases/ARABD isg4@farnam.hpc.yale.edu:/home/isg4/scratch60/drought-diff-exp/MEME
```

The copy of `update_results` contains the extracted non-coding regions (UTRs, introns, and upstream promotor regions).

Next I'll need to create databases of the CCM-related motifs from papers. This can be done using the accessory script `iupac2meme`:

```bash
(/gpfs/ysm/project/edwards/isg4/conda_envs/genome) [isg4@c20n10 MEME]$ iupac2meme -dna AACGC -named CAM-1
MEME version 4

ALPHABET= ACGT

strands: + -

Background letter frequencies (from uniform background):
A 0.25000 C 0.25000 G 0.25000 T 0.25000

MOTIF CAM-1

letter-probability matrix: alength= 4 w= 5 nsites= 20 E= 0
  1.000000	  0.000000	  0.000000	  0.000000
  1.000000	  0.000000	  0.000000	  0.000000
  0.000000	  1.000000	  0.000000	  0.000000
  0.000000	  0.000000	  1.000000	  0.000000
  0.000000	  1.000000	  0.000000	  0.000000

(/gpfs/ysm/project/edwards/isg4/conda_envs/genome) [isg4@c20n10 MEME]$ mkdir Motif-databases
(/gpfs/ysm/project/edwards/isg4/conda_envs/genome) [isg4@c20n10 MEME]$ mv ARABD/* Motif-databases/
(/gpfs/ysm/project/edwards/isg4/conda_envs/genome) [isg4@c20n10 MEME]$ touch Wai-et-al-2019.meme
(/gpfs/ysm/project/edwards/isg4/conda_envs/genome) [isg4@c20n10 MEME]$ iupac2meme -dna CACGTGGC -named ABF/ABRE >> Wai-et-al-2019.meme
(/gpfs/ysm/project/edwards/isg4/conda_envs/genome) [isg4@c20n10 MEME]$ iupac2meme -dna CCACGTGG -named CBF2 >> Wai-et-al-2019.meme
(/gpfs/ysm/project/edwards/isg4/conda_envs/genome) [isg4@c20n10 MEME]$ iupac2meme -dna AAAAATCT -named CCA1-binding-site >> Wai-et-al-2019.meme
(/gpfs/ysm/project/edwards/isg4/conda_envs/genome) [isg4@c20n10 MEME]$ iupac2meme -dna CCACAC -named Morning-element >> Wai-et-al-2019.meme
(/gpfs/ysm/project/edwards/isg4/conda_envs/genome) [isg4@c20n10 MEME]$ iupac2meme -dna AAATATCT -named Evening-element >> Wai-et-al-2019.meme
(/gpfs/ysm/project/edwards/isg4/conda_envs/genome) [isg4@c20n10 MEME]$ iupac2meme -dna AGATAT -named GATA >> Wai-et-al-2019.meme
(/gpfs/ysm/project/edwards/isg4/conda_envs/genome) [isg4@c20n10 MEME]$ iupac2meme -dna CACGTG -named G-box >> Wai-et-al-2019.meme
(/gpfs/ysm/project/edwards/isg4/conda_envs/genome) [isg4@c20n10 MEME]$ iupac2meme -dna AAACCCTA -named TBX >> Wai-et-al-2019.meme
(/gpfs/ysm/project/edwards/isg4/conda_envs/genome) [isg4@c20n10 MEME]$ iupac2meme -dna AACGC -named CAM-1 >> Wai-et-al-2019.meme
(/gpfs/ysm/project/edwards/isg4/conda_envs/genome) [isg4@c20n10 MEME]$ iupac2meme -dna AATCGAC -named CAM-2 >> Wai-et-al-2019.meme
(/gpfs/ysm/project/edwards/isg4/conda_envs/genome) [isg4@c20n10 MEME]$ iupac2meme -dna AATTAGG -named CAM-3 >> Wai-et-al-2019.meme
(/gpfs/ysm/project/edwards/isg4/conda_envs/genome) [isg4@c20n10 MEME]$ iupac2meme -dna CGATCGA -named CAM-4 >> Wai-et-al-2019.meme
(/gpfs/ysm/project/edwards/isg4/conda_envs/genome) [isg4@c20n10 MEME]$ iupac2meme -dna AATCAACA -named CAM-5 >> Wai-et-al-2019.meme
(/gpfs/ysm/project/edwards/isg4/conda_envs/genome) [isg4@c20n10 MEME]$ iupac2meme -dna CGATCGAA -named CAM-6 >> Wai-et-al-2019.meme
(/gpfs/ysm/project/edwards/isg4/conda_envs/genome) [isg4@c20n10 MEME]$ iupac2meme -dna GAACCGAA -named CAM-7 >> Wai-et-al-2019.meme
(/gpfs/ysm/project/edwards/isg4/conda_envs/genome) [isg4@c20n10 MEME]$ iupac2meme -dna CGAAACCC -named CAM-8 >> Wai-et-al-2019.meme
(/gpfs/ysm/project/edwards/isg4/conda_envs/genome) [isg4@c20n10 MEME]$ mv Wai-et-al-2019.meme Motif-databases/
```

I then made sure to remove the duplicated lines from each append after the initial call

```
MEME version 4

ALPHABET= ACGT

strands: + -

Background letter frequencies (from uniform background):
A 0.25000 C 0.25000 G 0.25000 T 0.25000
```
### 8.2.2 Extracting relevant sequences
Now that I've gotten these non-coding regions properly formatted, I need a way of extracting sequences. As [Bailey (2007)](https://doi.org/10.1007/978-1-59745-514-5_17) describes, motif discovery is most successful when you have well chosen inputs. He reccomends:
> 1. Include as many sequences as possible that contain the motifs.
> 2. Keep the sequences as short as possible.
> 3. Remove sequences that are unlikely to contain any motifs.

I won't be altering the lengths of the sequences here, but we can leverage our co-expression results to search for motifs withinn co-expression modules. To do this I wrote a short script that takes a file containing the list of gene models (one per line) and a fasta to extract from. `Gene-model-extractor.py` pulls out any records that match the gene models. I'll begin by getting gene lists for each WGCNA module for both water and drought. 

I've created a list of all of the photosynthetic genes (`phang-genemodels.txt`) and placed it in a new `Motif-analysis` directory on my local machine. Here's an example of how to extract all of the 5'UTRs for the photosynthetic gene models.

```bash
## LOCAL MACHINE
(phylo) ➜  Drought_Experiment_3 git:(master) ✗ $ mkdir -p Motif-analysis
(phylo) ➜  Drought_Experiment_3 git:(master) ✗ $ python ./Scripts/Gene-model-extractor.py --models ./Motif-analysis/phang-genemodels.txt --fasta ~/Dropbox/GitHub_repos/finalproject/scratch/Pamilis_funannotate/TRAIN/Portulaca-amilis.v0-FA1.6.0/update_results/Portulaca_amilis.five_prime_UTR.FIMO.fasta --output ./Motif-analysis/Gene-sets/P-amilis.phangs.5UTR.FIMO.fasta

   _____ __  __ ______
  / ____|  \/  |  ____|
 | |  __| \  / | |__
 | | |_ | |\/| |  __|
 | |__| | |  | | |____
  \_____|_|  |_|______|

Gene Model Extractor

Created output directory /Users/iangilman/Dropbox/Drought-experiments/Drought_Experiment_3/Motif-analysis/Gene-sets
Model labels path: Motif-analysis/phang-genemodels.txt
Master fasta path: /Users/iangilman/Dropbox/GitHub_repos/finalproject/scratch/Pamilis_funannotate/TRAIN/Portulaca-amilis.v0-FA1.6.0/update_results/Portulaca_amilis.five_prime_UTR.FIMO.fasta
Output path: Motif-analysis/Gene-sets/P-amilis.phangs.5UTR.FIMO.fasta
Portulaca_amilis.five_prime_UTR.FIMO.fasta contains 26969 records
100%|███████████████████████████████████████████████████████████████████████████████████████████████████████████████████████████████████████████| 453/453 [00:04<00:00, 97.91it/s]
[04 Jan 2021 15:02:45] Time elapsed: 0:00:05.025076
```

Now that the script is up and running, I'll extract each well-watered and drought set of genes. I first used a little CLI iPython to generate these lists and deposited them in `Motif-analysis/Gene-sets`, and then ran bash (I actually run zsh on my own computer) loops to extract the relvant features. For example,

```zsh
(phylo) ➜  Gene-sets git:(master) ✗ $ for f in Drought-modules/*.txt;
do;
NAME=$f:t:r;
echo ./Drought-modules/${NAME}.fasta;
python ../../Scripts/Gene-model-extractor.py --models $f --fasta ~/Dropbox/GitHub_repos/finalproject/scratch/Pamilis_funannotate/TRAIN/Portulaca-amilis.v0-FA1.6.0/update_results/Portulaca_amilis.five_prime_UTR.FIMO.fasta --output ./Drought-modules/${NAME}.5UTR.fasta;
done
```

I repeated this with 3'UTR, 2kb upstream promoter, and intronic regions and then sent the results to the cluster.

```bash
(phylo) ➜  Motif-analysis git:(master) ✗ $ rsync -av Gene-sets isg4@farnam.hpc.yale.edu:/home/isg4/scratch60/drought-diff-exp/Motif-analysis
```

I forgot I had to do this for the intersection _ppc-1E1a'_ and _ppc-1E1c_ drought and well watered modules. I pulled those lists from the `Network-plotting` notebook and then extracted the respective regions.



### 8.2.3 Motif identification
Now it's time to run MEME to detect motifs in the photosynthetic gene models. Before running MEME, I had to further remove sequences less thenn 8bp long. I did this with a short python script called `size-selector.py`.

```bash
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@p02r09n20 drought-diff-exp]$ cd Motif-analysis/Gene-sets
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@p02r09n20 Gene-sets]$ for d in Drought-modules/*.fasta; do python ../../Scripts/size-selector.py --in $d --minlen 8; done
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@p02r09n20 Gene-sets]$ mv Drought*.fasta Drought-modules/
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@p02r09n20 Gene-sets]$ for w in Well-watered-modules/*.fasta; do python ../../Scripts/size-selector.py --in $w --minlen 8; done
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@p02r09n20 Gene-sets]$ mv Well-watered-*.fasta Well-watered-modules/
```

I now have almost 250 individual files to search for motifs. This is a lot, so I'll take advantage of the [dead simple queue (dSQ)](https://docs.ycrc.yale.edu/clusters-at-yale/job-scheduling/dsq/) tool. Here is an example MEME command that will terminate after a maximum of 100 motifs found (this is excessive, but I just want it to keep looking), or if the e-value > 0.05. I also set the minimum motif size to 6.

```bash
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@p02r09n20 MEME]$ meme ../Gene-sets/P-amilis.phangs.3UTR.FIMO.min8.fasta -oc 3UTR/ -dna -nmotifs 100 -evt 0.05 -minw 6 -maxsize 100000000
```

Then I generated and ran the dSQ commands:

```bash
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@p02r09n20 MEME]$ for f in ../Gene-sets/*/*.min8.fasta; do STEM=$(basename $f .min8.fasta); echo meme $f -oc $STEM -dna -nmotifs 100 -evt 0.05 -minw 6 -maxsize 1000000 >> MEME.dsq; done
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@p02r09n20 MEME]$ dSQ --job-file MEME.dsq --mem-per-cpu 16g -t 24:00:00 --mail-type ALL --job-name MEME
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@p02r09n20 MEME]$ sbatch dsq-MEME-2021-01-08.sh
```

This ended up finding a total of 2134 motifs across all modules and gene model regions, however there is almost certainly some redundancy in these motifs.

### 8.2.4 Reducing redunant motifs
To remove redundant motifs, I'll use [Tomtom](http://meme-suite.org/tools/tomtom), the MEME suite tool for motif comparison. I'll run it like an all-by-all BLAST and identify sets of modules with _E_-values below a particular threshold. I made a small program called `merge` as part of a bigger project of `motif-tools` to merge multiple MEME files.

```bash
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@p02r09n20 Motif-analysis]$ (/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@p02r09n20 Motif-analysis]$ python ../Scripts/motif-tools/merge.py --input MEME/*5UTR/meme.txt --prefix infer --output Motif-databases/P-amilis-5UTR.meme --remove-homopolymers
[19 Jan 2021 16:14:27] Time elapsed: 0:00:00.781125
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@p02r09n20 Motif-analysis]$ python ../Scripts/motif-tools/merge.py --input MEME/*3UTR/meme.txt --prefix infer --output Motif-databases/P-amilis-3UTR.meme --remove-homopolymers
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@p02r09n20 Motif-analysis]$ python ../Scripts/motif-tools/merge.py --input MEME/*2kb*/meme.txt --prefix infer --output Motif-databases/P-amilis-2kbupstream.meme --remove-homopolymers
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@p02r09n20 Motif-analysis]$ python ../Scripts/motif-tools/merge.py --input MEME/*intron*/meme.txt --prefix infer --output Motif-databases/P-amilis-intron.meme --remove-homopolymers
```

Region | Candidate motifs
--|--
5'UTR | 217
3'UTR | 121
2kb upstream | 1126
Introns | 320

So it looks like the bulk of our momtifs are falling in the upstream region, which is what we might expect. Now I'll do a test Tomtom run so I can refine my `reduce` code.

```bash
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@p02r09n20 Motif-analysis]$ mkdir Tomtom
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@p02r09n20 Motif-analysis]$ tomtom -evalue -thresh 0.01 -oc Tomtom/5vs3 Motif-databases/P-amilis-5UTR.meme Motif-databases/P-amilis-3UTR.meme
```

I attempted to reduce the number of motifs here by turning each group of hits into a set, and then merging sets that had non-empty intersections. However, doing this resulted in just 2 massive sets, which would boil down to just 2 motifs. I'll have to figure out different critera for merging Tomtom results. To get an idea about how this works on a set of known motifs, I'll try working with a Tomtom run of one _Arabidopsis_ database to itself. 

```bash
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@p02r09n20 Motif-analysis]$ tomtom -evalue -thresh 0.01 -oc Tomtom/PBMvPBM Motif-databases/ArabidopsisPBM_20140210.meme Motif-databases/ArabidopsisPBM_20140210.meme
```

**Resolution**
My solution to this problem was to perform multiple Tomtom runs against an ever growing database instead of an all-by-all approach. The way this worked was I first combine the JASPAR motifs and motifs from Wai _et al._ (2019). Then I ran Tomtom with the 3'UTR motifs, and removed any query sequence that had a hit. The ones without hits were added to the existing set of targets, and the process was repeated with the next set of motifs (5'UTRs). I'm working on getting this into a fully fledged package, but that is most likely a waste of my time. Here is the relevant code chunk that did the work:

```python
for i,query in enumerate([three, five, intron, two]):
    if i>0: 
        master = tmp
    # Get query stem for naming
    stem = query.stem
    # Tomtom command
    cmd = ["tomtom", "-evalue", "-thresh", str(evalue), "-oc", Path(output / stem).absolute().as_posix(), 
           query.absolute().as_posix(), master.absolute().as_posix()]
    # Wrap to activate conda and call
    with_env = ' && '.join(["source activate phylo", ' '.join(cmd), "source deactivate"])
    subprocess.call(with_env, shell=True)
    
    # Get query motifs
    motifs = parse_query(query)
    print("{} contained {} motifs".format(query.as_posix(), len(motifs)))
    # Get Tomtom results
    tomtom = pd.read_csv(Path(output / stem / "tomtom.txt"), sep='\t')
    # Parse redundant queries
    redundant = tomtom['#Query ID'].unique()
    print("\t{} motifs had Tomtom hits less than e-value threshold ({})".format(len(redundant), evalue))
    
    if len(redundant) != len(motifs):
        # Remove redundant motifs
        remaining = motifs.copy()
        for m in motifs.keys():
            if motifs[m]['name'] in redundant:
                remaining.pop(m)
        # Merge remaining motifs with master
        merged = merge_motifs(motifs=[master, remaining])
        print("\t{} motifs were added".format(len(remaining)))
    else:
        print("No motifs were added")
    write_meme(motifs=merged, output=tmp, number=False)

tmp.rename(output / "Merged-reduced.meme")
print("Final merged file contains {} motifs".format(len(merged)))
```


```bash
(phylo) ➜  Motif-databases git:(master) ✗ $ rsync -av Merged-reduced.meme isg4@farnam.hpc.yale.edu:/gpfs/ysm/scratch60/edwards/isg4/drought-diff-exp/Motif-analysis/Motif-databases/
```

After realizing that the JASPAR database contained the two _Arabidopsis_ databases I was using, I re-did this analysis using the JASPAR and Wai motifs as the master list.

```bash
(phylo) ➜  Motif-databases git:(master) ✗ $ mv Motif-master-list.meme AT-PBD-DAP-Wai.motifs.meme
(phylo) ➜  Motif-databases git:(master) ✗ $ mv Merged-reduced.meme AT-PBD-DAP-Wait.merged-reduced.meme
(phylo) ➜  Motif-databases git:(master) ✗ $ cp ~/Downloads/motif_databases/JASPAR/JASPAR2018_CORE_plants_non-redundant.meme .
(phylo) ➜  Motif-databases git:(master) ✗ $ cp JASPAR2018_CORE_plants_non-redundant.meme Motif-master-list.meme
(phylo) ➜  Motif-databases git:(master) ✗ $ cat Wai-et-al-2019.meme >> Motif-master-list.meme
```

This database contains 505 motifs. I then reran the python chunk above to add in the _Portulaca_ motifs. The resulting database contains 1583 motifs.
### 8.2.5 Motif enrichment
To identify motifs that are enriched in my co-expression modules, I'll use the [AME](https://meme-suite.org/meme//doc/ame-tutorial.html) tool in MEME. It is important to note that AME 
> AME identifies **known user-provided** motifs that are either **relatively** enriched in your sequences compared with control sequences, that are enriched in the first sequences in your input file, or that are enriched in sequences with small values of scores that you can specify with your input sequences 

So we need to have a good set of motifs to compare to. To create this _control_ set, I'll use `seqtk` to randomly sample sequences from the respective genomic features (i.e., 5'UTR, 3'UTR, etc.).

```bash
(phylo) ➜  Gene-sets git:(master) ✗ $ pwd
/Users/iangilman/Dropbox/Drought-experiments/Drought_Experiment_3/Motif-analysis/Gene-sets
(phylo) ➜  Gene-sets git:(master) ✗ $ mkdir Control-sequences
(phylo) ➜  Gene-sets git:(master) ✗ $ for f in $(find *-modules/*.2kbupstream.fasta -type f | gshuf -n 10); do seqtk sample $f 20 >> Control-sequences/Random-2kupstream.fasta; done
(phylo) ➜  Gene-sets git:(master) ✗ $ for f in $(find *-modules/*.intron.fasta -type f | gshuf -n 10); do seqtk sample $f 20 >> Control-sequences/Random-intron.fasta; done
(phylo) ➜  Gene-sets git:(master) ✗ $ for f in $(find *-modules/*.3UTR.fasta -type f | gshuf -n 10); do seqtk sample $f 20 >> Control-sequences/Random-3UTR.fasta; done
(phylo) ➜  Gene-sets git:(master) ✗ $ for f in $(find *-modules/*.5UTR.fasta -type f | gshuf -n 10); do seqtk sample $f 20 >> Control-sequences/Random-5UTR.fasta; done
```

In each one of these loops we
1. Grab 10 random matching files: `find *-modules/*.2kbupstream.fasta -type f | gshuf -n 10`
2. Randomly sample 20 sequences: `seqtk sample $f 20`
3. Append them to our control file: `>> Control-sequences/Random-2kupstream.fasta`

Note that I had to remove some duplicate sequences from the control files. The final tallies were:
-  `2kbupstream`: 198 sequences
-  `3'UTR`: 197 sequences
-  `5'UTR`: 200 sequences
-  `intron`: 200 sequences

After doing a little testing through the MEME webserver, I'll tranfer the data to the cluster to run a dSQ job, since I have many tests to run. Specifically, I
ll test:
- Each drought (21) and well-watered module (41) for each region (4)
  - Subtotal: 248
- The intersection of the "CAM" and "C4" modules (2) for each region (4)
  - Subtotal: 8
- Total: 256

Back on the cluster, I'll create a new directory for the AME output and get the dSQ commands together.

```bash
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@farnam2 Motif-analysis]$ mkdir AME
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@farnam2 Motif-analysis]$ cd AME/
```

The command line AME is being a pain and having trouble importing files. I'll try the docker container:\.
```bash
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@p02r09n20 AME]$ singularity run docker://memesuite/memesuite
ame --verbose 5 --oc ./Well-watered-9.5UTR --scoring avg --method fisher --hit-lo-fraction 0.25 --control ~/scratch60/drought-diff-exp/Motif-analysis/Gene-sets/Control-sequences/Random-5UTR.fasta ~/scratch60/drought-diff-exp/Motif-analysis/Gene-sets/Well-watered-modules/Well-watered-9.5UTR.fasta ~/scratch60/drought-diff-exp/Motif-analysis/Motif-databases/Merged-reduced.meme
```

The docker image wasn't installing either so I created a new conda env with and old version of MEME following [this thread](https://www.biostars.org/p/401084/#454200) on Biostars.

```bash
(base) [isg4@p02r09n20 AME]$ conda create -n meme5.0.2 meme=5.0.2 icu=58.2
```

That's working, so now to make the dSQ commands.

```bash
(/gpfs/ysm/project/edwards/isg4/conda_envs/meme5.0.2) [isg4@p02r09n20 AME]$ for f in ../Gene-sets/Drought-modules/*min8.fasta; do STEM=$(basename "${f}" .min8.fasta); REGION="${STEM##*.}"; echo ame --verbose 1 --oc ./$STEM --scoring avg --method fisher --hit-lo-fraction 0.25 --evalue-report-threshold 10.0 --control ../Gene-sets/Control-sequences/Random-$REGION.fasta $f ../Motif-databases/Merged-reduced.meme >> AME.dsq; done
(/gpfs/ysm/project/edwards/isg4/conda_envs/meme5.0.2) [isg4@p02r09n20 AME]$ for f in ../Gene-sets/Well-watered-modules/*min8.fasta; do STEM=$(basename "${f}" .min8.fasta); REGION="${STEM##*.}"; echo ame --verbose 1 --oc ./$STEM --scoring avg --method fisher --hit-lo-fraction 0.25 --evalue-report-threshold 10.0 --control ../Gene-sets/Control-sequences/Random-$REGION.fasta $f ../Motif-databases/Merged-reduced.meme >> AME.dsq; done
(/gpfs/ysm/project/edwards/isg4/conda_envs/meme5.0.2) [isg4@p02r09n20 AME]$ for f in ../Gene-sets/Intersection-modules/*.fasta; do STEM=$(basename "${f}" .min8.fasta); REGION="${STEM##*.}"; echo ame --verbose 1 --oc ./$STEM --scoring avg --method fisher --hit-lo-fraction 0.25 --evalue-report-threshold 10.0 --control ../Gene-sets/Control-sequences/Random-$REGION.fasta $f ../Motif-databases/Merged-reduced.meme >> AME.dsq; done
(/gpfs/ysm/project/edwards/isg4/conda_envs/meme5.0.2) [isg4@p02r09n20 AME]$ dsq --job-file AME.dsq --mem-per-cpu 8g -t 1:00:00 --mail-type ALL --job-name AME-dSQ
(/gpfs/ysm/project/edwards/isg4/conda_envs/meme5.0.2) [isg4@farnam1 AME]$ sbatch dsq-AME-2021-02-09.sh
(/gpfs/ysm/project/edwards/isg4/conda_envs/meme5.0.2) [isg4@farnam1 AME]$ mkdir logs
(/gpfs/ysm/project/edwards/isg4/conda_envs/meme5.0.2) [isg4@farnam1 AME]$ mv *.out logs
```

186 jobs finished but 70 failed. It turns out that I mislabeled one of the control files (the one for the `2kbupstream` was labeled `2kupstream`). I printed to job autopsy and created a new list of commands for dSQ using `dsqa`. Then I fixed the file name and reran the jobs.

```bash
(base) [isg4@farnam2 AME]$ dsqa -j 49836897 -f AME.dsq > 49836897.report.txt
(base) [isg4@farnam2 AME]$ grep "2kbupstream" AME.dsq > re-run-jobs.dsq
(base) [isg4@farnam2 AME]$ mv ../Gene-sets/Control-sequences/Random-2kupstream.fasta ../Gene-sets/Control-sequences/Random-2kbupstream.fasta
(base) [isg4@farnam2 AME]$ dsq --job-file re-run-jobs.dsq --mem-per-cpu 8g -t 1:00:00 --mail-type ALL --job-name AME-dsQ
(base) [isg4@farnam2 AME]$ sbatch dsq-re-run-jobs-2021-02-05.sh
```


### FIMO
I will use the [FIMO](http://meme-suite.org/doc/fimo.html?man_type=web) tool within the MEME suite to search for motifs in the two _Arabidopsis_ [databases](http://meme-suite.org/doc/download.html) provided with MEME. I'll do a conda install and sync my local and remote copies of the `update_results` directories, as well as a copy of the _Arabidopsis_ databases.

```bash
(base) [isg4@c15n09 ~]$ conda activate genome
(/gpfs/ysm/project/edwards/isg4/conda_envs/genome) [isg4@c15n09 ~]$ conda install -c bioconda meme
(/gpfs/ysm/project/edwards/isg4/conda_envs/genome) [isg4@c15n09 update_results]$ mkdir -p ~/scratch60/drought-diff-exp/MEME
(/gpfs/ysm/project/edwards/isg4/conda_envs/genome) [isg4@c15n09 update_results]$ cd ~/scratch60/drought-diff-exp/MEME

## LOCAL MACHINE
(phylo) ➜  Portulaca-amilis.v0-FA1.6.0 git:(master) ✗ $ rsync -av update_results isg4@farnam.hpc.yale.edu:/home/isg4/scratch60/Pamilis_funannotate/TRAIN/Portulaca-amilis.v0-FA1.6.0/
(phylo) ➜  Portulaca-amilis.v0-FA1.6.0 git:(master) ✗ $ rsync -av ~/Downloads/motif_databases/ARABD isg4@farnam.hpc.yale.edu:/home/isg4/scratch60/drought-diff-exp/MEME
```

Here are my FIMO commands. After trying a few runs I decided to use *q*-value thresholding because many motifs with low *p*-values (e.g. <0.0001) still had *q*-values often >0.3, which seemed very problematic considering the number of tests we're running. Note that to do that I had to set `--thresh 1.0` so that FIMO can sample the full spectrum of *p*-values when calculating *q*-values. I also wanted to bump the `--max-stored-scores` up because the `introns` and `upstream_promoter` datasets quickly blew through the old ceiling (100,000) using the DAP library; note that this required an increase in job memory too.

```bash
#!/bin/bash
#SBATCH --job-name=FIMO
#SBATCH --time=24:00:00
#SBATCH -c 20
#SBATCH -p pi_edwards
#SBATCH --mem=48G
#SBATCH --array=1-5
#SBATCH --mail-type=ALL
#SBATCH --mail-user=ian.gilman@yale.edu
#SBATCH --output=fimo-%A-%a.out
#SBATCH --error=fimo-%A-%a.err
#SBATCH --ntasks-per-node=1

sleep $((SLURM_ARRAY_TASK_ID*60))

FEATURES=(
five_prime_UTR
intron
three_prime_UTR
upstream_promoter
)


FEATURE=${FEATURES[$SLURM_ARRAY_TASK_ID-1]}

fimo --qv-thresh --thresh 1.0 --max-stored-scores 1000000 --parse-genomic-coord --o ./${FEATURE}-PBM ARABD/ArabidopsisPBM_20140210.meme ~/scratch60/Pamilis_funannotate/TRAIN/Portulaca-amilis.v0-FA1.6.0/update_results/Portulaca_amilis.${FEATURE}.FIMO.fasta

fimo --qv-thresh --thresh 1.0 --max-stored-scores 1000000 --parse-genomic-coord --o ./${FEATURE}-DAP ARABD/ArabidopsisDAPv1.meme ~/scratch60/Pamilis_funannotate/TRAIN/Portulaca-amilis.v0-FA1.6.0/update_results/Portulaca_amilis.${FEATURE}.FIMO.fasta
```


# Appendices

## A1: References
- Babarinde I.A., Li Y., Hutchins A.P. 2019. **Computational Methods for Mapping, Assembly and Quantification for Coding and Non-coding Transcripts.** Computational and Structural Biotechnology Journal. 17:628–637.
- Bailey T.L. (2007) Discovering Sequence Motifs. In: Bergman N.H. (eds) Comparative Genomics. Methods in Molecular Biology™, vol 395. Humana Press. https://doi.org/10.1007/978-1-59745-514-5_17
- Heyduk K., Ray J.N., Ayyampalayam S., Moledina N., Borland A., Harding S.A., Tsai C.-J., Leebens-Mack J. 2019. **Shared expression of crassulacean acid metabolism (CAM) genes pre-dates the origin of CAM in the genus Yucca.** Journal of Experimental Botany. 2:16178–13.
- Hughes ME, Hogenesch JB, Kornacker K. **JTK_CYCLE: an efficient nonparametric algorithm for detecting rhythmic components in genome-scale data sets.** J Biol Rhythms. 2010;25(5):372-380. doi:10.1177/0748730410379711
- Hughes M.E., Abruzzi K.C., Allada R., Anafi R., Arpat A.B., Asher G., Baldi P., de Bekker C., Bell-Pedersen D., Blau J., Brown S., Ceriani M.F., Chen Z., Chiu J.C., Cox J., Crowell A.M., DeBruyne J.P., Dijk D.-J., DiTacchio L., Doyle F.J., Duffield G.E., Dunlap J.C., Eckel-Mahan K., Esser K.A., FitzGerald G.A., Forger D.B., Francey L.J., Fu Y.-H., Gachon F., Gatfield D., de Goede P., Golden S.S., Green C., Harer J., Harmer S., Haspel J., Hastings M.H., Herzel H., Herzog E.D., Hoffmann C., Hong C., Hughey J.J., Hurley J.M., la Iglesia de H.O., Johnson C., Kay S.A., Koike N., Kornacker K., Kramer A., Lamia K., Leise T., Lewis S.A., Li J., Li X., Liu A.C., Loros J.J., Martino T.A., Menet J.S., Merrow M., Millar A.J., Mockler T., Naef F., Nagoshi E., Nitabach M.N., Olmedo M., Nusinow D.A., Ptáček L.J., Rand D., Reddy A.B., Robles M.S., Roenneberg T., Rosbash M., Ruben M.D., Rund S.S.C., Sancar A., Sassone-Corsi P., Sehgal A., Sherrill-Mix S., Skene D.J., Storch K.-F., Takahashi J.S., Ueda H.R., Wang H., Weitz C., Westermark P.O., Wijnen H., Xu Y., Wu G., Yoo S.-H., Young M., Zhang E.E., Zielinski T., Hogenesch J.B. 2017. **Guidelines for Genome-Scale Analysis of Biological Rhythms**. J. Biol. Rhythms. 32:380–393.
- Kopylova E., Noé L. and Touzet H., "SortMeRNA: Fast and accurate filtering of ribosomal RNAs in metatranscriptomic data", Bioinformatics (2012), doi: 10.1093/bioinformatics/bts611.
- Nueda M.J., Tarazona S., Conesa A. 2014. **Next maSigPro: updating maSigPro bioconductor package for RNA-seq time series.** Bioinformatics. 30:2598–2602.
- Pimentel H., Bray N.L., Puente S., Melsted P., Pachter L. 2017. **Differential analysis of RNA-seq incorporating quantification uncertainty.** Nature Methods. 14:687–690.
- Wilhelmsson P.K.I., Chandler J.O., Fernandez-Pozo N., Graeber K., Ullrich K.K., Arshad W., Khan S., Hofberger J.A., Buchta K., Edger P.P., Pires J.C., Schranz M.E., Leubner-Metzger G., Rensing S.A. 2019. **Usability of reference-free transcriptome assemblies for detection of differential expression: a case study on Aethionema arabicum dimorphic seeds.** :1–19.
- Gang Wu, Ron C. Anafi, Michael E. Hughes, Karl Kornacker, John B. Hogenesch, **MetaCycle: an integrated R package to evaluate periodicity in large scale data**. Bioinformatics. Volume 32. Issue 21. 1 November 2016. Pages 3351–3353, https://doi.org/10.1093/bioinformatics/btw405