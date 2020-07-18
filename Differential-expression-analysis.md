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
The _P. amilis_ assembly took place during the annotation of the _P. amilis_ genome (see funannotate `train` section), but ultimately the _P. amilis_ reads will be mapped to the genome, and the transcriptome is primarily being used for annotation purposes. For _P. oleracea_, I\'ll assemble a _de novo_ transcriptome using `trinity`. I\'ll begin by creating concatenate read files of all of the _P. oleracea_ samples. This is probably overkill and we could probably just skim ~10M reads off the top of each file (instead of all ~20-25M), but greater read counts translates into greater k-mer counts, and in turn to an increased ability to call rare isoforms.

```bash
(super_funannotate) [isg4@c18n02 drought-diff-exp]$ mkdir  -p de-novo-assemby/P-oleracea-F
(super_funannotate) [isg4@c18n02 drought-diff-exp]$ cd quality_control/PRINSEQ/
(super_funannotate) [isg4@c18n02 PRINSEQ]$ cat ./*oleracea*/*G_1.fastq > P-oleracea-F-concat.G_1.fastq
(super_funannotate) [isg4@c18n02 PRINSEQ]$ tar -czvf P-oleracea-F-concat.G_1.fastq.gz P-oleracea-F-concat.G_1.fastq --remove-files
(super_funannotate) [isg4@c18n02 PRINSEQ]$ cat ./*oleracea*/*G_2.fastq > P-oleracea-F-concat.G_2.fastq
(super_funannotate) [isg4@c18n02 PRINSEQ]$ tar -czvf P-oleracea-F-concat.G_2.fastq.gz P-oleracea-F-concat.G_2.fastq --remove-files
```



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

## 3.2 Kallisto
I'll also try using Kallisto, an alignment-free program, already part of our `conda` environment.

```bash
(super_funannotate) [isg4@c15n07 drought-diff-exp]$ mkdir -p Kallisto/Portulaca-amilis
(super_funannotate) [isg4@c15n07 drought-diff-exp]$ cd Kallisto/Portulaca-amilis
(super_funannotate) [isg4@c15n07 Portulaca-amilis]$ kallisto index -i ./P-amilis-update-mRNA.index ~/scratch60/Pamilis_funannotate/TRAIN/Portulaca-amilis.v0-FA1.6.0/update_results/Portulaca_amilis.mrna-transcripts.fa > P-amilis-update-mRNA.index.log 2>&1
```

# 4. DGE analyses
# 4.1 sleuth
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

# 5. Co-expression networks
## 5.1 WGCNA

# 6. Orthology assignment
## 6.1 Building gene trees
For the genes that we're most interested in I want to do some in-depth orthology analyses so that we're sure which copies are being used when and where. To do this I'll use the set of genes that Ferrari et al. (2020) focused on, the associated transcripts and CDS Jose used during that work, and CDS from Phytyozome. I downloaded the CDS and annotation information from [Phytozome 13](https://genome.jgi.doe.gov/portal/pages/dynamicOrganismDownload.jsf?organism=Phytozome) for phylogenetically dispersed taxa (for anchoring relationships) and included taxa of interested (for example, CAM taxa and Portullugo members).

- **Early diverging**
  - _Amborella trichopoda_
- **Eudicots**
  - **Ranunculales**
    - _Aquilegia coerulea_
  - **Pentapetalae**
    - **Saxifragales**
      - _Kalanchoe fedschenkoi_ (CAM)
      - _Kalanchoe laxiflora_ (CAM)
      - _Sedum alba_ (facultative CAM)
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
    - [_Phaelenopsis equestris_](https://ftp.ncbi.nlm.nih.gov/genomes/refseq/plant/Phalaenopsis_equestris/latest_assembly_versions/GCF_001263595.1_ASM126359v1/)
  - **Poales**
    - **Poaceae**
      - _Brachypodium distachyon_
      - _Oryza sativa_
      - _Sorghum bicolor_
      - _Zea mays_

I spent a little time building a bash script that runs BLAST, extracts sequences, aligned them with MAFFT, and finally creates gene trees with iqtree. I ran this with Jose's CDS to pull out the _P. amilis_ CDS for each gene, but now I need to extract CDS from the Phytozome sequences.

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

Quick test using _ppc_.

```bash
(base) [isg4@farnam1 Phytozome]$ mkdir ppc1
(base) [isg4@farnam1 Phytozome]$ conda activate phylo
(/gpfs/ysm/project/edwards/isg4/conda_envs/phylo) [isg4@farnam1 Phytozome]$ python ~/scratch60/drought-diff-exp/InDepth-Annotation-Pipeline/Scripts/homology-finder.py --db_targets ../ppc1/ppc1.unaligned.fasta --query ./PhytozomeV13/all_phytozome13_cds.fasta --db_name ppc1 --output_dir ./ppc1/
```

Since I'm having trouble with the final annotation step of funannotate, I'll pull all of the annotations and work with that as some sort of dictionary so that I get at least a preliminary sense of what the dynamics are. The file is `Portulaca-amilis.v0-FA1.6.0/annotate_misc/all.annotations.txt` and it looks like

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


# 7. Rhythmic expression analysis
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

Didn't have great results using the DTW fetures of `tslearn`. For the few time points we collected it doesn't appear that time warping is a good idea.

```bash
(python3) ➜  ~ $ conda install tslearn
```

# 8. _cis_-element finding
Now that we've identified different expression profiles we can look back to the genome to see if there are any _cis_-regulatory elements upstream or in intronic regions that may be related to the expression profile recovered. I'll begin by creating a Python scripts that takes a set of genome scaffolds and an associated `gff` file and extracts the possible regulatory regions. For simplicity, I'll consider only 2000bp upstream, intronic regions, 5' UTRs, and 3'UTRs. After generating these sequence files I'll use the [MEME suite](http://meme-suite.org/index.html) to detect elements.

## 8.1 Regultory element extraction
In the Jupyter notebook `Regulatory-element-extractor` I used `gffutils` to parse `gff` and `tbl` files of genomic features and extract hypothetical regulatory elements from the genomic scaffolds. These include

- 26969 5'UTRs
- 208192 introns
- 25336 3'UTRs
- 57188 2kb upstream windows

which have all been created in the working directory `GitHub_repos/finalproject/scratch/Pamilis_funannotate/TRAIN/Portulaca-amilis.v0-FA1.6.0/update_results`.

## 8.2 Motif identification
I will use the [FIMO](http://meme-suite.org/doc/fimo.html?man_type=web) tool within the MEME suite to search for motifs in the two _Arabidopsis_ [databases](http://meme-suite.org/doc/download.html) provided with MEME. There is a version of MEME (4.11) on the cluster, but there have been major speed improvements in MEME v5, so I'll do a conda install and sync my local and remote copies of the `update_results` directories, as well as a copy of the _Arabidopsis_ databases.

```bash
(base) [isg4@c15n09 ~]$ conda activate genome
(/gpfs/ysm/project/edwards/isg4/conda_envs/genome) [isg4@c15n09 ~]$ conda install -c bioconda meme
(/gpfs/ysm/project/edwards/isg4/conda_envs/genome) [isg4@c15n09 update_results]$ mkdir -p ~/scratch60/drought-diff-exp/MEME
(/gpfs/ysm/project/edwards/isg4/conda_envs/genome) [isg4@c15n09 update_results]$ cd ~/scratch60/drought-diff-exp/MEME

## LOCAL MACHINE
(phylo) ➜  Portulaca-amilis.v0-FA1.6.0 git:(master) ✗ $ rsync -av update_results isg4@farnam.hpc.yale.edu:/home/isg4/scratch60/Pamilis_funannotate/TRAIN/Portulaca-amilis.v0-FA1.6.0/
(phylo) ➜  Portulaca-amilis.v0-FA1.6.0 git:(master) ✗ $ rsync -av ~/Downloads/motif_databases/ARABD isg4@farnam.hpc.yale.edu:/home/isg4/scratch60/drought-diff-exp/MEME

```


# References
- Babarinde I.A., Li Y., Hutchins A.P. 2019. **Computational Methods for Mapping, Assembly and Quantification for Coding and Non-coding Transcripts.** Computational and Structural Biotechnology Journal. 17:628–637.
- Heyduk K., Ray J.N., Ayyampalayam S., Moledina N., Borland A., Harding S.A., Tsai C.-J., Leebens-Mack J. 2019. **Shared expression of crassulacean acid metabolism (CAM) genes pre-dates the origin of CAM in the genus Yucca.** Journal of Experimental Botany. 2:16178–13.
- Hughes ME, Hogenesch JB, Kornacker K. **JTK_CYCLE: an efficient nonparametric algorithm for detecting rhythmic components in genome-scale data sets.** J Biol Rhythms. 2010;25(5):372-380. doi:10.1177/0748730410379711
- Hughes M.E., Abruzzi K.C., Allada R., Anafi R., Arpat A.B., Asher G., Baldi P., de Bekker C., Bell-Pedersen D., Blau J., Brown S., Ceriani M.F., Chen Z., Chiu J.C., Cox J., Crowell A.M., DeBruyne J.P., Dijk D.-J., DiTacchio L., Doyle F.J., Duffield G.E., Dunlap J.C., Eckel-Mahan K., Esser K.A., FitzGerald G.A., Forger D.B., Francey L.J., Fu Y.-H., Gachon F., Gatfield D., de Goede P., Golden S.S., Green C., Harer J., Harmer S., Haspel J., Hastings M.H., Herzel H., Herzog E.D., Hoffmann C., Hong C., Hughey J.J., Hurley J.M., la Iglesia de H.O., Johnson C., Kay S.A., Koike N., Kornacker K., Kramer A., Lamia K., Leise T., Lewis S.A., Li J., Li X., Liu A.C., Loros J.J., Martino T.A., Menet J.S., Merrow M., Millar A.J., Mockler T., Naef F., Nagoshi E., Nitabach M.N., Olmedo M., Nusinow D.A., Ptáček L.J., Rand D., Reddy A.B., Robles M.S., Roenneberg T., Rosbash M., Ruben M.D., Rund S.S.C., Sancar A., Sassone-Corsi P., Sehgal A., Sherrill-Mix S., Skene D.J., Storch K.-F., Takahashi J.S., Ueda H.R., Wang H., Weitz C., Westermark P.O., Wijnen H., Xu Y., Wu G., Yoo S.-H., Young M., Zhang E.E., Zielinski T., Hogenesch J.B. 2017. **Guidelines for Genome-Scale Analysis of Biological Rhythms**. J. Biol. Rhythms. 32:380–393.
- Nueda M.J., Tarazona S., Conesa A. 2014. **Next maSigPro: updating maSigPro bioconductor package for RNA-seq time series.** Bioinformatics. 30:2598–2602.
- Pimentel H., Bray N.L., Puente S., Melsted P., Pachter L. 2017. **Differential analysis of RNA-seq incorporating quantification uncertainty.** Nature Methods. 14:687–690.
- Wilhelmsson P.K.I., Chandler J.O., Fernandez-Pozo N., Graeber K., Ullrich K.K., Arshad W., Khan S., Hofberger J.A., Buchta K., Edger P.P., Pires J.C., Schranz M.E., Leubner-Metzger G., Rensing S.A. 2019. **Usability of reference-free transcriptome assemblies for detection of differential expression: a case study on Aethionema arabicum dimorphic seeds.** :1–19.
- Gang Wu, Ron C. Anafi, Michael E. Hughes, Karl Kornacker, John B. Hogenesch, **MetaCycle: an integrated R package to evaluate periodicity in large scale data**. Bioinformatics. Volume 32. Issue 21. 1 November 2016. Pages 3351–3353, https://doi.org/10.1093/bioinformatics/btw405