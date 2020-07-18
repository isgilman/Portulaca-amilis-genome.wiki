## 0. Installation
Zack has had some success with [funnannotate](https://funannotate.readthedocs.io/en/latest/index.html), and it seems like it could be a more user-friendly annotation pipeline than `MAKER`. I'm going to try setting it up and annotating our genome. I'll be able to compare annotations between it and `MAKER` to see if there are any quantitative differences in terms of annotation quality as well as gauge the ease of use. I'll be following the [installation procedures](https://github.com/dunnlab/genome_annotation/blob/master/funannotate_install.txt) outlined by Zack and Ben (note that these instructions may be private, sorry).

**Update:** I was having some weird issues trying to install `threads`, below, and [here](https://superuser.com/questions/1431425/cpanm-no-c-compiler-found-to-build-module) for more information.

```bash
(funannotate) [isg4@c20n07 ~]$ cpanm threads threads::shared
```

So, thankfully, Ben Evans was able to get a working installation of `funannotate`, called `super_funannotate` on my cluster account. Unfortunately, this means I can't go over the details of _how_ he got it working (**the funannotate developers have since created a [`conda` package](https://anaconda.org/bioconda/funannotate) that is easily accessible**). For now, I'll go ahead with `conda activate super_funannotate`. There are a few loose ends that I had to clean up along the way, but all of the major parts are in working order. To test to see if all of the components of `funannotate` are installed and working, try `funannotate check --show-versions`. When I did this I had and error stating that `gmes_petap.pl` couldn't be found. This is because the GeneMark suite of `perl` modules has a hardcoded shebang that calls `/usr/bin/perl`. All of the `perl` modules can be changed by using the `change_path_in_perl_scripts.pl` script.

```bash
(super_funannotate) [isg4@c14n10 ~]$ cd super_funannotate/funannotate_deps/gmes_petap
(super_funannotate) [isg4@c14n10 gmes_petap]$ perl change_path_in_perl_scripts.pl "super_funannotate/bin/perl"
```

## 1. Downloading the data (again)
I'm going to try a few new things here, like reducing heterozygosity, and I also want to fix the names of the scaffolds to be more human-readable. So I'll pull all of the data from Dovetail Genomics again. Note that the base working directory for the rest of this section will be `~/scratch60/Pamilis_funannotate`, unless otherwise noted.

```bash
(super_funannotate) [isg4@c15n09 scratch60]$ mkdir Pamilis_funannotate
(super_funannotate) [isg4@c15n09 scratch60]$ cd Pamilis_funannotate/
(super_funannotate) [isg4@c15n09 Pamilis_funannotate]$ mkdir data
```

After adding all the files, here is what `data` contains.

```bash
(super_funannotate) [isg4@farnam1 data]$ ls -lah
  36G Apr 30  2018 DTG-SG-110_R1_001.fastq.gz
  39G Apr 30  2018 DTG-SG-110_R2_001.fastq.gz
  32G May  2  2018 DTG-SG-112-NS_S1_R1_001.fastq.gz
  33G May  2  2018 DTG-SG-112-NS_S1_R2_001.fastq.gz
  30G Apr 22 14:21 lib_001.sorted.md.bam
  53G Apr 22 14:26 lib_002.sorted.md.bam
 1.3K Apr 22 10:43 manifest.txt
  181 Apr 22 10:43 md5sums.txt
 390M Apr 22 10:43 Pamilis_denovo.fasta
 1.7K Apr 22 10:43 Pamilis_denovo.input_breaks.txt
 1.4M Apr 22 10:43 Pamilis_denovo.table.txt
 390M Apr 22 10:43 Pamilis_Final_HiRise.fasta
 2.4K Apr 22 10:43 Pamilis_Final_HiRise.input_breaks.txt
 321K Apr 22 10:43 Pamilis_Final_HiRise.table.txt
```

Dovetail includes this description of some files in `manifest.txt`.

**The data**

_Portulaca_ Manifest | November 26, 2018

- `Pamilis_Final_HiRise.fasta.gz`
  - FASTA file containing the final Hirise scaffolds.
- `Pamilis_Final_HiRise.input_breaks.txt`
  - Tab-delimited table describing positions of breaks made in the input assembly scaffolds. Follows the same format as the table file described below.
- `Pamilis_Final_HiRise.report.pdf`
  - Hirise scaffolding report, contains Dovetail library insert distribution(s), and contiguity plots and statistics for the input and output assemblies.
- `Pamilis_Final_HiRise.table.txt`
  - Tab-delimited table describing positions of input assembly scaffolds in the Hirise scaffolds. The table has the following format:
      1. HiRise scaffold name
      2. Input sequence name
      3. Starting base (zero-based) of the input sequence
      4. Ending base of the input sequence
      5. Strand (- or +) of the input sequence in the scaffold, where '-' in the strand column indicates that the sequence is reverse complemented relative to the input assembly
      6. Starting base (zero-based) in the HiRise scaffold
      7. Ending base in the HiRise scaffold

Note that I changed the original file names to make them more discernible for what they contain with `rename "portulaca_26Nov2018_oK3Ko" "Pamilis_Final_HiRise" *`. Dovetail did not explain the following files in `manifest.txt`, but I think I figured them out:

- `lib_001.sorted.md.bam`
  - Sorted `bam` file of the original reads
- `lib_002.sorted.md.bam`
  - Sorted `bam` file of the HiRise reads
- `md5sums.txt`
  - Hash table for `lib_001.sorted.md.bam`, `lib_002.sorted.md.bam`, and `Pamilis_Final_HiRise.fasta.gz`


### \*_Update 10 February 2020_
Since the original annotation using the 1KP transcriptomes, I have generated dozens of new _P. amilis_  transcriptomes for a differential expression experiment and had time to adjust a number of the `funannoate` parameters to see their effects on the final annotation. I'm going to do a final annotation using the new transcriptomes that encompass a suite of physiologically states that should provide evidence for many more genome models, and, furthermore, are from _P. amilis_ lines directly from the individual who's genome we had sequences. Note that there will be overlap between this part of the wiki and the [differential expression analysis]().

**Experiment** | _P. amilis_ transcriptomes from a differential expression experiment that induced facultative CAM photosynthesis. These plants were grown in a growth chamber with 14 hour days and a maximum PAR of ~385 (mol)(m^-2)(s^-1). Temperature and lighting were as follows:

- 00:00 lights off, 22.0°
- 06:00 lights on, 25°C
- 20:00 lights off, 22.0°

Plants were allowed to grow for 4-6 weeks until they had begun to flower, fruit, and had developed sufficient branching and leaves for repeated sampling. At which point RNA was sampled from six replicates at the following time points:

- 10:00, a few hours into the light period plants are rapidly photosynthesizing; CAM plants are decarboxylating over-night malate stores
- 16:00, in the late afternoon photosynthetic rates tend to slow, especially in CAM plants that have used much of their stored malate
- 22:00, a few hours into the dark period photosynthesis has halted and CAM plants ramp up malate production
- 04:00, malate production is showing in CAM plants

Water was then withheld for ~10 days and induction of CAM was monitored in a sample of designated indicator plants that were subject to repeated tests of nocturnal acid accumulation. After significant changes in nocturnal acid accumulation were found in the indicator samples, all test plants were considered to be exhibiting CAM, and again sampled at the above time points. This resulted in 4 time points x 6 replicates x 2 conditions (well-water vs. drought) = 48 samples. We also included two populations of _P. oleracea_ in this experiment, but those data won't be considered here.

**Data** |  Library preparation and sequencing was done at the [Yale Center for Genome Analysis (YCGA)](https://medicine.yale.edu/keck/ycga/). Our libraries were done with poly-A tailing and sequenced on an Illumina HiSeq (100bp PE) in pools such that each sample received ~25M reads.

For annotation purposes, we're only concerned with capturing _diversity_ of transcripts to provide evidence to gene models. To this end, I'll concatenate all of the `.fastq` files that made it through filter with [PRINSEQ]() and use those for annotation.

I was hitting some walls in Trinity related to how read headers were formatted, which was solved by using the reformatting [suggested by Brian Haas](https://github.com/trinityrnaseq/trinityrnaseq/issues/481#issuecomment-500486118) and [implemented by izabelcavassim](https://github.com/trinityrnaseq/trinityrnaseq/issues/481#issuecomment-500547978). I used her solution to reformat each set of reads, and also to concatenate those reformatted reads into a single file for annotation purposes. This problem is supposed to be addressed in newer versions of Trinity, but I was still having trouble somewhere between an updated version of funannotate (I tried v1.7.4) and the version of Trinity is used (v.2.8.5), so I remained on funannotate v1.6.0, which uses Trinity v2.5.1.

```bash
(super_funannotate) [isg4@c23n08 training]$ cd ~/scratch60/drought-diff-exp/quality_control/PRINSEQ/
```

Then, within a batch file I ran
```bash
for f in *amilis*/*.G_1.fastq
do
        STEM=$(basename "${f}" .fastq)
        DIR=$(basename "${STEM}" .G_1)
        echo $STEM
        echo $DIR
        cat $f | sed '/^@/ s/ .*//' > ./${DIR}/${STEM}.RFT.fastq.tmp
        awk '{ if (NR%4==1) { print $1""$2"/1" } else { print } }' ./${DIR}/${STEM}.RFT.fastq.tmp > ./${DIR}/${STEM}.RFT.fastq
        rm ./${DIR}/${STEM}.RFT.fastq.tmp
        cat ./${DIR}/${STEM}.RFT.fastq >> P-amilis-concat.RFT.G_1.fastq
done

for f in *amilis*/*.G_2.fastq
do
       	STEM=$(basename "${f}" .fastq)
	DIR=$(basename "${STEM}" .G_2)
        echo $STEM
        echo $DIR
        cat $f | sed '/^@/ s/ .*//' > ./${DIR}/${STEM}.RFT.fastq.tmp
        awk '{ if (NR%4==1) { print $1""$2"/2" } else { print } }' ./${DIR}/${STEM}.RFT.fastq.tmp > ./${DIR}/${STEM}.RFT.fastq
	rm ./${DIR}/${STEM}.RFT.fastq.tmp
	cat ./${DIR}/${STEM}.RFT.fastq >> P-amilis-concat.RFT.G_2.fastq
done
```


## 2. Reducing low quality and redundant information
I've taken excerpts from the authors of [`funannotate`](https://funannotate.readthedocs.io/en/latest/prepare.html#prepare), [`referee`](https://gwct.github.io/referee/index.html), and [`purge_haplotigs`](https://bitbucket.org/mroachawri/purge_haplotigs) that describe some of the problems faced when taking an assembly in the form of contigs and preparing it for haploid genome annotation.

**Problems**
- `funannotate`: When working with haploid assemblies, sometimes you want to remove some repetitive contigs that are contained in other scaffolds of the assembly. If the repeats are indeed unique, then we want to keep them in the assembly.
- `referee`: Modern genome sequencing technologies provide a succinct measure of quality at each position in every read, however all of this information is lost in the assembly process.
- `purge_haplotigs`: Some parts of a genome may have a very high degree of heterozygosity. This causes contigs for both haplotypes of that part of the genome to be assembled as separate primary contigs, rather than as a contig and an associated haplotig. This can be an issue for downstream analysis whether you're working on the haploid or phased-diploid assembly.

**Solutions**
- `funannotate`: Use a “leave one out” method (minimap2 or mummer (nucmer)), where the the shortest contigs/scaffolds are aligned to the rest of the assembly to determine if it is repetitive.
- `referee`: Calculate the likelihoods of base calls from a pileup file to score and correct sites in the assembly.
- `purge_haplotigs`: Identify pairs of contigs that are syntenic and move one of them to the haplotig 'pool'.

I'm not sure how Dovetail did this during the assembly process, but the previous run-through of `MAKER` produced sensible results, so I'm not overly concerned with the downstream influence heterozygosity, especially since _P. amilis_ is highly [cleistogamous](https://en.wikipedia.org/wiki/Cleistogamy). Regardless, it would be ideal to understand the degree of heterozygosity, correct base calls, and separate haplotigs.

### 2.1 Method 1: Using `funannotate`
In my `data` directory I ran the follow batch file.

```bash
#!/bin/bash
#SBATCH --job-name=funannotate_clean
#SBATCH --time=120:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=12
#SBATCH --ntasks=1
#SBATCH --partition=general
#SBATCH --mem=60G
#SBATCH --mail-type=ALL
#SBATCH --mail-user=ian.gilman@yale.edu
#SBATCH --output=funannotate_clean-%j.out
#SBATCH --error=funannotate_clean-%j.err

funannotate clean --input Pamilis_Final_HiRise.fasta --out Pamilis_Final_HiRise.clean.fasta
```

Next I used the sort and rename function of `funannotate` to rename scaffolds that have names that make `Augustus` unhappy and sorted scaffolds by size. Then, to keep track of which files were generated by which steps, I put all of the `clean`-related files into a directory called `CLEAN`
```bash
(super_funannotate) [isg4@c20n01 data]$ funannotate sort -b scaffold -i Pamilis_Final_HiRise.clean.fasta -o Pamilis_Final_HiRise.clean.sorted.fasta
(super_funannotate) [isg4@c20n01 Pamilis_funannotate]$ mkdir -p ../CLEAN
(super_funannotate) [isg4@c20n01 Pamilis_funannotate]$ mv data/*clean* ../CLEAN
```

### 2.2 Method 2: Using `referee`
First I'll clone `referee` to my applications, grab `bwa` from Anaconda, and then move to a new directory. Note that we already have a `.fai` file (Step 1 of Referee walkthrough) from the above `funannotate clean` step.

```bash
(super_funannotate) [isg4@c14n11 Pamilis_funannotate]$ cd ~/project/apps/
(super_funannotate) [isg4@c14n11 apps]$ git clone https://github.com/gwct/referee.git
(super_funannotate) [isg4@c14n11 apps]$ conda install -c bioconda bwa
(super_funannotate) [isg4@c14n11 apps]$ cd ~/scratch60/Pamilis_funannotate
(super_funannotate) [isg4@c14n11 Pamilis_funannotate]$ mkdir Referee
```

To keep analyses using the same set of scaffold names, I'm going to use the cleaned and sorted genome scaffolds (`Pamilis_Final_HiRise.clean.sorted.fasta`) for `referee`.

```bash
(super_funannotate) [isg4@c20n01 Pamilis_funannotate]$ cp CLEAN/Pamilis_Final_HiRise.clean.sorted.fasta Referee/
(super_funannotate) [isg4@c14n11 Pamilis_funannotate]$ cd Referee
```

Then I did the indexing and mapping in a batch file because it's relatively time consuming.

```bash
#!/bin/bash
#SBATCH --job-name=bwa_mem
#SBATCH --time=120:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=20
#SBATCH --ntasks=1
#SBATCH --partition=general
#SBATCH --mem=120G
#SBATCH --mail-type=ALL
#SBATCH --mail-user=ian.gilman@yale.edu
#SBATCH --output=bwa_mem-%j.out
#SBATCH --error=bwa_mem-%j.err

bwa index Pamilis_Final_HiRise.clean.sorted.fasta
bwa mem Pamilis_Final_HiRise.clean.sorted.fasta ../data/DTG-SG-112-NS_S1_R1_001.fastq ../data/DTG-SG-112-NS_S1_R2_001.fastq > Pamilis_Final_HiRise.clean.sorted-reads-mapped.sam
```

The resulting `.sam` file was over 300Gb! Now to prepare the `.bam` file. Checking out the contents of the `.sam`

```bash
(super_funannotate) [isg4@c13n11 Referee]$ head Pamilis_Final_HiRise.clean.sorted-reads-mapped.sam
@SQ	SN:scaffold_1	LN:53436919
@SQ	SN:scaffold_2	LN:45464428
@SQ	SN:scaffold_3	LN:45200182
@SQ	SN:scaffold_4	LN:44979772
@SQ	SN:scaffold_5	LN:42597560
@SQ	SN:scaffold_6	LN:42146318
@SQ	SN:scaffold_7	LN:41375687
@SQ	SN:scaffold_8	LN:41005119
@SQ	SN:scaffold_9	LN:39183218
@SQ	SN:scaffold_10	LN:560248
```

it looks like it's properly formatted (first line doesn't start with `@HQ`), so I'll go ahead with the conversion, sorting, and creation of the `pileup` file.

```bash
(super_funannotate) [isg4@c13n11 Referee]$ samtools view -b Pamilis_Final_HiRise.clean.sorted-reads-mapped.sam > Pamilis_Final_HiRise.clean.reads-mapped.bam
(super_funannotate) [isg4@c19n05 Referee]$ samtools sort Pamilis_Final_HiRise.clean.reads-mapped.bam -o Pamilis_Final_HiRise.clean.sorted-reads-mapped.bam
(super_funannotate) [isg4@c19n05 Referee]$ samtools mpileup -d 999999999 -f Pamilis_Final_HiRise.clean.sorted.fasta -Q 0 -s -B -o Pamilis_Final_HiRise.clean.sorted-reads-mapped.pileup Pamilis_Final_HiRise.clean.sorted-reads-mapped.bam
```

The above commands ended up taking longer than I anticipated to run so I each as a batch file. Finally, I'll run the last step of `Referee` that calculates the reference quality scores.

```bash
#!/bin/bash
#SBATCH --job-name=referee
#SBATCH --time=120:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=20
#SBATCH --ntasks=1
#SBATCH --partition=general
#SBATCH --mem=48G
#SBATCH --mail-type=ALL
#SBATCH --mail-user=ian.gilman@yale.edu
#SBATCH --output=referee-%j.out
#SBATCH --error=referee-%j.err

~/project/apps/referee/referee.py -gl Pamilis_Final_HiRise.clean.sorted-reads-mapped.pileup -ref Pamilis_Final_HiRise.clean.sorted.fasta --pileup --fastq --correct --raw -p 20 -o Pamilis.referee
```

### 2.3 Method 3: Using `purge_haplotigs`
Following the `purge_haplotigs` walkthrough, I'll create a new `conda` environment so that I don't interfere with the `funannotate` environment.

```bash
(super_funannotate) [isg4@c20n01 data]$ conda activate base
(base) [isg4@c20n01 data]$ conda create -n purge_haplotigs
(base) [isg4@c20n01 data]$ conda activate purge_haplotigs
(purge_haplotigs) [isg4@c20n01 data]$ conda config --add channels defaults
(purge_haplotigs) [isg4@c20n01 data]$ conda config --add channels bioconda
(purge_haplotigs) [isg4@c20n01 data]$ conda config --add channels conda-forge
(purge_haplotigs) [isg4@c20n01 data]$ conda install purge_haplotigs
(purge_haplotigs) [isg4@c20n01 data]$ mkdir ../Purge_Haplotigs
(purge_haplotigs) [isg4@c20n01 data]$ cd ../Purge_Haplotigs
```

The first step of `purge_haplotigs` is to generate a coverage histogram, similar to the pileup stage of `Referee`.

```bash
#!/bin/bash
#SBATCH --job-name=readhist
#SBATCH --time=120:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=20
#SBATCH --ntasks=1
#SBATCH --partition=general
#SBATCH --mem=36G
#SBATCH --mail-type=ALL
#SBATCH --mail-user=ian.gilman@yale.edu
#SBATCH --output=readhist-%j.out
#SBATCH --error=reahist-%j.err

purge_haplotigs readhist -b ../Referee/Pamilis_Final_HiRise.clean.sorted-reads-mapped.bam -g ../CLEAN/Pamilis_Final_HiRise.clean.sorted.fasta -t 20
```

Taking a look at the coverage plot below it does not appear that we have a bimodal distribution, as expected when assembling reads from a diploid organism into a haploid genome.

<img src="https://github.com/isgilman/finalproject/blob/master/Figures/Pamilis_Final_HiRise.clean.sorted-reads-mapped.bam.histogram.png" align="middle" width="500"/>

I'm not sure why this is the case. Even if Dovetail did take measures to assemble a haploid genome, the only way diploid reads would not form two piles due to heterozygous sites would be if they then removed all of the reads from one set of haplotigs. Because we do not see a bimodal distribution of reads I will not continue with `purge_haplotigs`.

## 3. Repeat analysis
Ben had installed `RepeatModeler`, `RepeatMasker`, and dependencies with Dfam 2.0, so first I updated the database to 3.0 within the directory `RepeatMasker/Libraries`. Check the [release notes](http://www.dfam.org/releases/Dfam_3.0/relnotes.txt) for changes from 2.0 to 3.0.

```bash
(super_funannotate) [isg4@c20n01 Libraries]$ curl -O http://www.dfam.org/releases/Dfam_3.0/families/Dfam.hmm.gz
(super_funannotate) [isg4@c20n01 Libraries]$ curl -O http://www.dfam.org/releases/Dfam_3.0/families/Dfam.embl.gz
(super_funannotate) [isg4@c20n01 Libraries]$ gunzip Dfam.hmm.gz
(super_funannotate) [isg4@c20n01 Libraries]$ gunzip Dfam.embl.gz
```

Back in my `funannotate` directory, I made a `MASK` working directory for repeat-related steps.

```bash
(super_funannotate) [isg4@c20n01 Pamilis_funannotate]$ mkdir MASK
(super_funannotate) [isg4@c20n01 Pamilis_funannotate]$ cd MASK
```

### 3.1 Repeat modeling
First, we need to build the database for a custom `repeatmodeler` run.

```bash
(super_funannotate) [isg4@c20n01 MASK]$ BuildDatabase -name Portulaca_amilis -engine ncbi ../CLEAN/Pamilis_Final_HiRise.clean.sorted.fasta
>>> Building database Portulaca_amilis:
>>>  Adding ../CLEAN/Pamilis_Final_HiRise.clean.sorted.fasta to database
>>> Number of sequences (bp) added to database: 4053 ( 403885173 bp )
```

This produced the expected output files 
- `<prefix>.nhr`
- `<prefix>.nnd`
- `<prefix>.nog`
- `<prefix>.translation`
- `<prefix>.nin`
-  `<prefix>.nni`
-  `<prefix>.nsq`
- something that looks like `RM_18698.WedMay80847052019`

 There is no update to `RepeatModeler` (still v1.0.11) but the new `RepeatMasker` (v4.0.9-p2) release contains the new databases so I think I'll try to reinstall a local verion outside of the funannotate pipeline because it worked that way before. Below I'll rename the old `RepeatMasker` directories to reflect their versions, download the the new `RepeatMasker`, and add the RepBase libraries. At the end I reconfigure `RepeatModeler` and update the path the `RepeatMasker`.

```bash
(base) [isg4@c13n11 ~]$ cd project/apps
(base) [isg4@c13n11 apps]$ mv RepeatMasker/ RepeatMasker4.0.9
(base) [isg4@c13n11 apps]$ curl -O http://www.repeatmasker.org/RepeatMasker-open-4-0-9-p2.tar.gz
(base) [isg4@c13n11 apps]$ gunzip RepeatMasker-open-4-0-9-p2.tar.gz
(base) [isg4@c13n11 apps]$ tar xvf RepeatMasker-open-4-0-9-p2.tar
(base) [isg4@c13n11 apps]$ mv RepeatMasker RepeatMasker4.0.9-p2
(base) [isg4@c13n11 apps]$ cd RepeatMasker4.0.9-p2/
(base) [isg4@c13n11 RepeatMasker4.0.9-p2]$ curl -O https://www.girinst.org/server/RepBase/protected/repeatmaskerlibraries/RepBaseRepeatMaskerEdition-20181026.tar.gz
(base) [isg4@c13n11 RepeatMasker4.0.9-p2]$ gunzip RepBaseRepeatMaskerEdition-20181026.tar.gz
(base) [isg4@c13n11 RepeatMasker4.0.9-p2]$ tar xvf RepBaseRepeatMaskerEdition-20181026.tar
(base) [isg4@c13n11 RepeatMasker4.0.9-p2]$ conda activate super_funannotate
(super_funannotate) [isg4@c13n11 RepeatMasker4.0.9-p2]$ perl ./configure
(super_funannotate) [isg4@c13n11 RepeatMasker4.0.9-p2]$ cd ../RepeatModeler
(super_funannotate) [isg4@c13n11 RepeatMasker4.0.9-p2]$ perl ./configure
```

Then I built the database,

```bash
(super_funannotate) [isg4@c13n11 RepeatMasker4.0.9-p2]$ cd ~/scratch60/Pamilis_funannotate/MASK/
(super_funannotate) [isg4@c13n11 MASK]$ /home/isg4/project/apps/RepeatModeler/BuildDatabase -name Portulaca_amilis -engine ncbi ../CLEAN/Pamilis_Final_HiRise.clean.sorted.fasta
Building database Portulaca_amilis:
  Reading ../CLEAN/Pamilis_Final_HiRise.clean.sorted.fasta...
Number of sequences (bp) added to database: 4053 ( 403885173 bp )
```

and submitted `RepeatModeler` as a batch file.

```bash
#!/bin/bash
#SBATCH --job-name=repeat_modeler
#SBATCH --time=144:00:00
#SBATCH -c 20
#SBATCH -p general
#SBATCH --mem=36G
#SBATCH --mail-type=ALL
#SBATCH --mail-user=ian.gilman@yale.edu
#SBATCH --output=repeatmodeler-%j.out
#SBATCH --error=repeatmodeler-%j.err
#SBATCH --ntasks-per-node=1

/home/isg4/project/apps/RepeatModeler/RepeatModeler -pa 36 -engine ncbi -database Portulaca_amilis
```
 Checking the results,

```bash
(super_funannotate) [isg4@c19n05 RM_7749.ThuMay160205052019]$ grep ">" consensi.fa.classified | wc
  2092   37625  240749
(super_funannotate) [isg4@c19n05 RM_7749.ThuMay160205052019]$ grep "Unknown" consensi.fa.classified | wc
  1419   25515  162009
```

~67.8% of our repeats were not classified. In my previous run of `RepeatModeler` as part of the `MAKER` pipeline I recovered slightly more repeat families (2130) but classified the same percentage of them. Next, I'll put this consensus file (`consensi.fa.classified`) into [TEclass](http://www.compgen.uni-muenster.de/tools/teclass/generate/index.pl?lang=en) to aid in repeat family classification.

- `ID`: <blank>
- `Title`: RM_7749.ThuMay160205052019
- `File`: consensi.fa.classified
- `Text`: <blank>

Resulting `ID` is [TEclass 155809850939466](http://www.compgen.uni-muenster.de/tools/teclass/generate/index.pl?id=155809850939466&lang=en), and stats are below.

Total | 2089
--|--  
DNA transposons | 661
LTRs |  617
LINEs | 288
SINEs | 71
Unclear |  452

I downloaded the resulting file (`RM_7749.ThuMay160205052019-lib.txt`) and opened it in a text editor so that I could change the format of the sequence names to match `RepeatModeler` (see [Genome annotation with MAKER2 2.2](https://github.com/isgilman/finalproject/wiki/Genome-annotation-with-MAKER2#22-classify-unknown-tes-with-teclass) for more). Then I pushed it back to the cluster, and renamed it.

```bash
# LOCAL MACHINE
➜  RM_7749.ThuMay160205052019 $ rsync -av RM_7749.ThuMay160205052019-lib.txt isg4@farnam.hpc.yale.edu:/home/isg4/scratch60/Pamilis_funannotate/MASK/RM_7749.ThuMay160205052019/
# CLUSTER
(super_funannotate) [isg4@c19n05 RM_7749.ThuMay160205052019]$ mv RM_7749.ThuMay160205052019-lib.txt consensi.TEclass.fa.classified
```

### \* Update 18 May 2020
I've tried multiple times to rerun RepeatModeler because my original files were purged from `scratch60` when it was converted to `scratch30` during the COVID-19 outbreak. It keeps getting hung up and rerunning rounds (reached round-6), which is concerning. Before I fixed this by doing a clean install of the most updated packages. To be safe I'll try this again in the `genome` environment so that I don't disrupt my funannotate environments.

```bash
(genome) [isg4@c13n11 project]$ cd ~/project/apps/
(genome) [isg4@c13n11 apps]$ curl -O http://www.repeatmasker.org/RepeatMasker-4.1.0.tar.gz
(genome) [isg4@c13n11 apps]$ gunzip RepeatMasker-4.1.0.tar.gz
(genome) [isg4@c13n11 apps]$ tar xvf RepeatMasker-4.1.0.tar
(genome) [isg4@c13n11 apps]$ mv RepeatMasker/ RepeatMasker-4.1.0
(genome) [isg4@c13n11 apps]$ cd RepeatMasker-4.1.0/
(genome) [isg4@c13n11 RepeatMasker-4.1.0]$ curl -O https://www.girinst.org/server/RepBase/protected/repeatmaskerlibraries/RepBaseRepeatMaskerEdition-20181026.tar.gz
(genome) [isg4@c13n11 RepeatMasker-4.1.0]$ gunzip RepBaseRepeatMaskerEdition-20181026.tar.gz
(genome) [isg4@c13n11 RepeatMasker-4.1.0]$ tar xvf RepBaseRepeatMaskerEdition-20181026.tar
(genome) [isg4@c13n11 RepeatMasker-4.1.0]$ cd Libraries
# Remove Dfam version 2 and copy version 3 files
(genome) [isg4@c13n11 Libraries]$ rm Dfam*
(genome) [isg4@c13n11 Libraries]$ cp ../../RepeatMasker4.0.9-p2/Libraries/Dfam.* .
(genome) [isg4@c13n11 Libraries]$ cd ..
# Run configuration
(genome) [isg4@c13n11 Libraries]$ perl ./configure
(genome) [isg4@c13n11 RepeatMasker-4.1.]$ cd ~/project/apps/
(genome) [isg4@c13n11 apps]$ mv RepeatModeler/ RepeatModeler-1.0.10
(genome) [isg4@c13n11 apps]$ curl -O http://www.repeatmasker.org/RepeatModeler/RepeatModeler-2.0.1.tar.gz
(genome) [isg4@c13n11 apps]$ gunzip RepeatModeler-2.0.1.tar.gz
(genome) [isg4@c13n11 apps]$ tar xvf RepeatModeler-2.0.1.tar
(genome) [isg4@c13n11 apps]$ cd RepeatModeler-2.0.1
```

Note that the deletion and copy of Dfam file was to remove version 2 and copy previously downloaded version 3 data. Then I had to go through the configuration of RepeatModeler, which involved adding some missing perl modules, and updated version of RepeatScout, LTR_retriever (a new feature for this version RepeatModeler), MAFFT, the NINJA phylogenetic package, and an updated version of RMBLAST.

```bash
(genome) [isg4@c13n11 RepeatModeler-2.0.1]$ conda install perl-json perl-file-which perl-uri perl-lwp-protocol-https
(genome) [isg4@farnam2 apps]$ curl -O http://www.repeatmasker.org/RepeatScout-1.0.6.tar.gz
(genome) [isg4@farnam2 apps]$ tar -zxvf RepeatScout-1.0.6.tar.gz
(genome) [isg4@farnam2 apps]$ conda install ltr_retriever mafft
(genome) [isg4@farnam2 apps]$ curl -O https://github.com/TravisWheelerLab/NINJA/archive/0.95-cluster_only.tar.gz
(genome) [isg4@farnam2 apps]$ tar -xzvf 0.95-cluster_only.tar.gz
(genome) [isg4@farnam2 apps]$ cd NINA-0.95-cluster_only/NINJA
(genome) [isg4@farnam2 NINJA]$ make
(genome) [isg4@farnam2 NINJA]$ cd ~/project/apps
(genome) [isg4@c13n11 apps]$ curl -O http://repeatmasker.org/rmblast-2.10.0+-x64-linux.tar.gz
(genome) [isg4@c13n11 apps]$ tar xzvf rmblast-2.10.0+-x64-linux.tar.gz
```

Now to build the database,

```bash
(genome) [isg4@c13n11 MASK]$ ~/project/apps/RepeatModeler-2.0.1/BuildDatabase -name Portulaca_amilis -engine ncbi ~/project/Pamilis_funannotate/CLEAN/Pamilis_Final_HiRise.clean.sorted.fasta
Building database Portulaca_amilis:
  Reading /home/isg4/project/Pamilis_funannotate/CLEAN/Pamilis_Final_HiRise.clean.sorted.fasta...
Number of sequences (bp) added to database: 4053 ( 403885173 bp )
```

and submit the modeling job:

```bash
#!/bin/bash
#SBATCH --job-name=repeat_modeler
#SBATCH --time=1-00:00:00
#SBATCH -c 32
#SBATCH -p bigmem
#SBATCH --mem=256G
#SBATCH --mail-type=ALL
#SBATCH --mail-user=ian.gilman@yale.edu
#SBATCH --output=repeatmodeler-%j.out
#SBATCH --error=repeatmodeler-%j.err
#SBATCH --ntasks-per-node=1

~/project/apps/RepeatModeler-2.0.1/RepeatModeler -pa 32 -engine ncbi -database Portulaca_amilis -LTRStruct
```

Checking the number of unknown elements,

```bash
(/gpfs/ysm/project/edwards/isg4/conda_envs/funannotate) [isg4@c14n11 RM_247923.WedMay202032242020]$ grep ">" consensi.fa | wc -l
3143
(/gpfs/ysm/project/edwards/isg4/conda_envs/funannotate) [isg4@c14n11 RM_247923.WedMay202032242020]$ grep "rnd" consensi.fa | wc -l
2561
```
 we have ~80% unclassified elements. I'll download the `consensi.fa` file and run TEclass through the webservice.

 ```bash
 ## LOCAL MACHINE
 (base) ➜  MASK git:(master) ✗ $ rsync -av isg4@farnam.hpc.yale.edu:/home/isg4/scratch60/Pamilis_funannotate/MASK/RM_247923.WedMay202032242020/consensi.fa .
 ```

- `ID`: <blank>
- `Title`: [Portulaca-amilis-v1](http://www.compgen.uni-muenster.de/tools/teclass/generate/index.pl?id=159191271029471)
- `File`: consensi.fa.classified
- `Text`: <blank>

Repeat statistics:
Type | Count
--|--
DNA transposons | 898 (28.8%)
LTRs |  1071 (34.3%)
LINEs | 466 (14.9%)
SINEs | 87 (2.8%)
Unclear |  600 (19.2%)
Total | 3122

After downloading the results I renamed them and sent them back to the cluster.

```bash
## LOCAL MACHINE
(base) ➜  MASK git:(master) ✗ $ mv ~/Downloads/Portulaca-amilis-v1-lib.txt ./consensi.TEclass.fa
(base) ➜  MASK git:(master) ✗ $ rsync -av consensi.TEclass.fa isg4@farnam.hpc.yale.edu:/home/isg4/scratch60/Pamilis_funannotate/MASK/RM_247923.WedMay202032242020/
```

Now save a copy in `project` for long term use.

```bash
(genome) [isg4@farnam2 MASK]$ mkdir -p ~/project/Pamilis_funannotate/Portulaca-amilis.v1/MASK
(genome) [isg4@farnam2 MASK]$ cp -r * ~/project/Pamilis_funannotate/Portulaca-amilis.v1/MASK/
```

### 3.2 Repeat masking
As [before](https://github.com/isgilman/finalproject/wiki/Genome-annotation-with-MAKER2#23-mask-repeats-with-repeatmasker), I'll first mask repeats using the custom library I made above and then use the Viridiplantae repeat library. I'll make a new directory for each analysis and run `RepeatMasker` in batch files.

```bash
(super_funannotate) [isg4@c19n05 MASK]$ mkdir Pamilis_MASK
(super_funannotate) [isg4@c19n05 MASK]$ cd Pamilis_MASK/
```
**UPDATE: In the `RepeatMasker` call below I used the `-x`, which hardmasks the genome. Later, [PASA is called](https://github.com/isgilman/finalproject/wiki/Step-by-step-genome-annotation-of-Portulaca-amilis#451-gene-structure-annotation-and-analysis-with-pasa), and PASA cannot take hardmasked files. I reran the exact same command but changed `-x` to `-xsmall`, which softmasks the genome.**

```bash
#!/bin/bash
#SBATCH --job-name=repeat_masker
#SBATCH --time=72:00:00
#SBATCH -c 16
#SBATCH -p general
#SBATCH --mem=48G
#SBATCH --mail-type=ALL
#SBATCH --mail-user=ian.gilman@yale.edu
#SBATCH --output=repeatmasker-%j.out
#SBATCH --error=repeatmasker-%j.err
#SBATCH --ntasks-per-node=1

~/project/apps/RepeatMasker4.0.9-p2/RepeatMasker -a -gff -x -pa 20 -e ncbi -lib ../RM_7749.ThuMay160205052019/consensi.TEclass.fa.classified -dir ./ ../../CLEAN/Pamilis_Final_HiRise.clean.sorted.fasta
```

 The results are below, and follow very closely to the previous analysis.

 ```bash
 ==================================================
file name: Pamilis_Final_HiRise.clean.sorted.fasta
sequences:          4053
total length:  403885173 bp  (400444544 bp excl N/X-runs)
GC level:         37.05 %
bases masked:  185395132 bp ( 45.90 %)
==================================================
               number of      length   percentage
               elements*    occupied  of sequence
--------------------------------------------------
SINEs:            21169      2585805 bp    0.64 %
      ALUs            0            0 bp    0.00 %
      MIRs            0            0 bp    0.00 %

LINEs:           112223     30401101 bp    7.53 %
      LINE1       23651     10545765 bp    2.61 %
      LINE2         363       192115 bp    0.05 %
      L3/CR1       1054       921651 bp    0.23 %

LTR elements:    166932     70282446 bp   17.40 %
      ERVL            0            0 bp    0.00 %
      ERVL-MaLRs      0            0 bp    0.00 %
      ERV_classI    191        48453 bp    0.01 %
      ERV_classII     0            0 bp    0.00 %

DNA elements:    274638     56733054 bp   14.05 %
     hAT-Charlie    227       259411 bp    0.06 %
     TcMar-Tigger     0            0 bp    0.00 %

Unclassified:     93162     19071981 bp    4.72 %

Total interspersed repeats:179074387 bp   44.34 %


Small RNA:         1137       154279 bp    0.04 %

Satellites:         305       351303 bp    0.09 %
Simple repeats:  126037      5319059 bp    1.32 %
Low complexity:   17962       857397 bp    0.21 %
```

Because the file names keep growing in length, I'll rename all of the `RepeatMasker` output files with a truncated prefix and indicate that this is a custom library mask.

```bash
(super_funannotate) [isg4@c13n10 Pamilis_MASK]$ rename Pamilis_Final_HiRise.clean.sorted.fasta Pamilis_FHR.clean.sort.PAMmask.fasta *
```

Here, `FHR` stands for `Final_HiRise` and `PAMmask` refers to the _P. amilis_ custom library mask. Now I'll use the output from the custom library repeat masking (`Pamilis_FHR.clean.sort.PAMmask.fasta.masked`) as the input into the next round of `RepeatMasker` with the Viridiplantae library.

```bash
(super_funannotate) [isg4@c13n10 MASK]$ mkdir Viridiplantae_MASK
(super_funannotate) [isg4@c13n10 MASK]$ cd Viridiplantae_MASK/
```
I then altered the `RepeatMasker` command in the batch file above,

```bash
~/project/apps/RepeatMasker4.0.9-p2/RepeatMasker -a -gff -x -pa 20 -e ncbi -species viridiplantae -dir ./ ../Pamilis_MASK/Pamilis_FHR.clean.sort.PAMmask.fasta.masked
```
and ran it. Once it finished I renamed the results.

```bash
(super_funannotate) [isg4@c13n10 Viridiplantae_MASK]$ rename PAMmask VIRmask *
(super_funannotate) [isg4@c13n10 Viridiplantae_MASK]$ rename .masked. . *
```
We can see that very little additional masking was done.

```bash
==================================================
file name: Pamilis_FHR.clean.sort.PAMmask.fasta.masked
sequences:          4053
total length:  403885173 bp  (215249207 bp excl N/X-runs)
GC level:         37.28 %
bases masked:    2760236 bp ( 0.68 %)
==================================================
               number of      length   percentage
               elements*    occupied  of sequence
--------------------------------------------------
Retroelements         8009      1742061 bp    0.43 %
   SINEs:               42         3621 bp    0.00 %
   Penelope              1          101 bp    0.00 %
   LINEs:             2050       322990 bp    0.08 %
    CRE/SLACS            1           45 bp    0.00 %
     L2/CR1/Rex          0            0 bp    0.00 %
     R1/LOA/Jockey       0            0 bp    0.00 %
     R2/R4/NeSL          0            0 bp    0.00 %
     RTE/Bov-B          90        12702 bp    0.00 %
     L1/CIN4          1954       309936 bp    0.08 %
   LTR elements:      5917      1415450 bp    0.35 %
     BEL/Pao             0            0 bp    0.00 %
     Ty1/Copia        3319       912973 bp    0.23 %
     Gypsy/DIRS1      2358       449750 bp    0.11 %
       Retroviral        0            0 bp    0.00 %

DNA transposons       3471       749055 bp    0.19 %
   hobo-Activator      897       281623 bp    0.07 %
   Tc1-IS630-Pogo       60        23185 bp    0.01 %
   En-Spm                0            0 bp    0.00 %
   MuDR-IS905            0            0 bp    0.00 %
   PiggyBac              0            0 bp    0.00 %
   Tourist/Harbinger   387        95104 bp    0.02 %
   Other (Mirage,        2           95 bp    0.00 %
    P-element, Transib)

Rolling-circles        559       111953 bp    0.03 %

Unclassified:           89        13760 bp    0.00 %

Total interspersed repeats:     2504876 bp    0.62 %


Small RNA:             976       112690 bp    0.03 %

Satellites:             50         2964 bp    0.00 %
Simple repeats:        467        23079 bp    0.01 %
Low complexity:        115         6305 bp    0.00 %
==================================================
```

### _**\*Update 11 June 2020**_
```bash
(/gpfs/ysm/project/edwards/isg4/conda_envs/funannotate) [isg4@c14n11 MASK]$ mkdir Portulaca-amilis-MASK
(/gpfs/ysm/project/edwards/isg4/conda_envs/funannotate) [isg4@c14n11 MASK]$ cd Portulaca-amilis-MASK/
```
Adapted batch file from above:
```bash
#!/bin/bash
#SBATCH --job-name=repeat_masker
#SBATCH --time=72:00:00
#SBATCH -c 16
#SBATCH -p pi_edwards
#SBATCH --mem=48G
#SBATCH --mail-type=ALL
#SBATCH --mail-user=ian.gilman@yale.edu
#SBATCH --output=repeatmasker-%j.out
#SBATCH --error=repeatmasker-%j.err
#SBATCH --ntasks-per-node=1

 ~/project/apps/RepeatMasker-4.1.0/RepeatMasker -a -gff -xsmall -pa 20 -e ncbi -lib ./RM_247923.WedMay202032242020/consensi.TEclass.fa -dir ./Portulaca-amilis-MASK ../CLEAN/Pamilis_Final_HiRise.clean.sorted.fasta
```

Looking at the output,

```bash
(base) [isg4@farnam2 Portulaca-amilis-MASK]$ cat Pamilis_Final_HiRise.clean.sorted.fasta.tbl
==================================================
file name: Pamilis_Final_HiRise.clean.sorted.fasta
sequences:          4053
total length:  403885173 bp  (400444544 bp excl N/X-runs)
GC level:         37.05 %
bases masked:  202692783 bp ( 50.19 %)
==================================================
               number of      length   percentage
               elements*    occupied  of sequence
--------------------------------------------------
Retroelements            0            0 bp    0.00 %
   SINEs:                0            0 bp    0.00 %
   Penelope              0            0 bp    0.00 %
   LINEs:                0            0 bp    0.00 %
    CRE/SLACS            0            0 bp    0.00 %
     L2/CR1/Rex          0            0 bp    0.00 %
     R1/LOA/Jockey       0            0 bp    0.00 %
     R2/R4/NeSL          0            0 bp    0.00 %
     RTE/Bov-B           0            0 bp    0.00 %
     L1/CIN4             0            0 bp    0.00 %
   LTR elements:         0            0 bp    0.00 %
     BEL/Pao             0            0 bp    0.00 %
     Ty1/Copia           0            0 bp    0.00 %
     Gypsy/DIRS1         0            0 bp    0.00 %
       Retroviral        0            0 bp    0.00 %

DNA transposons          0            0 bp    0.00 %
   hobo-Activator        0            0 bp    0.00 %
   Tc1-IS630-Pogo        0            0 bp    0.00 %
   En-Spm                0            0 bp    0.00 %
   MuDR-IS905            0            0 bp    0.00 %
   PiggyBac              0            0 bp    0.00 %
   Tourist/Harbinger     0            0 bp    0.00 %
   Other (Mirage,        0            0 bp    0.00 %
    P-element, Transib)

Rolling-circles          0            0 bp    0.00 %

Unclassified:       868755    196908283 bp   48.75 %

Total interspersed repeats:   196908283 bp   48.75 %


Small RNA:               0            0 bp    0.00 %

Satellites:              0            0 bp    0.00 %
Simple repeats:     140963      5784500 bp    1.43 %
Low complexity:          0            0 bp    0.00 %
==================================================

* most repeats fragmented by insertions or deletions
  have been counted as one element


RepeatMasker Combined Database: Dfam_3.0, RepBase-20181026
```
more bases were masked (now ~50% of the genome), but almost none of the repeats were classified. Not sure what's going on.



### 3.3 Repeat processing
See [previous analysis](https://github.com/isgilman/finalproject/wiki/Genome-annotation-with-MAKER2#233-processing-repeats-for-maker-input) on processing and parsing repeats for more information. In brief, we need to do a little tidying up of our repeats, because some of them may be fragmented, and then merge/update classifications. After that's done we can parse the repeats to build a repeat landscape.

```bash
(super_funannotate) [isg4@c13n10 MASK]$ mkdir Final_MASK
(super_funannotate) [isg4@c13n10 MASK]$ cd Final_MASK/
(super_funannotate) [isg4@c13n10 Final_MASK]$ cp ../Viridiplantae_MASK/Pamilis_FHR.clean.sort.VIRmask.fasta.masked ./Pamilis_FHR.clean.sort.FINALmask.fasta
(super_funannotate) [isg4@c13n10 Final_MASK]$ cp ../Viridiplantae_MASK/Pamilis_FHR.clean.sort.VIRmask.fasta.out ./Pamilis_FHR.clean.sort.FINALmask.out
(super_funannotate) [isg4@c13n10 Final_MASK]$ gunzip ../Viridiplantae_MASK/*.cat.gz ../Pamilis_MASK/*.cat.gz
(super_funannotate) [isg4@c13n10 Final_MASK]$ cat ../Viridiplantae_MASK/*.cat ../Pamilis_MASK/*.cat > Pamilis_FHR.clean.sort.FINALmask.cat
```

Finally, I input the `.cat` files into `ProcessRepeats`.

```bash
#!/bin/bash
#SBATCH --job-name=process_repeats
#SBATCH --time=48:00:00
#SBATCH -c 16
#SBATCH -p general
#SBATCH --mem=48G
#SBATCH --mail-type=ALL
#SBATCH --mail-user=ian.gilman@yale.edu
#SBATCH --output=processrepeats-%j.out
#SBATCH --error=processrepeats-%j.err
#SBATCH --ntasks-per-node=1

ProcessRepeats -species viridiplantae Pamilis_FHR.clean.sort.FINALmask.cat -a
```
Remember to include the `-a` so `ProcessRepeats` outputs a `.align` file for use in `parseRM` below. The final output looks almost identical to the original set of `RepeatMasker` runs.

```bash
==================================================
file name: Pamilis_FHR.clean.sort.FINALmask
sequences:          4053
total length:  403885173 bp  (400656769 bp excl N/X-runs)
GC level:        Unknown %
bases masked:  189675681 bp ( 46.96 %)
==================================================
               number of      length   percentage
               elements*    occupied  of sequence
--------------------------------------------------
Retroelements       308416    104987661 bp   25.99 %
   SINEs:            21212      2589408 bp    0.64 %
   Penelope            313       310102 bp    0.08 %
   LINEs:           114290     30723714 bp    7.61 %
    CRE/SLACS            1           45 bp    0.00 %
     L2/CR1/Rex       1417      1113766 bp    0.28 %
     R1/LOA/Jockey       0            0 bp    0.00 %
     R2/R4/NeSL       2427       336211 bp    0.08 %
     RTE/Bov-B       25497      4664931 bp    1.16 %
     L1/CIN4         25604     10855295 bp    2.69 %
   LTR elements:    172914     71674539 bp   17.75 %
     BEL/Pao          1253       454421 bp    0.11 %
     Ty1/Copia       33964     15102607 bp    3.74 %
     Gypsy/DIRS1     47222     32995813 bp    8.17 %
       Retroviral      191        48453 bp    0.01 %

DNA transposons     278077     57477188 bp   14.23 %
   hobo-Activator    35562      8219511 bp    2.04 %
   Tc1-IS630-Pogo    37369      6253034 bp    1.55 %
   En-Spm                0            0 bp    0.00 %
   MuDR-IS905            0            0 bp    0.00 %
   PiggyBac              0            0 bp    0.00 %
   Tourist/Harbinger  6678      1926232 bp    0.48 %
   Other (Mirage,        2           95 bp    0.00 %
    P-element, Transib)

Rolling-circles          0            0 bp    0.00 %

Unclassified:        99562     20464466 bp    5.07 %

Total interspersed repeats:   182929315 bp   45.29 %


Small RNA:            2117       266904 bp    0.07 %

Satellites:            356       354267 bp    0.09 %
Simple repeats:     126494      5341955 bp    1.32 %
Low complexity:      18049       863668 bp    0.21 %
==================================================
```

Now we'll do a little post-processing to get them ready for downstream analyses.

```bash
(super_funannotate) [isg4@c13n10 Final_MASK]$ ~/project/apps/RepeatMasker4.0.9-p2/util/rmOutToGFF3.pl Pamilis_FHR.clean.sort.FINALmask.out > Pamilis_FHR.clean.sort.FINALmask.out.gff3
(super_funannotate) [isg4@c13n10 Final_MASK]$ grep -v -e "Satellite" -e ")n" -e "-rich" Pamilis_FHR.clean.sort.FINALmask.out.gff3 > Pamilis_FHR.clean.sort.FINALmask.complex.out.gff3
(super_funannotate) [isg4@c13n10 Final_MASK]$ cat Pamilis_FHR.clean.sort.FINALmask.complex.out.gff3 | perl -ane '$id; if(!/^\#/){@F = split(/\t/, $_); chomp $F[-1];$id++; $F[-1] .= "\;ID=$id"; $_ = join("\t", @F)."\n"} print $_' > Pamilis_FHR.clean.sort.FINALmask.complex.out.reformat.gff3
```

And finally I'll run `parseRM` to generate the data for a repeat landscape.
```bash
#!/bin/bash
#SBATCH --job-name=parseRM
#SBATCH --time=48:00:00
#SBATCH -p bigmem
#SBATCH -N 1
#SBATCH -c 16
#SBATCH --mem 200G
#SBATCH --mail-type=ALL
#SBATCH --mail-user=ian.gilman@yale.edu
#SBATCH --output=parseRM-%j.out
#SBATCH --error=parseRM-%j.err

perl ~/project/apps/Parsing-RepeatMasker-Outputs/parseRM.pl -i Pamilis_FHR.clean.sort.FINALmask.align -g 403885173 --parse
perl ~/project/apps/Parsing-RepeatMasker-Outputs/parseRM.pl -i Pamilis_FHR.clean.sort.FINALmask.align --land 50,1 -v
```

I created some code to create repeat landscapes that is available in the [Genome statistics notebook](https://github.com/isgilman/finalproject/blob/master/Notebooks/Genome_statistics.ipynb). Here's the _Portulaca amilis_ repeat landscape, where the main figure shows the repeat families and the inset shows the broader repeat classes. The top left color in the legends refer to the top color of each stacked bar and proceed down each legend column from left to right. I find the easiest portion to see how the legend reads is from MULE-MuDR to Gypsy. Many of the current plotting command for creating repeat landscapes use sequencial color, which I think are very hard to differentiate when there are many segments to the stacked bars.  Instead, I use a random draw of colors that can be customized.

<img src="https://github.com/isgilman/finalproject/blob/master/Figures/P_amilis.repeatlandscape.png" align="middle" width="750"/>

## 4. Extracting high quality gene models
The purpose of most genome annotation projects is ultimately, on some level, to produce a functional genome annotation; that is, to identify and name homologous genomic features. In particular, gene models are often what we are most interested in. Therefore, choosing which evidence to provide to the annotation pipeline is one of the most important decisions a user makes. At a minimum, a researcher should have a transcriptome from the same organism, but the addition of ESTs and protein models will greatly improve final gene models. 

Most non-model systems will not have EST data or sets of manually curated proteins for annotation. It's tempting to use the giant repositories online to pull ESTs and protein models from other organisms, and many papers, walkthroughs, and software docs say it's fine to use data from "closely related organisms". Unfortunately, virtually no one states what "closely related" means and what the short comings are of using less closely related organisms. As far as I am aware, at the time of writing this (early spring 2019), Stefanie Konig _et al._ (2017) provide the only assessment of accuracy when annotating a target genome (_Drosphila melanogaster_) with protein models from increasing distantly related taxa. Their Figure 2 is below.

<img src="https://github.com/isgilman/finalproject/blob/master/Figures/Konig_etal_2018_Fig2.png" align="middle" width="750"/>

A few notes are needed to fully explain this figure out of context. See also Box 4 of Yandell _et al._ (2012) for more information on annotation accuracy.
- these metrics are usually measured on a nucleotide basis, but they do not specify that here (alternatively they can be measured at the exon level)
- "exon F1" = "accuracy", where accuracy is the harmonic mean of specificity and sensitivity
  - sensitivity = (true positives)/(true positives + false negatives); a measure of what fraction of the reference was predicted
  - specificity = (true positives)/(true positives + false positives); a measure of the overlap between prediction and reference annotation
- Ding _et al._ (2015) find a divergence time of ~65 MY between _Drosphila_ and _Musca_ using mitochondial data
- divergence dates between memebers of _Drosphila_ are given in the table below from Obbard _et al._ (2012), who suggest the Hawaiian Island divergence models may be less accurate than the previously published dates or those based on mutation rate

<img src="https://github.com/isgilman/finalproject/blob/master/Figures/Obbard_etal_2012_Table3.png" align="middle" width="750"/>


The authors of `funannotate` suggest **avoiding proteins from closely related organisms** (see [the docs](https://funannotate.readthedocs.io/en/latest/evidence.html#providing-evidence-to-funannotate)) because they will more often then not hurt your predictions, as can be seen by the drop off in accuracy when using more distantly related _Drosophila_ species, above.

### 4.1 Running `funannotate train`
 I'll be using the [PASA pipeline](https://github.com/PASApipeline/PASApipeline/wiki) wrapper in `funannotate`, the `train` command. First I'll create a new directory called `PASA` and then use the cleaning script provided.

```bash
(super_funannotate) [isg4@c14n06 Pamilis_funannotate]$ mkdir TRAIN
(super_funannotate) [isg4@c14n06 Pamilis_funannotate]$ cd TRAIN/
```

When I tried to run the test command, below, I got an error saying `Missing Dependencies: fasta.`
```bash
(super_funannotate) [isg4@c13n01 TRAIN]$ funannotate train --input ../MASK/Final_MASK/Pamilis_FHR.clean.sort.FINALmask.fasta --out ./PASA --left ../data/1kp_transcriptome/ERR2040261_R1_.fastq --right ../data/1kp_transcriptome/ERR2040261_R2_.fastq --species "Portulaca amilis" --cpus 20 --memory 100G
```

I checked that I had `fasta` installed, and I did, but the program is called `fasta36` on my machine. Following [this suggestion](https://github.com/nextgenusfs/funannotate/issues/243#issuecomment-449535313) I created a symlink that solved the problem.

```bash
(super_funannotate) [isg4@c13n01 TRAIN]$ cd super_funannotate/funannotate_deps/fasta-36/bin/
(super_funannotate) [isg4@c13n05 bin]$ ln -s fasta36 fasta
(super_funannotate) [isg4@c13n05 bin]$ cd ~/scratch60/Pamilis_funannotate/TRAIN
```

However, when I tried to run the `train` command with my raw `.fastq` files I repeatedly received an error from BioPython: `ValueError: Sequence and quality captions differ`. I think this is being thrown during `trimmomatic`, which I've run before on these files. So I tried to use my [previously generated](https://github.com/isgilman/finalproject/wiki/Step-by-step-genome-annotation-of-Portulaca-amilis#12-guided-transcriptome-assembly) Trinity-guided transcripts. This did not solve the problem so I took the advice of peterjc from [this issue](https://github.com/biopython/biopython/issues/1898#issuecomment-455532783) and commented out

```python
raise ValueError("Sequence and quality captions differ.")
```

and replaced it with

```python
warnings.warn("Sequence and quality captions differ.", BiopythonParserWarning)
```

 which allowed `funannotate` to continue. After that, an error stating `TransDecoder.LongOrfs` and `TransDecoder.Predict` could not be found.

```bash
* Running CMD: super_funannotate/funannotate_deps/PASApipeline/pasa-plugins/transdecoder/TransDecoder.Predict -t __all_transcripts.fasta
Cant exec "super_funannotate/funannotate_deps/PASApipeline/pasa-plugins/transdecoder/TransDecoder.Predict": No such file or directory at super_funannotate/funannotate_deps/PASApipeline/PerlLib/Pipeliner.pm line 175.
Error, cmd: super_funannotate/funannotate_deps/PASApipeline/pasa-plugins/transdecoder/TransDecoder.Predict -t __all_transcripts.fasta  died with ret -1 No such file or directory at super_funannotate/funannotate_deps/PASApipeline/PerlLib/Pipeliner.pm line 186.
	Pipeliner::run(Pipeliner=HASH(0x55baaff45428)) called at super_funannotate/funannotate_deps/PASApipeline/Launch_PASA_pipeline.pl line 1044
```
For some reason, although I had a `transdecoder` directory installed in `$PASAHOME/pasa-plugins/`,  there was nothing inside it. I created a symlink to a previous `TransDecoder` install and that fixed the issue.

```bash
(super_funannotate) [isg4@c14n03 transdecoder]$ ln -s ~/project/apps/TransDecoder/ $PASAHOME/pasa-plugins/transdecoder
```

Then I ran tried running `train` again step in an interactive session

```bash
(super_funannotate) [isg4@c14n03 TRAIN]$ funannotate train --input ../MASK/Final_MASK/Pamilis_FHR.clean.sort.FINALmask.fasta --out ./PASA --left /home/isg4/scratch60/P_amilis_genome/Transcriptomics/ERR2040261_1.overep_filtered.fq --right /home/isg4/scratch60/P_amilis_genome/Transcriptomics/ERR2040261_2.overep_filtered.fq --trinity ~/scratch60/P_amilis_genome/Transcriptomics/Trinity-guided/trinity_out_dir/Trinity-GG.fasta --species "Portulaca amilis" --cpus 20 --memory 50G --no_trimmomatic
```

but in the logfile I noticed that I didn't recover any gene models

```bash
[06/18/19 16:38:38]: Wrote 0 PASA gene models
```

which I traced back to to hardmasking the genome.

```bash
Error, feature_seq: XXXXXXXXXXXXCACTCAGTATGAGTACTACAA contains non-GATC chars... skipping
```
So I ended up [going back](https://github.com/isgilman/finalproject/wiki/Genome-annotation-with-FUNannotate#32-repeat-masking) to `RepeatMasker` and rerunning it (along with `ProcessRepeats`) with the flag `-x`, which hardmasks the genome, changed to `-xsmall`, which softmasks. Finally, the `train` command above ran to completion without any errors in a batch file.

```bash
#!/bin/bash
#SBATCH --job-name=TRAIN
#SBATCH --time=24:00:00
#SBATCH -c 20
#SBATCH -p general
#SBATCH --mem=64G
#SBATCH --mail-type=ALL
#SBATCH --mail-user=ian.gilman@yale.edu
#SBATCH --output=train-%j.out
#SBATCH --error=train-%j.err
#SBATCH --ntasks-per-node=1

funannotate train --input ../MASK/Final_MASK/Pamilis_FHR.clean.sort.FINALsoftmask.fasta --out ./ --left ~/scratch60/P_amilis_genome/Data/1kp_transcriptome/ERR2040261_R1_.fastq --right ~/scratch60/P_amilis_genome/Data/1kp_transcriptome/ERR2040261_R2_.fastq --species "Portulaca amilis" --cpus 20 --memory 50G
```

### _\*Update 19 March 2020_
For the final annotation I'll create a new directory, `Portulaca-amilis.v0-FA1.6.0`, denoting that this will be the office v0 genome, created with funannotate v1.6.0. In line with the above `train` scripts, I submitted the following script as a batch file on our cluster node:

```bash
funannotate train --input ../MASK/Final_MASK/Pamilis_FHR.clean.sort.FINALsoftmask.fasta --out ./Portulaca-amilis.v0-FA1.6.0/ --left ~/scratch60/drought-diff-exp/quality_control/PRINSEQ/P-amilis-concat.RFT.G_1.fastq --right ~/scratch60/drought-diff-exp/quality_control/PRINSEQ/P-amilis-concat.RFT.G_2.fastq --max_intronlen 10000 --species "Portulaca amilis" --cpus 20 --memory 50G --no_trimmomatic
```

This is again yielded an error during read normalization that I opened as [issue #377](https://github.com/nextgenusfs/funannotate/issues/377) on GitHub. The issue traces back to an unrecognized flag (`--min_cov 5`) that funannotate is passing to Trinity's read normalization script (`insilico_read_normalization.pl`). I got around this by running normalization (from Trinity v2.8.5) in a standalone script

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

/gpfs/ysm/project/edwards/isg4/conda_envs/funannotate/opt/trinity-2.8.5/util/insilico_read_normalization.pl --PARALLEL_STATS --JM 500G --max_cov 50 --seqType fq --output ./normalize/ --CPU 20 --pairs_together --left ~/scratch60/drought-diff-exp/quality_control/PRINSEQ/P-amilis-concat.RFT.G_1.fastq --right ~/scratch60/drought-diff-exp/quality_control/PRINSEQ/P-amilis-concat.RFT.G_2.fastq
```

One quick thing beore we run `train` again. I originally thought that producing these normalized reads _exactly_ where funannotate does would be the best idea because it would preserve the directory structure so that funannotate knows where to find all of the ingredients and leave output files. However, when you pass reads to funannotate it creates a symlink to the original data such that if things don't go the way you expect, or if you want to rerun analyses, the orginal files are preserved. So, when I originally placed my new `left.norm.fq` and `right.norm.fq` in `training/normalize`, it created a symlink to itself, which throws an error. So, to fix this mistake I moved the normalized reads to a new dirctory: `training/backup/`. Then I ran `train` again, but now with a slightly amended set of flags that skip normalization by declaring my reads are already normalized.

```bash
funannotate train --input ../MASK/Final_MASK/Pamilis_FHR.clean.sort.FINALsoftmask.fasta --out ./Portulaca-amilis.v0-FA1.6.0/ --left_norm ./Portulaca-amilis.v0-FA1.6.0/training/backup/P-amilis-concat.RFT.G_1.fastq.normalized_K25_maxC50_minC0_maxCV10000.fq --right_norm ./Portulaca-amilis.v0-FA1.6.0/training/backup/P-amilis-concat.RFT.G_2.fastq.normalized_K25_maxC50_minC0_maxCV10000.fq --max_intronlen 10000 --species "Portulaca amilis" --cpus 20 --memory 55G
```

The HISAT2 stats (see `funannotate-train.log`) show that we had an overall alignment rate of 83.82% from the normalized RNAseq reads to the genome.

```bash
31285193 reads; of these:
  31285193 (100.00%) were paired; of these:
    7279748 (23.27%) aligned concordantly 0 times
    23872104 (76.30%) aligned concordantly exactly 1 time
    133341 (0.43%) aligned concordantly >1 times
    ----
    7279748 pairs aligned concordantly 0 times; of these:
      447852 (6.15%) aligned discordantly 1 time
    ----
    6831896 pairs aligned 0 times concordantly or discordantly; of these:
      13663792 mates make up the pairs; of these:
        10126049 (74.11%) aligned 0 times
        3446476 (25.22%) aligned exactly 1 time
        91267 (0.67%) aligned >1 times
83.82% overall alignment rate
```

The aligned reads were grouped into 45,522 clusters during genome-guided assembly by Trinity, and assembled into 223,935 trancripts.

### 4.2 BUSCOs
I'm going to track the BUSCO counts throughout the annotation process using the resulting proteins for each step of the analysis.

```bash
(/gpfs/ysm/project/isg4/conda_envs/super_funannotate) [isg4@c13n04 TRAIN]$ cd training/pasa
(/gpfs/ysm/project/isg4/conda_envs/super_funannotate) [isg4@c13n04 pasa]$ python $CONDA_PREFIX/funannotate/util/funannotate-BUSCO2.py -i Portulaca_amilis.assemblies.fasta.transdecoder.pep -o busco -l /gpfs/ysm/scratch60/isg4/Pamilis_funannotate/TRAIN/funannotate_database/embryophyta/ -m proteins -c 20 -sp arabidopsis
```

python $CONDA_PREFIX/funannotate/util/funannotate-BUSCO2.py -i ./training/pasa/Portulaca_amilis.assemblies.fasta.transdecoder.pep -o BUSCO-training

### _\*Update 30 March 2020_
We can now compare the BUSCOs of the 1KP transcriptome to the combined experimental transcriptomes.

```bash
(super_funannotate) [isg4@c14n02 TRAIN]$ cd Portulaca-amilis.v0-FA1.6.0/training/pasa
(super_funannotate) [isg4@c14n02 pasa]$ python $CONDA_PREFIX/funannotate/util/funannotate-BUSCO2.py -i Portulaca_amilis.assemblies.fasta.transdecoder.pep -o busco -l /gpfs/ysm/scratch60/isg4/Pamilis_funannotate/TRAIN/funannotate_database/embryophyta/ -m proteins -c 20 -sp arabidopsis
```

BUSCO (1440 total)  |  1KP transcriptome  |  Experimental transcriptomes
--|---|--
Complete (C) |  773  |  1311
Complete single copy (S)  |  643 |  621
Complete duplicated (D) |  130  |  690
Fragmented (F)  |  192  |  42
Missing (M)  |  475  |  87

So it looks like we've drastically lowered the number of missing BUSCOs and increased the number of complete BUSCOs used for annotation by switching to the new experimental data.

Funannotate v1.6.0 uses BUSCO v2, but the most current version of BUSCO is v4. Since these are pretty easy analyses to run, I'll redo the BUSCO analyses in another environment because it requires changing versions of many genomics-related packages. I'll use an environment called `genome` that more-or-less a genomics junk drawer.

```bash
(super_funannotate) [isg4@c14n02 Portulaca-amilis.v0-FA1.6.0]$ conda activate genome
(genome) [isg4@c14n02 Portulaca-amilis.v0-FA1.6.0]$ conda install -c bioconda -c conda-forge busco=4.0.5
```

I'll also keep track of these BUSCO results in a new folder (`Pamilis_funannotate/TRAIN/Portulaca-amilis.v0-FA1.6.0/BUSCO`)


## 5. Training gene predictors
### 5.1 Predicting gene models
#### 5.1.1 Running `funannotate predict`
The next step in the `funannotate` pipeline is `predict`. It's worth reading Jon's comments on how `funannotate` handles information from repeats and RNAseq data [here](https://github.com/nextgenusfs/funannotate/issues/238#issuecomment-442604465). First I'll make the `funannotate_database`, which maybe should have been done earlier, but wasn't necessary. When I tried to setup the database using

```bash
(super_funannotate) [isg4@c20n11 Pamilis_funannotate]$ funannotate setup --install all --busco_db embryophyta --database funannotate_database
```

I kept recieving timeout errors from `urllib2` (`urllib2.URLError: <urlopen error [Errno 110] Connection timed out>`). I found this [issue]() that states that the links in `funannotate/lib/library.py` on lines L174-176 need to be updated from

```python
  'dbCAN': 'http://cys.bios.niu.edu/dbCAN2/download/Databases/dbCAN-HMMdb-V7.txt',
  'dbCAN-tsv': 'http://cys.bios.niu.edu/dbCAN2/download/Databases/CAZyDB.07312018.fam-activities.txt',
  'dbCAN-log': 'http://cys.bios.niu.edu/dbCAN2/download/Databases/dbCAN-old@UGA/readme.txt',
```
to
```python
  'dbCAN': 'http://bcb.unl.edu/dbCAN2/download/Databases/dbCAN-HMMdb-V7.txt',
  'dbCAN-tsv': 'http://bcb.unl.edu/dbCAN2/download/Databases/CAZyDB.07312018.fam-activities.txt',
  'dbCAN-log': 'http://bcb.unl.edu/dbCAN2/download/Databases/dbCAN-old@UGA/readme.txt',
```

and forced a reconstruction of the database that was successful.

```bash
(super_funannotate) [isg4@c20n11 TRAIN]$ funannotate setup --install all --busco_db embryophyta --database funannotate_database --force
(super_funannotate) [isg4@c20n11 TRAIN]$ export FUNANNOTATE_DB=/gpfs/ysm/scratch60/isg4/Pamilis_FUNannotate/TRAIN/funannotate_database
```

Then `predict` was run interactively to test is everything was working

```bash
(super_funannotate) [isg4@c20n11 TRAIN]$ funannotate predict --input ../MASK/Final_MASK/Pamilis_FHR.clean.sort.FINALsoftmask.fasta --out ./ --species "Portulaca amilis" --cpus 20 --busco_seed_species embryophyta --optimize_augustus --busco_db embryophyta --organism other
```

but I received the following error

```python
Traceback (most recent call last):
  File "super_funannotate/funannotate/bin/funannotate-predict.py", line 733, in <module>
    lib.runSubprocess(cmd, '.', lib.log)
  File "super_funannotate/funannotate/lib/library.py", line 694, in runSubprocess
    proc = subprocess.Popen(cmd, cwd=dir, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
  File "super_funannotate/lib/python2.7/subprocess.py", line 394, in __init__
    errread, errwrite)
  File "super_funannotate/lib/python2.7/subprocess.py", line 1047, in _execute_child
    raise child_exception
OSError: [Errno 2] No such file or directory
```

which I tracked down to line 730 of `funannotate-predict.py` (version 1.5.0-12dd8c7)
```python
GFF2GB = os.path.join(AUGUSTUS_BASE, 'scripts', 'gff2gbSmallDNA.pl')
```

The problem here is that I do not have the `scripts` subdirectory where `augustus` is installed. Again, since I have a previous install of `augustus` that does contain that folder I'll make a symlink and rerun `predict`, which will pick up where it left off before.

```bash
(super_funannotate) [isg4@c21n02 super_funannotate]$ ln -s ~/project/apps/Augustus/scripts/ ./scripts
```

After making all these adjustments everything ran to completion, although I did get an error that `CodyingQuarry` failed to run that has been already been reported in an [issue](https://github.com/nextgenusfs/funannotate/issues/289). I recovered 54,630 protein coding gene models, which seem high. This is primarily driven by GeneMarkES, which found ~68,000 models. I'm going to update `funannotate` to version 1.6.0 (from 1.5.0) because more prediction software has been added and it's more straightforward to pass weights to [EVidenceModeler](https://evidencemodeler.github.io) (EVM). I also want to compare the results of GeneMarkES, which is evidence free, and GeneMarkET, which uses RNAseq data as hints. Hopefully GeneMarkET will produce more fewer models and GeneMark will have less weight as more predictors are given to EVM.

**Updating to `funannotate` version 1.6.0**, which uses `snap` and `glimmerhmm`.
```bash
(super_funannotate) [isg4@c20n04 funannotate]$ conda install -c bioconda snap
(super_funannotate) [isg4@c20n04 funannotate]$ conda install -c bioconda glimmerhmm
(super_funannotate) [isg4@c20n04 funannotate]$ cd super_funannotate
(super_funannotate) [isg4@c20n04 super_funannotate]$ mv funannotate funannotate-1.5.0
(super_funannotate) [isg4@c20n04 super_funannotate]$ git clone https://github.com/nextgenusfs/funannotate.git
```
Nothing else needed to be modified. Now

```bash
(super_funannotate) [isg4@c20n04 super_funannotate]$ cd ~/scratch60/Pamilis_funannotate/TRAIN/
(super_funannotate) [isg4@c20n04 TRAIN]$ mkdir GeneMarkES
(super_funannotate) [isg4@c20n04 TRAIN]$ mkdir GeneMarkET
```

```bash
#!/bin/bash
#SBATCH --job-name=PREDICT
#SBATCH --time=2-00:00:00
#SBATCH -c 20
#SBATCH -p general
#SBATCH --mem=48G
#SBATCH --mail-type=ALL
#SBATCH --mail-user=ian.gilman@yale.edu
#SBATCH --output=predict-%j.out
#SBATCH --error=predict-%j.err
#SBATCH --ntasks-per-node=1

export FUNANNOTATE_DB=/gpfs/ysm/scratch60/isg4/Pamilis_FUNannotate/TRAIN/funannotate_database

funannotate predict --input ../MASK/Final_MASK/Pamilis_FHR.clean.sort.FINALsoftmask.fasta --pasa_gff training/funannotate_train.pasa.gff3 --rna_bam training/funannotate_train.coordSorted.bam --transcript_evidence training/funannotate_train.trinity-GG.fasta --out ./GeneMarkES --species "Portulaca amilis" --cpus 20 --genemark_mode ES --busco_seed_species embryophyta --optimize_augustus --busco_db embryophyta --organism other

funannotate predict --input ../MASK/Final_MASK/Pamilis_FHR.clean.sort.FINALsoftmask.fasta --pasa_gff training/funannotate_train.pasa.gff3 --rna_bam training/funannotate_train.coordSorted.bam --transcript_evidence training/funannotate_train.trinity-GG.fasta --out ./GeneMarkET --species "Portulaca amilis" --cpus 20 --genemark_mode ET --busco_seed_species embryophyta --optimize_augustus --busco_db embryophyta --organism other
```

I recovered slightly different gene models between runs. In hopes of reigning in the number of gene models I reran the code above with an updated `--weights` flag

```bash
 --weights augustus:3 hiq:2 genemark:1 pasa:10 codingquarry:1 snap:1 glimmerhmm:1 proteins:1 transcripts:3
```

that puts more emphasis on `augustus`, `pasa`, and my transcript evidence. Finally, after seeing that the analysis using GeneMarkES with updated weight produced the fewest gene models (which I was hoping for), I'm going to try running another `predict` step that incorporates repeat evidence in `EVM`. See [here](https://github.com/nextgenusfs/funannotate/issues/238#issuecomment-442604465) for more information, but, in brief, the `funannotate` default is to keep repeat information from `EVM` because fungal genomes have very short intergenic regions that can cause `EVM` to confuse dense coding regions with repetitive regions. This was done by rerunning the `predict` step above with the updated weights flag and the `--repeats2evm` flag.

```bash
(super_funannotate) [isg4@farnam2 TRAIN]$ mkdir GeneMarkES_updated_weights_repeats2evm
(super_funannotate) [isg4@farnam2 TRAIN]$ funannotate predict --input ../MASK/Final_MASK/Pamilis_FHR.clean.sort.FINALsoftmask.fasta --pasa_gff training/funannotate_train.pasa.gff3 --rna_bam training/funannotate_train.coordSorted.bam --transcript_evidence training/funannotate_train.trinity-GG.fasta --out ./GeneMarkES_updated_weights_repeats2evm --species "Portulaca amilis" --cpus 20 --genemark_mode ES --busco_seed_species embryophyta --optimize_augustus --busco_db embryophyta --organism other --repeats2evm --weights augustus:3 hiq:2 genemark:1 pasa:10 codingquarry:1 snap:1 glimmerhmm:1 proteins:1 transcripts:3
```

### _\*Update 22 March 2020_
I needed to export my `FUNANNOTATE_DB` and reinstall the repeat databases before running `predict`. It's worth noting here that I accidentally set my original `FUNANNOTATE_DB=/gpfs/ysm/scratch60/isg4/Pamilis_FUNannotate/TRAIN/funannotate_database`, which used an earlier directory (`PamilisFUNannotate` vs `Pamilis_funannotate`). For some reason, even though I can create new databases, the steps of funannotate keep using that original database. I haven't been able to figure out how to cleanly move or reset `FUNANNOTATE_DB` that allows pipeline steps to run, so I've decided to just leave this orphaned directory where it is.

```bash
(super_funannotate) [isg4@c15n02 TRAIN]$ export FUNANNOTATE_DB=/gpfs/ysm/scratch60/isg4/Pamilis_FUNannotate/TRAIN/funannotate_database
(super_funannotate) [isg4@c15n02 TRAIN]$ funannotate setup -i repeats
(super_funannotate) [isg4@c15n02 TRAIN]$ funannotate setup -b embryophyta
```

Then I ran the `predict` batch script above with the following command:
```bash
funannotate predict --input ../MASK/Final_MASK/Pamilis_FHR.clean.sort.FINALsoftmask.fasta --pasa_gff ./Portulaca-amilis.v0-FA1.6.0/training/funannotate_train.pasa.gff3 --rna_bam ./Portulaca-amilis.v0-FA1.6.0/training/funannotate_train.coordSorted.bam --transcript_evidence ./Portulaca-amilis.v0-FA1.6.0/training/funannotate_train.trinity-GG.fasta --out ./Portulaca-amilis.v0-FA1.6.0/ --species "Portulaca amilis v0" --cpus 20 --genemark_mode ET --busco_seed_species embryophyta --optimize_augustus --busco_db embryophyta --organism other --weights augustus:1 hiq:1 genemark:1 pasa:10 codingquarry:0 snap:1 glimmerhmm:1 proteins:1 transcripts:1
```

## Possibly better
```bash
funannotate predict --input ../MASK/Final_MASK/Pamilis_FHR.clean.sort.FINALsoftmask.fasta --pasa_gff ./Portulaca-amilis.v0-FA1.6.0/training/funannotate_train.pasa.gff3 --rna_bam ./Portulaca-amilis.v0-FA1.6.0/training/funannotate_train.coordSorted.bam --transcript_evidence ./Portulaca-amilis.v0-FA1.6.0/training/funannotate_train.trinity-GG.fasta --out ./Portulaca-amilis.v0-FA1.6.0/ --species "Portulaca amilis" --cpus 20 --genemark_mode ET --optimize_augustus --busco_db embryophyta --organism other --weights augustus:1 hiq:5 genemark:1 pasa:10 codingquarry:0 snap:1 glimmerhmm:1 proteins:1 transcripts:1
```

I altered the weights a bit to reflect what I've found in the EVM manual and what other users have tried. It seems like most users give a lot of weight (i.e. 10) to PASA models because they are direct evidence of gene models, while _ab initio_ predictors are weighted lightly (i.e. usually 1). Here is a summary of the weights and evidence passed to `predict` across different analyses.

Analysis name  | Augustus  | HiQ  |  GeneMark | PASA  | CodingQuarry  | SNAP  |  GlimmerHMM | Proteins  |  Transcripts | Max intron size | Repeats
--|---|---|---|---|---|---|---|---|---|---|--
GeneMarkES  | 1  | 2  | 1 (ES)  | 6  | 2  | 1  | 1  | 1  | 1  | 3000  |  excluded  
GeneMarkET  | 1  | 2  | 1 (ET)  | 6  | 2  | 1  | 1  | 1  | 1  | 3000  |  excluded
GeneMarkES + weights 1  | 3  | 2  | 1 (ES)  | 10  | 1  |  1 |  1 |  1 | 3  | 3000  |  excluded
GeneMarkET + weights 1  | 3  | 2  | 1 (ET)  | 10  | 1  |  1 |  1 |  1 | 3  | 3000  |  excluded
GeneMarkES + weights 2  | 3  | 5  | 1 (ES) | 10  | 0  |  1 |  0 |  1 | 3  | 3000  |  excluded
GeneMarkET + weights 2 + repeats  | 3  |  5 | 1 (ET) | 10  | 0  | 1  | 0  | 1  | 3  | 10000  |  included
Final annotation  | 1  | 1  | 1 (ET)  | 10  | 0  | 1  | 1  | 1  | 1  | 10000  |  excluded



Looking at the output from our final `predict` run, we recovered ~300k models.
```bash
(super_funannotate) [isg4@c15n03 TRAIN]$ cat predict-5128113.out
  Feature       Specificity   Sensitivity
-------------------------------------------------------
  nucleotides   96.1%         92.5%
  exons         84.1%         82.5%
  genes         38.2%         36.1%

  Feature       Specificity   Sensitivity
-------------------------------------------------------
  nucleotides   96.3%         92.9%
  exons         85.1%         83.6%
  genes         42.1%         40.6%

  Source       Weight   Count
-------------------------------------------------------
  Augustus     1        38091
  GeneMark     1        73646
  GlimmerHMM   1        84494
  HiQ          1        11410
  pasa         10       27667
  snap         1        68073
  Total        -        303381
-------------------------------------------------------
FUN_026572	Feature begins or ends in gap starting at 4468020
FUN_026574	Feature begins or ends in gap starting at 4469294
FUN_047027	Feature begins or ends in gap starting at 36649341
```

#### 5.1.2 Fixing/dropping gene models
Now I'll fix or drop the 3 gene models that were flagged for errors. To do this I downloaded the `Pamilis_funannotate/TRAIN/Portulaca-amilis.v0-FA1.6.0/predict_results/Portulaca_amilis.gff3` and looked at the flagged models in [mygenomebrowser](https://bbric-pipelines.toulouse.inra.fr/myGenomeBrowser?). Below `FUN_025728` (model numbers vary among analyses) runs into a gap spanned with `N`s, so I'll drop that model.

 <img src="https://github.com/isgilman/finalproject/blob/master/Figures/FUN_025728-broken.png" align="middle" width="500"/>

 This was true of the other two models, so I'll drop those too. In each analysis directory the list of models with errors are in `predict_results/Portulaca_amilis.models-need-fixing.txt`, which needs to be modified so that it contains only on gene model per line with no header or second column.

```bash
(super_funannotate) [isg4@c13n05 predict_results]$ cp Portulaca_amilis.models-need-fixing.txt Portulaca_amilis.models-to-drop.txt
```

Then I edited this file to look like
```bash
FUN_025243
FUN_025245
FUN_044740
```

and ran `fix`
```bash
(super_funannotate) [isg4@c13n05 GeneMarkES]$ funannotate fix -i ./predict_results/Portulaca_amilis.gbk -t ./predict_results/Portulaca_amilis.tbl --drop ./predict_results/Portulaca_amilis.models-to-drop.txt
```

All the above steps were repeated to fix the models in `GeneMarkET`, `GeneMarkES_updated_weights`, `GeneMarkET_updated_weights`, and `GeneMarkES_updated_weights_repeats2evm`. The outputs of `predict` are two directories: `predict_results` and `predict_misc`. The results directory contains all of the primary results that will be carried forward in the annotation pipeline and the misc directory contains intermediate files from the software that was run during the `predict` step.

#### 5.1.3 BUSCOs
# CONVERT TO FIGURE
Within each anlysis' `predict_misc` directory I'll run BUSCO on the resulting proteins.

```bash
(super_funannotate) [isg4@c16n02 GeneMarkES]$ cd predict_misc/
(super_funannotate) [isg4@c16n02 run_busco]$ python super_funannotate/funannotate/util/funannotate-BUSCO2.py -i /gpfs/ysm/scratch60/isg4/Pamilis_funannotate/TRAIN/GeneMarkES/predict_results/Portulaca_amilis.proteins.fa -o busco -l /gpfs/ysm/scratch60/isg4/Pamilis_funannotate/TRAIN/funannotate_database/embryophyta/ -m proteins -c 20 -sp arabidopsis
```

BUSCO (1440 total)  | Raw scaffolds  | ES  | ET  | ES + weights 1 |  ET + weights 1 |  ES + weights 1 + repeats  | ES + weights 2  |  ET + weights 2 + repeats  |  Final annotation
--|---|---|---|---|---|---|---|---|--
Complete (C) | 1291  | 1229  | 1234  | 1229  | 1226  |  1215  |  |  |
Complete single copy (S)  | 1228 | 1148  | 1155  | 1153  | 1150  |  1140  |  |  |  
Complete duplicated (D) | 63 | 81  | 79  | 76  | 76  |  75  |  |  |  
Fragmented (F)  | 29  | 90  | 90  | 91  | 90  |  97  |  |  |  
Missing (M)  | 120  | 121  | 116  | 120  | 124  |  128  |  |  |  

### _\*Update 23 March 2020_
After `predict` finished I recovered the three gene models that needed to be fixed above that must be dropped because they begin or end where gaps have been closed with `N`s. 

```bash
(super_funannotate) [isg4@c15n03 Portulaca-amilis.v0-FA1.6.0]$ printf "FUN_026572\nFUN_026574\nFUN_047027" > predict_results/Portulaca_amilis_v0.models-to-drop.txt
(super_funannotate) [isg4@c15n03 Portulaca-amilis.v0-FA1.6.0]$ funannotate fix -i ./predict_results/Portulaca_amilis_v0.gbk -t ./predict_results/Portulaca_amilis_v0.tbl --drop ./predict_results/Portulaca_amilis_v0.models-to-drop.txt
``` 
### 5.2 Updating gene models
#### 5.2.1 Running `funannotate update`
After removing the problematic models I updated the models using our RNAseq data,

```bash
#!/bin/bash
#SBATCH --job-name=UPDATE
#SBATCH --time=24:00:00
#SBATCH -c 20
#SBATCH -p general
#SBATCH --mem=48G
#SBATCH --mail-type=ALL
#SBATCH --mail-user=ian.gilman@yale.edu
#SBATCH --output=update-%j.out
#SBATCH --error=update-%j.err
#SBATCH --ntasks-per-node=1

export FUNANNOTATE_DB=/gpfs/ysm/scratch60/isg4/Pamilis_FUNannotate/TRAIN/funannotate_database

funannotate update -i ./ --cpus 20 --left ../training/left.fq.gz --right ../training/right.fq.gz --trinity ../training/funannotate_train.trinity-GG.fasta --jaccard_clip --species "Portulaca amilis" --out ./
```

and repeated the `update` step for the three other directories.

### _\*Update 23 March 2020_
Below is the final `update` command, run after fixing the three problematic gene models.

```bash
funannotate update -i Portulaca-amilis.v0-FA1.6.0/ --cpus 20 --left_norm Portulaca-amilis.v0-FA1.6.0/training/normalize/left.norm.fq --right_norm Portulaca-amilis.v0-FA1.6.0/training/normalize/left.norm.fq --trinity Portulaca-amilis.v0-FA1.6.0/training/funannotate_train.trinity-GG.fasta --species "Portulaca amilis" --out Portulaca-amilis.v0-FA1.6.0/ --memory 60G
```

After `update` finished I recoved ~60,000 transcripts that correspond to ~53,00 gene models 

```bash
-------------------------------------------------------
Total Gene Models:	53,094
Total transcripts:	59,789
New Gene Models:	364
No Change:		35,328
Update UTRs:		17,344
Exons Changed:		33
Exons/CDS Changed:	25
Dropped Models:		0
CDS AED:		0.005
mRNA AED:		0.051
-------------------------------------------------------
```

#### 5.2.2 Fixing/dropping gene models
### _\*Update 27 March 2020_
Six more models that need to be fixed because they begin or end in gaps.
- FUN_020494 both spans and ends in a gap
  - Dropped
- FUN_030553 spans two gaps and ends in a gap
  - Dropped
- FUN_039881 spans two gaps and ends in a gap
  - Dropped
- FUN_047566 begins and ends in gaps
  - Dropped
- FUN_051747 begins and ends in gaps
  - Dropped
- FUN_053240 ends in a gap
  - Dropped

I thought it was a bit odd that funannotate's warnings specifically catch models that "begin or end in gaps", and does not say what happens to models that simply span gaps. To do this, I opened up my `.mrna-transcripts.fa` file in a text editor and transformed the interleaved `fasta` into a non-interleaved with two regex commands: 1) search `([ACGTN]\n)` replace `$1`, 2) search `>` replace `\n>`. Then I used `grep` to get the names and counts of the of the models.

```bash
# LOCAL MACHINE #
$ grep -B1 -E "NN+" Portulaca_amilis.mrna-transcripts.fa | awk -F '\n' 'ln ~ /^$/ { ln = "matched"; print $1 } $1 ~ /^--$/ { ln = "" }' > mrnas-spanning-gaps.txt
$ wc -l mrnas-spanning-gaps.txt
     104 mrnas-spanning-gaps.txt
 ```
So 104 predicted mRNAs have gaps. I posted [an issue](https://github.com/nextgenusfs/funannotate/issues/399) about this because there is a chance that these models are okay to include, but I believe dropping them is the better decision. We may be able to validate a gap-spanning model if, when we compare other evidence (e.g. transcript, protein), the gap falls in an intronic region and the model contains all exons. We might be able to assume then that the gap is indeed small enough to disregard in the model. To be safe, I'm going to be dropping all of these models using `funannotate fix`.

```bash
(super_funannotate) [isg4@farnam1 TRAIN]$ funannotate fix -i ./Portulaca-amilis.v0-FA1.6.0/update_results/Portulaca_amilis.gbk -t Portulaca-amilis.v0-FA1.6.0/update_results/Portulaca_amilis.tbl --drop ./Portulaca-amilis.v0-FA1.6.0/update_results/Portulaca_amilis.models-to-drop.txt
```

### 5.3 BUSCOs
Repeating the BUSCO analysis from above but with the results from `update`,

```bash
cd /home/isg4/scratch60/Pamilis_funannotate/TRAIN/GeneMarkES/update_results
python $CONDA_PREFIX/funannotate/util/funannotate-BUSCO2.py -i Portulaca_amilis.proteins.fa -o busco -l /gpfs/ysm/scratch60/isg4/Pamilis_funannotate/TRAIN/funannotate_database/embryophyta/ -m proteins -c 20 -sp arabidopsis
```

which was done for every `predict` directory.

BUSCO (1440 total)  | Raw scaffolds  | ES  | ET  | ES + weights 1 |  ET + weights 1 |  ES + weights 1 + repeats  | ES + weights 2  |  ET + weights 2 + repeats  |  Final annotation
--|---|---|---|---|---|---|---|---|--
Complete (C) | 1291  | 1229  |  1235  |  1232  | 1228  |   |  1224  |  
Complete single copy (S)  | 1228 | 1148  | 1140  | 1135  |  1134  |   | 1130  |  
Complete duplicated (D) | 63 | 81  | 95  |  97  |  94  |  |  94  |  
Fragmented (F)  | 29  | 90  | 91  |  90  |  90  |  |  94  |  
Missing (M)  | 120  | 121  | 114  |  118  |  122  |  |  122  |   

### 5.3 Summary of gene models
# CONVERT TO FIGURE
Below is a table summarizing the number of models that each predictor generated, how many of those passed various filtering steps, and the break down of those models into protein coding or non-protein coding. Columns show different analyses, bold rows trace the number of gene models through each analysis, and italic rows show how the models involved in each step are partitioned when relevant. Note that "HiQ" refers to high-quality Augustus models.

Analysis:  |  ES  |  ET  |  ES + weights 1  |  ET + weights 1  |  ES + weights 1 + repeats  | ES + weights 2 | ET + weights 2 + repeats |  Final annotation
--|---|---|---|---|---|---|---|--
**Pre-`EVM`**  |  **282,439**  |  **287,174**  |  **282,501**  |  **287,104**  |  **284,118**  |  **199,464**  |  **?**  |  
_GeneMark_  |  _68,629_  |  _73,236_  |  _68,629_  |  _73,236_  |  _68,629_  |  _68,629_  | _71,132_  |  
_HiQ_  |  _5,924_  |  _5,924_  |  _5,924_  |  _5,924_  |  _5,924_  | _5,924_  | _6,340_  |  
_pasa_  |  _17,458_  |  _17,458_  |  _17,458_  |  _17,458_  |  _17,458_  |  _17,458_  |  _16,769_  |  
_Augustus_  |  _43,618_  |  _43,618_  |  _43,618_  |  _43,618_  |  _43,618_  |  _43,618_  |  _?_  |  
_GlimmerHMM_  |  _82,988_  |  _83,116_  |  _83,050_  |  _83,046_  |  _82,995_  |  _0_  |  _0_  |  
_snap_  |  _63,822_  |  _63,822_  |  _63,822_  |  _63,822_  |  _63,822_  |  _63,835_  |  _59,681_  |  
**Post-`EVM`**  |  **62,974**  |  **65,036**  |  **50,574**  |  **50,820**  |  **49,541**  | **49,376**  |  **48,341**  |  
Removed  |  13,815  |  14,692  |  5,468  |  5,593  |  4,722  |  4,738  |  4,556  |  
_Too short_  |  _27_  |  _25_  |  _5_  |  _5_  |  _6_  |  _4_  |  _3_  |  
_Gap spanning_  |  _238_  |  _221_  |  _628_  |  _621_  |  _597_  |  _632_  |  _579_  |  
_TEs_  |  _15,159_  |  _16,530_  |  _5,201_  |  _5,396_  |  _4,210_  |  _4,212_  |  _4,059_  |  
_tRNAs (valid)_  |  _1,369 (1,158)_  |  _1,369 (1,166)_  |  _1,369 (1,140)_  |  _1,369 (1,137)_  |  _1,369 (1,147)_  |  _(1,131)_  |  _1,369 (1,138)_  |  
**Post-`predict`**  |  **50,317**  |  **51,510** |  **46,246**  |  **46,364**  |  **45,966**  |  **45,769**  |  **43,785**  |  
Needed repair/drop  |  3  |  2  |  4  |  4   |  4  |  4  |  3  |  
**Pre-`update`**  |  **50,314**  |  **51,508**  |  **46,239**   |  **46,360**  |  **45,962**  |  **45,765**  | **44,920**  |  
_Protein coding_  |  _49,159_  | _50,344_  |  _45,106_  | _45,227_  |  _44,819_  |  _44,638_  |  _43,785_  |  
_Non-coding_  |  _1,155_  |  _1,163_  | _1,136_  |  _1,133_  |  _1,143_  |  _1,127_  |  _1,135_  |  
**Final gene models**  |  **50,314**  |  **51,548**  |  **46,291**  |  **46,408**  |  **46,056**  |  **45,381**  |  **45,149**  |  
New gene models  |  0  |  63  |  71  |  69  |  171  |  77  |  347  |  
No change  |  50,314  |  39,068  |  34,317  |  34,407  |  34,191  |  33,949  |  33,232  |  
Update UTRs  |  0  |  12,388  |  11,879  |  11,908  |  11,663  |  11,782  |  11,543  |  
Exons changed  |  0  |  28  | 22  |  23  |  27  |  22  |  27  |  
Exons/CDS changed  |  0  |  1  |  2  |  1  |  4  |  1  |  0  |  
Dropped models  |  0  |  0  |  0  |  0  |  0  |  0  |  0  |  
CDS AED  |  0.000  |  0.002  |  0.002  |  0.002  |  0.003  |  0.002  |  0.004  |  
mRNA AED  |  0.000  |  0.030  |  0.032  |  0.032  |  0.033  |  0.033  |  0.037  |  

Note that after running `update` with the ES + weights 2 settings I had to drop 2 more models. This resulted in 45,059 protein coding and 1,125 tRNA genes. I was mainly interested in how the inclusion/exclusion of transcripts to GeneMark would affect the number of models recovered, as well as the weights passed to EvidenceModeler. Overall, the various analyses find ~45,000-50,000 gene models, although there is variation in which stage of the pipeline drops more models. For example, many more models are found when running `predict` with the default weights than with my updated weights, but many more of those models (~2/3) are then removed after being classified as transposable elements. However, I have not been able to figure out why the `update` step of the GeneMarkES with default weights did not make a single edit to any model; this seems suspicious.

## 6. Functional annotation
The last step in genome annotation is just that, _annotation_. `funannotate` will find Pfam domains, CAZYmes, secreted proteins, proteases (MEROPS), and BUSCO groups by default, but additional databases will increase and bolster functional annotations. Specifically, [InterProScan](https://www.ebi.ac.uk/interpro/) and [eggNOG](http://eggnogdb.embl.de/#/app/home) data can be passed to `funannotate`, but are best run outside of the `funannotate` pipeline.

### 6.1 Installing eggNOG and InterProScan

```bash
(super_funannotate) [isg4@farnam2 apps]$ git clone https://github.com/eggnogdb/eggnog-mapper.git
(super_funannotate) [isg4@farnam2 apps]$ cd eggnog-mapper/
(super_funannotate) [isg4@c13n07 eggnog-mapper]$ python download_eggnog_data.py
```

Then go through the necessary eggNOG prompts. I forgot that I had an install of eggNOG from my `conda` install of `funannotate` but the version I downloaded is much newer (v1.0.3 vs v0.12.7), so I'll stick with my more recent install. Next, [installing InterProScan](https://github.com/ebi-pf-team/interproscan/wiki/HowToDownload).

```bash
(super_funannotate) [isg4@c13n07 apps]$ mkdir interproscan
(super_funannotate) [isg4@c13n07 apps]$ cd interproscan/
(super_funannotate) [isg4@c13n07 interproscan]$ wget ftp://ftp.ebi.ac.uk/pub/software/unix/iprscan/5/5.35-74.0/interproscan-5.35-74.0-64-bit.tar.gz
--2019-07-02 14:21:26--  ftp://ftp.ebi.ac.uk/pub/software/unix/iprscan/5/5.35-74.0/interproscan-5.35-74.0-64-bit.tar.gz
(super_funannotate) [isg4@c13n07 interproscan]$ wget ftp://ftp.ebi.ac.uk/pub/software/unix/iprscan/5/5.35-74.0/interproscan-5.35-74.0-64-bit.tar.gz.md5
--2019-07-02 14:43:48--  ftp://ftp.ebi.ac.uk/pub/software/unix/iprscan/5/5.35-74.0/interproscan-5.35-74.0-64-bit.tar.gz.md5
(super_funannotate) [isg4@c13n07 interproscan]$ md5sum -c interproscan-5.35-74.0-64-bit.tar.gz.md5
(super_funannotate) [isg4@c13n07 interproscan]$ tar -pxvzf interproscan-5.35-74.0-64-bit.tar.gz
```

It's a good idea to run the `md5sum` check on files this large, as noted in the installation guides. Now for the InterProScan-associated Panther modules.

```bash
(super_funannotate) [isg4@c16n03 interproscan]$ cd interproscan-5.35-74.0/data/
(super_funannotate) [isg4@c16n03 data]$ wget ftp://ftp.ebi.ac.uk/pub/software/unix/iprscan/5/data/panther-data-14.1.tar.gz
(super_funannotate) [isg4@c16n03 data]$ wget ftp://ftp.ebi.ac.uk/pub/software/unix/iprscan/5/data/panther-data-14.1.tar.gz.md5
(super_funannotate) [isg4@c16n03 data]$ md5sum -c panther-data-14.1.tar.gz.md5
(super_funannotate) [isg4@c16n03 data]$ tar -pxvzf panther-data-14.1.tar.gz
```

After install InterProScan and Panther, I realized that I'm using in an incompatible Java version from `funannotate`.

```bash
(super_funannotate) [isg4@c16n03 interproscan-5.35-74.0]$ ./interproscan.sh
Java version 1.8 is required to run InterProScan.
Detected version 11.0
Please install the correct version.
```

I'll need to create a new `conda` environment to run these programs.

```bash
(super_funannotate) [isg4@c16n03 interproscan-5.35-74.0]$ conda activate base
(base) [isg4@c16n03 interproscan-5.35-74.0]$ conda create --name interproscan python=3 numpy pandas scipy matplotlib seaborn natsort scikit-learn psutil biopython requests
(base) [isg4@c16n03 interproscan-5.35-74.0]$ conda activate interproscan
(interproscan) [isg4@c16n03 interproscan-5.35-74.0]$ conda install -c bioconda java-jdk
```

Now running `./interproscan.sh` from my InterProScan directory gives the help menu as expected. I'll add [Phobius](http://phobius.sbc.su.se/instructions.html). After locally downloading Phobius, I sent it to the appropriate directory within InterProScan, then extract it and move the resulting directory (which extracts to `tmp/tmpiymRSP/phobius/` for some strange reason) to where InterProScan can recognize it.

```bash
# On my Mac
➜  ~ $ rsync -av ~/Downloads/phobius101_linux.tar.gz isg4@farnam.hpc.yale.edu:/home/isg4/project/apps/interproscan/interproscan-5.35-74.0/bin
# On Yale HPC farnam
(interproscan) [isg4@c16n03 signalp]$ cd ..
(interproscan) [isg4@c16n03 bin]$ tar -xzvf phobius101_linux.tar.gz
(interproscan) [isg4@c16n03 bin]$ cp tmp/tmpiymRSP/phobius/* phobius/1.01/
```

And I'll create symlinks to eukaryotic [SignalP 4](http://www.cbs.dtu.dk/services/SignalP-4.0/background/) and [TMHMM](http://www.cbs.dtu.dk/services/TMHMM/), which I've previsouly installed.

```bash
(interproscan) [isg4@c16n03 bin]$ cd signalp
(interproscan) [isg4@c16n03 signalp]$ rm -r 4.1/
(interproscan) [isg4@c16n03 signalp]$ ln -s ~/project/apps/signalp-4.1/ 4.1
(interproscan) [isg4@c16n03 signalp]$ cd ../../
(interproscan) [isg4@c16n03 interproscan-5.35-74.0]$ ln -s ~/project/apps/tmhmm-2.0c/bin/decodeanhmm.Linux_x86_64 bin/tmhmm/2.0c/decodeanhmm
(interproscan) [isg4@c16n03 interproscan-5.35-74.0]$ ln -s ~/project/apps/tmhmm-2.0c/lib/TMHMM2.0.model data/tmhmm/2.0c/TMHMM2.0c.model
```

If you're installing SignalP for the first time, remember to edit line 13 in `signalp` so that it reflects your path to SignalP; for me this became

```perl
    $ENV{SIGNALP} = '/home/isg4/project/apps/signalp-4.1';
```

Running `./interproscan.sh` from my InterProScan directory now shows that I have all available analyses, but I'll run the test datasets to verify that it's working.

```bash
(interproscan) [isg4@c16n03 interproscan-5.35-74.0]$ ./interproscan.sh -i test_proteins.fasta -f tsv -dp
```

I added the `-dp` flag to disable precalculated lookup because the server is temporarily down (as of 3 July 2019 10:26AM) and I have not preconfigured a local server.

### 6.2 Annotation with InterProScan
I'll create an annotation directory with a similar structure to the training/predicting directory.

```bash
(interproscan) [isg4@c16n03 interproscan-5.35-74.0]$ cd ~/scratch60/Pamilis_funannotate/
(interproscan) [isg4@c16n03 Pamilis_funannotate]$ mkdir ANNOTATE
(interproscan) [isg4@c16n03 Pamilis_funannotate]$ cd ANNOTATE/
(interproscan) [isg4@c15n11 ANNOTATE]$ mkdir -p GeneMarkES/InterProScan GeneMarkET/InterProScan GeneMarkES_updated_weights/InterProScan GeneMarkET_updated_weights/InterProScan GeneMarkES_updated_weights_repeats2evm/InterProScan
```

InterProScan doesn't currently support parallelization on with the SLURM scheduler, so many people split up their protein files into batches of 1,000 or so proteins per file using `split`. However, mine are interleaved and would require a little wrangling to divide them into even batches and combine the results, so I'll do the lazy thing and do a test run of InterProScan on my entire file in a batch file to gauge if it prohibitively slow.

```bash
#!/bin/bash
#SBATCH --job-name=INTERPROSCAN
#SBATCH --time=24:00:00
#SBATCH -c 20
#SBATCH -p general
#SBATCH --mem=36G
#SBATCH --mail-type=ALL
#SBATCH --mail-user=ian.gilman@yale.edu
#SBATCH --output=interproscan-%j.out
#SBATCH --error=interproscan-%j.err
#SBATCH --ntasks-per-node=1

conda activate interproscan

~/project/apps/interproscan/interproscan-5.35-74.0/interproscan.sh -i ../TRAIN/GeneMarkES/update_results/Portulaca_amilis.proteins.fa -d GeneMarkES/InterProScan --tempdir GeneMarkES/InterProScan/tmp/ -dp -f XML -goterms -dra
```

InterProScan took about a day to run, which isn't horrible, so I queued up four more jobs just as the one above for the remaining analyses. The main output from this is `Portulaca_amilis.proteins.fa.xml`, which contains our annotations. The `tmp` directories created should be empty if everything ran to completion.

### _\*Update 30 March 2020_
As above, I'll switch to the `interproscan` environment and copy the directory hierachary.

```bash
(super_funannotate) [isg4@c20n01 ~]$ conda activate interproscan
(interproscan) [isg4@c13n04 ~]$ mkdir -p scratch60/Pamilis_funannotate/ANNOTATE/Portulaca-amilis.v0-FA1.6.0/InterProScan
(interproscan) [isg4@c13n04 ~]$ cd scratch60/Pamilis_funannotate/
```

Now I'll run the following `interproscan.sh` command in batch file, as before.
```bash
~/project/apps/interproscan/interproscan-5.35-74.0/interproscan.sh -i ./Portulaca-amilis.v0-FA1.6.0/update_results/Portulaca_amilis.proteins.fa -d ./Portulaca-amilis.v0-FA1.6.0/InterProScan --tempdir ./Portulaca-amilis.v0-FA1.6.0/InterProScan/tmp/ -dp -f XML -goterms -dra
```

### 6.3 Annotation with eggNOG
First set up the output directories,

```bash
(super_funannotate) [isg4@c15n11 ANNOTATE]$ mkdir GeneMarkES/eggNOG GeneMarkET/eggNOG GeneMarkES_updated_weights/eggNOG GeneMarkET_updated_weights/eggNOG GeneMarkES_updated_weights_repeats2evm/eggNOG
```
then run a similar batch file to InterProScan.

```bash
#!/bin/bash
#SBATCH --job-name=EGGNOG
#SBATCH --time=2-00:00:00
#SBATCH -c 12
#SBATCH -p general
#SBATCH --mem=16G
#SBATCH --mail-type=ALL
#SBATCH --mail-user=ian.gilman@yale.edu
#SBATCH --output=eggnog-%j.out
#SBATCH --error=eggnog-%j.err
#SBATCH --ntasks-per-node=1


python ~/project/apps/eggnog-mapper/emapper.py -i ../TRAIN/GeneMarkES/update_results/Portulaca_amilis.proteins.fa --target_orthologs all -o ./GeneMarkES/eggNOG -m diamond --cpu 12

python ~/project/apps/eggnog-mapper/emapper.py -i ../TRAIN/GeneMarkET/update_results/Portulaca_amilis.proteins.fa --target_orthologs all -o ./GeneMarkET/eggNOG/ -m diamond --cpu 12

python ~/project/apps/eggnog-mapper/emapper.py -i ../TRAIN/GeneMarkES_updated_weights/update_results/Portulaca_amilis.proteins.fa --target_orthologs all -o ./GeneMarkES_updated_weights/eggNOG/ -m diamond --cpu 12

python ~/project/apps/eggnog-mapper/emapper.py -i ../TRAIN/GeneMarkET_updated_weights/update_results/Portulaca_amilis.proteins.fa --target_orthologs all -o ./GeneMarkET_updated_weights/eggNOG/ -m diamond --cpu 12

python ~/project/apps/eggnog-mapper/emapper.py -i ../TRAIN/GeneMarkES_updated_weights_repeats2evm/update_results/Portulaca_amilis.proteins.fa --target_orthologs all -o ./GeneMarkES_updated_weights_repeats2evm/eggNOG/ -m diamond --cpu 12
```

The main output from these analyses the we're concerned about are the `eggNOG.emapper.annotations` files. We'll feed these into `funannotate annotate` next.


### _\*Update 30 March 2020_
First switch back to `super_funannotate` and then create a new directory for eggNOG.

```bash
(interproscan) [isg4@c13n04 Pamilis_funannotate]$ conda activate super_funannotate
(super_funannotate) [isg4@c13n04 Pamilis_funannotate]$ mkdir ANNOTATE/Portulaca-amilis.v0-FA1.6.0/eggNOG
```

And then run the following in a similar eggNOG batch script.

```bash
~/project/apps/eggnog-mapper/emapper.py -i TRAIN/Portulaca-amilis.v0-FA1.6.0/update_results/Portulaca_amilis.proteins.fa --target_orthologs all -o ./ANNOTATE/Portulaca-amilis.v0-FA1.6.0/eggNOG/ -m diamond --cpu 20
```

Be careful not to overlook the eggNOG results, mine ended up being created as `.emapper.annotations` and `.emapper.seed_orthologs`, so I didn't notice them initially.


### 6.4 Final annotation with FUNannotate
Now that we have InterProScan and eggNOG annotations, we'll feed these into `funannotate annotate`, which will
- parse the protein-coding models and identify Pfam domains, CAZYmes, secreted proteins, proteases (MEROPS), and BUSCO groups
- generate additional InterPro terms and GO ontology
- add Eggnog annotations and COGs will be added to the functional annotation
- parse UniProtKb/SwissProt searches with Eggnog-mapper searches to generate gene names and product descriptions

The behavior of this command is a little funny with respect to the directory hierarchy required of input and output locations, see  [issue 302](https://github.com/nextgenusfs/funannotate/issues/302). I ran each `annotate` step from the directory in which my `predict_results` and `update_results` directories exist because `annotate` relies on being able to find them. Here is one of the commands.

```bash
#!/bin/bash
#SBATCH --job-name=ANNOTATE
#SBATCH --time=6:00:00
#SBATCH -c 20
#SBATCH -p general
#SBATCH --mem=36G
#SBATCH --mail-type=ALL
#SBATCH --mail-user=ian.gilman@yale.edu
#SBATCH --output=annotate-%j.out
#SBATCH --error=annotate-%j.err
#SBATCH --ntasks-per-node=1

export FUNANNOTATE_DB=/gpfs/ysm/scratch60/isg4/Pamilis_FUNannotate/TRAIN/funannotate_database

funannotate annotate -i ./ --eggnog ../../ANNOTATE/GeneMarkES_updated_weights/eggNOG/emapper.annotations --iprscan ../../ANNOTATE/GeneMarkES_updated_weights/InterProScan/Portulaca_amilis.proteins.fa.xml --busco_db embryophyta --cpus 20
```
After `annotate` finished there is a BUSCO (protein) summary in `annotate_misc/run_busco/short_summary_busco.txt`.

BUSCO (1440 total)  | Raw scaffolds  | ES  | ET  | ES + weights  |  ET + weights  |  ES + weights + repeats  
--|---|---|---|---|---|---
Complete (C) | 1291  | 1229  | 1235  | 1232  | 1228  |  1224  
Complete single copy (S)  | 1228 | 1148  | 1140  | 1135  | 1134  |  1130  
Complete duplicated (D) | 63 | 81  |  95 | 97  | 94  |  94  
Fragmented (F)  | 29  | 90  |  91 | 90  | 90  |  94  
Missing (M)  | 120  | 121  | 114  | 118  | 122  |  122  

### _\*Update 8 April 2020_
Since this is the final annotation (woohoo!), it's time to use an NCBI submission template file. The NCBI has a strange organization of information, and although there is a distinct template for "Plant sample", since this is whole genome sequence, I'll be using "Genome, metagenome or marker sequences (MIxS compliant)"/"Eukaryotic Genomic Sequences (MIGS)". I downloaded the `.tsv` version of the template (`MIGS.eu.5.0.tsv`), and put it in my `update_results` directory.

When I tried running `funannotate annotate`, I got an error that the datatbases were not set up correctly,

```bash
Database files not found in /gpfs/ysm/scratch60/isg4/Pamilis_FUNannotate/TRAIN/funannotate_database, run funannotate database and/or funannotate setup
```

so I forced an update of the databases with `funannotate setup -i all -f`, but the problem persisted. I found another user had posted [an issue](https://github.com/nextgenusfs/funannotate/issues/331) about this, and found that the problem was that the `dbCAN.hmm.h3p` and `Pfam-A.hmm.h3p` files were missing. I followed their advice and deleted the existing index files (`.h3i`) and used `hmmpress` to reinstall the missing files,

```bash
(super_funannotate) [isg4@c22n02 funannotate_database]$ cd $FUNANNOTATE_DB/
(super_funannotate) [isg4@c22n02 funannotate_database]$ rm Pfam-A.hmm.h3i dbCAN.hmm.h3i
(super_funannotate) [isg4@c22n02 funannotate_database]$ hmmpress Pfam-A.hmm
(super_funannotate) [isg4@c22n02 funannotate_database]$ hmmpress dbCAN.hmm
```

which resulted in all the necessary files. After I got that working I ran into another problem: the BUSCO results file was not being written. I traced this back to the `runBUSCO` function in [`library.py`](https://github.com/nextgenusfs/funannotate/blob/4aa2602cb50aeed54121aa51f8eeb5fbbdd69a54/funannotate/library.py#L4478), which is a wrapper for BUSCO. I recreated the command 

```bash
 (super_funannotate) [isg4@c22n02 Portulaca-amilis.v0-FA1.6.0]$ python $CONDA_PREFIX/funannotate/util/funannotate-BUSCO2.py -i ./annotate_misc/genome.proteins.fasta -m proteins -l $FUNANNOTATE_DB/embryophyta -o busco -c 20 -f
 ```

and found that the problem is that I'm missing the `hmm` files in my BUSCO database (`$FUNANNOTATE_DB/embryophyta/hmms`). Recreating the database with `funannoate setup` didn't fix the issue, so I decided to lift my BUSCOv4 results and place them where funannotate is looking during this stage. I did this in `ipython`, using [the parse and reformat section of `runBUSCO`](https://github.com/nextgenusfs/funannotate/blob/4aa2602cb50aeed54121aa51f8eeb5fbbdd69a54/funannotate/library.py#L4484).

```python
with open("~/scratch60/Pamilis_funannotate/TRAIN/Portulaca-amilis.v0-FA1.6.0/annotate_misc/annotations.busco.txt", "w+") as out:
    with open("~/scratch60/Pamilis_funannotate/TRAIN/Portulaca-amilis.v0-FA1.6.0/BUSCO/update/logs/run_embryophyta_odb10/full_tables.tsv", "r") as busco:
        for line in busco:
            if line.startswith('#'):
                continue
            col = line.split('\t')
            # if diploid these should show up, but problematic for drawing trees....
            if col[1] == 'Complete' or col[1] == 'Duplicated':
                out.write("%s\tnote\tBUSCO:%s\n" % (col[2], col[0]))
```

This left me with a correctly formatted `annotations.busco.txt` file,

```bash
(super_funannotate) [isg4@c22n02 annotate_misc]$ head annotations.busco.txt
FUN_023894-T1	note	BUSCO:2at3193
FUN_023894-T4	note	BUSCO:2at3193
FUN_034148-T1	note	BUSCO:5at3193
FUN_034148-T2	note	BUSCO:5at3193
FUN_034148-T3	note	BUSCO:5at3193
FUN_016865-T1	note	BUSCO:23at3193
FUN_016865-T4	note	BUSCO:23at3193
FUN_002334-T1	note	BUSCO:79at3193
FUN_051613-T1	note	BUSCO:241at3193
FUN_051613-T2	note	BUSCO:241at3193
```

and my final `annotate` script (below) ran to completion and parsed the BUSCO annotations.

```bash
(super_funannotate) [isg4@c19n03 TRAIN]$  funannotate annotate -i /gpfs/ysm/scratch60/edwards/isg4/Pamilis_funannotate/TRAIN/Portulaca-amilis.v0-FA1.6.0/ --eggnog /gpfs/ysm/scratch60/edwards/isg4/Pamilis_funannotate/ANNOTATE/Portulaca-amilis.v0-FA1.6.0/eggNOG/emapper.annotations --iprscan /gpfs/ysm/scratch60/edwards/isg4/Pamilis_funannotate/ANNOTATE/Portulaca-amilis.v0-FA1.6.0/InterProScan/Portulaca_amilis.proteins.fa.xml --busco_db embryophyta --cpus 20 --species "Portulaca amilis" --sbt /gpfs/ysm/scratch60/edwards/isg4/Pamilis_funannotate/TRAIN/Portulaca-amilis.v0-FA1.6.0/update_results/MIGS.eu.5.0.tsv
```

# Scratch
Trying 
```bash
/gpfs/ysm/project/edwards/isg4/conda_envs/funannotate/bin/python /gpfs/ysm/project/edwards/isg4/conda_envs/funannotate/lib/python2.7/site-packages/funannotate/aux_scripts/tbl2asn_parallel.py -i Portulaca-amilis.v0-FA1.6.0/annotate_misc/tbl2asn/genome.tbl -f Portulaca-amilis.v0-FA1.6.0/annotate_misc/tbl2asn/genome.fsa -o Portulaca-amilis.v0-FA1.6.0/annotate_misc/tbl2asn --sbt Portulaca-amilis.v0-FA1.6.0/update_results/MIGS.eu.5.0.tsv -d discrepency.report.txt -v 1 -c 20 -s "Portulaca amilis"
```

This seemed to work.

Now editting lines in `tbl2asn_parallel.py`

```bash
[05/11/20 11:42:48]: ERROR: GBK file conversion failed, tbl2asn parallel script has died
(funannotate) [isg4@c14n02 TRAIN]$  /gpfs/ysm/project/edwards/isg4/conda_envs/funannotate/bin/python /gpfs/ysm/project/edwards/isg4/conda_envs/funannotate/lib/python2.7/site-packages/funannotate/aux_scripts/tbl2asn_parallel.py -i Portulaca-amilis.v0-FA1.6.0/annotate_misc/tbl2asn/genome.tbl -f Portulaca-amilis.v0-FA1.6.0/annotate_misc/tbl2asn/genome.fsa -o Portulaca-amilis.v0-FA1.6.0/annotate_misc/tbl2asn --sbt Portulaca-amilis.v0-FA1.6.0/update_results/MIGS.eu.5.0.tsv -d discrepency.report.txt -s Portulaca_amilis -t -l paired-ends -v 1 -c 20
usage: tbl2asn_parallel.py [-h] -i INPUT -f FASTA -s SPECIES -o OUT --sbt SBT
                           [--isolate ISOLATE] [--strain STRAIN] [-c CPUS] -d
                           DISCREP [-t TBL2ASN] [-v VERSION]
tbl2asn_parallel.py: error: argument -t/--tbl2asn: expected one argument
```

Something is going wrong with the `-t` argument to `tbl2asn_parallel` and I think it's that `argparse.ArgumentParser` is not handling an argument with spaces in it correctly.


Thanks again for the help, I've made a little progress on this issue but haven't gotten `annotate` to complete. At your advice I checked `tbl2asn` and it was giving me the "over 1 year old" error. I've already made an installation of the latest version of funannotate (1.7.4), and got the same issue because condos version of `tbl2asn` is 25.7, but the most recent version from NCBI is 25.8. 

I copied the new version into `conda_envs/funannotate/bin/`, which works, but this resulted in a problem with `tbl2asn_parallel.py`:

```bash
/gpfs/ysm/project/edwards/isg4/conda_envs/funannotate/bin/python /gpfs/ysm/project/edwards/isg4/conda_envs/funannotate/lib/python2.7/site-packages/funannotate/aux_scripts/tbl2asn_parallel.py -i Portulaca-amilis.v0-FA1.6.0/annotate_misc/tbl2asn/genome.tbl -f Portulaca-amilis.v0-FA1.6.0/annotate_misc/tbl2asn/genome.fsa -o Portulaca-amilis.v0-FA1.6.0/annotate_misc/tbl2asn --sbt Portulaca-amilis.v0-FA1.6.0/update_results/MIGS.eu.5.0.tsv -d discrepency.report.txt -s Portulaca_amilis -t -l paired-ends -v 1 -c 20
usage: tbl2asn_parallel.py [-h] -i INPUT -f FASTA -s SPECIES -o OUT --sbt SBT
                           [--isolate ISOLATE] [--strain STRAIN] [-c CPUS] -d
                           DISCREP [-t TBL2ASN] [-v VERSION]
tbl2asn_parallel.py: error: argument -t/--tbl2asn: expected one argument
``` 

I thought this might have to do with `args.tbl2asn` in `annotate.py` because `args.tbl2asn` itself contains a flag and a space (default=`-l paired-ends`)




## To do list
- Merge repeat and gene model annotations
- Syntenty stuff
  - https://github.com/tanghaibao/jcvi/wiki/MCscan-(Python-version)
  - See [Zao and Schranz (2019)](https://www.pnas.org/content/116/6/2165)
- Use `compare` feature of `funannotate` to compare _Portulaca_ to beet and pineapple genomes
- Get into GenBank format for submission
- Submit product report to `funannotate`
- Do more fragmented genes in annotations means that some parts of genes didn't receive annotations?
- Which genes are missing between annotations?

## Appendix
### A1: References
For pieces of software that link multiple underlying analyses I'll only provide references to those pieces of software that I used, installed, and/or mentioned directly.

- Abrusán G., Grundmann N., DeMester L., Makalowski W. 2009. TEclass--a tool for automated classification of unknown eukaryotic transposable elements. _Bioinformatics_. 25:1329–1330. **| TEclass**
- Bao W., Kojima K.K., Kohany O. 2015. Repbase Update, a database of repetitive elements in eukaryotic genomes. _Mob DNA_. 6:11.
- Besemer J., Borodovsky M. 2005. GeneMark: web software for gene finding in prokaryotes, eukaryotes and viruses. _Nucleic Acids Res_. 33:W451–4. **| GeneMark**
- Ding S., Li X., Wang N., Cameron S.L., Mao M., Wang Y., Xi Y., Yang D. 2015. The Phylogeny and Evolutionary Timescale of Muscoidea (Diptera: Brachycera: Calyptratae) Inferred from Mitochondrial Genomes. _PLoS ONE_. 10:e0134170.
- Haas B.J., Delcher A.L., Mount S.M., Wortman J.R., Smith R.K., Hannick L.I., Maiti R., Ronning C.M., Rusch D.B., Town C.D., Salzberg S.L., White O. 2003. Improving the Arabidopsis genome annotation using maximal transcript alignment assemblies. _Nucleic Acids Res_. 31:5654–5666. **| PASA**
- Haas B.J., Salzberg S.L., Zhu W., Pertea M., Allen J.E., Orvis J., White O., Robin C.R., Wortman J.R. 2008. Automated eukaryotic gene structure annotation using EVidenceModeler and the Program to Assemble Spliced Alignments. _Genome Biology_. 9:R7. **| Evidence Modeler**
- Hubley R., Finn R.D., Clements J., Eddy S.R., Jones T.A., Bao W., Smit A.F.A., Wheeler T.J. 2016. The Dfam database of repetitive DNA families. _Nucleic Acids Res_. 44:D81–9.
- Huerta-Cepas J., Forslund K., Coelho L.P., Szklarczyk D., Jensen L.J., Mering von C., Bork P. 2017. Fast Genome-Wide Functional Annotation through Orthology Assignment by eggNOG-Mapper. _Mol. Biol. Evol_. 34:2115–2122. **| eggNOG-mapper**
- Jones P., Binns D., Chang H.-Y., Fraser M., Li W., McAnulla C., McWilliam H., Maslen J., Mitchell A., Nuka G., Pesseat S., Quinn A.F., Sangrador-Vegas A., Scheremetjew M., Yong S.-Y., Lopez R., Hunter S. 2014. InterProScan 5: genome-scale protein function classification. _Bioinformatics_. 30:1236–1240. **| InterProScan 5**
- Käll L., Krogh A., Sonnhammer E.L.L. 2004. A combined transmembrane topology and signal peptide prediction method. _J. Mol. Biol_. 338:1027–1036. **| Phobius**
- Konig S., Lars Romoth, and Mario Stanke. (2017). Comparative Genome Annotation. In Setubal J.C., Stoye J., and Stadler P.F. _Comparative Genomics_. New York, NY: Humana Press.
- Korf I. 2004. Gene finding in novel genomes. _BMC Bioinformatics_. 5:59. **| SNAP**
- Krogh A., Larsson B., Heijne von G., Sonnhammer E.L. 2001. Predicting transmembrane protein topology with a hidden Markov model: application to complete genomes. _J. Mol. Biol_. 305:567–580. **| TMHMM**
- Majoros W.H., Pertea M., Salzberg S.L. 2004. TigrScan and GlimmerHMM: two open source ab initio eukaryotic gene-finders. _Bioinformatics_. 20:2878–2879. **| GlimmerHMM**
- Matasci N., Hung L.-H., Yan Z., Carpenter E.J., Wickett N.J., Mirarab S., Nguyen N., Warnow T., Ayyampalayam S., Barker M., Burleigh J.G., Gitzendanner M.A., Wafula E., Der J.P., dePamphilis C.W., Roure B., Philippe H., Ruhfel B.R., Miles N.W., Graham S.W., Mathews S., Surek B., Melkonian M., Soltis D.E., Soltis P.S., Rothfels C., Pokorny L., Shaw J.A., DeGironimo L., Stevenson D.W., Villarreal J.C., Chen T., Kutchan T.M., Rolf M., Baucom R.S., Deyholos M.K., Samudrala R., Tian Z., Wu X., Sun X., Zhang Y., Wang J., Leebens-Mack J., Wong G.K.-S. 2014. Data access for the 1,000 Plants (1KP) project. _Gigascience_. 3:17.
- Petersen T.N., Brunak S., Heijne von G., Nielsen H. 2011. SignalP 4.0: discriminating signal peptides from transmembrane regions. _Nature Methods_. 8:785–786. **| SignalP 4.0**
- Roach M.J., Schmidt S.A., Borneman A.R. 2018. Purge Haplotigs: allelic contig reassignment for third-gen diploid genome assemblies. _BMC Bioinformatics_. 19:1–10. **| Purge Haplotigs**
- Simão F.A., Waterhouse R.M., Ioannidis P., Kriventseva E.V., Zdobnov E.M. 2015. BUSCO: assessing genome assembly and annotation completeness with single-copy orthologs. _Bioinformatics_. 31:3210–3212. **| BUSCO**
- Smit A. F. A., R. Hubley, P. Green. RepeatMasker Open-4.0. 2013-2015 <http://www.repeatmasker.org>. **| Repeat masker**
- Smit A. F. A., R. Hubley. RepeatModeler Open-1.0. 2008-2015 <http://www.repeatmasker.org>. **| Repeat modeler**
- Stanke M., Diekhans M., Baertsch R., Haussler D. 2008. Using native and syntenically mapped cDNA alignments to improve de novo gene finding. _Bioinformatics_. 24:637–644. **| Augustus**
- Thomas G.W.C., Hahn M.W. 2019. Referee: Reference assembly quality scores. _Genome Biol Evol_. 11:1483–1486. **| Referee**
- Wang B., Tseng E., Regulski M., Clark T.A., Hon T., Jiao Y., Lu Z., Olson A., Stein J.C., Ware D. 2016. Unveiling the complexity of the maize transcriptome by single-molecule long-read sequencing. _Nature Communications_. 7:1–13.
- Yandell M., Ence D. 2012. A beginner's guide to eukaryotic genome annotation. _Nat Rev Genet_. 13:1–14.


### A2: Environment details
#### A2.1 `conda` environment `super_funannotate`
```bash
# Name                    Version                   Build  Channel
argtable2                 2.13                          0    etetoolkit
asn1crypto                0.24.0                py27_1003    conda-forge
atk                       2.25.90           hb9dd440_1002    conda-forge
augustus                  3.2.3           pl526hcfae127_5    bioconda
backports                 1.0                        py_2    conda-forge
backports.functools_lru_cache 1.5                        py_1    conda-forge
backports_abc             0.5                        py_1    conda-forge
bamtools                  2.4.1                         1    bioconda
bedtools                  2.28.0               hdf88d34_0    bioconda
binutils_impl_linux-64    2.31.1               h6176602_1
binutils_linux-64         2.31.1               h6176602_6
biopython                 1.73             py27h14c3975_0    conda-forge
blast                     2.7.1                h4422958_6    bioconda
blat                      36                            0    bioconda
boost                     1.67.0           py27h3e44d54_0    conda-forge
boost-cpp                 1.67.0               h3a22d5f_0    conda-forge
bowtie                    1.2.2            py27h2d50403_1    bioconda
bowtie2                   2.3.5            py27he860b03_0    bioconda
bwa                       0.7.17               h84994c4_5    bioconda
bzip2                     1.0.6             h14c3975_1002    conda-forge
ca-certificates           2019.3.9             hecc5488_0    conda-forge
cairo                     1.16.0            ha4e643d_1000    conda-forge
certifi                   2019.3.9                 py27_0    conda-forge
cffi                      1.12.3           py27h8022711_0    conda-forge
chardet                   3.0.4                 py27_1003    conda-forge
clustalo                  1.2.4                h4346872_0    etetoolkit
clustalw                  2.1                  h6bb024c_4    bioconda
codingquarry              2.0              py27h6bb024c_0    bioconda
collectl                  4.0.4                         2    bioconda
cryptography              2.6.1            py27h72c5cf5_0    conda-forge
curl                      7.64.1               hf8cf82a_0    conda-forge
cycler                    0.10.0                     py_1    conda-forge
dbus                      1.13.6               he372182_0    conda-forge
dialigntx                 1.0.2                hdce4c0c_0    etetoolkit
diamond                   0.9.24               ha87ae23_0    bioconda
eggnog-mapper             1.0.0                    py27_0    bioconda
enum34                    1.1.6                 py27_1001    conda-forge
ete3                      3.1.1              pyhf5214e1_0    etetoolkit
ete_toolchain             3.0.0                h73706c9_0    etetoolkit
exonerate                 2.4.0                hb9dd440_2    bioconda
expat                     2.2.5             hf484d3e_1002    conda-forge
fasta3                    36.3.8               h470a237_4    bioconda
fastool                   0.1.4                ha92aebf_3    bioconda
fasttree                  2.1                  hdfd2403_0    etetoolkit
fisher                    0.1.4            py27h24bf2e0_1    bioconda
fontconfig                2.13.1            he4413a7_1000    conda-forge
freetype                  2.10.0               he983fc9_0    conda-forge
functools32               3.2.3.2                    py_3    conda-forge
futures                   3.2.0                 py27_1000    conda-forge
gcc_impl_linux-64         7.3.0                habb00fd_1    conda-forge
gcc_linux-64              7.3.0                h553295d_6    conda-forge
gdk-pixbuf                2.32.2                        1    bioconda
gettext                   0.19.8.1          hc5be6a0_1002    conda-forge
gfortran_impl_linux-64    7.3.0                hdf63c60_1
gfortran_linux-64         7.3.0                h553295d_6
giflib                    5.1.9                h516909a_0    conda-forge
glib                      2.58.3            hf63aee3_1001    conda-forge
gmap                      2018.07.04      pl526he4cf2ce_0    bioconda
gmp                       6.1.2             hf484d3e_1000    conda-forge
gnutls                    3.5.19               h2a4e5f8_1    conda-forge
goatools                  0.8.12                     py_0    bioconda
gobject-introspection     1.56.1          py27h2da5eee_1002    conda-forge
graphite2                 1.3.13            hf484d3e_1000    conda-forge
graphviz                  2.40.1               h0dab3d1_0    conda-forge
gsl                       2.2.1                h0c605f7_3
gst-plugins-base          1.14.4            hdf3bae2_1001    conda-forge
gstreamer                 1.14.4            h66beb1c_1001    conda-forge
gtk2                      2.24.31           hb68c50a_1001    conda-forge
harfbuzz                  2.4.0                h37c48d4_0    conda-forge
hdf5                      1.10.4          nompi_h3c11f04_1106    conda-forge
hisat2                    2.1.0            py27h6bb024c_3    bioconda
hmmer                     3.2.1                hf484d3e_1    bioconda
icu                       58.2              hf484d3e_1000    conda-forge
idna                      2.8                   py27_1000    conda-forge
infernal                  1.1.2                h14c3975_2    bioconda
intel-openmp              2019.3                      199
ipaddress                 1.0.22                     py_1    conda-forge
iqtree                    1.5.5                he390d98_0    etetoolkit
jellyfish                 2.2.10               h6bb024c_1    bioconda
jemalloc                  4.5.0                         0    bioconda
jpeg                      9c                h14c3975_1001    conda-forge
kalign                    2.03                 h29c49b8_0    etetoolkit
kallisto                  0.45.1               hb6a4e58_0    bioconda
kiwisolver                1.1.0            py27hc9558a2_0    conda-forge
krb5                      1.16.3            h05b26f9_1001    conda-forge
libblas                   3.8.0                     8_mkl    conda-forge
libcblas                  3.8.0                     8_mkl    conda-forge
libcurl                   7.64.1               hda55be3_0    conda-forge
libdb                     6.1.26                        0    bioconda
libdeflate                1.0                  h14c3975_1    bioconda
libedit                   3.1.20170329      hf8c457e_1001    conda-forge
libffi                    3.2.1             he1b5a44_1006    conda-forge
libgcc                    7.2.0                h69d50b8_2    conda-forge
libgcc-ng                 8.2.0                hdf63c60_1
libgd                     2.2.5             h0d07dcb_1005    conda-forge
libgfortran               3.0.0                         1    conda-forge
libgfortran-ng            7.3.0                hdf63c60_0
libiconv                  1.15              h516909a_1005    conda-forge
libidn11                  1.34                 h1cef754_0    conda-forge
liblapack                 3.8.0                     8_mkl    conda-forge
libpng                    1.6.37               hed695b0_0    conda-forge
libssh2                   1.8.2                h22169c7_2    conda-forge
libstdcxx-ng              8.2.0                hdf63c60_1
libtiff                   4.0.10            h648cc4a_1001    conda-forge
libtool                   2.4.6             h14c3975_1002    conda-forge
libuuid                   2.32.1            h14c3975_1000    conda-forge
libwebp                   1.0.2                h576950b_1    conda-forge
libxcb                    1.13              h14c3975_1002    conda-forge
libxml2                   2.9.9                h13577e0_0    conda-forge
libxslt                   1.1.32            h4785a14_1002    conda-forge
lp_solve                  5.5.2.5           h14c3975_1001    conda-forge
lxml                      4.3.0            py27hefd8a0e_0
mafft                     7.407                         1    bioconda
matplotlib                2.2.3            py27hb69df0a_0
matplotlib-base           2.2.3            py27h60b886d_1    conda-forge
metis                     5.1.0             hf484d3e_1003    conda-forge
minimap2                  2.16                 h84994c4_1    bioconda
mkl                       2019.3                      199
mmtf-python               1.0.2                    py27_0    bioconda
msgpack-python            0.6.1            py27h6bb024c_0    conda-forge
mummer                    3.23                    pl526_8    bioconda
muscle                    3.8.31               he5e28f3_0    etetoolkit
mysql-connector-c         6.1.6                         2    bioconda
natsort                   6.0.0                      py_0    conda-forge
ncurses                   6.1               hf484d3e_1002    conda-forge
nettle                    3.3                           0    conda-forge
numpy                     1.16.3           py27he5ce36f_0    conda-forge
olefile                   0.46                       py_0    conda-forge
openblas                  0.2.20                        8    conda-forge
openjdk                   11.0.1            h516909a_1015    conda-forge
openssl                   1.1.1b               h14c3975_1    conda-forge
paml                      4.8                  h48adae2_0    etetoolkit
pandas                    0.24.2           py27hf484d3e_0    conda-forge
pango                     1.40.14           h4ea9474_1004    conda-forge
parafly                   r2013_01_21                   1    bioconda
patsy                     0.5.1                      py_0    conda-forge
pcre                      8.41              hf484d3e_1003    conda-forge
perl                      5.26.2            h516909a_1006    conda-forge
perl-aceperl              1.92                    pl526_2    bioconda
perl-algorithm-diff       1.1903                  pl526_2    bioconda
perl-algorithm-munkres    0.08                    pl526_1    bioconda
perl-apache-test          1.40                    pl526_1    bioconda
perl-app-cpanminus        1.7044                  pl526_1    bioconda
perl-appconfig            1.71                    pl526_1    bioconda
perl-archive-tar          2.32                    pl526_0    bioconda
perl-array-compare        3.0.1                   pl526_1    bioconda
perl-autoloader           5.74                    pl526_2    bioconda
perl-base                 2.23                    pl526_1    bioconda
perl-bio-asn1-entrezgene  1.73                    pl526_0    bioconda
perl-bio-coordinate       1.007001                pl526_0    bioconda
perl-bio-featureio        1.6.905                 pl526_1    bioconda
perl-bio-phylo            0.58                    pl526_1    bioconda
perl-bio-samtools         1.43            pl526h1341992_1    bioconda
perl-bio-tools-phylo-paml 1.7.3                   pl526_0    bioconda
perl-bio-tools-run-alignment-clustalw 1.7.4                   pl526_0    bioconda
perl-bio-tools-run-alignment-tcoffee 1.7.4                   pl526_1    bioconda
perl-bioperl              1.7.2                   pl526_9    bioconda
perl-bioperl-core         1.7.2                   pl526_3    bioconda
perl-bioperl-run          1.007002                pl526_3    bioconda
perl-business-isbn        3.004                   pl526_0    bioconda
perl-business-isbn-data   20140910.003            pl526_0    bioconda
perl-cache-cache          1.08                    pl526_0    bioconda
perl-capture-tiny         0.48                    pl526_0    bioconda
perl-carp                 1.38                    pl526_3    bioconda
perl-cgi                  4.40            pl526h14c3975_1    bioconda
perl-class-data-inheritable 0.08                    pl526_1    bioconda
perl-class-inspector      1.34                    pl526_0    bioconda
perl-class-load           0.25                    pl526_0    bioconda
perl-class-load-xs        0.10            pl526h6bb024c_2    bioconda
perl-class-method-modifiers 2.12                    pl526_0    bioconda
perl-clone                0.41            pl526h14c3975_1    bioconda
perl-clone-choose         0.010                   pl526_0    bioconda
perl-common-sense         3.74                    pl526_2    bioconda
perl-compress-raw-bzip2   2.086           pl526hf484d3e_0    bioconda
perl-compress-raw-zlib    2.086           pl526h6bb024c_0    bioconda
perl-constant             1.33                    pl526_1    bioconda
perl-convert-binary-c     0.78            pl526h6bb024c_3    bioconda
perl-convert-binhex       1.125                   pl526_1    bioconda
perl-cpan-meta            2.150010                pl526_0    bioconda
perl-cpan-meta-requirements 2.140                   pl526_0    bioconda
perl-cpan-meta-yaml       0.018                   pl526_0    bioconda
perl-crypt-rc4            2.02                    pl526_1    bioconda
perl-data-dumper          2.173                   pl526_0    bioconda
perl-data-optlist         0.110                   pl526_2    bioconda
perl-data-stag            0.14                    pl526_1    bioconda
perl-date-format          2.30                    pl526_2    bioconda
perl-db-file              1.852           pl526h14c3975_0    bioconda
perl-dbd-mysql            4.046           pl526h2d50403_0    bioconda
perl-dbd-sqlite           1.60            pl526h470a237_0    bioconda
perl-dbi                  1.642                   pl526_0    bioconda
perl-devel-globaldestruction 0.14                    pl526_0    bioconda
perl-devel-overloadinfo   0.005                   pl526_0    bioconda
perl-devel-stacktrace     2.03                    pl526_1    bioconda
perl-digest-hmac          1.03                    pl526_3    bioconda
perl-digest-md5           2.55                    pl526_0    bioconda
perl-digest-perl-md5      1.9                     pl526_1    bioconda
perl-digest-sha1          2.13            pl526h6bb024c_1    bioconda
perl-dist-checkconflicts  0.11                    pl526_2    bioconda
perl-dynaloader           1.25                    pl526_1    bioconda
perl-email-date-format    1.005                   pl526_2    bioconda
perl-encode               2.88                    pl526_1    bioconda
perl-encode-locale        1.05                    pl526_6    bioconda
perl-error                0.17027                 pl526_1    bioconda
perl-eval-closure         0.14            pl526h6bb024c_4    bioconda
perl-exception-class      1.44                    pl526_0    bioconda
perl-qer             5.72                    pl526_1    bioconda
perl-exporter-tiny        1.002001                pl526_0    bioconda
perl-extutils-cbuilder    0.280230                pl526_1    bioconda
perl-extutils-makemaker   7.36                    pl526_1    bioconda
perl-extutils-manifest    1.72                    pl526_0    bioconda
perl-extutils-parsexs     3.35                    pl526_0    bioconda
perl-file-listing         6.04                    pl526_1    bioconda
perl-file-path            2.16                    pl526_0    bioconda
perl-file-slurp-tiny      0.004                   pl526_1    bioconda
perl-file-sort            1.01                    pl526_2    bioconda
perl-file-temp            0.2304                  pl526_2    bioconda
perl-file-which           1.23                    pl526_0    bioconda
perl-font-afm             1.20                    pl526_2    bioconda
perl-font-ttf             1.06                    pl526_0    bioconda
perl-gd                   2.70            pl526he941832_0    bioconda
perl-getopt-long          2.50                    pl526_1    bioconda
perl-graph                0.9704                  pl526_1    bioconda
perl-graphviz             2.24            pl526h734ff71_0    bioconda
perl-hash-merge           0.300                   pl526_0    bioconda
perl-html-element-extended 1.18                    pl526_1    bioconda
perl-html-entities-numbered 0.04                    pl526_1    bioconda
perl-html-formatter       2.16                    pl526_0    bioconda
perl-html-parser          3.72            pl526h6bb024c_5    bioconda
perl-html-tableextract    2.13                    pl526_2    bioconda
perl-html-tagset          3.20                    pl526_3    bioconda
perl-html-tidy            1.60                    pl526_0    bioconda
perl-html-tree            5.07                    pl526_1    bioconda
perl-html-treebuilder-xpath 0.14                    pl526_1    bioconda
perl-http-cookies         6.04                    pl526_0    bioconda
perl-http-daemon          6.01                    pl526_1    bioconda
perl-http-date            6.02                    pl526_3    bioconda
perl-http-message         6.18                    pl526_0    bioconda
perl-http-negotiate       6.01                    pl526_3    bioconda
perl-image-info           1.38                    pl526_1    bioconda
perl-image-size           3.300                   pl526_2    bioconda
perl-io-compress          2.086           pl526hf484d3e_0    bioconda
perl-io-html              1.001                   pl526_2    bioconda
perl-io-sessiondata       1.03                    pl526_1    bioconda
perl-io-socket-ssl        2.066                   pl526_0    bioconda
perl-io-string            1.08                    pl526_3    bioconda
perl-io-stringy           2.111                   pl526_1    bioconda
perl-io-tty               1.12                    pl526_1    bioconda
perl-io-zlib              1.10                    pl526_2    bioconda
perl-ipc-cmd              1.02                    pl526_0    bioconda
perl-ipc-run              20180523.0              pl526_0    bioconda
perl-ipc-sharelite        0.17            pl526h6bb024c_1    bioconda
perl-jcode                2.07                    pl526_2    bioconda
perl-json                 4.00                    pl526_0    bioconda
perl-json-pp              4.02                    pl526_0    bioconda
perl-json-xs              2.34            pl526h2d50403_2    bioconda
perl-lib                  0.63                    pl526_1    bioconda
perl-libwww-perl          6.36                    pl526_1    bioconda
perl-libxml-perl          0.08                    pl526_2    bioconda
perl-list-moreutils       0.428                   pl526_1    bioconda
perl-list-moreutils-xs    0.428                   pl526_0    bioconda
perl-locale-maketext-simple 0.21                    pl526_2    bioconda
perl-lwp-mediatypes       6.02                    pl526_3    bioconda
perl-lwp-protocol-https   6.07                    pl526_4    bioconda
perl-lwp-simple           6.15            pl526h470a237_4    bioconda
perl-mailtools            2.20                    pl526_0    bioconda
perl-math-cdf             0.1             pl526h14c3975_5    bioconda
perl-math-derivative      1.01                    pl526_0    bioconda
perl-math-random          0.72            pl526h14c3975_2    bioconda
perl-math-spline          0.02                    pl526_2    bioconda
perl-mime-base64          3.15                    pl526_1    bioconda
perl-mime-lite            3.030                   pl526_1    bioconda
perl-mime-tools           5.508                   pl526_1    bioconda
perl-mime-types           2.17                    pl526_0    bioconda
perl-mldbm                2.05                    pl526_1    bioconda
perl-module-build         0.4224                  pl526_3    bioconda
perl-module-corelist      5.20181218              pl526_0    bioconda
perl-module-implementation 0.09                    pl526_2    bioconda
perl-module-load          0.32                    pl526_1    bioconda
perl-module-load-conditional 0.68                    pl526_2    bioconda
perl-module-metadata      1.000033                pl526_0    bioconda
perl-module-runtime       0.016                   pl526_0    bioconda
perl-module-runtime-conflicts 0.003                   pl526_0    bioconda
perl-moo                  2.003004                pl526_0    bioconda
perl-moose                2.2011          pl526h2d50403_0    bioconda
perl-mozilla-ca           20180117                pl526_0    bioconda
perl-mro-compat           0.13                    pl526_0    bioconda
perl-net-http             6.18                    pl526_0    bioconda
perl-net-ssleay           1.86            pl526h90d6eec_0    bioconda
perl-ntlm                 1.09                    pl526_4    bioconda
perl-ole-storage_lite     0.19                    pl526_3    bioconda
perl-package-deprecationmanager 0.17                    pl526_0    bioconda
perl-package-stash        0.38            pl526hfc679d8_0    bioconda
perl-package-stash-xs     0.28            pl526hf484d3e_1    bioconda
perl-parallel-forkmanager 2.02                    pl526_0    bioconda
perl-params-check         0.38                    pl526_1    bioconda
perl-params-util          1.07            pl526h6bb024c_4    bioconda
perl-parent               0.236                   pl526_1    bioconda
perl-parse-recdescent     1.967015                pl526_0    bioconda
perl-pathtools            3.75            pl526h14c3975_1    bioconda
perl-pdf-api2             2.033                   pl526_0    bioconda
perl-perl-ostype          1.010                   pl526_1    bioconda
perl-pod-escapes          1.07                    pl526_1    bioconda
perl-pod-usage            1.69                    pl526_1    bioconda
perl-postscript           0.06                    pl526_2    bioconda
perl-role-tiny            2.000006                pl526_0    bioconda
perl-scalar-list-utils    1.45            pl526h470a237_3    bioconda
perl-scalar-util-numeric  0.40                    pl526_1    bioconda
perl-set-scalar           1.29                    pl526_2    bioconda
perl-soap-lite            1.19                    pl526_1    bioconda
perl-socket               2.027                   pl526_1    bioconda
perl-sort-naturally       1.03                    pl526_2    bioconda
perl-spreadsheet-parseexcel 0.65                    pl526_2    bioconda
perl-spreadsheet-writeexcel 2.40                    pl526_2    bioconda
perl-statistics-descriptive 3.0702                  pl526_0    bioconda
perl-storable             3.11                    pl526_0    bioconda
perl-sub-exporter         0.987                   pl526_2    bioconda
perl-sub-exporter-progressive 0.001013                pl526_0    bioconda
perl-sub-identify         0.12                    pl526_1    bioconda
perl-sub-install          0.928                   pl526_2    bioconda
perl-sub-name             0.21                    pl526_1    bioconda
perl-sub-quote            2.006003                pl526_0    bioconda
perl-sub-uplevel          0.2800          pl526h14c3975_2    bioconda
perl-svg                  2.84                    pl526_0    bioconda
perl-svg-graph            0.02                    pl526_3    bioconda
perl-task-weaken          1.06                    pl526_0    bioconda
perl-template-toolkit     2.26                    pl526_1    bioconda
perl-test                 1.26                    pl526_1    bioconda
perl-test-deep            1.128                   pl526_1    bioconda
perl-test-differences     0.64                    pl526_2    bioconda
perl-test-exception       0.43                    pl526_2    bioconda
perl-test-harness         3.42                    pl526_0    bioconda
perl-test-leaktrace       0.16            pl526h14c3975_2    bioconda
perl-test-most            0.35                    pl526_0    bioconda
perl-test-requiresinternet 0.05                    pl526_0    bioconda
perl-test-warn            0.36                    pl526_1    bioconda
perl-text-abbrev          1.02                    pl526_0    bioconda
perl-text-diff            1.45                    pl526_0    bioconda
perl-text-parsewords      3.30                    pl526_0    bioconda
perl-text-soundex         3.05                 pl526_1000    conda-forge
perl-threaded             5.26.0                        0    bioconda
perl-tie-ixhash           1.23                    pl526_2    bioconda
perl-time-hires           1.9760          pl526h14c3975_1    bioconda
perl-time-local           1.28                    pl526_1    bioconda
perl-timedate             2.30                    pl526_1    bioconda
perl-tree-dag_node        1.31                    pl526_0    bioconda
perl-try-tiny             0.30                    pl526_1    bioconda
perl-type-tiny            1.004004                pl526_0    bioconda
perl-types-serialiser     1.0                     pl526_2    bioconda
perl-unicode-map          0.112           pl526h6bb024c_3    bioconda
perl-uri                  1.76                    pl526_0    bioconda
perl-version              0.9924                  pl526_0    bioconda
perl-www-robotrules       6.02                    pl526_3    bioconda
perl-xml-dom              1.46                    pl526_0    bioconda
perl-xml-dom-xpath        0.14                    pl526_1    bioconda
perl-xml-filter-buffertext 1.01                    pl526_2    bioconda
perl-xml-libxml           2.0132          pl526hbc14f71_0    bioconda
perl-xml-libxslt          1.94                    pl526_1    bioconda
perl-xml-namespacesupport 1.12                    pl526_0    bioconda
perl-xml-parser           2.44            pl526h3a4f0e9_6    bioconda
perl-xml-regexp           0.04                    pl526_2    bioconda
perl-xml-sax              1.00                    pl526_0    bioconda
perl-xml-sax-base         1.09                    pl526_0    bioconda
perl-xml-sax-expat        0.51                    pl526_3    bioconda
perl-xml-sax-writer       0.57                    pl526_0    bioconda
perl-xml-simple           2.25                    pl526_1    bioconda
perl-xml-twig             3.52                    pl526_2    bioconda
perl-xml-writer           0.625                   pl526_2    bioconda
perl-xml-xpath            1.44                    pl526_0    bioconda
perl-xml-xpathengine      0.14                    pl526_2    bioconda
perl-xsloader             0.24                    pl526_0    bioconda
perl-yaml                 1.27                    pl526_0    bioconda
phylobayes                4.1c                 hac87e47_0    etetoolkit
phyml                     20160115.patched      hee5dff1_0    etetoolkit
pillow                    6.0.0            py27he7afcd5_0    conda-forge
pip                       19.1                     py27_0    conda-forge
pixman                    0.34.0            h14c3975_1003    conda-forge
pmodeltest                1.4              py27hb4d0d57_0    etetoolkit
psutil                    5.6.2            py27h516909a_0    conda-forge
pthread-stubs             0.4               h14c3975_1001    conda-forge
pycparser                 2.19                     py27_1    conda-forge
pydot                     1.4.1                 py27_1000    conda-forge
pygraphviz                1.3.1                    py27_0    bioconda
pyopenssl                 19.0.0                   py27_0    conda-forge
pyparsing                 2.4.0                      py_0    conda-forge
pyqt                      5.9.2            py27h05f1152_2
pysocks                   1.6.8                 py27_1002    conda-forge
python                    2.7.15            h721da81_1008    conda-forge
python-dateutil           2.8.0                      py_0    conda-forge
python-wget               3.2                      py27_0    bioconda
pytz                      2019.1                     py_0    conda-forge
qt                        5.9.7                h52cfd70_1    conda-forge
raxml                     8.2.11               h6db2ed4_0    etetoolkit
readline                  7.0               hf8c457e_1001    conda-forge
recon                     1.08                 h470a237_1    bioconda
repeatmasker              4.0.8                  pl526_14    bioconda
repeatmodeler             1.0.11                  pl526_1    bioconda
repeatscout               1.0.5                h470a237_1    bioconda
reportlab                 3.5.20           py27h7d98c4e_0    conda-forge
requests                  2.21.0                py27_1000    conda-forge
rmblast                   2.6.0                h4422958_0    bioconda
samtools                  1.9                 h8571acd_11    bioconda
scikit-learn              0.20.3           py27ha8026db_1    conda-forge
scipy                     1.2.1            py27h09a28d5_1    conda-forge
seaborn                   0.9.0                      py_1    conda-forge
setuptools                41.0.1                   py27_0    conda-forge
singledispatch            3.4.0.3               py27_1000    conda-forge
sip                       4.19.8          py27hf484d3e_1000    conda-forge
six                       1.12.0                py27_1000    conda-forge
slclust                   02022010                      2    bioconda
slr                       1.4.3                h816ab49_0    etetoolkit
sqlite                    3.26.0            h67949de_1001    conda-forge
statsmodels               0.9.0           py27h3010b51_1000    conda-forge
stringtie                 1.3.6                h92e31bf_0    bioconda
subprocess32              3.5.3            py27h14c3975_0    conda-forge
suitesparse               4.5.6             heab0a99_1202    conda-forge
t_coffee                  11.0.8           py27hea885bf_8    bioconda
tbb                       2019.5               hc9558a2_0    conda-forge
tbl2asn                   25.6                          3    bioconda
tidyp                     1.04                          1    bioconda
tk                        8.6.9             h84994c4_1001    conda-forge
tornado                   5.1.1           py27h14c3975_1000    conda-forge
trf                       4.09                          1    bioconda
trimal                    1.4.1                h6bb024c_3    bioconda
trimmomatic               0.39                          1    bioconda
trinity                   2.5.1                         1    bioconda
trnascan-se               2.0             pl526h470a237_1    bioconda
ucsc-pslcdnafilter        357                           1    bioconda
urllib3                   1.24.2                   py27_0    conda-forge
wheel                     0.33.1                   py27_0    conda-forge
xlsxwriter                1.1.7                      py_0    conda-forge
xorg-kbproto              1.0.7             h14c3975_1002    conda-forge
xorg-libice               1.0.9             h516909a_1004    conda-forge
xorg-libsm                1.2.3             h84519dc_1000    conda-forge
xorg-libx11               1.6.7             h14c3975_1000    conda-forge
xorg-libxau               1.0.9                h14c3975_0    conda-forge
xorg-libxdmcp             1.1.3                h516909a_0    conda-forge
xorg-libxext              1.3.4                h516909a_0    conda-forge
xorg-libxpm               3.5.12            h14c3975_1002    conda-forge
xorg-libxrender           0.9.10            h516909a_1002    conda-forge
xorg-libxt                1.1.5             h14c3975_1002    conda-forge
xorg-renderproto          0.11.1            h14c3975_1002    conda-forge
xorg-xextproto            7.3.0             h14c3975_1002    conda-forge
xorg-xproto               7.0.31            h14c3975_1007    conda-forge
xz                        5.2.4             h14c3975_1001    conda-forge
zlib                      1.2.11            h14c3975_1004    conda-forge
```

#### A2.2 `conda` environment `interproscan`
```bash
# Name                    Version                   Build  Channel
_libgcc_mutex             0.1                        main
asn1crypto                0.24.0                py37_1003    conda-forge
biopython                 1.73             py37h14c3975_0    conda-forge
bzip2                     1.0.6             h14c3975_1002    conda-forge
ca-certificates           2019.6.16            hecc5488_0    conda-forge
certifi                   2019.6.16                py37_0    conda-forge
cffi                      1.12.3           py37h8022711_0    conda-forge
chardet                   3.0.4                 py37_1003    conda-forge
cryptography              2.7              py37h72c5cf5_0    conda-forge
cycler                    0.10.0                     py_1    conda-forge
dbus                      1.13.6               he372182_0    conda-forge
expat                     2.2.5             he1b5a44_1003    conda-forge
fontconfig                2.13.1            he4413a7_1000    conda-forge
freetype                  2.10.0               he983fc9_0    conda-forge
gettext                   0.19.8.1          hc5be6a0_1002    conda-forge
glib                      2.58.3            h6f030ca_1001    conda-forge
gst-plugins-base          1.14.5               h0935bb2_0    conda-forge
gstreamer                 1.14.5               h36ae1b5_0    conda-forge
icu                       58.2              hf484d3e_1000    conda-forge
idna                      2.8                   py37_1000    conda-forge
intel-openmp              2019.4                      243
java-jdk                  8.0.112                       1    bioconda
joblib                    0.13.2                     py_0    conda-forge
jpeg                      9c                h14c3975_1001    conda-forge
kiwisolver                1.1.0            py37hc9558a2_0    conda-forge
libblas                   3.8.0                    10_mkl    conda-forge
libcblas                  3.8.0                    10_mkl    conda-forge
libffi                    3.2.1             he1b5a44_1006    conda-forge
libgcc-ng                 9.1.0                hdf63c60_0
libgfortran-ng            7.3.0                hdf63c60_0
libiconv                  1.15              h516909a_1005    conda-forge
liblapack                 3.8.0                    10_mkl    conda-forge
libpng                    1.6.37               hed695b0_0    conda-forge
libstdcxx-ng              9.1.0                hdf63c60_0
libuuid                   2.32.1            h14c3975_1000    conda-forge
libxcb                    1.13              h14c3975_1002    conda-forge
libxml2                   2.9.9                h13577e0_0    conda-forge
matplotlib                3.1.1                    py37_0    conda-forge
matplotlib-base           3.1.1            py37hfd891ef_0    conda-forge
mkl                       2019.4                      243
natsort                   6.0.0                      py_0    conda-forge
ncurses                   6.1               hf484d3e_1002    conda-forge
numpy                     1.16.4           py37h95a1406_0    conda-forge
openjdk                   8.0.112          zulu8.19.0.1_3    conda-forge
openssl                   1.1.1b               h14c3975_1    conda-forge
pandas                    0.24.2           py37hb3f55d8_0    conda-forge
patsy                     0.5.1                      py_0    conda-forge
pcre                      8.41              hf484d3e_1003    conda-forge
pip                       19.1.1                   py37_0    conda-forge
psutil                    5.6.3            py37h516909a_0    conda-forge
pthread-stubs             0.4               h14c3975_1001    conda-forge
pycparser                 2.19                     py37_1    conda-forge
pyopenssl                 19.0.0                   py37_0    conda-forge
pyparsing                 2.4.0                      py_0    conda-forge
pyqt                      5.9.2            py37hcca6a23_0    conda-forge
pysocks                   1.7.0                    py37_0    conda-forge
python                    3.7.3                h33d41f4_1    conda-forge
python-dateutil           2.8.0                      py_0    conda-forge
pytz                      2019.1                     py_0    conda-forge
qt                        5.9.7                h52cfd70_2    conda-forge
readline                  8.0                  hf8c457e_0    conda-forge
requests                  2.22.0                   py37_0    conda-forge
scikit-learn              0.21.2           py37hcdab131_1    conda-forge
scipy                     1.3.0            py37h921218d_0    conda-forge
seaborn                   0.9.0                      py_1    conda-forge
setuptools                41.0.1                   py37_0    conda-forge
sip                       4.19.8          py37hf484d3e_1000    conda-forge
six                       1.12.0                py37_1000    conda-forge
sqlite                    3.28.0               hcee41ef_1    conda-forge
statsmodels               0.10.0           py37hc1659b7_0    conda-forge
tk                        8.6.9             hed695b0_1002    conda-forge
tornado                   6.0.3            py37h516909a_0    conda-forge
urllib3                   1.24.3                   py37_0    conda-forge
wheel                     0.33.4                   py37_0    conda-forge
xorg-libxau               1.0.9                h14c3975_0    conda-forge
xorg-libxdmcp             1.1.3                h516909a_0    conda-forge
xz                        5.2.4             h14c3975_1001    conda-forge
zlib                      1.2.11            h14c3975_1004    conda-forge
```

#### A2.3 `conda` environment `purge_haplotigs`
```bash
# Name                    Version                   Build  Channel
_r-mutex                  1.0.0               anacondar_1
bedtools                  2.28.0               hdf88d34_0    bioconda
binutils_impl_linux-64    2.31.1               h6176602_1
binutils_linux-64         2.31.1               h6176602_3
bwidget                   1.9.11                        1
bzip2                     1.0.6             h14c3975_1002    conda-forge
ca-certificates           2019.3.9             hecc5488_0    conda-forge
cairo                     1.16.0            ha4e643d_1000    conda-forge
curl                      7.64.1               hf8cf82a_0    conda-forge
fontconfig                2.13.1            he4413a7_1000    conda-forge
freetype                  2.10.0               he983fc9_0    conda-forge
gcc_impl_linux-64         7.3.0                habb00fd_1    conda-forge
gcc_linux-64              7.3.0                h553295d_3    conda-forge
gettext                   0.19.8.1          hc5be6a0_1002    conda-forge
gfortran_impl_linux-64    7.3.0                hdf63c60_1
gfortran_linux-64         7.3.0                h553295d_3
glib                      2.58.3            hf63aee3_1001    conda-forge
graphite2                 1.3.13            hf484d3e_1000    conda-forge
gsl                       2.4               h294904e_1006    conda-forge
gxx_impl_linux-64         7.3.0                hdf63c60_1    conda-forge
gxx_linux-64              7.3.0                h553295d_3    conda-forge
harfbuzz                  2.4.0                h37c48d4_0    conda-forge
icu                       58.2              hf484d3e_1000    conda-forge
jpeg                      9c                h14c3975_1001    conda-forge
krb5                      1.16.3            h05b26f9_1001    conda-forge
libblas                   3.8.0                8_openblas    conda-forge
libcblas                  3.8.0                8_openblas    conda-forge
libcurl                   7.64.1               hda55be3_0    conda-forge
libdeflate                1.0                  h14c3975_1    bioconda
libedit                   3.1.20170329      hf8c457e_1001    conda-forge
libffi                    3.2.1             he1b5a44_1006    conda-forge
libgcc-ng                 8.2.0                hdf63c60_1
libgfortran-ng            7.3.0                hdf63c60_0
libiconv                  1.15              h516909a_1005    conda-forge
libpng                    1.6.37               hed695b0_0    conda-forge
libssh2                   1.8.2                h22169c7_2    conda-forge
libstdcxx-ng              8.2.0                hdf63c60_1
libtiff                   4.0.10            h648cc4a_1001    conda-forge
libuuid                   2.32.1            h14c3975_1000    conda-forge
libxcb                    1.13              h14c3975_1002    conda-forge
libxml2                   2.9.9                h13577e0_0    conda-forge
make                      4.2.1             h14c3975_2004    conda-forge
minimap2                  2.17                 h84994c4_0    bioconda
mummer4                   4.0.0beta2      pl526hf484d3e_4    bioconda
ncurses                   6.1               hf484d3e_1002    conda-forge
openblas                  0.3.6                h6e990d7_1    conda-forge
openssl                   1.1.1b               h14c3975_1    conda-forge
pango                     1.40.14           h4ea9474_1004    conda-forge
pcre                      8.41              hf484d3e_1003    conda-forge
perl                      5.26.2            h516909a_1006    conda-forge
pixman                    0.34.0            h14c3975_1003    conda-forge
pthread-stubs             0.4               h14c3975_1001    conda-forge
purge_haplotigs           1.0.4                         0    bioconda
r-assertthat              0.2.1            r351h6115d3f_0    conda-forge
r-base                    3.5.1             h271c98b_1006    conda-forge
r-cli                     1.1.0            r351h6115d3f_0    conda-forge
r-colorspace              1.4_1            r351hcdcec82_0    conda-forge
r-crayon                  1.3.4           r351h6115d3f_1001    conda-forge
r-digest                  0.6.18          r351h96ca727_1000    conda-forge
r-fansi                   0.4.0           r351h96ca727_1000    conda-forge
r-ggplot2                 3.1.1            r351h6115d3f_0    conda-forge
r-glue                    1.3.1            r351hcdcec82_0    conda-forge
r-gtable                  0.3.0            r351h6115d3f_0    conda-forge
r-labeling                0.3             r351h6115d3f_1001    conda-forge
r-lattice                 0.20_38         r351h96ca727_1000    conda-forge
r-lazyeval                0.2.2            r351hcdcec82_0    conda-forge
r-magrittr                1.5             r351h6115d3f_1001    conda-forge
r-mass                    7.3_51.4         r351hcdcec82_0    conda-forge
r-matrix                  1.2_17           r351hcdcec82_0    conda-forge
r-mgcv                    1.8_28           r351hcdcec82_0    conda-forge
r-munsell                 0.5.0           r351h6115d3f_1001    conda-forge
r-nlme                    3.1_139          r351h9bbef5b_0    conda-forge
r-pillar                  1.3.1           r351h6115d3f_1000    conda-forge
r-pkgconfig               2.0.2           r351h6115d3f_1001    conda-forge
r-plyr                    1.8.4           r351h29659fb_1002    conda-forge
r-r6                      2.4.0            r351h6115d3f_0    conda-forge
r-rcolorbrewer            1.1_2           r351h6115d3f_1001    conda-forge
r-rcpp                    1.0.1            r351h0357c0b_0    conda-forge
r-reshape2                1.4.3           r351h29659fb_1003    conda-forge
r-rlang                   0.3.4            r351hcdcec82_0    conda-forge
r-scales                  1.0.0           r351h29659fb_1001    conda-forge
r-stringi                 1.4.3            r351h0357c0b_0    conda-forge
r-stringr                 1.4.0            r351h6115d3f_0    conda-forge
r-tibble                  2.1.1            r351hcdcec82_0    conda-forge
r-utf8                    1.1.4           r351h96ca727_1000    conda-forge
r-viridislite             0.3.0           r351h6115d3f_1001    conda-forge
r-withr                   2.1.2           r351h6115d3f_1000    conda-forge
readline                  7.0               hf8c457e_1001    conda-forge
samtools                  1.9                 h8571acd_11    bioconda
tk                        8.6.9             h84994c4_1001    conda-forge
tktable                   2.10                 h14c3975_0
xorg-kbproto              1.0.7             h14c3975_1002    conda-forge
xorg-libice               1.0.9             h516909a_1004    conda-forge
xorg-libsm                1.2.3             h84519dc_1000    conda-forge
xorg-libx11               1.6.7             h14c3975_1000    conda-forge
xorg-libxau               1.0.9                h14c3975_0    conda-forge
xorg-libxdmcp             1.1.3                h516909a_0    conda-forge
xorg-libxext              1.3.4                h516909a_0    conda-forge
xorg-libxrender           0.9.10            h516909a_1002    conda-forge
xorg-renderproto          0.11.1            h14c3975_1002    conda-forge
xorg-xextproto            7.3.0             h14c3975_1002    conda-forge
xorg-xproto               7.0.31            h14c3975_1007    conda-forge
xz                        5.2.4             h14c3975_1001    conda-forge
zlib                      1.2.11            h14c3975_1004    conda-forge
```

#### A2.4 `funannotate` dependencies and environment
```bash
-------------------------------------------------------
Checking dependencies for funannotate v1.6.0-dfd805f
-------------------------------------------------------
You are running Python v 2.7.15. Now checking python packages...
biopython: 1.73
goatools: 0.8.12
matplotlib: 2.2.3
natsort: 6.0.0
numpy: 1.16.3
pandas: 0.24.2
psutil: 5.6.2
requests: 2.21.0
scikit-learn: 0.20.3
scipy: 1.2.1
seaborn: 0.9.0
All 11 python packages installed


You are running Perl v 5.026002. Now checking perl modules...
Bio::Perl: 1.007002
Carp: 1.38
Clone: 0.41
DBD::SQLite: 1.60
DBD::mysql: 4.046
DBI: 1.642
DB_File: 1.852
Data::Dumper: 2.173
File::Basename: 2.85
File::Which: 1.23
Getopt::Long: 2.5
Hash::Merge: 0.300
JSON: 4.00
LWP::UserAgent: 6.36
Logger::Simple: 2.0
POSIX: 1.76
Parallel::ForkManager: 2.02
Pod::Usage: 1.69
Scalar::Util::Numeric: 0.40
Storable: 3.11
Text::Soundex: 3.05
Thread::Queue: 3.13
Tie::File: 1.02
URI::Escape: 3.31
YAML: 1.27
threads: 2.21
threads::shared: 1.59
All 27 Perl modules installed


Checking external dependencies...
CodingQuarry: 2.0
RepeatMasker: RepeatMasker 4.0.8
RepeatModeler: RepeatModeler version DEV
Trinity: 2.5.1
augustus: 3.2.3
bamtools: bamtools 2.4.1
bedtools: bedtools v2.28.0
blat: BLAT v36
diamond: diamond 0.9.24
emapper.py: emapper-0.12.7
ete3: 3.1.1
exonerate: exonerate 2.4.0
fasta: no way to determine
gmap: 2018-07-04
gmes_petap.pl: 4.38
hisat2: 2.1.0
hmmscan: HMMER 3.2.1 (June 2018)
hmmsearch: HMMER 3.2.1 (June 2018)
java: 11.0.1
kallisto: 0.45.1
mafft: v7.407 (2018/Jul/23)
makeblastdb: makeblastdb 2.6.0+
minimap2: 2.16-r922
nucmer: 3.1
pslCDnaFilter: no way to determine
rmblastn: rmblastn 2.6.0+
samtools: samtools 1.9
stringtie: 1.3.6
tRNAscan-SE: 2.0 (December 2017)
tbl2asn: unknown, likely 25.3
tblastn: tblastn 2.6.0+
trimal: trimAl v1.4.rev15 build[2013-12-17]
All 32 external dependencies are installed

Checking Environmental Variables...
$FUNANNOTATE_DB=/gpfs/ysm/scratch60/isg4/Pamilis_funannotate/TRAIN/funannotate_database
$PASAHOME=super_funannotate/funannotate_deps/PASApipeline
$TRINITYHOME=super_funannotate/opt/trinity-2.5.1
$EVM_HOME=super_funannotate/funannotate_deps/evidencemodeler
$AUGUSTUS_CONFIG_PATH=super_funannotate/config/
$GENEMARK_PATH=super_funannotate/funannotate_deps/gmes_petap
$BAMTOOLS_PATH=super_funannotate/bin
All 7 environmental variables are set
-------------------------------------------------------
```
