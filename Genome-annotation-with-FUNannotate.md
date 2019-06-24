# Genome annotation with FUNannotate
## 0. Installation

Zack has had some success with [Funnannotate](https://funannotate.readthedocs.io/en/latest/index.html), and it seems like it could be a more user-friendly annotation pipeline than `MAKER`. I'm going to try setting it up and annotating our genome. I'll be able to compare annotations between it and `MAKER` to see if there are any quantitative differences in terms of annotation quality as well as gauge the ease of use. I'll be following the [installing procedures](https://github.com/dunnlab/genome_annotation/blob/master/funannotate_install.txt) outlined by Zack and Ben (note that these instructions may be private, sorry).

**Update:** I was having some weird issues trying to install `threads`, below, and [here](https://superuser.com/questions/1431425/cpanm-no-c-compiler-found-to-build-module) for more information.

```bash
(funannotate) [isg4@c20n07 ~]$ cpanm threads threads::shared
```

So, thankfully, Ben Evans was able to get a working installation of `funannotate`, called `super_funannotate` on my cluster account. Unfortunately, this means I can't go over the details of _how_ he got it working. In the future we'll hopefully have a `conda` environment that is easily accessible. For now, I'll go ahead with `conda activate super_funannotate`.

## 1. Downloading the data (again)
I'm going to try a few new things here, like reducing heterozygosity, and I also want to fix the names of the scaffolds and such each on in the process. So I'll pull all of the data from Dovetail Genomics again. Note that the base working directory for the rest of this section will be `~/scratch60/Pamilis_FUNannotate`, unless otherwise noted.
```bash
(super_funannotate) [isg4@c15n09 scratch60]$ mkdir Pamilis_FUNannotate
(super_funannotate) [isg4@c15n09 scratch60]$ cd Pamilis_FUNannotate/
(super_funannotate) [isg4@c15n09 Pamilis_FUNannotate]$ mkdir data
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
Portulaca Manifest
November 26, 2018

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
      5. Strand (- or +) of the input sequence in the scaffold
      6. Starting base (zero-based) in the HiRise scaffold
      7. Ending base in the HiRise scaffold

      where '-' in the strand column indicates that the sequence is reverse complemented relative to the input assembly.

Note that I changed the original file names to make them more discernible for what they contain with `rename "portulaca_26Nov2018_oK3Ko" "Pamilis_Final_HiRise" *`. The files they did not explain in `manifest.txt` are

- `lib_001.sorted.md.bam`
  - Sorted `bam` file of the original reads
- `lib_002.sorted.md.bam`
  - Sorted `bam` file of the HiRise reads
- `md5sums.txt`
  - Hash table for `lib_001.sorted.md.bam`, `lib_002.sorted.md.bam`, and `Pamilis_Final_HiRise.fasta.gz`

Unfortunately, my `bam` files contain references to the original scaffold names (which I changed because they were cumbersome and upsetting `Augustus`). I'll have to either change them in the file or generate new `bam` files.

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
In my `data` directory I ran the follow batch file. _Note that_ `funannotate-contig_cleaner.py` _had to be edited to allow multithreading_ `minimap2`_. Threads are hard coded to 12 here._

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

Next I used the sort and rename function of `funannotate` to rename scaffolds that have names that make `Augustus` unhappy and sort scaffolds by size. Then, to keep track of which files were generated by which steps, I put all of the `clean`-related files into a directory called `CLEAN`
```bash
(super_funannotate) [isg4@c20n01 data]$ funannotate sort -b scaffold -i Pamilis_Final_HiRise.clean.fasta -o Pamilis_Final_HiRise.clean.sorted.fasta
(super_funannotate) [isg4@c20n01 Pamilis_FUNannotate]$ mkdir -p ../CLEAN
(super_funannotate) [isg4@c20n01 Pamilis_FUNannotate]$ mv data/*clean* ../CLEAN
```

### 2.2 Method 2: Using `referee`
First I'll clone `referee` to my applications, grab `bwa` from Anaconda, and then move to a new directory. Note that we already have a `.fai` file (made in Step 1 of Referee walkthrough) from the above `funannotate clean` step.

```bash
(super_funannotate) [isg4@c14n11 Pamilis_FUNannotate]$ cd ~/project/apps/
(super_funannotate) [isg4@c14n11 apps]$ git clone https://github.com/gwct/referee.git
(super_funannotate) [isg4@c14n11 apps]$ conda install -c bioconda bwa
(super_funannotate) [isg4@c14n11 apps]$ cd ~/scratch60/Pamilis_FUNannotate
(super_funannotate) [isg4@c14n11 Pamilis_FUNannotate]$ mkdir Referee
```

To keep analyses using the same set of scaffold names, I'm going to use the cleaned and sorted genome scaffolds (`Pamilis_Final_HiRise.clean.sorted.fasta`) for `referee`.

```bash
(super_funannotate) [isg4@c20n01 Pamilis_FUNannotate]$ cp CLEAN/Pamilis_Final_HiRise.clean.sorted.fasta Referee/
(super_funannotate) [isg4@c14n11 Pamilis_FUNannotate]$ cd Referee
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

The above commands ended up taking longer than I anticipated to run so I each as a batch file.

Finally, I'll run the last step of `Referee` that calculates the reference quality scores.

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

## 3. Quality and completeness assessment
* QUAST and BUSCO

## 4. Repeat analysis
Ben had installed `RepeatModeler`, `RepeatMasker`, and dependencies with Dfam 2.0, so first I updated the database to 3.0 within the directory `RepeatMasker/Libraries`. Check the [release notes](http://www.dfam.org/releases/Dfam_3.0/relnotes.txt) for changes from 2.0 to 3.0.

```bash
(super_funannotate) [isg4@c20n01 Libraries]$ curl -O http://www.dfam.org/releases/Dfam_3.0/families/Dfam.hmm.gz
(super_funannotate) [isg4@c20n01 Libraries]$ curl -O http://www.dfam.org/releases/Dfam_3.0/families/Dfam.embl.gz
(super_funannotate) [isg4@c20n01 Libraries]$ gunzip Dfam.hmm.gz
(super_funannotate) [isg4@c20n01 Libraries]$ gunzip Dfam.embl.gz
```

Back in my `funannotate` directory, I made a `MASK` working directory for repeat-related steps.

```bash
(super_funannotate) [isg4@c20n01 Pamilis_FUNannotate]$ mkdir MASK
(super_funannotate) [isg4@c20n01 Pamilis_FUNannotate]$ cd MASK
```

### 4.1 Repeat modeling
First, we need to build the database for a custom `repeatmodeler` run.

```bash
(super_funannotate) [isg4@c20n01 MASK]$ BuildDatabase -name Portulaca_amilis -engine ncbi ../CLEAN/Pamilis_Final_HiRise.clean.sorted.fasta
Building database Portulaca_amilis:
  Adding ../CLEAN/Pamilis_Final_HiRise.clean.sorted.fasta to database
Number of sequences (bp) added to database: 4053 ( 403885173 bp )
```
Now to run `RepeatModeler` as a batch file.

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

RepeatModeler -pa 36 -engine ncbi -database Portulaca_amilis
```

This should `<prefix>.nhr`,  `<prefix>.nnd`,  `<prefix>.nog`,  `<prefix>.translation`, `<prefix>.nin`,  `<prefix>.nni`,  `<prefix>.nsq`, and something that looks like `RM_18698.WedMay80847052019`.

**Currently having an issue with RepeatModeler**. No output is being produced so I sent the output and logs to one of the developers. There is no update to `RepeatModeler` (still v1.0.11) but the new `RepeatMasker` (v4.0.9-p2) release contains the new databases so I think I'll try to reinstall a local verion outside of the FUNannotate pipeline because it worked that way before. Below I'll rename the old (and, later, new) `RepeatMasker` directories to reflect their versions, download the the new `RepeatMasker`, and add the RepBase libraries. At the end I reconfigure `RepeatModeler` and update the path the `RepeatMasker`.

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
(super_funannotate) [isg4@c13n11 RepeatMasker4.0.9-p2]$ cd ~/scratch60/Pamilis_FUNannotate/MASK/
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
This should `<prefix>.nhr`,  `<prefix>.nnd`,  `<prefix>.nog`,  `<prefix>.translation`, `<prefix>.nin`,  `<prefix>.nni`,  `<prefix>.nsq`, and something that looks like `RM_18698.WedMay80847052019`. Checking the results,
```bash
(super_funannotate) [isg4@c19n05 RM_7749.ThuMay160205052019]$ grep ">" consensi.fa.classified | wc
  2092   37625  240749
(super_funannotate) [isg4@c19n05 RM_7749.ThuMay160205052019]$ grep "Unknown" consensi.fa.classified | wc
  1419   25515  162009
```

~67.8% of our repeats were not classified. In my previous run of `RepeatModeler` as part of the `MAKER` pipeline I recovered slightly more repeat families (2130) but classified the same percentage of them. Net I'll put this consensus file (`consensi.fa.classified`) into [`TEclass`](http://www.compgen.uni-muenster.de/tools/teclass/generate/index.pl?lang=en) to aid in repeat family classification.

- `ID`: <blank>
- `Title`: RM_7749.ThuMay160205052019
- `File`: consensi.fa.classified
- `Text`: <blank>

Resulting `ID` is [TEclass 155809850939466](http://www.compgen.uni-muenster.de/tools/
teclass/generate/index.pl?id=155809850939466&lang=en), and stats are below.


Total | 2089
--|--  
DNA transposons | 661
LTRs |  617
LINEs | 288
SINEs | 71
Unclear |  452

I downloaded the resulting file (`RM_7749.ThuMay160205052019-lib.txt`) and opened it in a text editor so that I could change the format of the sequence names to match `RepeatModeler` (see [2.2](https://github.com/isgilman/finalproject/wiki/Step-by-step-genome-annotation-of-Portulaca-amilis#22-classify-unknown-tes-with-teclass) for more). Then I pushed it back to the cluster, and renamed it.

```bash
# LOCAL MACHINE
➜  RM_7749.ThuMay160205052019 $ rsync -av RM_7749.ThuMay160205052019-lib.txt isg4@farnam.hpc.yale.edu:/home/isg4/scratch60/Pamilis_FUNannotate/MASK/RM_7749.ThuMay160205052019/
# CLUSTER
(super_funannotate) [isg4@c19n05 RM_7749.ThuMay160205052019]$ mv RM_7749.ThuMay160205052019-lib.txt consensi.TEclass.fa.classified
```

### 4.2 Repeat masking
As [before](https://github.com/isgilman/finalproject/wiki/Step-by-step-genome-annotation-of-Portulaca-amilis#23-mask-repeats-with-repeatmasker), I'll first mask repeats using the custom library I made above and then use the Viridiplantae repeat library. I'll make a new directory for each analysis and run `RepeatMasker` in batch files.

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

Here, `FHR` stands for `Final_HiRise` and `PAMmask` refers to the _P. amilis_ custom library mask.

Now I'll use the output from the custom library repeat masking (`Pamilis_FHR.clean.sort.PAMmask.fasta.masked`) as the input into the next round of `RepeatMasker` with the Viridiplantae library.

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

### 4.2 Repeat processing
See [previous analysis](https://github.com/isgilman/finalproject/wiki/Step-by-step-genome-annotation-of-Portulaca-amilis#233-processing-repeats-for-maker-input) on processing and parsing repeats for more information. In brief, we need to do a little tidying up of our repeats, because some of them may be fragmented, and then merge/update classifications. After that's done we can parse the repeats to build a repeat landscape.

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

## 5. Extracting high quality gene models
The purpose of most genome annotation projects is ultimately, on some level, to produce a functional genome annotation; that is, to identify and name homologous genomic features. In particular, gene models are often what we are most interested in. Therefore, choosing which evidence to provide to the annotation pipeline is one of the most important decisions a user makes. At a minimum, a researcher should have a transcriptome from the same organism, but the addition of ESTs and protein models will greatly improve final gene models. Most non-model systems will not have EST data or sets of manually curated proteins for annotation. It's tempting to use the giant repositories online to pull ESTs and protein models from other organisms, and many papers, walkthroughs, and software docs say it's fine to use these data from "closely related organisms". Unfortunately, virtually no one states what "closely related" means and what the short comings are of using less closely related organisms. As far as I am aware, Stefanie Konig _et al._ (2017) provide the only assessment of accuracy when annotating a target genome (_Drosphila melanogaster_) with protein models from increasing distantly related taxa. Their Figure 2 is below.

<img src="https://github.com/isgilman/finalproject/blob/master/Figures/Konig_etal_2018_Fig2.png" align="middle" width="750"/>

A few notes are needed to fully explain this figure out of context. See also Box 4 of Yandell _et al._ (2012) for more information on annotation accuracy.
- these metrics are usually measured on a nucleotide basis, but they do not specify that here (alternatively they can be measured at the exon level)
- "exon F1" = "accuracy", where accuracy is the harmonic mean of specificity and sensitivity
  - sensitivity = (true positives)/(true positives + false negatives); a measure of what fraction of the reference was predicted
  - specificity = (true positives)/(true positives + false positives); a measure of the overlap between prediction and reference annotation
- Ding _et al._ (2015) find a divergence time of ~65 MY between _Drosphila_ and _Musca_ using mitochondial data
- divergence dates between memebers of _Drosphila_ are given in the table below from Obbard _et al._ (2012), who suggest the Hawaiian Island divergence models may be less accurate than the previously published dates or those based on mutation rate

<img src="https://github.com/isgilman/finalproject/blob/master/Figures/Obbard_etal_2012_Table3.png" align="middle" width="750"/>

**Fill in some more information about what this means later. Main point is that the pipeline will fork here. One path will use the _B. vulgaris_ proteins and the other will not.**

### 5.1 Gene structure annotation and analysis with PASA
I'll be using the [PASA pipeline](https://github.com/PASApipeline/PASApipeline/wiki) wrapper in `FUNannotate`, the `train` command.

First I'll create a new directory called `PASA` and then use the cleaning script provided.
```bash
(super_funannotate) [isg4@c14n06 Pamilis_FUNannotate]$ mkdir TRAIN
(super_funannotate) [isg4@c14n06 Pamilis_FUNannotate]$ cd TRAIN/
```

When I tried to run the test command, below, I got an error saying `Missing Dependencies: fasta.`
```bash
(super_funannotate) [isg4@c13n01 TRAIN]$ funannotate train --input ../MASK/Final_MASK/Pamilis_FHR.clean.sort.FINALmask.fasta --out ./PASA --left ../data/1kp_transcriptome/ERR2040261_R1_.fastq --right ../data/1kp_transcriptome/ERR2040261_R2_.fastq --species "Portulaca amilis" --cpus 20 --memory 100G
```

I checked that I had `fasta` installed, and I did, but the program is called `fasta36` on my machine. Following [this suggestion](https://github.com/nextgenusfs/funannotate/issues/243#issuecomment-449535313) I created a symlink that solved the problem.

```bash
(super_funannotate) [isg4@c13n01 TRAIN]$ cd /gpfs/ysm/project/isg4/conda_envs/super_funannotate/funannotate_deps/fasta-36/bin/
(super_funannotate) [isg4@c13n05 bin]$ ln -s fasta36 fasta
(super_funannotate) [isg4@c13n05 bin]$ cd ~/scratch60/Pamilis_FUNannotate/TRAIN
```

However, when I tried to run the `train` command with my raw `.fastq` files I repeatedly received an error from BioPython: `ValueError: Sequence and quality captions differ`. I think this is being thrown during `trimmomatic`, which I've run before on these files. So I tried to use my [previously generated](https://github.com/isgilman/finalproject/wiki/Step-by-step-genome-annotation-of-Portulaca-amilis#12-guided-transcriptome-assembly) Trinity-guided transcripts. This did not solve the problem so I took the advice of peterjc from [this issue](https://github.com/biopython/biopython/issues/1898#issuecomment-455532783) and commented out

```python
raise ValueError("Sequence and quality captions differ.")
```

and replaced it with

```python
warnings.warn("Sequence and quality captions differ.", BiopythonParserWarning)
```

 which allowed `FUNannotate` to continue. After that, an error stating `TransDecoder.LongOrfs` and `TransDecoder.Predict` could not be found.

```bash
* Running CMD: /gpfs/ysm/project/isg4/conda_envs/super_funannotate/funannotate_deps/PASApipeline/pasa-plugins/transdecoder/TransDecoder.Predict -t __all_transcripts.fasta
Cant exec "/gpfs/ysm/project/isg4/conda_envs/super_funannotate/funannotate_deps/PASApipeline/pasa-plugins/transdecoder/TransDecoder.Predict": No such file or directory at /gpfs/ysm/project/isg4/conda_envs/super_funannotate/funannotate_deps/PASApipeline/PerlLib/Pipeliner.pm line 175.
Error, cmd: /gpfs/ysm/project/isg4/conda_envs/super_funannotate/funannotate_deps/PASApipeline/pasa-plugins/transdecoder/TransDecoder.Predict -t __all_transcripts.fasta  died with ret -1 No such file or directory at /gpfs/ysm/project/isg4/conda_envs/super_funannotate/funannotate_deps/PASApipeline/PerlLib/Pipeliner.pm line 186.
	Pipeliner::run(Pipeliner=HASH(0x55baaff45428)) called at /gpfs/ysm/project/isg4/conda_envs/super_funannotate/funannotate_deps/PASApipeline/Launch_PASA_pipeline.pl line 1044
```
For some reason, although I had a `transdecoder` directory installed in `$PASAHOME/pasa-plugins/`,  there was nothing inside it. I created a symlink to a previous `TransDecoder` install and that fixed the issue.

```bash
(super_funannotate) [isg4@c14n03 transdecoder]$ ln -s ~/project/apps/TransDecoder/ $PASAHOME/pasa-plugins/transdecoder
```

Then I ran tried running `train` again step in a batch file

```bash
(super_funannotate) [isg4@c14n03 TRAIN]$ funannotate train --input ../MASK/Final_MASK/Pamilis_FHR.clean.sort.FINALmask.fasta --out ./PASA --left /home/isg4/scratch60/P_amilis_genome/Transcriptomics/ERR2040261_1.overep_filtered.fq --right /home/isg4/scratch60/P_amilis_genome/Transcriptomics/ERR2040261_2.overep_filtered.fq --trinity ~/scratch60/P_amilis_genome/Transcriptomics/Trinity-guided/trinity_out_dir/Trinity-GG.fasta --species "Portulaca amilis" --cpus 20 --memory 50G --no_trimmomatic
```

but in the logfile I noticed that I didn't recover any gene models

```bash
[06/18/19 16:38:38]: Wrote 0 PASA gene models
```

which is is related to hardmasking the genome.

```bash
Error, feature_seq: XXXXXXXXXXXXCACTCAGTATGAGTACTACAA contains non-GATC chars... skipping
```
So I ended up [going back]() to `RepeatMasker` and rerunning it (along with `ProcessRepeats`) with the flag `-x`, which hardmasks the genome, changed to `-xsmall`, which softmasks.

### 4.6 Training gene predictors
The next step in the `FUNannotate` pipeline is `predict`. First I'll make the `funannotate_database`, which maybe should have been done earlier, but wasn't necessary. When I tried to setup the databse using

```bash
(super_funannotate) [isg4@c20n11 Pamilis_FUNannotate]$ funannotate setup --install all --busco_db embryophyta --database funannotate_database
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

Then `predict` was run in a batch file from the `TRAIN` database because I think it requires the directory hierarchy in the `training` directory.
```bash
#!/bin/bash
#SBATCH --job-name=PREDICT
#SBATCH --time=5-00:00:00
#SBATCH -c 20
#SBATCH -p general
#SBATCH --mem=48G
#SBATCH --mail-type=ALL
#SBATCH --mail-user=ian.gilman@yale.edu
#SBATCH --output=predict-%j.out
#SBATCH --error=predict-%j.err
#SBATCH --ntasks-per-node=1

funannotate predict -i ../MASK/Final_MASK/Pamilis_FHR.clean.sort.FINALsoftmask.fasta -o ./ -s "Portulaca amilis" --cpus 20 --genemark_mode ET --busco_seed_species embryophyta --optimize_augustus --busco_db embryophyta --organism other
```

but I received the following error

```python
Traceback (most recent call last):
  File "/gpfs/ysm/project/isg4/conda_envs/super_funannotate/funannotate/bin/funannotate-predict.py", line 733, in <module>
    lib.runSubprocess(cmd, '.', lib.log)
  File "/gpfs/ysm/project/isg4/conda_envs/super_funannotate/funannotate/lib/library.py", line 694, in runSubprocess
    proc = subprocess.Popen(cmd, cwd=dir, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
  File "/gpfs/ysm/project/isg4/conda_envs/super_funannotate/lib/python2.7/subprocess.py", line 394, in __init__
    errread, errwrite)
  File "/gpfs/ysm/project/isg4/conda_envs/super_funannotate/lib/python2.7/subprocess.py", line 1047, in _execute_child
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

### Big to dos
- Syntenty stuff
  - https://github.com/tanghaibao/jcvi/wiki/MCscan-(Python-version)
  - See [Zao and Schranz (2019)](https://www.pnas.org/content/116/6/2165)


## Appendix
### A1: References
- [Wang _et al._ 2016](https://www.nature.com/articles/ncomms11708)
- Stefanie Konig, Lars Romoth, and Mario Stanke. (2017). Comparative Genome Annotation. In Setubal J.C., Stoye J., and Stadler P.F. _Comparative Genomics_. New York, NY: Humana Press.
- Yandell M., Ence D. 2012. A beginner's guide to eukaryotic genome annotation. Nat Rev Genet. 13:1–14.
- Ding S., Li X., Wang N., Cameron S.L., Mao M., Wang Y., Xi Y., Yang D. 2015. The Phylogeny and Evolutionary Timescale of Muscoidea (Diptera: Brachycera: Calyptratae) Inferred from Mitochondrial Genomes. PLoS ONE. 10:e0134170.