# _Portulaca amilis_ genome project
In this Wiki I'll walk through the entire genome annotation process for _Portulaca amilis_. I'll be using large portions of previous walk-throughs (e.g. [Ya Yang's transcriptome assembly pipeline](https://bitbucket.org/yanglab/phylogenomic_dataset_construction/), [Daren Card's MAKER annotation pipeline](https://gist.github.com/darencard/bb1001ac1532dd4225b030cf0cd61ce2)) and assume anyone reading/using this has a fair amount of comfort with the command line because there will inevitably be slight differences in commands and directory hierarchies across users and platforms. Although vignettes on genome annotation exists already, most only show the short, successful path taken. I hope that this Wiki in particular helps clarify common issues faced by users who are new to these software, file formats, etc.

Many of the genomics tools used for genome annotation are pipelines or wrappers that leverage other software, often requiring specific versions or builds, making these packages finicky at best and unusable at worst. To alleviate some of headaches associated with integrating all of these pieces of software I'm going to great a new `conda` environment called `genome` to manage packages; so when things inevitably break, the problems will be contained, traceable, and  more easily rebuilt or removed. See [Supplementary materials](https://github.com/isgilman/finalproject/wiki/Step-by-step-genome-annotation-for-Portulaca-amilis#supplementary-information) for a full `conda` environment description. In addition to using `conda` to manage my environment, I'll take advantage of some software already installed on Yale HPC's [Farnam Cluster](https://docs.ycrc.yale.edu/clusters-at-yale/clusters/farnam/). I've found that using these installations addresses issues where multiple pieces of software wrapped in a single package attempt to use different, incompatible versions of the same dependencies or look for dependencies in incorrect directories. All other software is installed in a directory called `apps`. As always, _actually reading_ any `README` and/or `INSTALL` files goes a long, long way.

```bash
[isg4@farnam ~]$ conda create --name genome
[isg4@farnam ~]$ conda activate genome
```
## 0 Quality control
I'm going to try a suite of somewhat redundant quality control packages, most of which focus metrics like contig and gap size and Benchmarking Universal Single Copy Orthologs ([BUSCO](https://busco.ezlab.org)). Many of these same metrics are remeasured in later annotation and prediction steps (e.g. see [Training `Augustus`](https://github.com/isgilman/finalproject/wiki/Step-by-step-genome-annotation-for-Portulaca-amilis#2421-training-augustus)), but it's useful to recalculate these (in particular BUSCO stats) as our annotation improves. Furthermore, some of these pipelines have installation processes that are major headaches (for me, `circos` was a tough one), while others are simple webservers like [gVolante](https://github.com/isgilman/finalproject/wiki/Step-by-step-genome-annotation-for-Portulaca-amilis#02-gvolante-completeness-assessment-of-genometranscriptome-sequences). So it's good to know if they produce similar results, when possible, if you don't want to go through superfluous installs and configurations.

### 0.1 [QUAST](https://github.com/ablab/quast)
QUAST computes various genome quality metrics about
- Contig sizes
- Misassemblies and structural variations
- Genome representation and its functional elements
- Variations of N50 based on aligned blocks

and generates plots for some of these. It can be used with and without a reference genome so that initial quality can be assessed and reassessed after subsequent rounds of curation. One of the most interesting features of QUAST is the [Circos](http://www.circos.ca) output for mapping and visualizing multiple genomic features to a circular representation of the genome. It has to be installed separately, but QUAST will run without it.

**QUAST Installation** `Version: 5.0.2`
```bash
[isg4@farnam apps]$ wget https://downloads.sourceforge.net/project/quast/quast-5.0.2.tar.gz
[isg4@farnam apps]$ tar -xzf quast-5.0.2.tar.gz
[isg4@farnam quast-5.0.2]$ cd quast-5.0.2
[isg4@farnam quast-5.0.2]$ ./setup.py install_full
[isg4@farnam quast-5.0.2]$ ./setup.py test
```
**Circos Installation** `Version: 0.69-6`
`Circos` requires `libgd`
```bash
[isg4@farnam apps]$ wget http://www.circos.ca/distribution/circos-0.69-6.tgz
[isg4@farnam apps]$ tar -xvzf circos-0.69-6.tgz
[isg4@farnam apps]$ module load libgd/2.2.3-foss-2016b
[isg4@farnam apps]$ cd /home/isg4/project/apps/circos-0.69-6/bin
[isg4@farnam bin]$ circos -modules
```
The final command should list the `perl` dependencies and their status. I installed everything that was missing with `cpanm`. Some modules (`Clone`, `GD`, `GD::Polyline`, and `List::MoreUtils`) are throwing the `/bin/sh: /tmp/build/80754af9/perl_1527832170752/_build_env/bin/x86_64-conda_cos6-linux-gnu-gcc: No such file or directory` error. After so much digging around different forums I finally found a [solution](https://github.com/ContinuumIO/anaconda-issues/issues/10690). As I had discussed with various Yale HPC people, the paths to the compilers seemed to be hardcoded, so they were being searched for places that didn't exist. Switching to a different `perl` build fixed this issue.

```bash
[isg4@farnam bin]$ conda install -c conda-forge perl=5.26.2=h470a237_0
```
After switching builds, only `GD` and `GD::Polyline` remain--which the `circos` authors also state are troublesome. I've found that [this walkthrough](https://pachterlab.github.io/kallisto/local_build.html) on locally compiling is one of the more easy to follow if you're having trouble installing packages without `root` privledges.  

```bash
# Install libjpeg
[isg4@farnam bin]$ cd ~/project/apps
[isg4@farnam apps]$ curl -O http://www.ijg.org/files/jpegsrc.v8d.tar.gz
[isg4@farnam apps]$ tar -xzvf jpegsrc.v8d.tar.gz
[isg4@farnam apps]$ cd jpeg-8d/
[isg4@farnam apps]$ export HOME=/home/isg4
[isg4@farnam apps]$ export PATH=$HOME/bin:$PATH
[isg4@farnam apps]$ export LD_LIBRARY_PATH=$HOME/lib:$LD_LIBRARY_PATH
[isg4@farnam apps]$ ./configure --prefix=$HOME
[isg4@farnam apps]$ make
[isg4@farnam apps]$ make install
# Install libpng
[isg4@farnam apps]$ curl -O https://sourceforge.net/projects/libpng/files/libpng16/1.6.36/libpng-1.6.36.tar.gz
[isg4@farnam apps]$ tar -xzvf libpng-1.6.36.tar.gz
[isg4@farnam apps]$ cd libpng-1.6.36/
[isg4@farnam libpng-1.6.36]$ ./configure --prefix=$HOME
[isg4@farnam libpng-1.6.36]$ make
[isg4@farnam libpng-1.6.36]$ make install
# Install lidgd
[isg4@farnam apps]$ curl -O https://github.com/libgd/libgd/releases/download/gd-2.2.5/libgd-2.2.5.tar.gz
[isg4@farnam apps]$ tar -xzvf libgd-2.2.g.tar.gz
[isg4@farnam apps]$ cd libgd-2.2.5/
[isg4@farnam libgd-2.2.5]$ ./configure --prefix=$HOME
** Configuration summary for libgd 2.2.5:

   Support for Zlib:                 yes
   Support for PNG library:          no
   Support for JPEG library:         no
   Support for WebP library:         no
   Support for TIFF library:         no
   Support for Freetype 2.x library: no
   Support for Fontconfig library:   no
   Support for Xpm library:          no
   Support for liq library:          no
   Support for pthreads:             yes
```
The `circos` install guide says we'll need support for Freetype and Fontconfig. But running `circos -module` showed that everything looks fine. I'll try running the example dataset as a test.
```bash
(base) [isg4@farnam circos-0.69-6]$ cd ~/project/apps/circos-0.69-6/example/
(base) [isg4@farnam example]$ ./run
```
This created two images: `circos.png` (below) and `circos.svg`, so everything looks good.

<img src="https://github.com/isgilman/finalproject/blob/master/Figures/circos.png" align="middle" width="500"/>

**QUAST command format**
```bash
quast.py [input_sequence_data] -t [cores]
```
Now to run `QUAST` with `Circos` on our own data. Based on the type of data you start with, you may want to add some additional parameters to your `QUAST` command. For example,
- `--split-scaffolds`: assemblies are scaffolds (rather than contigs)
- `--eukaryote`: genome is eukaryotic--affects gene finding, conserved orthologs finding and contig alignment
- `--large`: genome is large (typically > 100 Mbp)--affects some parameters
- `--k-mer-stats`: compute k-mer-based quality metrics
- `--circos`: plot Circos version of Icarus contig alignment viewer
- `--gene-finding`: enables gene finding
- `--rna-finding`: enables ribosomal RNA gene finding
- `--conserved-genes-finding`: enables search for Universal Single-Copy Orthologs using `BUSCO`

Some of these commands may be redundant (e.g. I think that `--large` is forced by `--eukaryote`), but I'm not entirely sure based on the documentation. When I first ran `QUAST` I received the following warning
>WARNING: License period for GeneMark has ended!
>To update license, please visit http://exon.gatech.edu/GeneMark/license_download.cgi page and fill in the form.
You should choose GeneMarkS tool and your operating system (note that GeneMark is free for non-commercial use).
Download the license key and replace your ~/.gm_key with the updated version. After that you can restart QUAST.

so I went over to the [GeneMark download page](http://exon.gatech.edu/GeneMark/license_download.cgi) and grabbed the GeneMark-ES / ET v.4.38 for Linux 64 key (`gm_key_64`), which fixed the problem. However, if you're using the `conda` build of `QUAST` see [issue 84](https://github.com/ablab/quast/issues/84) for a work around. My final `QUAST` command is rather expensive because of the prediction steps, so I submitted it as a batch file.

```bash
#!/bin/bash
#SBATCH --job-name=QUAST
#SBATCH -c 20
#SBATCH --mem=36G
#SBATCH -t 120:00:00
#SBATCH --mail-type=ALL
#SBATCH --mail-user=ian.gilman@yale.edu
#SBATCH -o quast.%A-%a.out
#SBATCH -e quast.%A-%a.err

python /home/isg4/project/apps/quast-5.0.2/quast.py ~/scratch60/P_amilis_genome/Data/portulaca_26Nov2018_oK3Ko.fixed.fasta -t 20 --split-scaffolds --eukaryote --large --k-mer-stats --circos --gene-finding --rna-finding --conserved-genes-finding
```

The `Circos` plot isn't being generated here for some reason. I'm thinking because I'm not specifying a reference genome.
###### To do list
- Get `Circos` plot working

### 0.2 gVolante: Completeness Assessment of Genome/Transcriptome Sequences
[gVolante](https://gvolante.riken.jp) let's users assess the completeness of their genomes using contig and BUSCO metrics. It's an easy to use webserver. [Here](https://gvolante.riken.jp/script/result.cgi?201812080128-U9FRY4TQPVFK2FAK)is a link to my results, and below is a summary of the BUSCO results.

Total number of core genes queried |	1440
--|--
Complete core genes detected | 1291 (89.65%)
Complete + Partial core genes detected	| 1320 (91.67%)
Number of missing core genes	| 120 (8.33%)
Average number of orthologs per core genes	| 1.06
% of detected core genes that have more than 1 ortholog	| 4.88

After the run finished I downloaded a compressed file containing to results because I'm not sure how long the link will last.

## 1. Transcriptome analysis
For functional annotation of a genome requires a transcriptome, which I snagged from 1kp (reference ID: [ERR2040261](https://www.ncbi.nlm.nih.gov/sra/ERR2040261)) with
```bash
[isg4@farnam Data]$ cd /home/isg4/scratch60/P_amilis_genome/Data
[isg4@farnam Data]$ fastq-dump.2.8.2 --defline-seq '@$sn[_$rn]/$ri' --split-files ERR2040261
```
The `--defline-seq` flag is needed to reformat the headers of the forward and reverse files so that downstream programs recognize them.

I will be following [Ya Yang's pipeline](https://bitbucket.org/yanglab/phylogenomic_dataset_construction/) in part, but using the reference-guided version of `trinity`.
```bash
[isg4@farnam apps]$ git clone https://bitbucket.org/yanglab/phylogenomic_dataset_construction.git
```

### 1.0 Software prerequisites
The pipeline has some prequisites that we need to install.
- [Rcorrector](https://github.com/mourisl/Rcorrector)
```bash
[isg4@farnam ~]$ cd $APPS
[isg4@farnam apps]$ `git clone https://github.com/mourisl/Rcorrector.git`
[isg4@farnam apps]$ cd Rcorrector
[isg4@farnam Rcorrector]$ make
```
`Version: 1.0.3.1`
- [`Trimmomatic`](http://www.usadellab.org/cms/?page=trimmomatic)
```bash
[isg4@farnam ~]$ module load Trimmomatic
```
`Version: 0.036`
- [`Trinity`](https://github.com/trinityrnaseq/trinityrnaseq/wiki)
```bash
[isg4@farnam ~]$ module load Trinity/2.6.5-foss-2016b
```
`Version: 2.6.5`
- [`Bowtie2`](http://bowtie-bio.sourceforge.net/bowtie2/index.shtml)
```bash
[isg4@farnam ~]$ module load Bowtie2/2.3.4.1-foss-2016b
```
`Version: 2.3.4.1`
- [`FastQC`](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/)
```bash
[isg4@farnam ~]$ module load FastQC/0.11.5-Java-1.8.0_121
```
`Version: 0.11.5`
- [`Transrate`](http://hibberdlab.com/transrate/)
I had trouble using `curl` to get his to work so I downloaded from the [install page](http://hibberdlab.com/transrate/installation.html) and then copied to to my cluster account using `rsync`.
`Version: 1.0.3`
- [`TransDecoder`](https://github.com/TransDecoder/TransDecoder/wiki)
```bash
[isg4@farnam apps]$ git clone https://github.com/TransDecoder/TransDecoder.git
```
`Version: 5.5.0`
- [`BLAST`](https://blast.ncbi.nlm.nih.gov/Blast.cgi)
```bash
[isg4@farnam ~]$ `conda install -c bioconda blast`
```
`Version: 2.5.0+`
- [SAMtools](https://www.htslib.org)
```bash
[isg4@farnam ~]$ module load SAMtools/1.9-foss-2016b
```
`Version: 1.9`
- [HISAT2](https://ccb.jhu.edu/software/hisat2/manual.shtml)
```bash
[isg4@farnam ~]$ module load HISAT2/2.1.0-foss-2016b
`Version: 2.1.0`

### 1.1 Read processing
The Yang pipeline specifies that read files needs to be in the format `taxonID_1.fq` and `taxonID_2.fq`. I renamed my files `ERR2040261_1.fq` and `ERR2040261_2.fq`.

**Command format:**
```bash
python filter_fq.py [forward_reads] [reverse_reads] [order_name] [organelle] [cores] [output_dir]
```
- `clean`: removes intermediate files.

```bash
#!/bin/bash
#SBATCH --job-name=filter_fq
#SBATCH -c 20
#SBATCH --mem=36G
#SBATCH -t 60:00:00
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=ian.gilman@yale.edu
#SBATCH -o filter_fq.%A-%a.out
#SBATCH -e filter_fq.%A-%a.err

conda activate genome

python ~/project/apps/phylogenomic_dataset_construction/scripts/filter_fq.py ../Data/1kp_transcriptome/ERR2040261_1.fq ../Data/1kp_transcriptome/ERR2040261_2.fq Caryophyllales both 20 /home/isg4/scratch60/P_amilis_genome/Transcriptomics clean > filter_fq.log
```
The above command will
1. Correct random sequencing error with `Rcorrector`
2. Remove read pairs that cannot be corrected
3. Remove sequencing adapters and low quality sequences with `Trimmomatic`
4. Filter organelle reads (cpDNA, mtDNA or both) with `Bowtie2`. Files containing only organelle reads will be produced which can be use to assemble for example the plastomes with [Fast-Plast](https://github.com/mrmckain/Fast-Plast)
5. Run `FastQC` to check read quality and detect over-represented reads
6. Remove Over-represented sequences

### 1.2 Guided transcriptome assembly with Trinity
#### 1.2.1 Indexing the _P. amilis_ genome and mapping transcriptome reads to indices
First, created the `hisat2` index for the genome.
**Command format:**
```bash
hisat2-build [genome_fasta] [index_prefix]
```

```bash
[isg4@farnam HISAT-indices]$ hisat2-build ../Data/portulaca_26Nov2018_oK3Ko.fasta P_amilis
```
This results in 8 indices that look like `P_amilis.1.ht2`. Now we'll map reads from the transcriptome to these indices which generates a `.sam` file. Downstream analyses with `trinity` require a coordinate-sorted `.bam` file (which just means that the reads are sorted in the file by their position on the genome rather than randomly). The following batch script first creates a path variable (`HISAT2_INDEXES`) that `hisat2` recognizes, then maps the reads using `hisat2`, and finally converts the output to the required `.bam` format using `samtools`.
**Command format:**
```bash
hisat2 -p [cores] --rg-id [read_group_ID] --rg [read_group_info] --summary-file [summary_output] --new-summary -x [index_prefix] -U [forward_reads,reverse_reads] | samtools view -bhuS - | samtools sort - -m [max_memory] -o [output_bam]
```
- `--rg`: This flag lets users to associate metadata with read groups. For example, the sequencing platform can be specified as Illumina with `PU:ILLUMINA`. See [tags in the `samtools` manual](https://samtools.github.io/hts-specs/SAMv1.pdf) for help
- `--new-summary`: Print output in a machine-friendly format.
- `-x`: Note that the index prefix is in the format of a path, for example `/home/isg4/scratch60/P_amilis_genome/HISAT2/indices/P_amilis` for a prefix of `P_amilis`

```bash
#!/bin/bash
#SBATCH --job-name=hisat2bam
#SBATCH -c 8
#SBATCH --mem=48G
#SBATCH -t 48:00:00
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=ian.gilman@yale.edu
#SBATCH -o hisat2bam.%A-%a.out
#SBATCH -e hisat2bam.%A-%a.err

HISAT2_INDEXES=/home/isg4/scratch60/P_amilis_genome/HISAT2/indices

hisat2 -p 20 --rg-id "ERR2040261" --rg "LB:ERR2040261" --rg "PU:ILLUMINA" --rg "SM:ERR2040261_leaf_mature" --summary-file /home/isg4/scratch60/P_amilis_genome/hisat2 --rg-id "ERR2040261" --rg "LB:ERR2040261" --rg "PU:ILLUMINA" --rg "SM:ERR2040261_leaf_mature" --summary-file /home/isg4/scratch60/P_amilis_genome/HISAT2/ERR2040261-alnstats.txt --new-summary -x /home/isg4/scratch60/P_amilis_genome/HISAT2/indices/P_amilis -U /home/isg4/scratch60/P_amilis_genome/Transcriptomics/ERR2040261_1.overep_filtered.fq,/home/isg4/scratch60/P_amilis_genome/Transcriptomics/ERR2040261_2.overep_filtered.fq | samtools view -bhuS - | samtools sort - -m 2G -o ERR2040261.bam

samtools index ERR2040261.bam
```

Brief HISAT2 summary stats:

Total reads | 17281410
  --|--
Aligned 0 time | 752513 (4.35%)
Aligned 1 time | 16261258 (94.10%)
Aligned >1 times |  267639 (1.55%)
Overall alignment rate |  95.65%

I renamed the `ERR2040261.bam` file `ERR2040261.coordSorted.bam` to explicitly denote that it is sorted.

#### 1.2.2 Genome guided transcriptome assembly
Because I have an assembled genome I'll deviate from Ya Yang's pipeline here. We'll use the _P. amilis_ genome scaffolds for a [guided `trinity` assembly](https://github.com/trinityrnaseq/trinityrnaseq/wiki/Genome-Guided-Trinity-Transcriptome-Assembly).

**Command format:**
```bash
Trinity --genome_guided_bam [coordinate_sorted_bam] --genome_guided_max_intron [max_intron_size] --max_memory [max_memory] --CPU [cores]
```

```bash
#!/bin/bash
#SBATCH --job-name=trinity_guided
#SBATCH -c 20
#SBATCH -p general
#SBATCH --mem=120G
#SBATCH -t 72:00:00
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=ian.gilman@yale.edu
#SBATCH -o trinity_guided.%A-%a.out
#SBATCH -e trinity_guided.%A-%a.err

conda activate genome

Trinity --genome_guided_bam /home/isg4/scratch60/P_amilis_genome/HISAT2/ERR2040261.coordSorted.bam --genome_guided_max_intron 10000 --max_memory 110G --CPU 20
```
See `/P_amilis_genome/Transcriptomics/Trinity-guided/trinity_out_dir/Trinity-GG.fasta` for reconstructed transcripts. In Yang's pipeline the output transcripts from `trinity` are put through three filtering steps:
- `transrate`, which filters reads based on internal quality metrics
- `run_chimera_detection.py`, which Yang and Smith (2013) describe
- `corset`, extracts a representative sequence from clusters of transcripts.
But I'm going to skip these for now because we guided our assembly with the genome, which should hopefully increase its quality.

## 1.3 Transcript translation
Note from the authors:
>Ya benchmarked blastp vs. PfamAB vs. both and found that since we have closely related, high quality proteomes available for the Caryophyllales, blastp using a custom blast database is much faster (hours vs. days) and more sensitive than Pfam. You should try both options and see the difference for your data sets. Here we use the blastp-only option.

I'll follow suit and use the _A. thaliana_ and _B. vulgaris_ transcriptomes packaged with Yang's pipeline to build a `blast` database. This is pretty convenient since _P. amilis_ (Portulacaceae) is a member of the Caryophyllales.

```bash
[isg4@farnam Transcriptomics]$ mkdir Transdecoder
[isg4@farnam Transcriptomics]$ cd Transdecoder
[isg4@farnam Transdecoder]$ cat ~/project/apps/phylogenomic_dataset_construction/databases/Atha.fa ~/project/apps/phylogenomic_dataset_construction/databases/Beta.fa  > AthaBeta.fa
[isg4@farnam Transdecoder]$ makeblastdb -in ./AthaBeta.fa -parse_seqids -dbtype prot -out AthaBeta.db
```
Now we can run the `transdecoder` wrapper.

**Editting `transdecoder_wrapper.py`**
I hit a number of issues using this wrapper script.
1. I added parens around print statements using a quick search-and-replace Vim statement: `%s/print \(.*\)/print(\1)/c`
2. I commented out line 133 because there was an `AssertionError`. This error was being caused by asking if the `blast` database exists, but this database is referenced as a path to the database and the database prefix (e.g. `/Transdecoder/mydatabase`, which tells the program to look in `/Transdecoder/` for `blast` database files with the prefix `mydatabase`) and therefore is not a real file.
3. Files aren't being opened and closed correctly in lines 170-192. I substituted a `file.open()` and `file.close()` method for a `with file.open()` method. Here are my rewritten lines 170-192:
```python
    ##ISGinfile = gzip.open(cds,"rb")
    ##ISGfor line in lines:
    ##ISG    if line[0] == ">":
    ##ISG        cdsids.append((line.split(" ")[0][1:]))
    ##ISGfor line in infile:
    ##ISG    if line[0] == ">": cdsids.append((line.split(" ")[0])[1:])
    ##ISGinfile.close()
    with gzip.open(cds, "rb") as f:##ISG
        cds_lines = f.readlines()##ISG
        for line in cds_lines:##ISG
            if line[0]==">":##ISG
                cdsids.append(line.split()[0][1:])##ISG

    assert len(cdsids) > 0, cds+"is not in correct fasta format"
    ##ISGinfile = gzip.open(blastpout,"rb")
    with gzip.open(blastpout, "rb") as b:##ISG
        query_list = [] # list of all query ids
        hitcov_dict = {} # key is hit seqid, value is the max hit coverage
        for line in b.readlines():
            spls = line.strip().split("\t")
            query,hit,piden = spls[0],spls[1],float(spls[2])
            if query not in cdsids:
                continue # only the ones get translated matters
                # Turns out that the cds file contains all seqs that has blastp hits
                # Filtering for ids in cds file doesn't really matter
            query_list.append(query)
            if piden < min_pident or not hit.startswith(hitID):
                continue # only look at highly similar hits to the closest proteome
            hitcov = int(spls[9])-int(spls[8])
            if hit not in hitcov_dict:
                hitcov_dict[hit] = hitcov
            else: hitcov_dict[hit] = max(hitcov_dict[hit],hitcov)
    ##ISGinfile.close()
```
**`transdecoder_wrapper.py` command format**
```bash
python transdecoder_wrapper.py [transcripts] [cores] [strandedness] [output_directory]
```

```bash
#!/bin/bash
#SBATCH --job-name=transdecoder_wrapper
#SBATCH -c 20
#SBATCH -p general
#SBATCH --mem=36G
#SBATCH -t 72:00:00
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=ian.gilman@yale.edu
#SBATCH -o transdecoder_wrapper.%A-%a.out
#SBATCH -e transdecoder_wrapper.%A-%a.err

conda activate genome

python /home/isg4/project/apps/phylogenomic_dataset_construction/scripts/transdecoder_wrapper.py ../Trinity-guided/trinity_out_dir/Trinity-GG.fasta 20 non-stranded .
```
The output files we're mostly concerned with are `Trinity-GG.pep.fa` and `Trinity-GG.cds.fa`. Dr. Yang goes on to do some phylogenetically-aware clustering and paralog pruning but since we mapped everything to the reference genome we shouldn't have to worry as much about these problems. At this point I'll copy the transcriptomics directory with all of these analyses to `project` space for long term storage and use.

###### To do list
- Not critical: compare this transcriptome assembly with that in the 1KP database for [1kp_code QMUN](http://www.onekp.com/public_data.html)

## 2. Genome annotation
I'll be following [Daren Card's MAKER annotation pipeline](https://gist.github.com/darencard/bb1001ac1532dd4225b030cf0cd61ce2) and the [MAKER Tutorial for WGS Assembly and Annotation](http://weatherby.genetics.utah.edu/MAKER/wiki/index.php/MAKER_Tutorial_for_WGS_Assembly_and_Annotation_Winter_School_2018#About_MAKER). Here are the software prerequisites with the versions he used with my notes on installation.

### 2.0 Software prerequisites
**[`MAKER`](http://www.yandell-lab.org/software/maker.html)**
After numerous attempts as installing from source and using `conda`, I settled on using the Yale HPC installed `MAKER`.
Version: 2.31.10
Notes: This install was not configured for MPI, so it's pretty slow.

**[`tRNA-scan`](http://lowelab.ucsc.edu/tRNAscan-SE/)**
First, `tRNA-scan` requires a package called `infernal` that contains `cmscan`. I installed that with `conda` before
```bash
[isg4@farnam ~]$ conda install -c bioconda infernal=1.1.2
[isg4@farnam ~]$ export APPS=/home/isg4/apps
[isg4@farnam ~]$ cd $APPS
[isg4@farnam apps]$ curl -O http://trna.ucsc.edu/software/trnascan-se-2.0.2.tar.gz
[isg4@farnam apps]$ gunzip trnascan-se-2.0.2.tar.gz
[isg4@farnam apps]$ cd tRNAscan-SE-2.0
```
Then I had to edit the `infernal_dir: {bin_dir}` line of `tRNAscan-SE.conf` and `tRNAscan-SE.conf.src` to reflect the path to my `infernal` installation as in [this post](https://bioinformatics.stackexchange.com/questions/4637/trnascan-se-error-fatal-unable-to-find-usr-local-bin-cmsearch-executable).
```bash
[isg4@farnam apps]$ export HOME=/home/isg4
[isg4@farnam apps]$ ./configure --prefix=$HOME
[isg4@farnam apps]$ make
[isg4@farnam apps]$ make install
```

### 2.1 Repeat library construction with RepeatModeler
The first step in _de novo_ genome annotation is building a species specific repeat library for masking purposes. This is done in the MAKER pipeline with RepeatModeler. RepeatModeler collects sequences based on a threshold copy number and then classifies them based on similarity to known transposable elements (TEs). Note that low copy TEs will not be included by RepeatModeler. First we need to install `RepeatMasker` and `RepeatModeler`.

**Installing [RepeatMasker](http://www.repeatmasker.org/RMDownload.html)** | [GitHub](https://github.com/rmhubley/RepeatMasker)
First, download `RepeatMasker` from Github.
```bash
[isg4@farnam ~]$ cd $APPS
[isg4@farnam ~]$ git clone https://github.com/rmhubley/RepeatMasker.git
```
`Version: 1.332`
Then install/download some dependencies.
- [Tandem Repeats Finder](http://tandem.bu.edu/trf/trf.html)
```bash
`conda install -c bioconda trf`
```
`Version: 4.09`
- [RepBase](http://www.girinst.org/repbase/)
Download:`RepBaseRepeatMaskerEdition-20181026.tar.gz`, or whatever the latest version is, from the [Genetic Information Research Institute](http://www.girinst.org/) and move it to the `RepeatMasker` directory.
```bash
[isg4@farnam ~]$ cd $APPS/RepeatMasker
[isg4@farnam RepeatMasker]$ gunzip RepBaseRepeatMaskerEdition-20181026.tar.gz
[isg4@farnam RepeatMasker]$ tar -xvf RepBaseRepeatMaskerEdition-20181026.tar.gz
```
- [Dfam](http://www.dfam.org)
Download `Dfam.hmm.gz` from [here](http://www.dfam.org/releases/Dfam_3.0/families/) and save it to `RepeatMasker/Libraries`
`Version: 23-Sep-2015 05:23`
Notes: Unfortunately, the Dfam 2.0 database only contains data from human, mouse, zebrafish, fruit fly, and nematode. Dfam 3.0 was released in March 2019 and contains "partial libraries for four additional species", although I can't find out what taxa these are. Since I had run `RepeatModeler` and `RepeatMasker` before Dfam 3.0 was released, I'll need to go back and update the repeating masking.

- [Tandem Repeats Finder](http://tandem.bu.edu/trf/trf.html)
```bash
[isg4@farnam ~]$ conda install -c bioconda trf
```
`Version: 4.09`

Lastly, we need to configure `RepeatMasker` once all the dependencies are installed.
```bash
[isg4@farnam apps]$ cd RepeatMasker
[isg4@farnam apps]$ perl ./configure
```

**[RepeatModeler](http://www.repeatmasker.org/RepeatModeler/)** | [GitHub](https://github.com/rmhubley/RepeatModeler)
`RepeatModeler` also has some dependencies we'll need to install but first we'll clone it from GitHub.
```bash
[isg4@farnam ~]$ cd $APPS
[isg4@farnam ~]$ git clone https://github.com/rmhubley/RepeatModeler.git
```
`Version: 1.0.11`
Now to the dependencies.
- `RECON` (available at [RepeatModeler](http://www.repeatmasker.org/RepeatModeler/))
```bash
[isg4@farnam apps]$ curl -O http://www.repeatmasker.org/RepeatModeler/RECON-1.08.tar.gz
[isg4@farnam apps]$ gunzip RECON-1.08.tar.gz
[isg4@farnam apps]$ cd RECON-1.08
[isg4@farnam RECON-1.08]$ make
[isg4@farnam RECON-1.08]$ make install
```
`Version: 1.08`

- `RepeatScout` (available at [RepeatModeler](http://www.repeatmasker.org/RepeatModeler/))
[isg4@farnam apps]$ curl -O http://www.repeatmasker.org/RepeatScout-1.0.5.tar.gz
[isg4@farnam apps]$ gunzip RepeatScout-1.0.5.tar.gz
[isg4@farnam apps]$ cd RepeatScout-1
[isg4@farnam RepeatScout-1]$ make
`Version: 1.0.5`

Now we're ready to build a repeat database using the _P. amilis_ genome.
```bash
[isg4@farnam RepeatModeler]$ BuildDatabase -name Portulaca_amilis -engine ncbi ../Data/portulaca_26Nov2018_oK3Ko.fasta

>>> Building database Portulaca_amilis:
>>>  Adding ../Data/portulaca_26Nov2018_oK3Ko.fasta to database
>>> Number of sequences (bp) added to database: 4053 ( 403885173 bp )
```

Next, as a batch job, run RepeatModeler using the `Portulaca_amilis` database.
```bash
#!/bin/bash
#SBATCH --job-name=repeat_modeler
#SBATCH --time=144:00:00
#SBATCH -c 20
#SBATCH -p general
#SBATCH --mem=36G
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=ian.gilman@yale.edu
#SBATCH --output=repeatmodeler-%A-%a.out
#SBATCH --error=repeatmodeler-%A-%a.err
#SBATCH --ntasks-per-node=1

/home/isg4/project/apps/RepeatModeler/RepeatModeler -pa 36 -engine ncbi -database Portulaca_amilis
```

Here is the tail end of the resulting output:
```BashDiscovery complete: 2130 families found
Classifying Repeats...
RepeatClassifier Version open-1.0.11
===============================
Search Engine = ncbi
  - Looking for Simple and Low Complexity sequences..
  - Looking for similarity to known repeat proteins..
  - Looking for similarity to known repeat consensi..
Classification Time: 01:49:18 (hh:mm:ss) Elapsed Time
Program Time: 18:00:32 (hh:mm:ss) Elapsed Time
Working directory:  /gpfs/ysm/scratch60/isg4/P_amilis_genome/RepeatModeler/RM_28676.MonMar41925222019
may be deleted unless there were problems with the run.

The results have been saved to:
  Portulaca_amilis-families.fa  - Consensus sequences for each family identified.
  Portulaca_amilis-families.stk - Seed alignments for each family identified.

This version of RepeatModeler can upload families directly to the
open repeat database - Dfam_consensus.  Please consider uploading your final
curated library using the RepeatModeler "util/dfamConsensusTool.pl" script
( details at http://www.repeatmasker.org/RepeatModeler/dfamConsensusTool ) or
posting your raw (uncurated) RepeatModeler results to the TE Raw Dataset
Repository ( http://www.repeatmasker.org/Dfam_consensus/#/public/repository ).
```
The main outputs from this run of `RepeatModeler` are in the directory `/home/isg4/scratch60/P_amilis_genome/RepeatModeler/RM_28676.MonMar41925222019`, which contains the following files of interest:
- `1.6M Mar  5 11:36 consensi.fa`
- `1.6M Mar  5 13:25 consensi.fa.classified`
- `1.6M Mar  5 12:12 consensi.fa.masked`
- `123M Mar  5 13:25 families-classified.stk`
- `123M Mar  5 11:36 families.stk`

###### To do list
- Make sure to add data to above libraries when done

### 2.2 Classify unknown TEs with `TEclass`
After identification and classification of repeats with `RepeatModeler`, 1464/2130 (68.7%) repeats were still unclassified. [`TEclass`](http://www.compgen.uni-muenster.de/tools/teclass/index.hbi?lang=en) classifies unknown transpsosable elements into DNA transposons, LTRs, LINEs, and SINEs, and identified ORFs.

The `consensi.fa.classified` file from `RepeatModeler` was input into the `TEclass` [online tool](http://www.compgen.uni-muenster.de/tools/teclass/generate/index.pl?lang=en). [Here](http://www.compgen.uni-muenster.de/tools/teclass/generate/index.pl?id=155188653124595) is a link to the output.

**Repeat statistics:**
Total  |  2118
--|--
DNA transposons  |  686
LTRs  |  610
LINEs |  292
SINEs |  67
Unclear |  463

The output file `P_amilis.consensi.fa.classified-lib.txt` was reformatted for consistency with `RepeatModeler` output using regex:
1. find: `^>(\w*.*)#(Unknown)(.*)\|TEclass result: (\w+)\|.*`; replace: `>$1#$4 $3`
2. find: `unclear`; replace: `Unknown`

It was saved as `P_amilis.consensi.classified.fa`.

### 2.3 Mask repeats with `RepeatMasker`
For an indepth overview of `RepeatMasker`, see [this chapter](http://sebastien.tempel.free.fr/Boulot/UsingRepeatMasker.pdf) from Sebastian Tempel. As in the _Boa_ annotation, we'll do multiple rounds of repeat masking, with the output of a given run then fed into the next round of masking as input.

#### 2.3.1 _P. amilis_ custom library
For this first run I'll use the _P. amilis_ custom library and output to directory `P_amilis_mask`.

Command format:
`RepeatMasker -a -gff -x -pa [N cores] -e [search engine] -lib [repeat library] [genome fasta]`
- `-a` : Writes alignments in .align output file
- `-gff` : Creates an additional Gene Feature Finding format output
- `-x` : Returns repetitive regions masked with Xs rather than Ns

`RepeatMasker -a -gff -x -pa 20 -e ncbi -lib /home/isg4/scratch60/P_amilis_genome/TEclass/P_amilis.consensi.classified.fa ../Data/portulaca_26Nov2018_oK3Ko.fasta`

```bash
#!/bin/bash
#SBATCH --job-name=repeat_masker
#SBATCH --time=72:00:00
#SBATCH -c 16
#SBATCH -p general
#SBATCH --mem=48G
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=ian.gilman@yale.edu
#SBATCH --output=repeatmasker-%A-%a.out
#SBATCH --error=repeatmasker-%A-%a.err
#SBATCH --ntasks-per-node=1

/home/isg4/project/apps/RepeatMasker/RepeatMasker -a -gff -x -pa 20 -e ncbi -lib /home/isg4/scratch60/P_amilis_genome/TEclass/P_amilis.consensi.classified.fa ../Data/portulaca_26Nov2018_oK3Ko.fasta
```
Here is the resulting `.tbl` file statistics:
```bash
==================================================
file name: portulaca_26Nov2018_oK3Ko.fasta
sequences:          4053
total length:  403885173 bp  (400444544 bp excl N/X-runs)
GC level:         37.05 %
bases masked:  186495552 bp ( 46.18 %)
==================================================
               number of      length   percentage
               elements*    occupied  of sequence
--------------------------------------------------
SINEs:            32632      4910134 bp    1.22 %
      ALUs            0            0 bp    0.00 %
      MIRs            0            0 bp    0.00 %

LINEs:            90978     24862301 bp    6.16 %
      LINE1       23598     10541551 bp    2.61 %
      LINE2         154        44815 bp    0.01 %
      L3/CR1          0            0 bp    0.00 %

LTR elements:    175015     75606386 bp   18.72 %
      ERVL            0            0 bp    0.00 %
      ERVL-MaLRs      0            0 bp    0.00 %
      ERV_classI      0            0 bp    0.00 %
      ERV_classII     0            0 bp    0.00 %

DNA elements:    259282     53048834 bp   13.13 %
     hAT-Charlie    359        90896 bp    0.02 %
     TcMar-Tigger     0            0 bp    0.00 %

Unclassified:    104129     21755512 bp    5.39 %

Total interspersed repeats:180183167 bp   44.61 %


Small RNA:         3162       598313 bp    0.15 %

Satellites:         552       406101 bp    0.10 %
Simple repeats:  132909      6308671 bp    1.56 %
Low complexity:   17954       863838 bp    0.21 %
==================================================
```
No we can take the ouputs and generate a [repeat landscape](http://repeatmasker.org/genomicDatasets/RMGenomicDatasets.html). Zack had some trouble directly using the accessory scripts included with `repeatmasker` (`calcDivergenceFromAlign.pl` and `createRepeatLandscape.pl`) so we're using this [parser](https://github.com/4ureliek/Parsing-RepeatMasker-Outputs), which was installed using `git clone` instead. First we'll parse the `.align` file to generate relavent stats (using the `--parse` flag) and then build the files needed for plotting (using the `--land` flag). My first run through this with 120G of memory quit because it exceeded the memory limit. I'm going to put it on the `bigmem` node instead.

```bash
#!/bin/bash
#SBATCH --job-name=parseRM
#SBATCH --time=72:00:00
#SBATCH -p bigmem
#SBATCH -N 1
#SBATCH -c 16
#SBATCH --mem 200G
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=ian.gilman@yale.edu
#SBATCH --output=parseRM-%A-%a.out
#SBATCH --error=parseRM-%A-%a.err

conda activate genome

perl ~/project/apps/Parsing-RepeatMasker-Outputs/parseRM.pl -i portulaca_26Nov2018_oK3Ko.fasta.align -g 403885173 --parse
perl ~/project/apps/Parsing-RepeatMasker-Outputs/parseRM.pl -i portulaca_26Nov2018_oK3Ko.fasta.align --land 50,1 -v
```

To keep repeat libraries clearly labeled I've renamed most output files by removing `.fasta.` or `.fasta.align.` to `Pamilis` or `Pamilis_`.

```bash
[isg4@farnam P_amilis_mask]$ mv portulaca_26Nov2018_oK3Ko.fasta.align.landscape.Div.Rclass.tab portulaca_26Nov2018_oK3Ko.Pamilis_landscape.Div.Rclass.tab
[isg4@farnam P_amilis_mask]$ mv portulaca_26Nov2018_oK3Ko.fasta.align.landscape.Div.Rfam.tab portulaca_26Nov2018_oK3Ko.Pamilis_landscape.Div.Rfam.tab
[isg4@farnam P_amilis_mask]$ mv portulaca_26Nov2018_oK3Ko.fasta.align.landscape.Div.Rname.tab portulaca_26Nov2018_oK3Ko.Pamilis_landscape.Div.Rname.tab
[isg4@farnam P_amilis_mask]$ mv portulaca_26Nov2018_oK3Ko.fasta.align.parseRM.all-repeats.tab portulaca_26Nov2018_oK3Ko.Pamilis_parseRM.all-repeats.tab
[isg4@farnam P_amilis_mask]$ mv portulaca_26Nov2018_oK3Ko.fasta.align.parseRM.summary.tab portulaca_26Nov2018_oK3Ko.Pamilis_parseRM.summary.tab
[isg4@farnam P_amilis_mask]$ mv portulaca_26Nov2018_oK3Ko.fasta.masked portulaca_26Nov2018_oK3Ko.Pamilis_masked.fasta
[isg4@farnam P_amilis_mask]$ mv portulaca_26Nov2018_oK3Ko.fasta.masked.align portulaca_26Nov2018_oK3Ko.Pamilis_masked.align
[isg4@farnam P_amilis_mask]$ mv portulaca_26Nov2018_oK3Ko.fasta.masked.cat.gz portulaca_26Nov2018_oK3Ko.Pamilis_masked.cat.gz
[isg4@farnam P_amilis_mask]$ mv portulaca_26Nov2018_oK3Ko.fasta.masked.masked portulaca_26Nov2018_oK3Ko.Pamilis_masked.masked
[isg4@farnam P_amilis_mask]$ mv portulaca_26Nov2018_oK3Ko.fasta.masked.out portulaca_26Nov2018_oK3Ko.Pamilis_masked.out
[isg4@farnam P_amilis_mask]$ mv portulaca_26Nov2018_oK3Ko.fasta.masked.out.gff portulaca_26Nov2018_oK3Ko.Pamilis_masked.out.gff
[isg4@farnam P_amilis_mask]$ mv portulaca_26Nov2018_oK3Ko.fasta.masked.tbl portulaca_26Nov2018_oK3Ko.Pamilis_masked.tbl
[isg4@farnam P_amilis_mask]$ mv portulaca_26Nov2018_oK3Ko.fasta.out portulaca_26Nov2018_oK3Ko.Pamilis.out
[isg4@farnam P_amilis_mask]$ mv portulaca_26Nov2018_oK3Ko.fasta.align portulaca_26Nov2018_oK3Ko.Pamilis.align
```


#### 2.3.2 Viridiplantae library
For this first run I'll use a Viridiplantae library assembled from plants on RepBase and output to directory `Pamilis_Viridiplantae_mask`. The repeat libraries for Viridiplantae come from grasses and _Arabidopsis thaliana_, so I don't expect too much to be added to our _ab initio_ library. **Important**: the `-lib` has been substituted for `-species` to tell `RepeatMasker` to search RepBase for all Viridiplantae repeats instead of a custom library. Following the _Boa_ walkthrough, it looks like the masked output from custom library is then fed back into `repeatmasker` for the next round of masking instead of doing two separate masks on the same input scaffolds. Here I'm trying this and I'll compare the outputs from all three.
```bash
#!/bin/bash
#SBATCH --job-name=repeat_masker
#SBATCH --time=72:00:00
#SBATCH -c 16
#SBATCH -p general
#SBATCH --mem=48G
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=ian.gilman@yale.edu
#SBATCH --output=repeatmasker-%A-%a.out
#SBATCH --error=repeatmasker-%A-%a.err
#SBATCH --ntasks-per-node=1

/home/isg4/project/apps/RepeatMasker/RepeatMasker -a -gff -x -pa 20 -e ncbi -species viridiplantae /home/isg4/scratch60/P_amilis_genome/RepeatMasker/P_amilis_mask/portulaca_26Nov2018_oK3Ko.Pamilis_masked.fasta
```

The results show that almost all of the repeats masked in the Viridiplantae only mask were already detected in the _de novo_ library.

```bash
==================================================
file name: portulaca_26Nov2018_oK3Ko.fasta.masked
sequences:          4053
total length:  403885173 bp  (214147364 bp excl N/X-runs)
GC level:         37.24 %
bases masked:    2402689 bp ( 0.59 %)
==================================================
               number of      length   percentage
               elements*    occupied  of sequence
--------------------------------------------------
Retroelements         7149      1413325 bp    0.35 %
   SINEs:               42         3347 bp    0.00 %
   Penelope              0            0 bp    0.00 %
   LINEs:             1777       258286 bp    0.06 %
    CRE/SLACS            2           77 bp    0.00 %
     L2/CR1/Rex          0            0 bp    0.00 %
     R1/LOA/Jockey       0            0 bp    0.00 %
     R2/R4/NeSL          0            0 bp    0.00 %
     RTE/Bov-B          84        12027 bp    0.00 %
     L1/CIN4          1689       246220 bp    0.06 %
   LTR elements:      5330      1151692 bp    0.29 %
     BEL/Pao             0            0 bp    0.00 %
     Ty1/Copia        2902       740890 bp    0.18 %
     Gypsy/DIRS1      2202       350576 bp    0.09 %
       Retroviral        0            0 bp    0.00 %

DNA transposons       3308       707766 bp    0.18 %
   hobo-Activator      741       232569 bp    0.06 %
   Tc1-IS630-Pogo       66        23441 bp    0.01 %
   En-Spm                0            0 bp    0.00 %
   MuDR-IS905            0            0 bp    0.00 %
   PiggyBac              0            0 bp    0.00 %
   Tourist/Harbinger   368        68250 bp    0.02 %
   Other (Mirage,        3          147 bp    0.00 %
    P-element, Transib)

Rolling-circles          0            0 bp    0.00 %

Unclassified:          711       132855 bp    0.03 %

Total interspersed repeats:     2253946 bp    0.56 %


Small RNA:             706        93632 bp    0.02 %

Satellites:            127        14073 bp    0.00 %
Simple repeats:        558        35176 bp    0.01 %
Low complexity:        119         6682 bp    0.00 %
==================================================
```

The outputs were again renamed to reflect both masks.
```bash
[isg4@farnam Pamilis_Viridiplantae_mask]$ mv portulaca_26Nov2018_oK3Ko.fasta.masked.align portulaca_26Nov2018_oK3Ko.Pamilis_Viridiplantae_masked.align
[isg4@farnam Pamilis_Viridiplantae_mask]$ mv portulaca_26Nov2018_oK3Ko.fasta.masked.align.landscape.Div.Rclass.tab portulaca_26Nov2018_oK3Ko.Pamilis_Viridiplantae_landscape.Div.Rclass.tab
[isg4@farnam Pamilis_Viridiplantae_mask]$ mv portulaca_26Nov2018_oK3Ko.fasta.masked.align.landscape.Div.Rfam.tab portulaca_26Nov2018_oK3Ko.Pamilis_Viridiplantae_landscape.Div.Rfam.tab
[isg4@farnam Pamilis_Viridiplantae_mask]$ mv portulaca_26Nov2018_oK3Ko.fasta.masked.align.landscape.Div.Rname.tab portulaca_26Nov2018_oK3Ko.Pamilis_Viridiplantae_landscape.Div.Rname.tab
[isg4@farnam Pamilis_Viridiplantae_mask]$ mv portulaca_26Nov2018_oK3Ko.fasta.masked.align.parseRM.all-repeats.tab portulaca_26Nov2018_oK3Ko.Pamilis_Viridiplantae_parseRM.all-repeats.tab
[isg4@farnam Pamilis_Viridiplantae_mask]$ mv portulaca_26Nov2018_oK3Ko.fasta.masked.align.parseRM.summary.tab portulaca_26Nov2018_oK3Ko.Pamilis_Viridiplantae_parseRM.summary.tab
[isg4@farnam Pamilis_Viridiplantae_mask]$ mv portulaca_26Nov2018_oK3Ko.fasta.masked.cat.gz portulaca_26Nov2018_oK3Ko.Pamilis_Viridiplantae_masked.cat.gz
[isg4@farnam Pamilis_Viridiplantae_mask]$ mv portulaca_26Nov2018_oK3Ko.fasta.masked.masked portulaca_26Nov2018_oK3Ko.Pamilis_Viridiplantae_masked.fasta
[isg4@farnam Pamilis_Viridiplantae_mask]$ mv portulaca_26Nov2018_oK3Ko.fasta.masked.out portulaca_26Nov2018_oK3Ko.Pamilis_Viridiplantae_masked.out
[isg4@farnam Pamilis_Viridiplantae_mask]$ mv portulaca_26Nov2018_oK3Ko.fasta.masked.out.gff portulaca_26Nov2018_oK3Ko.Pamilis_Viridiplantae_masked.out.gff
[isg4@farnam Pamilis_Viridiplantae_mask]$ mv portulaca_26Nov2018_oK3Ko.fasta.masked.tbl portulaca_26Nov2018_oK3Ko.Pamilis_Viridiplantae_masked.tbl
```

#### 2.3.3 Processing repeats for MAKER input
Now we'll combine the results from the two repeat libraries and polish them with `ProcessRepeats`. From [Sebastian Tempel](http://sebastien.tempel.free.fr/Boulot/UsingRepeatMasker.pdf)
>ProcessRepeats follows the RepeatMasker application. It organizes and processes the results by assembling and sorting the fragmented repeats. Many repeat subfamilies are similar to each other and could be close in the sequence, thus the main difficulty of ProcessRepeats algorithm is to merge fragmented repeats and to assign appropriate subfamily names to the search engine output.

This process involves copying the final `repeatmasker` output (`Pamilis_Viridiplantae`) `.fasta` and `.out` files to a new directory that I called `Full_mask`, unzipping the `.cat` mask files, and combining the unzipped `.cat` files, which `ProcessRepeats` takes as an input.
```bash
[isg4@farnam Full_mask]$ cp ../Pamilis_Viridiplantae_mask/portulaca_26Nov2018_oK3Ko.Pamilis_Viridiplantae_masked.fasta ./portulaca_26Nov2018_oK3Ko.full_mask.fasta
[isg4@farnam Full_mask]$ cp ../Pamilis_Viridiplantae_mask/portulaca_26Nov2018_oK3Ko.Pamilis_Viridiplantae_masked.out ./portulaca_26Nov2018_oK3Ko.full_mask.out
[isg4@farnam Full_mask]$ gunzip ../Pamilis_Viridiplantae_mask/*.cat.gz ../P_amilis_mask/*.cat.gz
[isg4@farnam Full_mask]$ cat ../P_amilis_mask/*.cat ../Pamilis_Viridiplantae_mask/*.cat > portulaca_26Nov2018_oK3Ko.full_mask.cat
```

Here is the final `ProcessRepeats` command which
```bash
#!/bin/bash
#SBATCH --job-name=process_repeats
#SBATCH --time=48:00:00
#SBATCH -c 16
#SBATCH -p general
#SBATCH --mem=48G
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=ian.gilman@yale.edu
#SBATCH --output=processrepeats-%A-%a.out
#SBATCH --error=processrepeats-%A-%a.err
#SBATCH --ntasks-per-node=1

conda activate genome
ProcessRepeats -species viridiplantae ./portulaca_26Nov2018_oK3Ko.full_mask.cat
```

I'm receiving an error that `Text::Soundex` can't be found. Install with `cpanm` is failing with message `x86_64-conda_cos6-linux-gnu-gcc: No such file or directory`. [This issue](https://github.com/ContinuumIO/anaconda-issues/issues/6232) recommends `conda install gxx_linux-64` as a fix, but this didn't do it for me. Now trying the suggestion of [this thread](https://stackoverflow.com/questions/46450912/unable-to-execute-x86-64-conda-cos6-linux-gnu-gcc-no-such-file-or-directory/47763117), which is to update `conda` with `conda update conda`. Checking the location of relevant packages shows nothing out of order:

```Bash
[isg4@farnam Full_mask]$ which perl cpanm x86_64-conda_cos6-linux-gnu-gcc
/gpfs/ysm/project/isg4/conda_envs/genome/bin/perl
/gpfs/ysm/project/isg4/conda_envs/genome/bin/cpanm
/gpfs/ysm/project/isg4/conda_envs/genome/bin/x86_64-conda_cos6-linux-gnu-gcc
```
I submitted a ticket about this to the YCRC. In the meantime I'll start setting up the first `MAKER` analysis.

**WORK AROUND**
For some reason I'm not running into this issue when running `ProcessRepeats` in my `base` `conda` environment. Although it would be elegant to have a complete `conda` environment where everything works together, I'm just going to execute the command in the `base` environment to move on to MAKER.

The final, combined, processed repeat library stats are as follows:
```bash
==================================================
file name: portulaca_26Nov2018_oK3Ko.full_mask
sequences:          4053
total length:  403885173 bp  (218727942 bp excl N/X-runs)
GC level:        Unknown %
bases masked:  190195790 bp ( 47.09 %)
==================================================
               number of      length   percentage
               elements*    occupied  of sequence
--------------------------------------------------
Retroelements       305777    106783617 bp   26.44 %
   SINEs:            32675      4913584 bp    1.22 %
   Penelope            610        67079 bp    0.02 %
   LINEs:            92758     25120119 bp    6.22 %
    CRE/SLACS            2           77 bp    0.00 %
     L2/CR1/Rex        154        44815 bp    0.01 %
     R1/LOA/Jockey       0            0 bp    0.00 %
     R2/R4/NeSL       1361       199934 bp    0.05 %
     RTE/Bov-B       22907      4438791 bp    1.10 %
     L1/CIN4         25289     10787434 bp    2.67 %
   LTR elements:    180344     76749914 bp   19.00 %
     BEL/Pao           887       227343 bp    0.06 %
     Ty1/Copia       34581     15478925 bp    3.83 %
     Gypsy/DIRS1     46749     33227704 bp    8.23 %
       Retroviral        0            0 bp    0.00 %

DNA transposons     262562     53752744 bp   13.31 %
   hobo-Activator    37465      8597777 bp    2.13 %
   Tc1-IS630-Pogo    35361      6202845 bp    1.54 %
   En-Spm                0            0 bp    0.00 %
   MuDR-IS905            0            0 bp    0.00 %
   PiggyBac              0            0 bp    0.00 %
   Tourist/Harbinger 10210      2510657 bp    0.62 %
   Other (Mirage,        3          147 bp    0.00 %
    P-element, Transib)

Rolling-circles          0            0 bp    0.00 %

Unclassified:       104842     21888128 bp    5.42 %

Total interspersed repeats:   182424489 bp   45.17 %


Small RNA:            3871       691903 bp    0.17 %

Satellites:            679       419983 bp    0.10 %
Simple repeats:     133456      6343506 bp    1.57 %
Low complexity:      18042       870498 bp    0.22 %
==================================================
```

These repeats now need to be converted to `.gff3` format and simple repeats need to be removed. The reason that simple repeats need to be removed is that simple repeats can be part of valid gene models, therefore we do not want to hard mask them before we train our gene models later. Complex repeats, however, usually derive from transposable elements that can be inserted into intronic regions. These confuse gene prediction software downstream and lead to many missed or mis-annotated gene models.

```bash
# convert to .gff3
[isg4@farnam Full_mask]$ ~/project/apps/RepeatMasker/util/rmOutToGFF3.pl portulaca_26Nov2018_oK3Ko.full_mask.out > portulaca_26Nov2018_oK3Ko.full_mask.out.gff3
# isolate complex repeats
[isg4@farnam Full_mask]$ grep -v -e "Satellite" -e ")n" -e "-rich" portulaca_26Nov2018_oK3Ko.full_mask.out.gff3 > portulaca_26Nov2018_oK3Ko.full_mask.complex.gff3
# reformat complex reads for MAKER
[isg4@farnam Full_mask]$ cat portulaca_26Nov2018_oK3Ko.full_mask.complex.gff3 | perl -ane '$id; if(!/^\#/){@F = split(/\t/, $_); chomp $F[-1];$id++; $F[-1] .= "\;ID=$id"; $_ = join("\t", @F)."\n"} print $_' > portulaca_26Nov2018_oK3Ko.full_mask.complex.reformat.gff3
```

###### To do
- Generate final repeat landscape plot
- Figure out `ProcessRepeats` issue

### 2.4 Genome annotation with MAKER
#### 2.4.1 Initial MAKER analysis
We first need ot set up the `maker` control file. A template can be created with `maker -CTL`. This creates
- `maker_exe.ctl`: contains the path information for the underlying executables.
- `maker_bopt.ctl`: contains filtering statistics for BLAST and Exonerate
- `maker_opt.ctl`: contains all other information for MAKER, including the location of the input genome file.

We'll only be editting `maker_opts.ctl`. I received the following warning: `Possible precedence issue with control flow operator at /gpfs/ysm/home/isg4/anaconda2/lib/site_perl/5.26.2/Bio/DB/IndexedBase.pm line 845.`

Here are the sources of evidence we'll give to MAKER:
- `portulaca_26Nov2018_oK3Ko.fasta`: the scaffolds of the _P. amilis_ genome
- `Trinity-GG.fasta`: a _P. amilis_ transcriptome resulting from a reference-guided assembly in `trinity`
- `AthaBeta.fa`: a concatenated `.fasta` file of the _Arabidopsis thaliana_ and _Beta vulgaris_ proteomes from Ya Yang's transcriptomic pipeline

**Note:** The file `/gpfs/ysm/home/isg4/anaconda2/data/te_proteins.fasta` was written into the `repeat_protein` line of the control file when it was initiated. I'm not sure what this is, and this file does not exists for me at the path specified below, so I removed it because MAKER was throwing an error.


```bash
#-----Genome (these are always required)
genome=/home/isg4/scratch60/P_amilis_genome/Data/portulaca_26Nov2018_oK3Ko.fasta #genome sequence (fasta file or fasta embeded in GFF3 file)
organism_type=eukaryotic #eukaryotic or prokaryotic. Default is eukaryotic

#-----Re-annotation Using MAKER Derived GFF3
maker_gff= #MAKER derived GFF3 file
est_pass=0 #use ESTs in maker_gff: 1 = yes, 0 = no
altest_pass=0 #use alternate organism ESTs in maker_gff: 1 = yes, 0 = no
protein_pass=0 #use protein alignments in maker_gff: 1 = yes, 0 = no
rm_pass=0 #use repeats in maker_gff: 1 = yes, 0 = no
model_pass=0 #use gene models in maker_gff: 1 = yes, 0 = no
pred_pass=0 #use ab-initio predictions in maker_gff: 1 = yes, 0 = no
other_pass=0 #passthrough anyything else in maker_gff: 1 = yes, 0 = no

#-----EST Evidence (for best results provide a file for at least one)
est=/home/isg4/scratch60/P_amilis_genome/Transcriptomics/Trinity-guided/trinity_out_dir/Trinity-GG.fasta #set of ESTs or assembled mRNA-seq in fasta format
altest=/home/isg4/scratch60/P_amilis_genome/Transcriptomics/Transdecoder/Trinity-GG.cds.fa #EST/cDNA sequence file in fasta format from an alternate organism
est_gff= #aligned ESTs or mRNA-seq from an external GFF3 file
altest_gff= #aligned ESTs from a closly relate species in GFF3 format

#-----Protein Homology Evidence (for best results provide a file for at least one)
protein=/home/isg4/scratch60/P_amilis_genome/Transcriptomics/Transdecoder/AthaBeta.fa  #protein sequence file in fasta format (i.e. from mutiple oransisms)
protein_gff=  #aligned protein homology evidence from an external GFF3 file

#-----Repeat Masking (leave values blank to skip repeat masking)
model_org=viridiplantae #select a model organism for RepBase masking in RepeatMasker
rmlib= #provide an organism specific repeat library in fasta format for RepeatMasker
repeat_protein= #provide a fasta file of transposable element proteins for RepeatRunner
rm_gff=/home/isg4/scratch60/P_amilis_genome/RepeatMasker/Full_mask/portulaca_26Nov2018_oK3Ko.full_mask.complex.reformat.gff3 #pre-identified repeat elements from an external GFF3 file
prok_rm=0 #forces MAKER to repeatmask prokaryotes (no reason to change this), 1 = yes, 0 = no
softmask=1 #use soft-masking rather than hard-masking in BLAST (i.e. seg and dust filtering)

#-----Gene Prediction
snaphmm= #SNAP HMM file
gmhmm= #GeneMark HMM file
augustus_species= #Augustus gene prediction species model
fgenesh_par_file= #FGENESH parameter file
pred_gff= #ab-initio predictions from an external GFF3 file
model_gff= #annotated gene models from an external GFF3 file (annotation pass-through)
est2genome=1 #infer gene predictions directly from ESTs, 1 = yes, 0 = no
protein2genome=1 #infer predictions from protein homology, 1 = yes, 0 = no
trna=0 #find tRNAs with tRNAscan, 1 = yes, 0 = no
snoscan_rrna= #rRNA file to have Snoscan find snoRNAs
unmask=0 #also run ab-initio prediction programs on unmasked sequence, 1 = yes, 0 = no

#-----Other Annotation Feature Types (features MAKER doesn't recognize)
other_gff= #extra features to pass-through to final MAKER generated GFF3 file

#-----External Application Behavior Options
alt_peptide=C #amino acid used to replace non-standard amino acids in BLAST databases
cpus=1 #max number of cpus to use in BLAST and RepeatMasker (not for MPI, leave 1 when using MPI)

#-----MAKER Behavior Options
max_dna_len=100000 #length for dividing up contigs into chunks (increases/decreases memory usage)
min_contig=1 #skip genome contigs below this length (under 10kb are often useless)

pred_flank=200 #flank for extending evidence clusters sent to gene predictors
pred_stats=1 #report AED and QI statistics for all predictions as well as models
AED_threshold=1 #Maximum Annotation Edit Distance allowed (bound by 0 and 1)
min_protein=0 #require at least this many amino acids in predicted proteins
alt_splice=1 #Take extra steps to try and find alternative splicing, 1 = yes, 0 = no
always_complete=0 #extra steps to force start and stop codons, 1 = yes, 0 = no
map_forward=0 #map names and attributes forward from old GFF3 genes, 1 = yes, 0 = no
keep_preds=0 #Concordance threshold to add unsupported gene prediction (bound by 0 and 1)

split_hit=10000 #length for the splitting of hits (expected max intron size for evidence alignments)
single_exon=0 #consider single exon EST evidence when generating annotations, 1 = yes, 0 = no
single_length=250 #min length required for single exon ESTs if 'single_exon is enabled'
correct_est_fusion=0 #limits use of ESTs in annotation to avoid fusion genes

tries=2 #number of times to try a contig if there is a failure for some reason
clean_try=0 #remove all data from previous run before retrying, 1 = yes, 0 = no
clean_up=0 #removes theVoid directory with individual analysis files, 1 = yes, 0 = no
TMP= #specify a directory other than the system default temporary directory for temporary files
```

**Currently there is an issue with running this with MPI**. Running without MPI seems to work, so I executed the following job on a `tmux` session in separate directory to see how slow MAKER runs.

```bash
[isg4@farnam MAKER_single_core]$ maker -base P_amilis_R1 maker_opts.R1.ctl maker_bopts.ctl maker_exe.ctl 2>&1 | tee MAKER_single_core.log
```
For reference, here is the MPI command that keeps failing:
```bash
[isg4@farnam MAKER]$ mpiexec -n 20 --oversubscribe maker -base P_amilis_R1 maker_opts.R1.ctl maker_bopts.ctl maker_exe.ctl
```
### Major bug
**Apparently the issue I'm hitting concerning BioPerl, compiler location, etc. has been identified before by the MAKER developers (see [here](http://gmod.827538.n3.nabble.com/Does-Conda-Maker-actually-work-td4060214.html#a4060222), although the writer of the `conda` package claims that this bug should be patched. I'm going to go back, uninstall the `conda` `maker` package and try again with a clean install.**

### UPDATE
After
1. Tearing down Anaconda completely and installing Miniconda for a fresh, light build
2. Installing `rmblast`, `tRNAscan-se`, and `snocsan` with `conda` in a new environment (called `genome`, again)
3. Loading many module from the YCRC instead of `conda`, see environment details below
4. Installing `RepeatMasker` from source, and
5. Running `maker` with Jason's (from YCRC) install

it looks like MAKER is working but not the MPI version. Here is the relevant environment info and command:
```bash
[isg4@farnam MAKER_single_core]$ module list

Currently Loaded Modules:
  1) StdEnv                      (S)   5) GCC/5.4.0-2.26                  9) OpenBLAS/0.2.18-GCC-5.4.0-2.26-LAPACK-3.6.1               13) foss/2016b                17) ncurses/6.0-foss-2016b     21) Exonerate/2.4.0-foss-2016b  
  2) dSQ/0.92                          6) numactl/2.0.11-GCC-5.4.0-2.26  10) gompi/2016b                                               14) libffi/3.2.1-foss-2016b   18) gettext/0.19.8-foss-2016b  22) SAMtools/0.1.17-foss-2016b  25) Augustus/3.2.3-foss-2016b
  3) GCCcore/5.4.0                     7) hwloc/1.11.3-GCC-5.4.0-2.26    11) FFTW/3.3.4-gompi-2016b                                    15) XZ/5.2.2-foss-2016b       19) PCRE/8.39-foss-2016b       23) LAPACK/3.7.1-foss-2016b
  4) binutils/2.26-GCCcore-5.4.0       8) OpenMPI/1.10.3-GCC-5.4.0-2.26  12) ScaLAPACK/2.0.2-gompi-2016b-OpenBLAS-0.2.18-LAPACK-3.6.1  16) libxml2/2.9.4-foss-2016b  20) GLib/2.49.5-foss-2016b     24) zlib/1.2.11-GCCcore-5.4.0

  [isg4@farnam MAKER_single_core]$ conda list
  # packages in environment at /gpfs/ysm/project/isg4/conda_envs/genome:
  #
  # Name                    Version                   Build  Channel
  blast                     2.5.0                hc0b0e79_3    bioconda
  boost                     1.57.0                        4
  bzip2                     1.0.6                h14c3975_5
  icu                       58.2                 h9c2bf20_1
  infernal                  1.1.2                h14c3975_2    bioconda
  libgcc-ng                 8.2.0                hdf63c60_1
  libstdcxx-ng              8.2.0                hdf63c60_1
  perl                      5.26.2               h14c3975_0
  rmblast                   2.2.28               h21aa3a5_4    bioconda
  snoscan                   0.9b            pl526ha92aebf_2    bioconda
  trnascan-se               2.0             pl526h470a237_1    bioconda
  zlib                      1.2.11               h7b6447c_3

  [isg4@farnam MAKER_single_core]$ cat maker_exe.ycrc.ctl
  #-----Location of Executables Used by MAKER/EVALUATOR
  makeblastdb=/gpfs/ysm/project/isg4/conda_envs/genome/bin/makeblastdb #location of NCBI+ makeblastdb executable
  blastn=/gpfs/ysm/project/isg4/conda_envs/genome/bin/blastn #location of NCBI+ blastn executable
  blastx=/gpfs/ysm/project/isg4/conda_envs/genome/bin/blastx #location of NCBI+ blastx executable
  tblastx=/gpfs/ysm/project/isg4/conda_envs/genome/bin/tblastx #location of NCBI+ tblastx executable
  formatdb= #location of NCBI formatdb executable
  blastall= #location of NCBI blastall executable
  xdformat= #location of WUBLAST xdformat executable
  blasta= #location of WUBLAST blasta executable
  RepeatMasker=/home/isg4/project/apps/RepeatMasker/RepeatMasker #location of RepeatMasker executable
  exonerate=/ysm-gpfs/apps/software/Exonerate/2.4.0-foss-2016b/bin/exonerate #location of exonerate executable

  #-----Ab-initio Gene Prediction Algorithms
  snap= #location of snap executable
  gmhmme3= #location of eukaryotic genemark executable
  gmhmmp= #location of prokaryotic genemark executable
  augustus=/ysm-gpfs/apps/software/Augustus/3.2.3-foss-2016b/bin/augustus #location of augustus executable
  fgenesh= #location of fgenesh executable
  tRNAscan-SE=/gpfs/ysm/project/isg4/conda_envs/genome/bin/trnascan-1.4 #location of trnascan executable
  snoscan=/gpfs/ysm/project/isg4/conda_envs/genome/bin/snoscan #location of snoscan executable

  #-----Other Algorithms
  probuild= #location of probuild executable (required for genemark)

[isg4@farnam MAKER_single_core]$ /ysm-gpfs/project/jsi3/maker2/maker/bin/maker -base P_amilis_R1 maker_opts.R1.ctl maker_bopts.ctl maker_exe.ycrc.ctl
```

#### 2.4.2 Initial `MAKER` output
`MAKER` took about 5 days too finish, see below.
Job metric  |   Usage
--|--
Cores | 1
CPU Utilized | 4-05:48:06
CPU Efficiency | 91.44% of 4-15:20:10 core-walltime
Job Wall-clock time | 4-15:20:10
Memory Utilized | 2.24 GB
Memory Efficiency | 3.74% of 60.00 GB

So it took up most of the time I allotted but didn't strain the memory limits I set. This is in line with previous results that show `MAKER`'s speed increasing proportionally to the number of cores given. Sorry for wasting space Farnam users...

 The `MAKER` outputs consists of the following for each scaffold:
- `run.log`: a log of the `maker` run for this scaffold
- `<Scaffold>.maker.proteins.fasta`: protein sequences for MAKER annotations
- `<Scaffold>.maker.transcripts.fasta`: transcript sequences for MAKER annotations
- `<Scaffold>.gff`: scaffold annotations in `.gff` format
- `theVoid.<Scaffold>/`: a directory containing raw output files from all the programs MAKER ran

Not all scaffolds will have annotations, so to check out some that do, navigate to your `<project>.maker.output` directory and do `find . -type f -name *.proteins.fasta` to list some places where protein files exist.

Now we need to combine all of the MAKER annotations together using the accessory scripts `gff3_merge` and `fasta_merge`.
```bash
[isg4@farnam P_amilis_R1.maker.output]$ gff3_merge -s -d P_amilis_R1_master_datastore_index.log > P_amilis_R1.all.maker.gff
[isg4@farnam P_amilis_R1.maker.output]$ fasta_merge -d P_amilis_R1_master_datastore_index.log
# This last one creates a .gff without the sequences
[isg4@farnam P_amilis_R1.maker.output]$ gff3_merge -n -s -d P_amilis_R1_master_datastore_index.log > P_amilis_R1.all.maker.noseq.gff
```

###### To do list
* Fix the scaffold names in all `.gffs` in the output directory
### 2.5 Training _ab initio_ gene predicters
As noted in the _Boa_ annotation walkthrough, the output of the initial MAKER run (maps of empirical data to our scaffolds) is also an input for training gene prediction software like `snap` and `augustus`. The output from these predictors will then be used in subsequent MAKER analyses to refine gene models. For both trainings I'll work inside of the MAKER output directory, for me this is `P_amilis_R1.maker.output`.

#### 2.5.1 Installing and training SNAP
Before going forward I should note that I hit a roadblock for a few days trying to get SNAP to work. The initial weird behavior was the `genome.ann` and `genome.dna` files were missing the sequence data, and only contained metadata (headers, etc.). If you end up with a similar problem, take a look at a [possible bug with a possible fix]().
**Installation**
```bash
[isg4@farnam P_amilis_R1.maker.output]$ cd ~/project/apps
[isg4@farnam apps]$ git clone https://github.com/KorfLab/SNAP.git
[isg4@farnam SNAP]$ cd SNAP
[isg4@farnam SNAP]$ make
```

I'll train SNAP using only those annotations with Annotation Edit Distance (AED) less than 0.25 (`-x 0.25`) and who's length is 50+ amino acids (`-l 50`). As noted in [Yandell and Ence (2012)](https://www.google.com/url?sa=t&rct=j&q=&esrc=s&source=web&cd=3&ved=2ahUKEwjD1r7Rkq_hAhVxUN8KHZrcAecQFjACegQIBRAC&url=http%3A%2F%2Fwww.yandell-lab.org%2Fpublications%2Fpdf%2Feuk_genome_annotation_review.pdf&usg=AOvVaw1xt8A6PyLxBtBGCcghZxsR)
> An AED of 0 indicates that the annotation is in perfect agreement with its evidence, whereas an AED of 1 indicates a complete lack of evidence support for the annotation.

So we're being a bit more strict than the standard `maker2zff` settings (no minimum length and AED $\leq$ 0.50).
```bash
[isg4@farnam SNAP]$ cd ~/scratch60/P_amilis_genome/MAKER_single_core/P_amilis_R1.maker.output
[isg4@farnam P_amilis_R1.maker.output]$ export MAKERBIN=/ysm-gpfs/project/jsi3/maker2/maker/bin/
[isg4@farnam P_amilis_R1.maker.output]$ mkdir -p snap/round1
[isg4@farnam P_amilis_R1.maker.output]$ cd snap/round1
[isg4@farnam round1]$ $MAKERBIN/maker2zff -x 0.25 -l 50 ../../P_amilis_R1.all.maker.fixed.gff
[isg4@farnam round1]$ ~/project/apps/SNAP/fathom genome.ann genome.dna -gene-stats > gene-stats.log 2>&1
[isg4@farnam round1]$ ~/project/apps/SNAP/fathom genome.ann genome.dna -validate > validate.log 2>&1
[isg4@farnam round1]$ ~/project/apps/SNAP/fathom genome.ann genome.dna -categorize 1000 > categorize.log 2>&1
[isg4@farnam round1]$ ~/project/apps/SNAP/fathom uni.ann uni.dna -export 1000 -plus > uni-plus.log 2>&1
```
This will result in
- `alt.ann`, `alt.dna` (genes with alternative splicing)
- `err.ann`, `err.dna` (genes that have errors)
- `olp.ann`, `olp.dna` (genes that overlap other genes)
- `wrn.ann`, `wrn.dna` (genes with warnings)
- `uni.ann`, `uni.dna` (single gene per sequence)

Now we'll assemble the training paramers.
```bash
[isg4@farnam round1]$ mkdir params
[isg4@farnam round1]$ cd params
[isg4@farnam params]$ ~/project/apps/SNAP/forge ../export.ann ../export.dna > ../forge.log 2>&1
```
This will result in files that looks like `Acceptor*`, `Coding*`, `Donor*`, etc.

```bash
[isg4@farnam params]$ cd ..
[isg4@farnam round1]$ ~/project/apps/SNAP/hmm-assembler.pl genome params > P_amilis.length50.aed0.25.hmm
```

**Possible bug with possible solution**
Original problem: `genome.ann` and `genome.dna` files were missing the sequence data. This can occur if your `gff` from MAKER doesn't contain any information about genes. I checked this by using a few `grep`s.
```bash
[isg4@farnam P_amilis_R1.maker.output]$ grep "CDS" P_amilis_R1.all.maker.gff | wc -l
163117
[isg4@farnam P_amilis_R1.maker.output]$ grep "mRNA" P_amilis_R1.all.maker.gff | wc -l
365503
[isg4@farnam P_amilis_R1.maker.output]$ grep "gene" P_amilis_R1.all.maker.gff | wc -l
389396
[isg4@farnam P_amilis_R1.maker.output]$ grep "exon" P_amilis_R1.all.maker.gff | wc -l
389396
```
So that wasn't the issue. Empty files can also result from a lack of features that pass filtering thresholds, so I tried using the `-n` flag that tells `maker2zff` to grab everything, regardless of quality,
```bash
$ /ysm-gpfs/project/jsi3/maker2/maker/bin/maker2zff -n ../../P_amilis_R1.all.maker.gff
Use of uninitialized value in print at /ysm-gpfs/project/jsi3/maker2/maker/bin/maker2zff line 171, <GFF> line 10251786.
```
but this did not fix the issue either. This is when I realized that my "empty" files are not "empty" as other users have described--mine actually contain `.fasta` headers with an empty line each, not a completely empty file. This suggested that there is a bug in `maker2zff` that was preventing sequences from being appended after headers, which, in light of the warning made sense because the "uninitialized value" in line 171 prints the header and sequence to the output file. So, after checking that everything in `maker2zff` looked okay, I thought that there must be something about how sequences are referenced that prevented them from being associated with headers (or IDs). The most common way to handle sequence IDs and sequences is with some dictionary-like object that uses the IDs as keys and sequences as values. And, in fact, when I took a look as my `.gff` from `gff3_merge`, I noticed it refers to scaffolds like `Scaffold_27%3BHRSCAF%3D30`, but my actual scaffolds are identified like this `Scaffold_27;HRSCAF=30`. However, after reading [documentation](https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md) on proper `GFF3` format, this list of escaped characters suggests that the original file may have been valid.
>In addition, the following characters have reserved meanings in column 9 and must be escaped when used in other contexts:
>
>- ; semicolon (%3B)
>- = equals (%3D)
>- & ampersand (%26)
>- , comma (%2C)

Because I wasn't sure if everything was internally valid (`Scaffold_27%3BHRSCAF%3D30` in the `##gff-version 3` portion, but `Scaffold_27;HRSCAF=30` in the `##FASTA` portion of `P_amilis_R1.all.maker.gff`) I wrote a short Python script that converts them all to the latter format called [gff_fixer](https://github.com/isgilman/finalproject/blob/master/Scripts/gff_fixer.py).
```bash
[isg4@farnam P_amilis_R1.maker.output]$ python ~/project/apps/pythonscripts/gff_fixer.py --gff P_amilis_R1.all.maker.gff
```
This script automatically writes output to files with an extension `.fixed.gff` unless otherwise instructed. I then used `gff3validator` from [`genometools`](https://github.com/genometools/genometools) to check if the resulting file was properly formatted.
```bash
[isg4@farnam P_amilis_R1.maker.output]$ conda install -c bioconda genometools-genometools
[isg4@farnam P_amilis_R1.maker.output]$ gt gff3validator P_amilis_R1.all.maker.fixed.gff
gt gff3validator: error: illegal uppercase attribute "HRSCAF" on line 2 in file "P_amilis_R1.all.maker.fixed.gff" (uppercase attributes are reserved)
```
Finally, after looking back at the `GFF3` format guide, I thought that the `;` in the sequence IDs may be screwing the delimitation of various fields.
>**Column 1: "seqid"**
The ID of the landmark used to establish the coordinate system for the current feature. IDs may contain any characters, but must escape any characters not in the set [a-zA-Z0-9.:^\*$@!+\_?-|]. In particular, IDs may not contain unescaped whitespace and must not begin with an unescaped ">".

I also checked the original `.fasta` headers from the genome scaffolds and they have they two _unique_ identifiers: `>Scaffold_865;HRSCAF=1003`, so I dropped the second (search: `;HRSCAF=[\d]+`, replace: nothing), which made all my sequence IDs look like `>Scaffold_865`--perfectly kosher IDs. So, finally, all of my SNAP commands appear to be in working order.

###### To do list
-

#### 2.5.2 Installing and training `Augustus`
**Installing [`Augustus`](http://bioinf.uni-greifswald.de/augustus/)**
These next commands install and configure `Augustus` and `BUSCO` (this module contains both the BUSCO libraries and the script `run_BUSCO.py`), which may look a little different for me because I'm using a combination of Yale HPC- and self-installed software. This requires `SAMtools`, `BamTools`, `BCFtools`, and `HTSlib`, which we'll have to configure `Augustus` to find when we run our `make` command.

```bash
[isg4@farnam ~]$ module load BUSCO/3.0.2-foss-2016b-Python-2.7.13 SAMtools/1.9-foss-2016b BamTools/2.5.1-foss-2016b HTSlib/1.5-foss-2016b BCFtools/1.5-foss-2016b
[isg4@farnam ~]$ export BUSCO=/ysm-gpfs/apps/software/BUSCO/3.0.2-foss-2016b-Python-2.7.13
[isg4@farnam ~]$ cd $APPS
[isg4@farnam apps]$ git clone https://github.com/Gaius-Augustus/Augustus.git
[isg4@farnam apps]$ cd Augustus
```
The `Augustus` documentation tells you to run a `make` command here, but as this [installation guide](https://iamphioxus.org/2017/05/08/installing-augustus-with-manual-bamtools-installation/) from Jia-Xing Yue points out, you'll often run into problems with how `Augustus` references `bamtools`. Here are all the edits I made to various `Makefile`s and the final installation.
- `Augustus/auxprogs/bam2hintsq/Makefile`
  - Old: `INCLUDES = /usr/include/bamtools`
  - New: `INCLUDES = $(BAMTOOLS)/include/bamtools`
  - Old: `LIBS = -lbamtools -lz`
  - New: `LIBS = $(BAMTOOLS)/lib64/libbamtools.a -lz`
- `Augustus/auxprogs/filterBam/src/Makefile`
  - Old: `BAMTOOLS = /usr/include/bamtools`
  - Comment out: `# BAMTOOLS = /usr/include/bamtools`
  - Old: `INCLUDES = -I$(BAMTOOLS) -Iheaders -I./bamtools`
  - New: `INCLUDES = -I$(BAMTOOLS)/include/bamtools -Iheaders -I./bamtools`
  - Old: `LIBS = -lbamtools -lz`
  - New: `LIBS = $(BAMTOOLS)/lib64/libbamtools.a -lz`
- `Augustus/auxprogs/bam2wig/Makefile`
  - Old: `SAMTOOLS=$(TOOLDIR)/samtools`
  - Comment out: `# SAMTOOLS=$(TOOLDIR)/samtools`
  - Old: `HTSLIB=$(TOOLDIR)/htslib`
  - Comment out: `# HTSLIB=$(TOOLDIR)/htslib`
  - Old: `BCFTOOLS=$(TOOLDIR)/bcftools`
  - Comment out: `# BCFTOOLS=$(TOOLDIR)/bcftools`

Now when we run `make` we'll export the paths we just configured.
```bash
[isg4@farnam Augustus]$ make BAMTOOLS=/ysm-gpfs/apps/software/BamTools/2.5.1-foss-2016b SAMTOOLS=/ysm-gpfs/apps/software/SAMtools/1.9-foss-2016b/bin/ BCFTOOLS=/ysm-gpfs/apps/software/BCFtools/1.5-foss-2016b/bin/ HTSLIB=/ysm-gpfs/apps/software/HTSlib/1.5-foss-2016b/bin/
```
Even after all of this additional configuration I still had a warning that `bam2wig` could not be installed because `sam.h` couldn't be found. This is annoying, but it worked. When I load `Augustus` it resets my `AUGUSTUS_CONFIG_PATH`, so I have to set it after I load it.

```bash
[isg4@farnam Augustus]$ module load Augustus
[isg4@farnam Augustus]$ cd config
[isg4@farnam config]$ export AUGUSTUS_CONFIG_PATH=$PWD
[isg4@farnam config]$ cd ~/scratch60/P_amilis_genome/MAKER_single_core/P_amilis_R1.maker.output/Augustus/round1/
```
Similar to `Augustus`, `run_BUSCO.py` requires modifiable configuration files (`config.ini`), but these do not require a particular directory hierarchy. I made a copy of it in the working directory and edited it there before exporting a new `BUSCO_CONFIG_FILE` path variable.
```bash
[isg4@farnam round1]$ cp $BUSCO/config.ini .
[isg4@farnam round1]$ export BUSCO_CONFIG_FILE=$PWD/config.ini
```

Finally, we're ready to train `Augustus`. From Daren Card:
> First, we must put together training sequences using the gene models we created in our first run of MAKER. We do this by issuing the following command to excise the regions that contain mRNA annotations based on our initial MAKER run (with 1000bp on each side).

Daren uses a series of `awk` commands to parse his `.gff` before passing it to `bedtools`, which extracts a `.fasta` file from the coordinates given. I'm splitting this command up for readability and debugging.

**`bedtools` command format**
```bash
bedtools getfasta -fi [input_fasta] -bed [output_bedfile] -fo [output_fasta]
```

```bash
[isg4@farnam P_amilis_R1.maker.output]$ mkdir -p Augustus/round1
[isg4@farnam P_amilis_R1.maker.output]$ cd Augustus/round1
[isg4@farnam round1]$ module load BEDTools
[isg4@farnam round1]$ awk -v OFS="\t" '{ if ($3 == "mRNA") print $1, $4, $5 }' ../P_amilis_R1.all.maker.noseq.gff | awk -v OFS="\t" '{ if ($2 < 1000) print $1, "0", $3+1000; else print $1, $2-1000, $3+1000 }' > P_amilis.mRNA1000.txt
[isg4@farnam round1]$ head P_amilis.mRNA1000.txt
Scaffold_2854	0	1667
Scaffold_2993	69460	73795
Scaffold_2993	71785	76503
Scaffold_2993	5439	8586
Scaffold_2993	37880	44766
Scaffold_2993	76460	80062
Scaffold_2993	108811	114899
Scaffold_2993	90342	99079
Scaffold_2993	114848	118034
Scaffold_2993	121951	132264
[isg4@farnam round1]$ module load BEDTools/2.27.1-foss-2016b
[isg4@farnam round1]$ bedtools getfasta -fi ../../../../Data/portulaca_26Nov2018_oK3Ko.fixed.fasta -bed P_amilis.mRNA1000.txt -fo P_amilis.mRNA1000.fasta
```
There will likely be some warnings like
```bash
Feature (Scaffold_3845:0-1981) beyond the length of Scaffold_3845 size (1032 bp).  Skipping.
```
that indicate that a certain feature couldn't be extracted because $\pm$1000bp on either end extends past the end of the scaffold. We could have more cleverly selected fragments to avoid this, but this is just for training `Augustus`, and as long as we end up with 100s of features we should be fine. Now, as Daren Card notes, we have a `.fasta` but no associated gene model information, which is what `Augustus` needs to train:
>While we've only provided sequences from regions likely to contain genes, we've totally eliminated any existing annotation data about the starts/stops of gene elements. Augustus would normally use this as part of the training process. However, BUSCO will essentially do a reannotation of these regions using BLAST and built-in HMMs for a set of conserved genes (hundreds to thousands). This has the effect of recreating some version of our gene models for these conserved genes. We then leverage the internal training that BUSCO can perform (the `--long` argument) to optimize the HMM search model to train Augustus and produce a trained HMM for MAKER.

Using BUSCO here additionally tells us some information about the quality of our initial `MAKER` annotation. We know our original BUSCO metrics from running our raw scaffolds through [gVolante](https://github.com/isgilman/finalproject/wiki/Step-by-step-genome-annotation-for-Portulaca-amilis#02-gvolante-completeness-assessment-of-genometranscriptome-sequences). Now we can compare how many of those have moderately high quality evidence (AED $\leq$ 0.25, minimum 50 amino acids) associated with them and therefore would have been extracted to build our `Augustus` training set.

**Command format**
```bash
python run_BUSCO.py -i [input_fasta] -c [cores] -o [output_prefix] -m [analysis_mode] -l [taxon_database] --long -sp [starting_species_parameters] -z --augustus_parameters='--progress=true'
```
- `--long`: use the initial gene models it creates to optimize the HMM settings
- `-sp`: species for initial `Augustus` parameterization. I used tomato (_Solanum lycopersicum_) because it is the closest relative to _P. amilis_ listed in the [`Augustus README`](http://augustus.gobics.de/binaries/README.TXT).
- `-z`: create tarball of output
- `--augustus_parameters=='--progress=true'`: show a progressmeter

This is giving me trouble as a batch file so I'll go the `tmux`+`srun` route. For some reason, which I haven't yet looked into, this order of operations works, but the batch file wouldn't.
```bash
[isg4@farnam round1]$ tmux new -s busco
[isg4@farnam round1]$ srun --pty -p interactive bash
(/gpfs/ysm/project/isg4/conda_envs/genome) [isg4@farnam round1]$ module load BUSCO/3.0.2-foss-2016b-Python-2.7.13
(/gpfs/ysm/project/isg4/conda_envs/genome) [isg4@farnam round1]$ export BUSCO=/ysm-gpfs/apps/software/BUSCO/3.0.2-foss-2016b-Python-2.7.13/
(/gpfs/ysm/project/isg4/conda_envs/genome) [isg4@farnam round1]$ module load SAMtools/1.9-foss-2016b BamTools/2.5.1-foss-2016b HTSlib/1.5-foss-2016b BCFtools/1.5-foss-2016b Augustus
(/gpfs/ysm/project/isg4/conda_envs/genome) [isg4@farnam round1]$ export AUGUSTUS_CONFIG_PATH=~/project/apps/Augustus/config/
(/gpfs/ysm/project/isg4/conda_envs/genome) [isg4@farnam round1]$ export BUSCO_CONFIG_FILE=$PWD/config.ini
[isg4@farnam round1]$ python $BUSCO/bin/run_BUSCO.py -i P_amilis.mRNA1000.fasta -c 20 -o P_amilis_round1 -m genome -l $BUSCO/datasets/embryophyta_odb9 --long -sp tomato -z --augustus_parameters='--progress=true' 2>&1 | tee BUSCO.log
```
You'll see a `-r` flag in there that tells `run_BUSCO` to pick up from a run that did not complete. The way I typically work through pipelines like this is to build up to a working final command in an interactive `bash` session on our cluster and then submit the working command as a batch file. Including `-r` here is convenient because it allows the progress that `run_BUSCO` had already made to be utilized.

BUSCO  | Initial `MAKER`| Input scaffolds
--|--|--
Complete BUSCOs | 1031 (71.6%) | 1291 (89.7%)
Complete and single-copy BUSCOs | 814 (56.5%) | 1228 (85.3%)
Complete and duplicated BUSCOs | 217 (15.1%) | 63 (4.4%)
Fragmented BUSCOs | 158 (11.0%) | 29 (2.0%)
Missing BUSCOs | 251 (17.4%) | 120 (8.33%)
Total BUSCO groups searched | 1440 | 1440

It isn't surprising that our BUSCO scores were lower this time around; as I mentioned above, we only passed a subset of relatively high quality features to `run_BUSCO`+`Augustus`. These numbers are a bit on the low side though, and we'd ideally see the complete BUSCOs up around 80%. We also found almost four-fold as many duplicated BUSCOs than in our scaffolds. This is most likely due to isoforms that were annotated in `MAKER` but not filtered out before running `BUSCO`.

All of my relevant output files are in `P_amilis_genome/MAKER_single_core/P_amilis_R1.maker.output/Augustus/round1/sample_data/run_P_amilis_round1`; I'm not sure why they are in a directory called `sample_data`, which is empty except for `run_P_amilis_round1`, so I'll move it back a directory and get rid of `sample_data`. Then I'll rename the retraining parameters files (which look like `BUSCO_P_amilis_round1_4212217375_*`) in `run_P_amilis_round1/augustus_output/retraining_parameters/` for readability. Some of the retraining files reference other retraining files, so we need to change the file names within those parameter files using `sed`. If you don't do this last step you'll get error from `MAKER` saying that `Augustus` can't find things like rate matrices, etc.

```bash
[isg4@farnam1 round1]$ mv sample_data/run_P_amilis_round1/ .
[isg4@farnam1 round1]$ rm -r sample_data
[isg4@farnam1 round1]$ cd run_P_amilis_round1/augustus_output/retraining_parameters/
[isg4@farnam1 retraining_parameters]$ rename "BUSCO_P_amilis_round1_4212217375" "Portulaca_amilis" *
[isg4@farnam1 retraining_parameters]$ sed -i 's/BUSCO_P_amilis_round1_4212217375/Portulaca_amilis/g' *
```

Now we need to copy the retraining files into our `Augustus` `config` directory. Specifically, we're going to create a directory for a new species, just as there are pre-loaded parameters for dozens of species that come with `Augustus`; these directories live in `Augustus/config/species`.

```bash
[isg4@farnam1 retraining_parameters]$ export AUGUSTUS_CONFIG_PATH=/home/isg4/project/apps/Augustus/config
[isg4@farnam1 retraining_parameters]$ mkdir $AUGUSTUS_CONFIG_PATH/species/Portulaca_amilis
(base) [isg4@farnam1 retraining_parameters]$ cp * $AUGUSTUS_CONFIG_PATH/species/Portulaca_amilis
```

###### To do list
- Figure out the order of operations with `Augustus`--overall this whole section feels sloppy and hard to reproduce

### 2.6 `MAKER` with _ab initio_ gene prediction
With parameters for _ab initio_ gene prediction in hand, we're ready for another round of `MAKER`. This should consist of simply pointing `MAKER` towards our previously created `.gff` file from the initial run, our `SNAP` `.hmm` file, and the name of taxon for `Augustus` parameterization.

```bash
[isg4@farnam1 MAKER_single_core]$ mkdir Round2
[isg4@farnam1 MAKER_single_core]$ cp *.ctl Round2/
[isg4@farnam1 MAKER_single_core]$ cd Round2/
[isg4@farnam1 MAKER_single_core]$ mv maker_opts.R1.ctl maker_opts.R2.ctl
```
I made sure to save my entire environment set up this time so that I can run `MAKER` in the future without having to figure out how I set it up originally.
```bash
[isg4@c18n12 Round2]$ module save MAKER
[isg4@c18n12 Round2]$ env > env_MAKER.txt
[isg4@c18n12 Round2]$ less env_MAKER.txt
[isg4@c18n12 Round2]$ conda list > conda_MAKER.txt
```

In his tutorial, Daren Card said that `MAKER` wasn't recognizing his `.gff` from the original run, so he instead lifted the EST, protein, and repeat alignments using the commands below. Then he substituted them in the appropriate places in the `MAKER` `opts` file. I hit the same problem with my run and my initial run of `MAKER` with _ab initio_ gene prediction found no proteins or ESTs, so I followed his lead.

```bash
# transcript alignments
[isg4@farnam1 P_amilis_R1.maker.output]$ awk '{ if ($2 == "est2genome") print $0 }' P_amilis_R1.all.maker.noseq.fixed.gff > P_amilis_R1.all.maker.est2genome.fixed.gff
# protein alignments
[isg4@farnam1 P_amilis_R1.maker.output]$ awk '{ if ($2 == "protein2genome") print $0 }' P_amilis_R1.all.maker.noseq.fixed.gff > P_amilis_R1.all.maker.protein2genome.fixed.gff
# repeat alignments
[isg4@farnam1 P_amilis_R1.maker.output]$ awk '{ if ($2 ~ "repeat") print $0 }' P_amilis_R1.all.maker.noseq.fixed.gff > P_amilis_R1.all.maker.repeats.fixed.gff
```

Now to edit `maker_opts.R2.ctl` as stated above. Here is my new `opts` file. You'll notice a few things have changed for me that hopefully will stay the same for you; namely, I'm now pointing to a copy of my genome `.fasta` file with fixed scaffold names.

```bash
#-----Genome (these are always required)
genome=/home/isg4/scratch60/P_amilis_genome/Data/portulaca_26Nov2018_oK3Ko.fixed.fasta #genome sequence (fasta file or fasta embeded in GFF3 file)
organism_type=eukaryotic #eukaryotic or prokaryotic. Default is eukaryotic

#-----Re-annotation Using MAKER Derived GFF3
maker_gff=#MAKER derived GFF3 file
est_pass=0 #use ESTs in maker_gff: 1 = yes, 0 = no
altest_pass=0 #use alternate organism ESTs in maker_gff: 1 = yes, 0 = no
protein_pass=0 #use protein alignments in maker_gff: 1 = yes, 0 = no
rm_pass=0 #use repeats in maker_gff: 1 = yes, 0 = no
model_pass=0 #use gene models in maker_gff: 1 = yes, 0 = no
pred_pass=0 #use ab-initio predictions in maker_gff: 1 = yes, 0 = no
other_pass=0 #passthrough anyything else in maker_gff: 1 = yes, 0 = no

#-----EST Evidence (for best results provide a file for at least one)
est= #set of ESTs or assembled mRNA-seq in fasta format
altest= #EST/cDNA sequence file in fasta format from an alternate organism
est_gff=/home/isg4/scratch60/P_amilis_genome/MAKER_single_core/P_amilis_R1.maker.output/P_amilis_R1.all.maker.est2genome.fixed.gff #aligned ESTs or mRNA-seq from an external GFF3 file
altest_gff= #aligned ESTs from a closly relate species in GFF3 format

#-----Protein Homology Evidence (for best results provide a file for at least one)
protein=  #protein sequence file in fasta format (i.e. from mutiple oransisms)
protein_gff= #/home/isg4/scratch60/P_amilis_genome/MAKER_single_core/P_amilis_R1.maker.output/P_amilis_R1.all.maker.protein2genome.fixed.gff #aligned protein homology evidence from an external GFF3 file

#-----Repeat Masking (leave values blank to skip repeat masking)
model_org= #select a model organism for RepBase masking in RepeatMasker
rmlib= #provide an organism specific repeat library in fasta format for RepeatMasker
repeat_protein= #provide a fasta file of transposable element proteins for RepeatRunner
rm_gff=/home/isg4/scratch60/P_amilis_genome/MAKER_single_core/P_amilis_R1.maker.output/P_amilis_R1.all.maker.repeats.fixed.gff #pre-identified repeat elements from an external GFF3 file
prok_rm=0 #forces MAKER to repeatmask prokaryotes (no reason to change this), 1 = yes, 0 = no
softmask=1 #use soft-masking rather than hard-masking in BLAST (i.e. seg and dust filtering)

#-----Gene Prediction
snaphmm=/home/isg4/scratch60/P_amilis_genome/MAKER_single_core/P_amilis_R1.maker.output/SNAP/round1/P_amilis.length50.aed0.25.hmm #SNAP HMM file
gmhmm= #GeneMark HMM file
augustus_species=Portulaca_amilis #Augustus gene prediction species model
fgenesh_par_file= #FGENESH parameter file
pred_gff= #ab-initio predictions from an external GFF3 file
model_gff= #annotated gene models from an external GFF3 file (annotation pass-through)
est2genome=0 #infer gene predictions directly from ESTs, 1 = yes, 0 = no
protein2genome=0 #infer predictions from protein homology, 1 = yes, 0 = no
trna=1 #find tRNAs with tRNAscan, 1 = yes, 0 = no
snoscan_rrna= #rRNA file to have Snoscan find snoRNAs
unmask=0 #also run ab-initio prediction programs on unmasked sequence, 1 = yes, 0 = no

#-----Other Annotation Feature Types (features MAKER doesn't recognize)
other_gff= #extra features to pass-through to final MAKER generated GFF3 file

#-----External Application Behavior Options
alt_peptide=C #amino acid used to replace non-standard amino acids in BLAST databases
cpus=1 #max number of cpus to use in BLAST and RepeatMasker (not for MPI, leave 1 when using MPI)

#-----MAKER Behavior Options
max_dna_len=100000 #length for dividing up contigs into chunks (increases/decreases memory usage)
min_contig=1 #skip genome contigs below this length (under 10kb are often useless)

pred_flank=200 #flank for extending evidence clusters sent to gene predictors
pred_stats=1 #report AED and QI statistics for all predictions as well as models
AED_threshold=1 #Maximum Annotation Edit Distance allowed (bound by 0 and 1)
min_protein=0 #require at least this many amino acids in predicted proteins
alt_splice=1 #Take extra steps to try and find alternative splicing, 1 = yes, 0 = no
always_complete=0 #extra steps to force start and stop codons, 1 = yes, 0 = no
map_forward=0 #map names and attributes forward from old GFF3 genes, 1 = yes, 0 = no
keep_preds=0 #Concordance threshold to add unsupported gene prediction (bound by 0 and 1)

split_hit=10000 #length for the splitting of hits (expected max intron size for evidence alignments)
single_exon=0 #consider single exon EST evidence when generating annotations, 1 = yes, 0 = no
single_length=250 #min length required for single exon ESTs if 'single_exon is enabled'
correct_est_fusion=0 #limits use of ESTs in annotation to avoid fusion genes

tries=2 #number of times to try a contig if there is a failure for some reason
clean_try=0 #remove all data from previous run before retrying, 1 = yes, 0 = no
clean_up=0 #removes theVoid directory with individual analysis files, 1 = yes, 0 = no
TMP= #specify a directory other than the system default temporary directory for temporary files
```

##### To do list
-

### 2.7 Iteratively running `MAKER` with _ab initio_ gene prediction
As noted in Daren Card's _Boa_ walk though, `MAKER` should ideally be run multiple times to improve gene models. This involves combining the `MAKER` output from the last round (section [2.4.2]()) retraining `SNAP` and `Augustus` (section [2.5](https://github.com/isgilman/finalproject/wiki/Step-by-step-genome-annotation-for-Portulaca-amilis#25-training-ab-initio-gene-predicters)) to improve predictions, and then running `MAKER` again (section [2.6](https://github.com/isgilman/finalproject/wiki/Step-by-step-genome-annotation-for-Portulaca-amilis#26-maker-with-ab-initio-gene-prediction)). I also had a problem with an outdated install of `tRNA-scan` (I was using 1.4 but `MAKER` needs 2.x), so I needed to rerun `MAKER` to pick out tRNAs.

```bash
(/gpfs/ysm/project/isg4/conda_envs/genome) [isg4@c18n12 Round2]$ cd P_amilis_R2.maker.output
(/gpfs/ysm/project/isg4/conda_envs/genome) [isg4@c23n09 P_amilis_R2.maker.output]$ export MAKERBIN=/ysm-gpfs/project/jsi3/maker2/maker/bin
(/gpfs/ysm/project/isg4/conda_envs/genome) [isg4@farnam1 MAKER_single_core]$ mkdir Round3
(/gpfs/ysm/project/isg4/conda_envs/genome) [isg4@c23n09 MAKER_single_core]$ mkdir -p Round2/P_amilis_R2.maker.output/snap/round2
(/gpfs/ysm/project/isg4/conda_envs/genome) [isg4@c23n09 MAKER_single_core]$ cd Round2/P_amilis_R2.maker.output/snap/round2

```

## Big to dos
- Syntenty stuff
  - https://github.com/tanghaibao/jcvi/wiki/MCscan-(Python-version)
  - See [Zao and Schranz (2019)](https://www.pnas.org/content/116/6/2165)
- Compare _P. amilis_ stats like N50, BUSCO completeness, etc from Zao and Schranz (2019)
## Supplementary information

```bash
[isg4@farnam apps]$ conda list
# packages in environment at /gpfs/ysm/project/isg4/conda_envs/genome:
#
# Name                    Version                   Build  Channel
_r-mutex                  1.0.0               anacondar_1
augustus                  3.2.3               boost1.60_0    bioconda
bamtools                  2.5.1                he860b03_4    bioconda
blas                      1.0                         mkl
blast                     2.2.31              boost1.60_2    bioconda
boost                     1.60.0                   py36_0
boost-cpp                 1.63.0                        2    conda-forge
bowtie                    1.2.2            py36h2d50403_1    bioconda
bowtie2                   2.3.4.3          py36he860b03_1    bioconda
busco                     3.0.2                   py36_10    bioconda
bwidget                   1.9.11                        1
bzip2                     1.0.6             h14c3975_1002    conda-forge
ca-certificates           2018.11.29           ha4d7672_0    conda-forge
cairo                     1.14.12           h80bd089_1005    conda-forge
cd-hit                    4.8.1                hdbcaa40_0    bioconda
certifi                   2018.11.29            py36_1000    conda-forge
circos                    0.69.6                        4    bioconda
corset                    1.07                 he941832_0    bioconda
curl                      7.64.0               h646f8bb_0    conda-forge
cycler                    0.10.0                     py_1    conda-forge
dendropy                  4.1.0                    py36_0    bioconda
expat                     2.2.5             hf484d3e_1002    conda-forge
fastqc                    0.11.8                        1    bioconda
fasttree                  2.1.10               h470a237_2    bioconda
findutils                 4.6.0             h14c3975_1000    conda-forge
font-ttf-dejavu-sans-mono 2.37                 h6964260_0
fontconfig                2.13.1            h2176d3f_1000    conda-forge
freetype                  2.9.1             h94bbf69_1005    conda-forge
gblocks                   0.91b                         1    bioconda
gettext                   0.19.8.1          h9745a5d_1001    conda-forge
giflib                    5.1.4             h14c3975_1001    conda-forge
glib                      2.56.2            had28632_1001    conda-forge
glimmerhmm                3.0.4                h2d50403_2    bioconda
graphite2                 1.3.13            hf484d3e_1000    conda-forge
gridss                    2.1.0                         0    bioconda
gsl                       2.2.1                h0c605f7_3
harfbuzz                  1.9.0             he243708_1001    conda-forge
hmmer                     3.2.1                hf484d3e_1    bioconda
icu                       58.2              hf484d3e_1000    conda-forge
intel-openmp              2019.1                      144
java-jdk                  8.0.92                        1    bioconda
jellyfish                 2.2.10               h2d50403_0    bioconda
jemalloc                  5.1.0             hf484d3e_1000    conda-forge
joblib                    0.13.2                     py_0    conda-forge
jpeg                      9c                h14c3975_1001    conda-forge
kiwisolver                1.0.1           py36h6bb024c_1002    conda-forge
krb5                      1.16.3            hc83ff2d_1000    conda-forge
libboost                  1.67.0               h46d08c1_4
libcurl                   7.64.0               h01ee5af_0    conda-forge
libdeflate                1.0                  h14c3975_1    bioconda
libedit                   3.1.20170329      hf8c457e_1001    conda-forge
libffi                    3.2.1             hf484d3e_1005    conda-forge
libgcc                    7.2.0                h69d50b8_2    conda-forge
libgcc-ng                 7.3.0                hdf63c60_0    conda-forge
libgd                     2.2.5             h0d07dcb_1005    conda-forge
libgfortran               3.0.0                         1    conda-forge
libgfortran-ng            7.2.0                hdf63c60_3    conda-forge
libiconv                  1.15              h14c3975_1004    conda-forge
libpng                    1.6.36            h84994c4_1000    conda-forge
libssh2                   1.8.0             h1ad7b7a_1003    conda-forge
libstdcxx-ng              7.3.0                hdf63c60_0    conda-forge
libtiff                   4.0.10            h648cc4a_1001    conda-forge
libuuid                   2.32.1            h14c3975_1000    conda-forge
libwebp                   1.0.2                h576950b_1    conda-forge
libxcb                    1.13              h14c3975_1002    conda-forge
libxml2                   2.9.8             h143f9aa_1005    conda-forge
mafft                     7.407                         0    bioconda
make                      4.2.1             h14c3975_2004    conda-forge
matplotlib                3.0.3                    py36_0    conda-forge
matplotlib-base           3.0.3            py36h167e16e_0    conda-forge
mcl                       14.137          pl526h470a237_4    bioconda
mkl                       2019.1                      144
mkl_fft                   1.0.10           py36h14c3975_1    conda-forge
mkl_random                1.0.2            py36h637b7d7_2    conda-forge
ncurses                   6.1               hf484d3e_1002    conda-forge
numpy                     1.16.2           py36h7e9f1db_0
numpy-base                1.16.2           py36hde5b4d6_0
openjdk                   11.0.1            h14c3975_1014    conda-forge
openssl                   1.0.2r               h14c3975_0    conda-forge
pango                     1.40.14           hf0c64fd_1003    conda-forge
pasta                     1.8.2                    py36_2    genomedk
pcre                      8.41              hf484d3e_1003    conda-forge
perl                      5.26.2            h14c3975_1002    conda-forge
perl-app-cpanminus        1.7044                  pl526_1    bioconda
perl-autoloader           5.74                    pl526_1    bioconda
perl-carp                 1.38                    pl526_1    bioconda
perl-clone                0.41            pl526h470a237_0    bioconda
perl-config-general       2.63                    pl526_0    bioconda
perl-dbi                  1.642                   pl526_0    bioconda
perl-digest-perl-md5      1.9                     pl526_1    bioconda
perl-dynaloader           1.25                    pl526_1    bioconda
perl-exporter             5.72                    pl526_1    bioconda
perl-exporter-tiny        1.002001                pl526_0    bioconda
perl-extutils-makemaker   7.34                    pl526_3    bioconda
perl-font-ttf             1.06                    pl526_0    bioconda
perl-gd                   2.70            pl526he941832_0    bioconda
perl-io-string            1.08                    pl526_3    bioconda
perl-list-moreutils       0.428                   pl526_1    bioconda
perl-list-moreutils-xs    0.428                   pl526_0    bioconda
perl-math-bezier          0.01                    pl526_1    bioconda
perl-math-round           0.07                    pl526_1    bioconda
perl-math-vecstat         0.08                    pl526_1    bioconda
perl-module-implementation 0.09                    pl526_2    bioconda
perl-module-runtime       0.016                   pl526_0    bioconda
perl-number-format        1.75                    pl526_3    bioconda
perl-params-validate      1.29            pl526h470a237_0    bioconda
perl-pathtools            3.73                 h470a237_2    bioconda
perl-readonly             2.05                    pl526_0    bioconda
perl-regexp-common        2017060201              pl526_0    bioconda
perl-scalar-list-utils    1.45            pl526h470a237_3    bioconda
perl-set-intspan          1.19                    pl526_1    bioconda
perl-statistics-basic     1.6611                  pl526_2    bioconda
perl-svg                  2.84                    pl526_0    bioconda
perl-test-more            1.001002                pl526_1    bioconda
perl-text-format          0.59                    pl526_1    bioconda
perl-time-hires           1.9758                  pl526_0    bioconda
perl-try-tiny             0.30                    pl526_0    bioconda
perl-xml-parser           2.44_01         pl526h3a4f0e9_1    conda-forge
perl-xsloader             0.24                    pl526_0    bioconda
perl-yaml                 1.27                    pl526_0    bioconda
pip                       19.0.3                   py36_0    conda-forge
pixman                    0.34.0            h14c3975_1003    conda-forge
pthread-stubs             0.4               h14c3975_1001    conda-forge
pymongo                   3.3.0                    py36_0
pyparsing                 2.3.1                      py_0    conda-forge
pyqt                      4.11.4                   py36_3    conda-forge
python                    3.6.7             hd21baee_1002    conda-forge
python-dateutil           2.8.0                      py_0    conda-forge
qt                        4.8.7                         2
quast                     5.0.2           py36pl526ha92aebf_0    bioconda
r-assertthat              0.2.0           r351h6115d3f_1001    conda-forge
r-base                    3.5.1                h391c2eb_5    conda-forge
r-cli                     1.0.1           r351h6115d3f_1000    conda-forge
r-colorspace              1.4_0            r351h96ca727_0    conda-forge
r-crayon                  1.3.4           r351h6115d3f_1001    conda-forge
r-digest                  0.6.18          r351h96ca727_1000    conda-forge
r-fansi                   0.4.0           r351h96ca727_1000    conda-forge
r-ggplot2                 3.1.0           r351h6115d3f_1000    conda-forge
r-glue                    1.3.0           r351h14c3975_1002    conda-forge
r-gtable                  0.2.0           r351h6115d3f_1001    conda-forge
r-labeling                0.3             r351h6115d3f_1001    conda-forge
r-lattice                 0.20_38         r351h96ca727_1000    conda-forge
r-lazyeval                0.2.1           r351h96ca727_1002    conda-forge
r-magrittr                1.5             r351h6115d3f_1001    conda-forge
r-mass                    7.3_51.1        r351h96ca727_1000    conda-forge
r-matrix                  1.2_15          r351h96ca727_1000    conda-forge
r-mgcv                    1.8_26          r351h96ca727_1000    conda-forge
r-munsell                 0.5.0           r351h6115d3f_1001    conda-forge
r-nlme                    3.1_137         r351ha65eedd_1000    conda-forge
r-pillar                  1.3.1           r351h6115d3f_1000    conda-forge
r-pkgconfig               2.0.2           r351h6115d3f_1001    conda-forge
r-plyr                    1.8.4           r351h29659fb_1002    conda-forge
r-r6                      2.4.0            r351h6115d3f_0    conda-forge
r-rcolorbrewer            1.1_2           r351h6115d3f_1001    conda-forge
r-rcpp                    1.0.0           r351h29659fb_1000    conda-forge
r-reshape2                1.4.3           r351h29659fb_1003    conda-forge
r-rlang                   0.3.1            r351h96ca727_0    conda-forge
r-scales                  1.0.0           r351h29659fb_1001    conda-forge
r-stringi                 1.2.4           r351h29659fb_1001    conda-forge
r-stringr                 1.4.0            r351h6115d3f_0    conda-forge
r-tibble                  2.0.1            r351h96ca727_0    conda-forge
r-utf8                    1.1.4           r351h96ca727_1000    conda-forge
r-viridislite             0.3.0           r351h6115d3f_1001    conda-forge
r-withr                   2.1.2           r351h6115d3f_1000    conda-forge
raxml                     8.2.12               h470a237_0    bioconda
readline                  7.0               hf8c457e_1001    conda-forge
salmon                    0.12.0               h86b0361_1    bioconda
samtools                  1.9                  h57cc563_7    bioconda
setuptools                40.8.0                   py36_0    conda-forge
simplejson                3.16.1           py36h470a237_0    conda-forge
sip                       4.18                     py36_1    conda-forge
six                       1.12.0                py36_1000    conda-forge
sqlite                    3.26.0            h67949de_1000    conda-forge
tbb                       2019.4               h6bb024c_0    conda-forge
tk                        8.6.9             h84994c4_1000    conda-forge
tktable                   2.10                 h14c3975_0
tornado                   6.0.1            py36h14c3975_0    conda-forge
trimmomatic               0.38                          1    bioconda
trinity                   2.8.4           py36pl526h447964c_0    bioconda
wheel                     0.33.1                   py36_0    conda-forge
xorg-kbproto              1.0.7             h14c3975_1002    conda-forge
xorg-libice               1.0.9             h14c3975_1004    conda-forge
xorg-libsm                1.2.3             h4937e3b_1000    conda-forge
xorg-libx11               1.6.7             h14c3975_1000    conda-forge
xorg-libxau               1.0.9                h14c3975_0    conda-forge
xorg-libxdmcp             1.1.2             h14c3975_1007    conda-forge
xorg-libxext              1.3.3             h14c3975_1004    conda-forge
xorg-libxrender           0.9.10            h14c3975_1002    conda-forge
xorg-renderproto          0.11.1            h14c3975_1002    conda-forge
xorg-xextproto            7.3.0             h14c3975_1002    conda-forge
xorg-xproto               7.0.31            h14c3975_1007    conda-forge
xz                        5.2.4             h14c3975_1001    conda-forge
zlib                      1.2.11            h14c3975_1004    conda-forge
```



## Misc. sections
Most of these will probably be ditched as they are early or unsuccessful attempts at various parts of analyses above. I'll hold onto the code for now in case it's useful later (for example, the `hisat2` work was revived for the genome guided transcriptome assembly.).
#### Mapping reads to genome
Ben wrote a [`HISAT2`](https://ccb.jhu.edu/software/hisat2/manual.shtml#what-is-hisat2) command for mapping raw reads then piping the output to `samtools` for sorting and indexing. This will yield and overall alignment rate and a `.bam` file that we can spot check in a genome browser like `IGV`. Here is a sample command from Zack:

```bash
$ module load HISAT2 SAMtools
$ HISAT2_INDEXES=/gpfs/ysm/scratch60/be59/physalia/ref
$ hisat2 -p 8 --rg-id "CMN139" --rg "LB:CMN139" --rg "PU:ILLUMINA" --rg 'SM:CMN139_Gastrozooid_mature' --summary-file CMN139_alnstats.txt --new-summary -x physalia.contigs -U ../seq/CMN139_ACAGTG.R1.fastq | samtools view -bhuS - | samtools sort - -m 2G -o CMN139.bam
$ samtools index CMN139.bam
```

There are a bunch of flags here, I won't need all of them
* `-p 8` : **number of threads**
* `--rg-id "CMN139"` : Set the read group ID to "CMN139". This causes the SAM @RG header line to be printed, with "CMN139" as the value associated with the ID: tag. It also causes the RG:Z: extra field to be attached to each SAM output record, with value set to "CMN139".
* `--rg "LB:CMN139"` : Add "LB:CMN139" (usually of the form TAG:VAL, e.g. SM:Pool1) as a field on the @RG header line. Note: in order for the @RG line to appear, `--rg-id` must also be specified. This is because the ID tag is required by the SAM Spec. Specify `--rg` multiple times to set multiple fields. See the SAM Spec for details about what fields are legal
  * "LB" = library. See [SAMtools tags in manual](https://samtools.github.io/hts-specs/SAMv1.pdf) for help
* `--rg "PU:ILLUMINA"` : "PU" = Platform unit
* `--rg 'SM:CMN139_Gastrozooid_mature'` : "SM" = sample
* `--summary-file CMN139_alnstats.txt` : **human friendly alignment summary file**
* `--new-summary` : **machine friendly alignment summary**
* `-x physalia.contigs` : **reference genome**
* `-U ../seq/CMN139_ACAGTG.R1.fastq` : **file containing unpaired reads to be aligned**

There are also some other flags that might be useful:
* `--sra-acc` : SRA accession number
* `-S` : File to write SAM alignments to
* `-q` : reads are fastq files
* `--met-file` : Write hisat2 metrics to file

First, I created the HISAT2 index for my genome and set the `HISAT2_INDEXES` path variable:

```bash
$ hisat2-build ../portulaca_26Nov2018_oK3Ko.fasta P_amilis
[isg4@farnam HISAT-indices]$ hisat2-build ../Data/portulaca_26Nov2018_oK3Ko.fasta P_amilis
$ HISAT2_INDEXES=/gpfs/ysm/scratch60/

```
I have paired-end reads for the transcriptome, so I have 2 files after `-U`

The final command is
```bash
#!/bin/bash
#SBATCH --job-name=hisat2samtools
#SBATCH -c 8
#SBATCH --mem=36G
#SBATCH -t 120:00:00
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=ian.gilman@yale.edu
#SBATCH -o hisat2samtools.%A-%a.out
#SBATCH -e hisat2samtools.%A-%a.err

HISAT2_INDEXES=/home/isg4/scratch60/P_amilis_genome/hisat2-index

hisat2 -p 8 --rg-id "ERR2040261" --rg "LB:ERR2040261" --rg "PU:ILLUMINA" --rg "SM:ERR2040261_leaf_mature" --summary-file /home/isg4/scratch60/P_amilis_genome/1kp_transcriptome/ERR2040261-alnstats.txt --new-summary -x /home/isg4/scratch60/P_amilis_genome/hisat2-index/P_amilis -U ERR2040261_R1_.fastq,ERR2040261_R2_.fastq | samtools view -bhuS - | samtools sort - -m 2G -o ERR2040261.bam
samtools index ERR2040261.bam
```

### 1.2 *de novo* transcriptome assembly with `trinity`
```bash
#!/bin/bash
#SBATCH --job-name=trinity_wrapper
#SBATCH -p scavenge
#SBATCH -N 1
#SBATCH -n 20
#SBATCH --mem-per-cpu=64G
#SBATCH -t 120:00:00
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=ian.gilman@yale.edu
#SBATCH -o trinity_wrapper.%A-%a.out
#SBATCH -e trinity_wrapper.%A-%a.err

conda activate genome

python /gpfs/ysm/home/isg4/project/apps/phylogenomic_dataset_construction/scripts/trinity_wrapper.py ERR2040261_1.overep_filtered.fq ERR2040261_2.overep_filtered.fq ERR204 20 100 non-stranded /gpfs/ysm/home/isg4/scratch60/P_amilis_genome/Transcriptomics/ clean
```

To get the `trinity_wrapper.py` script to work I had to add parens, `()`, to a few `print` statements. Here is a quick search-and-replace Vim statement to correct this: `%s/print \(.*\)/print(\1)/c`.

The output from `Trinity` is `/home/isg4/scratch60/P_amilis_genome/Transcriptomics/ERR204.Trinity.fasta`.

### 1.3 Transcript filtering and translation
#### 1.3.1 _de novo_ assembly quality analysis with [`transrate`](http://hibberdlab.com/transrate/)

The `transrate_wrapper.py` script was modified so that the `sys` command that calls `transrate` can find the executable and, again, parens were added around `print` statements.

```bash
[isg4@farnam Transrate]$ ~/project/apps/transrate-1.0.3-linux-x86_64/transrate --assembly ~/scratch60/P_amilis_genome/Transcriptomics/Trinity/ERR204.Trinity.fasta --left ~/scratch60/P_amilis_genome/Transcriptomics/ERR2040261_1.overep_filtered.fq --right ~/scratch60/P_amilis_genome/Transcriptomics/ERR2040261_2.overep_filtered.fq --threads 20 --output ~/scratch60/P_amilis_genome/Transcriptomics/Transrate/

[ INFO] 2019-03-06 15:00:52 : Contig metrics:
[ INFO] 2019-03-06 15:00:52 : -----------------------------------
[ INFO] 2019-03-06 15:00:52 : n seqs                        37166
[ INFO] 2019-03-06 15:00:52 : smallest                        201
[ INFO] 2019-03-06 15:00:52 : largest                        9434
[ INFO] 2019-03-06 15:00:52 : n bases                    30355555
[ INFO] 2019-03-06 15:00:52 : mean len                     816.76
[ INFO] 2019-03-06 15:00:52 : n under 200                       0
[ INFO] 2019-03-06 15:00:52 : n over 1k                     10373
[ INFO] 2019-03-06 15:00:52 : n over 10k                        0
[ INFO] 2019-03-06 15:00:52 : n with orf                    14903
[ INFO] 2019-03-06 15:00:52 : mean orf percent              67.49
[ INFO] 2019-03-06 15:00:52 : n90                             346
[ INFO] 2019-03-06 15:00:52 : n70                             751
[ INFO] 2019-03-06 15:00:52 : n50                            1222
[ INFO] 2019-03-06 15:00:52 : n30                            1774
[ INFO] 2019-03-06 15:00:52 : n10                            2720
[ INFO] 2019-03-06 15:00:52 : gc                             0.44
[ INFO] 2019-03-06 15:00:52 : bases n                           0
[ INFO] 2019-03-06 15:45:23 : proportion n                    0.0
[ INFO] 2019-03-06 15:45:23 : Contig metrics done in 4 seconds
[ INFO] 2019-03-06 15:45:23 : Calculating read diagnostics...
[ERROR] 2019-03-06 15:45:30 : Failed to build Snap index
Welcome to SNAP version 1.0dev.96.
```

A number of other people have experienced issues with `SNAP` in `transcrate`, for example, [issue #218](https://github.com/blahah/transrate/issues/218). Because `transrate` is not necessary for this pipeline, I'll continue without it. Since we're ultimately mapping these transcripts back to the _P. amilis_ genome, I think we'll be okay without _de novo_ quality control, although it certainly would help.
