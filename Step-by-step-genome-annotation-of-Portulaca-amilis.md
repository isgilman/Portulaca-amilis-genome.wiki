receivedIn this Wiki I'll walk through the entire genome annotation process for _Portulaca amilis_. I'll be using large portions of previous walk-throughs (e.g. [Ya Yang's transcriptome assembly pipeline](https://bitbucket.org/yanglab/phylogenomic_dataset_construction/), [Daren Card's MAKER annotation pipeline](https://gist.github.com/darencard/bb1001ac1532dd4225b030cf0cd61ce2)) and assume anyone reading/using this has a fair amount of comfort with the command line because there will inevitably be slight differences in commands and directory hierarchies across users and platforms. Although vignettes on genome annotation exists already, most only show the short, successful path taken. I hope that this Wiki in particular helps clarify common issues faced by users who are new to these software, file formats, etc.

Many of the genomics tools used for genome annotation are pipelines or wrappers that leverage other software, often requiring specific versions or builds, making these packages finicky at best and unusable at worst. To alleviate some of headaches associated with integrating all of these pieces of software I'm going to great a new `conda` environment called `genome` to manage packages; so when things inevitably break, the problems will be contained, traceable, and  more easily rebuilt or removed. See [Appendix](https://github.com/isgilman/finalproject/wiki/Step-by-step-genome-annotation-for-Portulaca-amilis#supplementary-information) for a full `conda` environment description. In addition to using `conda` to manage my environment, I'll take advantage of some software already installed on Yale HPC's [Farnam Cluster](https://docs.ycrc.yale.edu/clusters-at-yale/clusters/farnam/). I've found that using these installations addresses issues where multiple pieces of software wrapped in a single package attempt to use different, incompatible versions of the same dependencies or look for dependencies in incorrect directories. All other software is installed in a directory called `apps`. As always, _actually reading_ any `README` and/or `INSTALL` files goes a long, long way.

```bash
[isg4@farnam ~]$ conda create --name genome
[isg4@farnam ~]$ conda activate genome
```
## 0. Quality control
I'm going to try a suite of somewhat redundant quality control packages, most of which focus metrics like contig and gap size and Benchmarking Universal Single Copy Orthologs ([BUSCOs](https://busco.ezlab.org)). Many of these same metrics are remeasured in later annotation and prediction steps (e.g. see [Training `Augustus`](https://github.com/isgilman/finalproject/wiki/Step-by-step-genome-annotation-for-Portulaca-amilis#2421-training-augustus)), but it's useful to recalculate these (in particular BUSCO stats) as our annotation improves. Furthermore, some of these pipelines have installation processes that are major headaches (for me, `circos` was a tough one), while others are simple webservers like [gVolante](https://github.com/isgilman/finalproject/wiki/Step-by-step-genome-annotation-for-Portulaca-amilis#02-gvolante-completeness-assessment-of-genometranscriptome-sequences). So it's good to know if they produce similar results, when possible, if you don't want to go through superfluous installs and configurations.

### 0.1 [`QUAST`](https://github.com/ablab/quast)
`QUAST` computes various genome quality metrics about
- Contig sizes
- Misassemblies and structural variations
- Genome representation and its functional elements
- Variations of N50 based on aligned blocks

and generates plots for some of these. It can be used with and without a reference genome so that initial quality can be assessed and reassessed after subsequent rounds of curation. One of the most interesting features of `QUAST` is the [`Circos`](http://www.circos.ca) output for mapping and visualizing multiple genomic features to a circular representation of the genome. It has to be installed separately, but `QUAST` will run without it.

**QUAST Installation** `Version: 5.0.2`
```bash
[isg4@farnam apps]$ wget https://downloads.sourceforge.net/project/quast/quast-5.0.2.tar.gz
[isg4@farnam apps]$ tar -xzf quast-5.0.2.tar.gz
[isg4@farnam quast-5.0.2]$ cd quast-5.0.2
[isg4@farnam quast-5.0.2]$ ./setup.py install_full
[isg4@farnam quast-5.0.2]$ ./setup.py test
```
**Circos Installation** `Version: 0.69-6`

```bash
[isg4@farnam apps]$ wget http://www.circos.ca/distribution/circos-0.69-6.tgz
[isg4@farnam apps]$ tar -xvzf circos-0.69-6.tgz
# Load dependency libgd
[isg4@farnam apps]$ module load libgd/2.2.3-foss-2016b
[isg4@farnam apps]$ cd /home/isg4/project/apps/circos-0.69-6/bin
[isg4@farnam bin]$ circos -modules
```
The final command should list the `perl` dependencies and their status. I installed everything that was missing with `cpanm`. Some modules (`Clone`, `GD`, `GD::Polyline`, and `List::MoreUtils`) are throwing the following error:
```bash
/bin/sh: /tmp/build/80754af9/perl_1527832170752/_build_env/bin/x86_64-conda_cos6-linux-gnu-gcc: No such file or directory
```
After so much digging around different forums I finally found a [solution](https://github.com/ContinuumIO/anaconda-issues/issues/10690); paths to some compilers seemed to be hardcoded, so they were being searched for in places that didn't exist. Switching to a different `perl` build fixed this issue.

```bash
[isg4@farnam bin]$ conda install -c conda-forge perl=5.26.2=h470a237_0
```
After switching builds, only `GD` and `GD::Polyline` remain--which the `Circos` authors also state are troublesome. I've found that [this walk-through](https://pachterlab.github.io/kallisto/local_build.html) on locally compiling is one of the more easy to follow if you're having trouble installing packages without `root` privledges.  

```bash
# Install libjpeg
[isg4@farnam ~]$ cd ~/project/apps
[isg4@farnam apps]$ curl -O http://www.ijg.org/files/jpegsrc.v8d.tar.gz
[isg4@farnam apps]$ tar -xzvf jpegsrc.v8d.tar.gz
[isg4@farnam apps]$ cd jpeg-8d/
[isg4@farnam jpeg-8d]$ export HOME=/home/isg4
[isg4@farnam jpeg-8d]$ export PATH=$HOME/bin:$PATH
[isg4@farnam jpeg-8d]$ export LD_LIBRARY_PATH=$HOME/lib:$LD_LIBRARY_PATH
[isg4@farnam jpeg-8d]$ ./configure --prefix=$HOME
[isg4@farnam jpeg-8d]$ make
[isg4@farnam jpeg-8d]$ make install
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
[isg4@farnam ~]$ cd ~/project/apps/circos-0.69-6/example/
[isg4@farnam example]$ ./run
```
This should create `circos.png` (below) and `circos.svg` if everything is in working order.

<img src="https://github.com/isgilman/finalproject/blob/master/Figures/circos.png" align="middle" width="500"/>

**`QUAST` command format:**
```bash
quast.py [input_sequence_data] -t [cores]
```
Now to run `QUAST` with `Circos` on our own data. Based on the type of data you start with, you may want to add some additional parameters to your `QUAST` command. For example,
- `--split-scaffolds`: assemblies are scaffolds (rather than contigs)
- `--eukaryote`: genome is eukaryotic&ndash;affects gene finding, conserved orthologs finding and contig alignment
- `--large`: genome is large (typically > 100 Mbp)&ndash;affects some parameters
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

so I went over to the [GeneMark download page](http://exon.gatech.edu/GeneMark/license_download.cgi) and grabbed the GeneMark-ES / ET v.4.38 for Linux 64 key (`gm_key_64`), which fixed the problem. However, if you're using the `conda` build of `QUAST` see [issue 84](https://github.com/ablab/quast/issues/84) for a work around. My final `QUAST` command is rather expensive because of the prediction steps so, after I got everything working in an interactive `bash` session, I submitted it as a batch file.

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

### 0.2 [gVolante](https://gvolante.riken.jp): Completeness Assessment of Genome/Transcriptome Sequences
gVolante let's users assess the completeness of their genomes using contig and BUSCO metrics. It's an easy to use webserver. [Here](https://gvolante.riken.jp/script/result.cgi?201812080128-U9FRY4TQPVFK2FAK) is a link to my results, and below is a summary of the BUSCO results.

Total number of core genes queried |	1440
--|--
Complete core genes detected | 1291 (89.65%)
Complete + Partial core genes detected	| 1320 (91.67%)
Number of missing core genes	| 120 (8.33%)
Average number of orthologs per core genes	| 1.06
% of detected core genes that have more than 1 ortholog	| 4.88

After the run finished I downloaded a compressed file containing to results because I'm not sure how long the link will last.

## 1. Transcriptome analysis
The functional annotation of a genome requires a set of expressed sequence tags (ESTs), which usually come in the form of an assembled and annotated transcriptome. I will be following [Ya Yang's pipeline](https://bitbucket.org/yanglab/phylogenomic_dataset_construction/) in part, but using the reference-guided version of `Trinity` to build my transcriptome.

### 1.0 Data acquisition and software prerequisites
Fortunately for me, _Portulaca amilis_ has a leaf transcriptome in the [1KP Initiative](https://sites.google.com/a/ualberta.ca/onekp/) (reference ID: [ERR2040261](https://www.ncbi.nlm.nih.gov/sra/ERR2040261)), which I accessed using `fastaq-dump` (`Version: 2.9.4`) from the `SRA-Toolkit`.

```bash
[isg4@farnam ~]$ cd /home/isg4/scratch60/P_amilis_genome/Data
[isg4@farnam Data]$ module load SRA-Toolkit
[isg4@farnam Data]$ fastq-dump --defline-seq '@$sn[_$rn]/$ri' --split-files ERR2040261
```

The `--defline-seq` flag is needed to reformat the headers of the forward and reverse files so that downstream programs recognize them, and `--split-files` tells `fastq-dump` to output the forward and reverse reads into separate files. Now we'll clone Dr. Yang's pipeline.

```bash
[isg4@farnam apps]$ git clone https://bitbucket.org/yanglab/phylogenomic_dataset_construction.git
```
The pipeline has some prequisites that we need to install.
- [Rcorrector](https://github.com/mourisl/Rcorrector) `Version: 1.0.3.1`
```bash
[isg4@farnam apps]$ git clone https://github.com/mourisl/Rcorrector.git
[isg4@farnam apps]$ cd Rcorrector
[isg4@farnam Rcorrector]$ make
```

- [`Trimmomatic`](http://www.usadellab.org/cms/?page=trimmomatic) `Version: 0.036`
```bash
[isg4@farnam ~]$ module load Trimmomatic
```

- [`Trinity`](https://github.com/trinityrnaseq/trinityrnaseq/wiki) `Version: 2.6.5`
```bash
[isg4@farnam ~]$ module load Trinity/2.6.5-foss-2016b
```

- [`Bowtie2`](http://bowtie-bio.sourceforge.net/bowtie2/index.shtml) `Version: 2.3.4.1`
```bash
[isg4@farnam ~]$ module load Bowtie2/2.3.4.1-foss-2016b
```

- [`FastQC`](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/) `Version: 0.11.5`
```bash
[isg4@farnam ~]$ module load FastQC/0.11.5-Java-1.8.0_121
```

- [`Transrate`](http://hibberdlab.com/transrate/) `Version: 1.0.3`

I had trouble using `curl` to get his to work so I downloaded a copy from the [install page](http://hibberdlab.com/transrate/installation.html) and then copied to to my cluster account using `rsync`.

- [`TransDecoder`](https://github.com/TransDecoder/TransDecoder/wiki) `Version: 5.5.0`
```bash
[isg4@farnam apps]$ git clone https://github.com/TransDecoder/TransDecoder.git
```

- [`BLAST`](https://blast.ncbi.nlm.nih.gov/Blast.cgi) `Version: 2.5.0+`
```bash
[isg4@farnam ~]$ conda install -c bioconda blast
```

- [SAMtools](https://www.htslib.org) `Version: 1.9`
```bash
[isg4@farnam ~]$ module load SAMtools/1.9-foss-2016b
```

- [HISAT2](https://ccb.jhu.edu/software/hisat2/manual.shtml) `Version: 2.1.0`
```bash
[isg4@farnam ~]$ module load HISAT2/2.1.0-foss-2016b
```

### 1.1 Read processing
The Yang pipeline specifies that read files needs to be in the format `taxonID_1.fq` and `taxonID_2.fq`. I renamed my files `ERR2040261_1.fq` and `ERR2040261_2.fq`.

**`filter_fq.py` command format:**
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
6. Remove over-represented sequences

### 1.2 Guided transcriptome assembly
#### 1.2.1 Indexing the _P. amilis_ genome and mapping transcriptome reads
Downstream analyses with `Trinity` require a coordinate-sorted `.bam` file, which just means that the reads are sorted in the file by their position on the genome rather than randomly. These coordinates will be used to bin reads based on their location. We'll use `hisat2` to fix split out genome into multiple indices and then map reads to those indices.

**`hisat2-build` command format:**
```bash
hisat2-build [genome_fasta] [index_prefix]
```

```bash
[isg4@farnam HISAT-indices]$ hisat2-build ../Data/portulaca_26Nov2018_oK3Ko.fasta P_amilis
```
This results in 8 indices that look like `P_amilis.1.ht2`. Now we'll map reads from the transcriptome to these indices to generate a `.sam` file. The following batch script will creates a path variable (`HISAT2_INDEXES`) that `hisat2` recognizes, map the reads using `hisat2`, and convert the output to the required `.bam` format using `samtools`.

**`hisat2` command format:**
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
I renamed the `ERR2040261.bam` file `ERR2040261.coordSorted.bam` to explicitly denote that it is sorted. Taking a look at the `hisat2` summary stats:

Total reads | 17281410
  --|--
Aligned 0 time | 752513 (4.35%)
Aligned 1 time | 16261258 (94.10%)
Aligned >1 times |  267639 (1.55%)
Overall alignment rate |  95.65%

we can see that the majority of our reads mapped to unique regions of the genome.

#### 1.2.2 Genome guided transcriptome assembly
Because I have an assembled genome I'll deviate from Ya Yang's pipeline here. We'll use the _P. amilis_ genome scaffolds for a [guided `Trinity` assembly](https://github.com/trinityrnaseq/trinityrnaseq/wiki/Genome-Guided-Trinity-Transcriptome-Assembly). The guided version of `Trinity` takes a hybrid approach to assembly: reads are first partitioned into bins based on their physical location on the genome, and then those bins undergo local _de novo_ assemblies. This means that the final transcripts are _not_ stitched together genomic sequences, as in some methods like [`cufflinks`](http://cole-trapnell-lab.github.io/cufflinks/). This is beneficial for two main reasons. First, my ESTs and reference genome sequences come from two different organisms, so they may not exactly match in sequence content. Second, this method has potential to retain more paralogs and isoforms, which can be collapsed into consensus sequences when constructing ESTs from genomic sequences. While some of these isoforms may artifacts of sequencing error, misassembly, etc., recent long-read sequencing of the maize transcriptome has shown that many of these are true ESTs ([Wang _et al._ 2016](https://www.nature.com/articles/ncomms11708)), and therefore should be retained for later estimation of gene models.

**`Trinity` command format:**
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

But I'm going to skip these for now because we guided our assembly with the genome, which should increase the quality of our assembly and decrease the chance of retaining chimeric sequences.

## 1.3 Transcript translation
**ISSUE**
Currently my `MAKER` runs are using the _A. thaliana_ and _B. vulgaris_ proteomes as guides for building gene models. This probably isn't a good idea because these are fairly distantly related taxa. I'll need to work on getting a proteome for _Portulaca_

Fortunately for me, Dr. Yang also works on taxa in the Caryophyllales and uses the _A. thaliana_ and _B. vulgaris_ proteomes to build a `blast` database. I'll use the same file, `AthaBeta.fa`, which is packaged with the repository.

```bash
[isg4@farnam Transcriptomics]$ mkdir Transdecoder
[isg4@farnam Transcriptomics]$ cd Transdecoder
[isg4@farnam Transdecoder]$ cat ~/project/apps/phylogenomic_dataset_construction/databases/Atha.fa ~/project/apps/phylogenomic_dataset_construction/databases/Beta.fa  > AthaBeta.fa
[isg4@farnam Transdecoder]$ makeblastdb -in ./AthaBeta.fa -parse_seqids -dbtype prot -out AthaBeta.db
```
Now we can run the `transdecoder` wrapper.

**Editting `transdecoder_wrapper.py`**
I hit a number of issues using this wrapper script, which I think stem from `python` 2 vs 3 incompatibilities.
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
**Command format**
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
- Reassess the use of `TransDecoder` here. Right now I'm not using the translated coding sequences (`Trinity-GG.pep.fa`) in `MAKER`, rather I'm using the _Arabidopsis_ and _Beta_ proteomes from earlier.  

## 2. Genome annotation
I'll be following [Daren Card's MAKER annotation pipeline](https://gist.github.com/darencard/bb1001ac1532dd4225b030cf0cd61ce2) and the [MAKER Tutorial for WGS Assembly and Annotation](http://weatherby.genetics.utah.edu/MAKER/wiki/index.php/MAKER_Tutorial_for_WGS_Assembly_and_Annotation_Winter_School_2018#About_MAKER). Here are the software prerequisites with the versions he used with my notes on installation.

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

```bash
[isg4@farnam apps]$ curl -O http://www.repeatmasker.org/RepeatScout-1.0.5.tar.gz
[isg4@farnam apps]$ gunzip RepeatScout-1.0.5.tar.gz
[isg4@farnam apps]$ cd RepeatScout-1
[isg4@farnam RepeatScout-1]$ make
`Version: 1.0.5`
```

Now we're ready to build a repeat database using the _P. amilis_ genome.

```bash
[isg4@farnam RepeatModeler]$ BuildDatabase -name Portulaca_amilis -engine ncbi ../Data/portulaca_26Nov2018_oK3Ko.fasta
>>> Building database Portulaca_amilis:
>>> Adding ../Data/portulaca_26Nov2018_oK3Ko.fasta to database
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
We'll feed the masked output from custom library back into `repeatmasker` for the next round of masking instead of doing two separate masks on the same input scaffolds. For this run I'll use a Viridiplantae library assembled from plants on RepBase and output to directory `Pamilis_Viridiplantae_mask`. The repeat libraries for Viridiplantae come from grasses and _Arabidopsis thaliana_, so I don't expect too much to be added to our _ab initio_ library. Note that `-lib` has been substituted for `-species` to tell `RepeatMasker` to search RepBase for all Viridiplantae repeats instead of a custom library.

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

The final, combined, processed repeat library stats are below.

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

Finally, we can reformat the ouputs so that we can generate a [repeat landscape](http://repeatmasker.org/genomicDatasets/RMGenomicDatasets.html). I had some trouble directly using the accessory scripts included with `repeatmasker` (`calcDivergenceFromAlign.pl` and `createRepeatLandscape.pl`) so I'm using this [Parsing-RepeatMasker-Outputs](https://github.com/4ureliek/Parsing-RepeatMasker-Outputs), which can be cloned and then we can use the scripts inside it without any additional installation steps.

```bash
[isg4@farnam ~]$ cd $APPS
[isg4@farnam apps]$ git clone https://github.com/4ureliek/Parsing-RepeatMasker-Outputs.git
```
First we'll parse the `.align` file to generate relavent stats (using the `--parse` flag) and then build the files needed for plotting (using the `--land` flag). My first run through this with 120G of memory quit because it exceeded the memory limit. I'm going to put it on the `bigmem` node instead.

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

perl ~/project/apps/Parsing-RepeatMasker-Outputs/parseRM.pl -i portulaca_26Nov2018_oK3Ko.full_mask.align -g 403885173 --parse
perl ~/project/apps/Parsing-RepeatMasker-Outputs/parseRM.pl -i portulaca_26Nov2018_oK3Ko.full_mask.align --land 50,1 -v
```

###### To do
- Generate final repeat landscape plot

### 2.4 Genome annotation with `MAKER`
I tried installing `MAKER` multiple times using `conda` builds and from source. The developers do not suggest using the `conda` build because there have been many issues posted, but the creator of the build claims it works when installed using the `bioconda/label/cf201901` channel versions of `MAKER` and its dependencies. In the end, I ended up using an installation of `MAKER` from the Yale HPC team (thanks Jason), although it wasn't configured for MPI use. Furthermore, I repeatedly had trouble with `symbol lookup error`s when running `MAKER` that stemmed from different packages used by `MAKER` trying to use different `perl`s. I worked around this by doing `unset PERL5LIB` before I'd call `MAKER`.

`MAKER` can utilize a number of different programs for identifying different genomic features. We'll install some of these later, like `SNAP` and `Augustus` for _ab initio_ gene finding, but I'll install `tRNA-scan` now. There are others that you may want to use depending on the data available and the organisms you're annotating.

**Installing [`tRNA-scan`](http://lowelab.ucsc.edu/tRNAscan-SE/)**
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

#### 2.4.1 Initial MAKER analysis
We first need ot set up the `maker` control file. A template can be created with `maker -CTL`. This creates
- `maker_exe.ctl`: contains the path information for the underlying executables
- `maker_bopt.ctl`: contains filtering statistics for BLAST and Exonerate
- `maker_opt.ctl`: contains all other information for MAKER, including the location of the input genome file

Here are the sources of evidence we'll give to MAKER,
- `portulaca_26Nov2018_oK3Ko.fasta`: the scaffolds of the _P. amilis_ genome
- `Trinity-GG.fasta`: a _P. amilis_ transcriptome resulting from a reference-guided assembly in `Trinity`
- `AthaBeta.fa`: a concatenated `.fasta` file of the _Arabidopsis thaliana_ and _Beta vulgaris_ proteomes from Ya Yang's transcriptomic pipeline

and below is the final `maker_opt.ctl` file, which I renamed `maker_opts.R1.ctl`,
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

and the `maker_exe.ctl` file, which I renamed `maker_exe.ycrc.ctl`.

```bash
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
snap=/home/isg4/project/apps/SNAP/snap #location of snap executable
gmhmme3= #location of eukaryotic genemark executable
gmhmmp= #location of prokaryotic genemark executable
augustus=/ysm-gpfs/apps/software/Augustus/3.2.3-foss-2016b/bin/augustus #location of augustus executable
fgenesh= #location of fgenesh executable
tRNAscan-SE=/home/isg4/project/apps/tRNAscan-SE-2.0/tRNAscan-SE #location of trnascan executable
snoscan=/gpfs/ysm/project/isg4/conda_envs/genome/bin/snoscan #location of snoscan executable

#-----Other Algorithms
probuild= #location of probuild executable (required for genemark)
```

After testing `MAKER` in an interactive session, I ran `MAKER` as a batch file.
```bash
#!/bin/bash
#SBATCH --job-name=MAKER
#SBATCH --time=120:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --partition=general
#SBATCH --mem=60G
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=ian.gilman@yale.edu
#SBATCH --output=MAKER-%A-%a.out
#SBATCH --error=MAKER-%A-%a.err

/ysm-gpfs/project/jsi3/maker2/maker/bin/maker -base P_amilis_R1 maker_opts.R1.ctl maker_bopts.ctl maker_exe.ycrc.ctl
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

Now we need to combine all of the MAKER annotations together using the accessory scripts `gff3_merge` and `fasta_merge`. Lastly, we'll calculate the number of predicted gene models and the mean length of each.
```bash
[isg4@farnam P_amilis_R1.maker.output]$ gff3_merge -s -d P_amilis_R1_master_datastore_index.log > P_amilis_R1.all.maker.gff
[isg4@farnam P_amilis_R1.maker.output]$ fasta_merge -d P_amilis_R1_master_datastore_index.log
# This last one creates a .gff without the sequences
[isg4@farnam P_amilis_R1.maker.output]$ gff3_merge -n -s -d P_amilis_R1_master_datastore_index.log > P_amilis_R1.all.maker.noseq.gff
[isg4@farnam P_amilis_R1.maker.output]$ cat P_amilis_R1.all.maker.noseq.gff | awk '{ if ($3 == "gene") print $0 }' | awk '{ sum += ($5 - $4) } END { print NR, sum / NR }'
23893 3661.38
```

###### To do list
-

### 2.5 Training _ab initio_ gene predicters
As noted in the _Boa_ annotation walkthrough, the output of the initial MAKER run, which maps our empirical data to our scaffolds, is also an input for training gene prediction software like `snap` and `augustus`. The output from these predictors will then be used in subsequent MAKER analyses to refine gene models. For both trainings I'll work inside of the `MAKER` output directory, for me this is `P_amilis_R1.maker.output`.

#### 2.5.1 Installing and training SNAP
Before going forward I should note that I hit a roadblock for a few days trying to get SNAP to work. The initial weird behavior was the `genome.ann` and `genome.dna` files were missing the sequence data, and only contained metadata (headers, etc.). If you end up with a similar problem, take a look at a [possible bug with a possible solution]().

**Installing [SNAP](https://github.com/KorfLab/SNAP)** `Version: 2006-07-28`
```bash
[isg4@farnam P_amilis_R1.maker.output]$ cd ~/project/apps
[isg4@farnam apps]$ git clone https://github.com/KorfLab/SNAP.git
[isg4@farnam SNAP]$ cd SNAP
[isg4@farnam SNAP]$ make
[isg4@farnam SNAP]$ export ZOE=$PWD/Zoe
```

I'll train SNAP using only those annotations with Annotation Edit Distance (AED) less than 0.25 (`-x 0.25`) and who's length is 50+ amino acids (`-l 50`). As noted in [Yandell and Ence (2012)](https://www.google.com/url?sa=t&rct=j&q=&esrc=s&source=web&cd=3&ved=2ahUKEwjD1r7Rkq_hAhVxUN8KHZrcAecQFjACegQIBRAC&url=http%3A%2F%2Fwww.yandell-lab.org%2Fpublications%2Fpdf%2Feuk_genome_annotation_review.pdf&usg=AOvVaw1xt8A6PyLxBtBGCcghZxsR)
> An AED of 0 indicates that the annotation is in perfect agreement with its evidence, whereas an AED of 1 indicates a complete lack of evidence support for the annotation.

So we're being a bit more strict than the standard `maker2zff` settings (no minimum length and AED $$\leq$$ 0.50).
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

#### 2.5.2 Possible bug with a possible solution
If you're having the a problem where `genome.ann` and `genome.dna` files were missing the sequence data, this section may help resolve that issue. If not, continue to the [installing and training `Augustus`](). This problem can occur if your `gff` from MAKER doesn't contain any information about genes. I checked this by using a few `grep`s.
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

Because I wasn't sure if everything was internally valid (`Scaffold_27%3BHRSCAF%3D30` in the `##gff-version 3` portion, but `Scaffold_27;HRSCAF=30` in the `##FASTA` portion of `P_amilis_R1.all.maker.gff`), so I converted all of the headers to the latter format in `iPython`. I then used `gff3validator` from [`genometools`](https://github.com/genometools/genometools) to check if the resulting file was properly formatted.
```bash
[isg4@farnam P_amilis_R1.maker.output]$ conda install -c bioconda genometools-genometools
[isg4@farnam P_amilis_R1.maker.output]$ gt gff3validator P_amilis_R1.all.maker.fixed.gff
gt gff3validator: error: illegal uppercase attribute "HRSCAF" on line 2 in file "P_amilis_R1.all.maker.fixed.gff" (uppercase attributes are reserved)
```
Finally, after looking back at the `GFF3` format guide, I thought that the `;` in the sequence IDs may be screwing the delimitation of various fields.
>**Column 1: "seqid"**
The ID of the landmark used to establish the coordinate system for the current feature. IDs may contain any characters, but must escape any characters not in the set [a-zA-Z0-9.:^\*$@!+\_?-|]. In particular, IDs may not contain unescaped whitespace and must not begin with an unescaped ">".

I also checked the original `.fasta` headers from the genome scaffolds and they have they two _unique_ identifiers: `>Scaffold_865;HRSCAF=1003`, so I dropped the second (search: `;HRSCAF=[\d]+`, replace: nothing), which made all my sequence IDs look like `>Scaffold_865`--perfectly kosher IDs. So, finally, all of my `SNAP` commands appear to be in working order.

###### To do list
-

#### 2.5.3 Installing and training `Augustus`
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

**Command format:**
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
that indicate that a certain feature couldn't be extracted because $$\pm$$1000bp on either end extends past the end of the scaffold. We could have more cleverly selected fragments to avoid this, but this is just for training `Augustus`, and as long as we end up with 100s of features we should be fine. Now, as Daren Card notes, we have a `.fasta` but no associated gene model information, which is what `Augustus` needs to train:
>While we've only provided sequences from regions likely to contain genes, we've totally eliminated any existing annotation data about the starts/stops of gene elements. Augustus would normally use this as part of the training process. However, BUSCO will essentially do a reannotation of these regions using BLAST and built-in HMMs for a set of conserved genes (hundreds to thousands). This has the effect of recreating some version of our gene models for these conserved genes. We then leverage the internal training that BUSCO can perform (the `--long` argument) to optimize the HMM search model to train Augustus and produce a trained HMM for MAKER.

Using `run_BUSCO.py` here additionally tells us some information about the quality of our initial `MAKER` annotation. We know our original BUSCO metrics from running our raw scaffolds through [gVolante](https://github.com/isgilman/finalproject/wiki/Step-by-step-genome-annotation-for-Portulaca-amilis#02-gvolante-completeness-assessment-of-genometranscriptome-sequences). Now we can compare how many of those have moderately high quality evidence (AED $$\leq$$ 0.25, minimum 50 amino acids) associated with them and therefore would have been extracted to build our `Augustus` training set.

**Command format:**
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
You'll see a `-r` flag in there that tells `run_BUSCO.py` to pick up from a run that did not complete. The way I typically work through pipelines like this is to build up to a working final command in an interactive `bash` session on our cluster and then submit the working command as a batch file. Including `-r` here is convenient because it allows the progress that `run_BUSCO.py` had already made to be utilized.

BUSCO  | Initial `MAKER`| Input scaffolds
--|--|--
Complete BUSCOs | 1031 (71.6%) | 1291 (89.7%)
Complete and single-copy BUSCOs | 814 (56.5%) | 1228 (85.3%)
Complete and duplicated BUSCOs | 217 (15.1%) | 63 (4.4%)
Fragmented BUSCOs | 158 (11.0%) | 29 (2.0%)
Missing BUSCOs | 251 (17.4%) | 120 (8.33%)
Total BUSCO groups searched | 1440 | 1440

It isn't surprising that our BUSCO scores were lower this time around; as I mentioned above, we only passed a subset of relatively high quality features to `run_BUSCO.py`+`Augustus`. These numbers are a bit on the low side though, and we'd ideally see the complete BUSCOs up around 80%. We also found almost four-fold as many duplicated BUSCOs than in our scaffolds. This is most likely due to isoforms that were annotated in `MAKER` but not filtered out before running `run_BUSCO.py`.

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
I made sure to save my entire environment set up this time so that I can run `MAKER` in the future without having to figure out how I set it up originally; you can find copies of these in the [Appendix]()
```bash
[isg4@c18n12 Round2]$ module save MAKER
[isg4@c18n12 Round2]$ env > env_MAKER.txt
[isg4@c18n12 Round2]$ less env_MAKER.txt
[isg4@c18n12 Round2]$ conda list > conda_MAKER.txt
```

In his tutorial, Daren Card said that `MAKER` wasn't recognizing his `.gff` from the original run, so he instead lifted the EST, protein, and repeat alignments using the commands below. Then he substituted them in the appropriate places in the `MAKER` `opts` file. I hit the same problem, and my initial run of `MAKER` with _ab initio_ gene prediction found no proteins or ESTs, so I followed his lead.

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
protein_gff= #aligned protein homology evidence from an external GFF3 file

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

### 3.0 PEPC fishing trip
As a quick proof of concept, I'm going to try to pull out the PEPC gene models of _P. amilis_ after the first round of `MAKER` to see if there's anything interesting going on. I'm using the _ppc-1E1_ alignment from [Moore _et al._ (2018)](https://academic.oup.com/sysbio/article/67/3/367/4222382) available on [Data Dryad](https://datadryad.org/resource/doi:10.5061/dryad.7h3f6), which I copied from my local machine to a directory called `PEPC_fishing`. I'm going to use `HMMER` to identify _ppc-1E1_ homologs; see the [manual](http://eddylab.org/software/hmmer/Userguide.pdf), which has a nice tutorial, if you aren't familiar with `HMMER`.

```bash
[isg4@farnam1 P_amilis_genome]$ mkdir PEPC_fishing
[isg4@farnam1 P_amilis_genome]$ cd PEPC_fishing/
[isg4@farnam1 PEPC_fishing]$ module load HMMER
[isg4@farnam1 PEPC_fishing]$ hmmbuild --dna --cpu 20 ppc1E1.hmm Moore2018_ppc1E1.fasta
[isg4@farnam1 PEPC_fishing]$ nhmmer --cpu 20 -o ppc1E1.nhmmer.log -A ppc1E1.nhmmer.sto --tblout ppc1E1.nhmmer.tbl ppc1E1.hmm ../Data/portulaca_26Nov2018_oK3Ko.fixed.fasta
[isg4@farnam1 PEPC_fishing]$ esl-reformat fasta ppc1E1.nhmmer.sto > ppc1E1.nhmmer.fasta
```

The last line converts the output alignment from `HMMER`, which is in Stockholm format, to `.fasta`. Looking at the tabular output file we can see all of the fragments identified by `HMMER`. Of particular interest is the tabular output, for me: `ppc1E1.nhmmer.tbl`. I'll use this to extract

```bash
# target name        accession  query name           accession  hmmfrom hmm to  alifrom   ali to  envfrom   env to   sq len strand   E-value  score  bias  description of target
#------------------- ---------- -------------------- ---------- ------- -------  -------  -------  -------  -------  ------- ------ --------- ------ ----- ---------------------
Scaffold_4051        -          Moore2018_ppc1E1     -                1     924 25432831 25431908 25432831 25431897 45200182    -      2e-271  908.2   2.2  -
Scaffold_2366        -          Moore2018_ppc1E1     -                1     924 34168050 34168973 34168050 34168980 41005119    +    3.3e-254  851.2   6.4  -
Scaffold_2993        -          Moore2018_ppc1E1     -              442     925 30561859 30562342 30561843 30562352 42597560    +    3.6e-120  407.2  12.8  -
Scaffold_2993        -          Moore2018_ppc1E1     -                1     453 30561016 30561468 30561016 30561486 42597560    +    1.8e-113  385.0   4.5  -
Scaffold_1695        -          Moore2018_ppc1E1     -              123     570  7132021  7131574  7132026  7131554 44979772    -    2.3e-112  381.4   3.6  -
Scaffold_4051        -          Moore2018_ppc1E1     -              918    1311 25430578 25430185 25430598 25430165 45200182    -    1.3e-103  352.4   3.2  -
Scaffold_2993        -          Moore2018_ppc1E1     -              899    1310 30563020 30563427 30563000 30563448 42597560    +     6.6e-98  333.5   3.6  -
Scaffold_1695        -          Moore2018_ppc1E1     -              558     925  7131348  7130981  7131368  7130974 44979772    -     1.4e-97  332.4   4.9  -
Scaffold_1695        -          Moore2018_ppc1E1     -              917    1310  7130313  7129918  7130333  7129898 44979772    -     3.3e-91  311.3   2.8  -
Scaffold_2366        -          Moore2018_ppc1E1     -              919    1311 34169476 34169868 34169456 34169888 41005119    +     1.8e-89  305.5   3.4  -
Scaffold_4051        -          Moore2018_ppc1E1     -             1307    1575 25429733 25429455 25429755 25429455 45200182    -     2.1e-56  196.0   0.5  -
Scaffold_1695        -          Moore2018_ppc1E1     -              670    1432 28272928 28272163 28272950 28272137 44979772    -     5.4e-54  188.0   2.3  -
Scaffold_2366        -          Moore2018_ppc1E1     -             1305    1573 34169963 34170244 34169942 34170246 41005119    +     6.8e-52  181.1   0.7  -
Scaffold_1695        -          Moore2018_ppc1E1     -             1282    1574  7128984  7128689  7129006  7128688 44979772    -     5.2e-50  174.9   4.1  -
Scaffold_2993        -          Moore2018_ppc1E1     -             1287    1574 30565253 30565523 30565233 30565524 42597560    +     4.7e-47  165.0   3.1  -
Scaffold_1695        -          Moore2018_ppc1E1     -              474     681 28274334 28274127 28274356 28274112 44979772    -     1.3e-32  117.2   3.9  -
Scaffold_1695        -          Moore2018_ppc1E1     -               51     201 28275858 28275708 28275878 28275690 44979772    -     5.4e-13   52.2   4.1  -
Scaffold_1695        -          Moore2018_ppc1E1     -              364     482 28274719 28274589 28274740 28274585 44979772    -        0.15   14.3   3.8  -
Scaffold_2366        -          Moore2018_ppc1E1     -             1103    1244  4965024  4965152  4964998  4965179 41005119    +        0.34   13.1   1.8  -
Scaffold_1695        -          Moore2018_ppc1E1     -              217     302 28275610 28275525 28275630 28275505 44979772    -        0.46   12.7   2.1  -
Scaffold_2225        -          Moore2018_ppc1E1     -              312     406 37757920 37758033 37757900 37758054 45464428    +         1.6   11.0   0.0  -
Scaffold_2366        -          Moore2018_ppc1E1     -             1105    1244  4919761  4919887  4919739  4919914 41005119    +         2.5   10.3   2.3  -
```

This shows the scaffold the fragment was identified on, where the alignment start

Another way of pulling out the _ppc-1E1_ homologs are to check the `.gff` from `MAKER` for regions annotated with _Arabidopsis thaliana_ _ppc1_. I searched for phosphoenolpyruvate carboxylase on [EnsemblPlants](http://plants.ensembl.org/Arabidopsis_thaliana/Gene/Summary?db=core;g=AT1G53310;r=1:19883935-19888413) and found the protein annotation `AT1G53310`.


On local machine

```bash
pip3 install pyGenomeTracks
```

## 4 Genome annotation with Funannotate
### 4.0 Installation

Zack has had some success with [Funnannotate](https://funannotate.readthedocs.io/en/latest/index.html), and it seems like it could be a more user-friendly annotation pipeline than `MAKER`. I'm going to try setting it up and annotating our genome. I'll be able to compare annotations between it and `MAKER` to see if there are any quantitative differences in terms of annotation quality as well as gauge the ease of use. I'll be following the [installing procedures](https://github.com/dunnlab/genome_annotation/blob/master/funannotate_install.txt) outlined by Zack and Ben (note that these instructions may be private, sorry).

**Update:** I was having some weird issues trying to install `threads`, below, and [here](https://superuser.com/questions/1431425/cpanm-no-c-compiler-found-to-build-module) for more information.

```bash
(funannotate) [isg4@c20n07 ~]$ cpanm threads threads::shared
```

So, thankfully, Ben Evans was able to get a working installation of `funannotate`, called `super_funannotate` on my cluster account. Unfortunately, this means I can't go over the details of _how_ he got it working. In the future we'll hopefully have a `conda` environment that is easily accessible. For now, I'll go ahead with `conda activate super_funannotate`.

### 4.1 Downloading the data (again)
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

### 4.2 Reducing low quality and redundant information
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

#### 4.2.1 Method 1: Using `funannotate`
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

#### 4.2.2 Method 2: Using `referee`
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

#### 4.2.3 Method 3: Using `purge_haplotigs`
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

### 4.3 Quality and completeness assessment
* QUAST and BUSCO

### 4.4 Repeat analysis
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

#### 4.4.1 Repeat modeling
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

#### 4.4.2 Repeat masking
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

#### 4.4.2 Repeat processing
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

### 4.5 Extracting high quality gene models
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

#### 4.5.1 Gene structure annotation and analysis with PASA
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

### 4.7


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

##### To do list
- Gather references and format them appropriately
### A2: `conda` environment details
```bash
# packages in environment at /gpfs/ysm/project/isg4/conda_envs/genome:
#
# Name                    Version                   Build  Channel
backcall                  0.1.0                    py37_0
blast                     2.5.0                hc0b0e79_3    bioconda
boost                     1.57.0                        4
bzip2                     1.0.6                h14c3975_5
ca-certificates           2019.1.23                     0
certifi                   2019.3.9                 py37_0
decorator                 4.4.0                    py37_1
expat                     2.2.5             hf484d3e_1002    conda-forge
fontconfig                2.13.1            he4413a7_1000    conda-forge
freetype                  2.10.0               he983fc9_0    conda-forge
genometools-genometools   1.5.10               h470a237_1    bioconda
gettext                   0.19.8.1             hd7bead4_3
giflib                    5.1.7                h516909a_1    conda-forge
icu                       58.2                 h9c2bf20_1
infernal                  1.1.2                h14c3975_2    bioconda
ipython                   7.4.0            py37h39e3cac_0
ipython_genutils          0.2.0                    py37_0
jedi                      0.13.3                   py37_0
jpeg                      9c                h14c3975_1001    conda-forge
libedit                   3.1.20181209         hc058e9b_0
libffi                    3.2.1                hd88cf55_4
libgcc-ng                 8.2.0                hdf63c60_1
libgd                     2.2.5             h0d07dcb_1005    conda-forge
libiconv                  1.15              h516909a_1005    conda-forge
libpng                    1.6.36            h84994c4_1000    conda-forge
libstdcxx-ng              8.2.0                hdf63c60_1
libtiff                   4.0.10            h648cc4a_1001    conda-forge
libuuid                   2.32.1            h14c3975_1000    conda-forge
libwebp                   1.0.2                h99fbfcb_2    conda-forge
libxml2                   2.9.8             h143f9aa_1005    conda-forge
ncurses                   6.1                  he6710b0_1
openssl                   1.1.1b               h7b6447c_1
parso                     0.3.4                    py37_0
perl                      5.26.2               h470a237_0    conda-forge
pexpect                   4.6.0                    py37_0
pickleshare               0.7.5                    py37_0
pip                       19.0.3                   py37_0
prompt_toolkit            2.0.9                    py37_0
ptyprocess                0.6.0                    py37_0
pygments                  2.3.1                    py37_0
python                    3.7.3                h0371630_0
readline                  7.0                  h7b6447c_5
rmblast                   2.2.28               h21aa3a5_4    bioconda
setuptools                40.8.0                   py37_0
six                       1.12.0                   py37_0
snoscan                   0.9b            pl526ha92aebf_2    bioconda
sqlite                    3.27.2               h7b6447c_0
tk                        8.6.8                hbc83047_0
traitlets                 4.3.2                    py37_0
wcwidth                   0.1.7                    py37_0
wheel                     0.33.1                   py37_0
xz                        5.2.4                h14c3975_4
zlib                      1.2.11               h7b6447c_3
```
