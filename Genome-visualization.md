## Goals
- Find good genome browser
  - [mygenomebrowser](https://bbric-pipelines.toulouse.inra.fr/myGenomeBrowser?)
  - [IGV](http://software.broadinstitute.org/software/igv/home)
  - [GIVE](https://zhong-lab-ucsd.github.io/GIVE_homepage/)
- Make useful plots
  - [circlize](https://jokergoo.github.io/circlize_book/book/) for plot density of
    - Repeats (Did we sequence telomeres?)
    - Genes
    - RNAseq reads throughout an experiment
- Create synteny maps with [MCScanX](http://chibba.pgml.uga.edu/mcscan2/)
  - Across paralogs in a genome
  - Compare synteny between multiple genomes

## Making Circos plots
After trying to get Circos working a few times, I've decided to go with the R package `circlize`, which Zack gave me some code for. To start messing with it I'll install the R kernel for Jupyter Notebooks. Most, if not all of this work will be done on my local machine.

```bash
➜  ~ $ conda create -n R_env r-essentials r-base
➜  ~ $ conda activate R_env
➜  ~ $ R
```
```R
> install.packages('IRkernel')
> IRkernel::installspec(user = FALSE)
```

```R
# In CLI R
> install.packages(c('repr', 'IRdisplay', 'evaluate', 'crayon', 'pbdZMQ', 'devtools', 'uuid', 'digest'))
> IRkernel::installspec(user = FALSE)
```

## browser
gsnap to map transcripts
samtools view -bs 1234 0.01
