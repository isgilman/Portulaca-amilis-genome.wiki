## 1. Selecting an annotation
After producing multiple [annotations with funannotate](https://github.com/isgilman/finalproject/wiki/Genome-annotation-with-FUNannotate), we'll have to move forward using just one set of annotations. The final number of gene models and BUSCO results show that the different annotations produced similar results, which makes selecting one in particular difficult, but also mean that there are only minor difference between them. I'll use the `funannotate compare` feature to do deeper and more expansive comparisons of a few of the annotations.

```bash
(/gpfs/ysm/project/isg4/conda_envs/super_funannotate) [isg4@c13n10 Pamilis_FUNannotate]$ mkdir COMPARE
(/gpfs/ysm/project/isg4/conda_envs/super_funannotate) [isg4@c13n10 Pamilis_FUNannotate]$ cd COMPARE/
```

Had an issue where I was missing a dependency, and I installed it with `conda`.

```bash
(/gpfs/ysm/project/isg4/conda_envs/super_funannotate) [isg4@c13n10 COMPARE]$ funannotate compare -i ../TRAIN/GeneMarkES/annotate_results/ ../TRAIN/GeneMarkES_updated_weights_repeats2evm/ --cpus 20 --run_dnds full --ml_method iqtree
-------------------------------------------------------
[11:14 AM]: OS: linux2, 20 cores, ~ 131 GB RAM. Python: 2.7.15
[11:14 AM]: Running funannotate v1.6.0-dfd805f
[11:14 AM]: Missing Dependencies: proteinortho5.pl.  Please install missing dependencies and re-run script
```

I downloaded **version 5** from [here](http://www.bioinf.uni-leipzig.de/Software/proteinortho/) (note that version 6 can be installed with `conda` but this will disrupt the funannotation install and dependencies).

```bash
# On my local machine
➜  ~ $ rsync -av ~/Downloads/proteinortho_v5.16b.tar isg4@farnam.hpc.yale.edu:/gpfs/ysm/project/isg4/conda_envs/super_funannotate/funannotate/util
# back on HPC
(/gpfs/ysm/project/isg4/conda_envs/super_funannotate) [isg4@c13n10 util]$ tar xvf proteinortho_v5.16b.tar
(/gpfs/ysm/project/isg4/conda_envs/super_funannotate) [isg4@c13n10 util]$ cd proteinortho_v5.16b
(/gpfs/ysm/project/isg4/conda_envs/super_funannotate) [isg4@c13n10 proteinortho_v5.16b]$ make
(/gpfs/ysm/project/isg4/conda_envs/super_funannotate) [isg4@c13n10 proteinortho_v5.16b]$ export PATH=$PATH:$PWD
```
(/gpfs/ysm/project/isg4/conda_envs/super_funannotate) [isg4@c13n10 COMPARE]$ funannotate compare -i ../TRAIN/GeneMarkES/annotate_results/ ../TRAIN/GeneMarkES_updated_weights_repeats2evm/ --cpus 20 --run_dnds full --ml_method iqtree -o foo

## 2. Comparing to the pineapple (_Ananas comosus_)
Download data from [Phytozome](https://phytozome.jgi.doe.gov/pz/portal.html#) for _A. comosus_ v3. Because JGI hosts the data, which is publicly available after you've created an account, I won't host the data on GitHub. I do have a modified, MarkDown version of the README that describes the files, naming conventions, etc. that can be found [here](https://github.com/isgilman/finalproject/blob/master/Data/Ananas_comosus_v3/Acomosus_321_v3.readme.md).

```bash
# On my local machine
➜  ~ $ rsync -av ~/Downloads/Acomosus isg4@farnam.hpc.yale.edu:/home/isg4/scratch60/Pamilis_FUNannotate/data/Acomosus
# back on HPC
(/gpfs/ysm/project/isg4/conda_envs/super_funannotate) [isg4@farnam1 ~]$ cd scratch60/Pamilis_FUNannotate/data/Acomosus/v3/
(/gpfs/ysm/project/isg4/conda_envs/super_funannotate) [isg4@farnam1 v3]$ gunzip annotation/*.gz
(/gpfs/ysm/project/isg4/conda_envs/super_funannotate) [isg4@farnam1 v3]$ gunzip assembly/*gz
```

## 3. PEPC
- Build gene tree
  - Protein sequences
  - Could try entire intron + exon region
- Look for differences in domain structure
  - Pfam gets domain scan
  - Pannzer
-
