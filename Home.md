In this Wiki I'll walk through the entire genome annotation process for _Portulaca amilis_ using `MAKER2` and `FUNannotate`. I'll be using large portions of previous walk-throughs (e.g. [Ya Yang's transcriptome assembly pipeline](https://bitbucket.org/yanglab/phylogenomic_dataset_construction/), [Daren Card's MAKER annotation pipeline](https://gist.github.com/darencard/bb1001ac1532dd4225b030cf0cd61ce2)) and assume anyone reading/using this has a fair amount of comfort with the command line because there will inevitably be slight differences in commands and directory hierarchies across users and platforms. Although vignettes on genome annotation exists already, most only show the short, successful path taken. I hope that this Wiki in particular helps clarify common issues faced by users who are new to these software, file formats, etc.

Many of the genomics tools used for genome annotation are pipelines or wrappers that leverage other software, often requiring specific versions or builds, making these packages finicky at best and unusable at worst. To alleviate some of headaches associated with integrating all of these pieces of software I'm going to great a new `conda` environment called `genome` to manage packages; so when things inevitably break, the problems will be contained, traceable, and  more easily rebuilt or removed. See [Appendix](https://github.com/isgilman/finalproject/wiki/Step-by-step-genome-annotation-for-Portulaca-amilis#supplementary-information) for a full `conda` environment description. In addition to using `conda` to manage my environment, I'll take advantage of some software already installed on Yale HPC's [Farnam Cluster](https://docs.ycrc.yale.edu/clusters-at-yale/clusters/farnam/). I've found that using these installations addresses issues where multiple pieces of software wrapped in a single package attempt to use different, incompatible versions of the same dependencies or look for dependencies in incorrect directories. All other software is installed in a directory called `apps`. As always, _actually reading_ any `README` and/or `INSTALL` files goes a long, long way.

## Questions
### What's up with PEPC?
- How did PEPC move around the genome?
  - Found four copies: two are on scaffold 4 and separated by ~21Mbp, and the other two are on scaffolds 5 and 8.
  - What is their history?
  - Do we see evidence of transposons flanking any of them?
- What do upstream, downstream, and intron regions look like around the various copies?
  - Is synteny preserved?
- Duplications of PEPC aren't necessary for CCMs, as no duplicates have been found in Agaves
  - The ideas/questions haven't crystalized yet, but what if there some sort of duplication-degeneration thing going on in CAM? Duplicates might arise and one of them is retained for C3 (maybe having more gene product here is even beneficial in some way) while the other accumulates mutations, which might make it useful in CAM. For facultative species there may be pressure to retain both copies, while in full CAM species there wouldn't be any resistance to losing the C3 copy. Most of our data on "which copies which species have" come from transcriptomes, not from genomes--so there's a real change that we could miss old, non-functional copies that are essentially dormant in the genome.



# To do
- Update `Home.md`
