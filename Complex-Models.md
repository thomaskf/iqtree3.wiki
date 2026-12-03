---
layout: userdoc
title: "Complex Models"
author: _AUTHOR_
date: _DATE_
docid: 11
icon: book
doctype: manual
tags:
- manual
description: Complex models such as partition and mixture models.
sections:
- name: Partition models
  url: partition-models
- name: Mixture models
  url: mixture-models
- name: Site-specific frequency models
  url: site-specific-frequency-models
- name: Heterotachy models
  url: heterotachy-models
- name: Multitree models
  url: multitree-models
---

Complex models
==============

Complex models such as partition and mixture models.

<!--more-->

This document gives detailed descriptions of complex maximum-likelihood models available in IQ-TREE. It is assumed that you know the [basic substitution models](Substitution-Models) already.


Partition models
----------------
<div class="hline"></div>


Partition models are intended for phylogenomic (e.g., multi-gene) alignments, which allow each partition to have its own substitution models and evolutionary rates. IQ-TREE supports three types of partition models:

1. *Edge-equal* partition model with equal branch lengths: All partitions share the same set of branch lengths.
2. *Edge-proportional* partition model with proportional branch lengths: Like above but each partition has its own partition specific rate, that rescales all its branch lengths. This model accomodates different evolutionary rates between partitions (e.g. between 1st, 2nd, and 3rd codon positions).
3. *Edge-unlinked* partition model: Each partition has its own set of branch lengths. This is the most parameter-rich partition model, that accounts for e.g., *heterotachy* ([Lopez et al., 2002]).

>**TIP**: The edge-equal partition model is typically unrealistic as it does not account for different evolutionary speeds between partitions, whereas the edge-unlinked partition model can be overfitting if there are many short partitions. Therefore, the edge-proportional partition model is recommended for a typical analysis. 
{: .tip}

### Partition file format

To apply partition models users must first prepare a partition file in RAxML-style or NEXUS format. The RAxML-style is defined by the RAxML software and may look like:

    DNA, part1 = 1-100
    DNA, part2 = 101-384

This means two DNA partitions of an alignment, where one groups aligment sites `1-100` into `part1` and `101-384` into `part2`.

The NEXUS format is more complex but more powerful. For example, the above partition scheme may look like:

    #nexus
    begin sets;
        charset part1 = 1-100;
        charset part2 = 101-384;
        charpartition mine = HKY+G:part1, GTR+I+G:part2;
    end;

The first line contains the keyword `#nexus` to indicate a NEXUS file. It has a `sets` block, which contains two character sets (`charset` command) named `part1` and `part2`. Furthermore, with the `charpartition` command we set the model `HKY+G` for `part1` and `GTR+I+G` for `part2`. This is not possible with the RAxML-style format (i.e., one cannot specify `+G` rate model for one partition and `+I+G` rate model for the other partition). 

> **TIP**: IQ-TREE fully supports mixed rate heterogeneity types types between partitions (see above example).
{: .tip}

One can also specify non-consecutive sites of a partition, e.g. under RAxML-style format:

    DNA, part1 = 1-100, 250-384
    DNA, part2 = 101-249\3, 102-249\3
    DNA, part3 = 103-249\3

or under NEXUS format:

    #nexus
    begin sets;
        charset part1 = 1-100 250-384;
        charset part2 = 101-249\3 102-249\3;
        charset part3 = 103-249\3;
    end;

This means, `part2` contains sites 101, 102, 104, 105, 107, ..., 246, 248, 249; whereas `part3` contains sites 103, 106, ..., 247. This is useful to specify partitions corresponding to 1st, 2nd and 3rd codon positions.

Moreover, the NEXUS file allows each partition to come from a separate alignment file (not possible under RAxML-style format) with e.g.:

    #nexus
    begin sets;
        charset part1 = aln1.phy: 1-100\3 201-300;
        charset part2 = aln1.phy: 101-200;
        charset part3 = aln2.phy: *;
        charpartition mine = HKY:part1, GTR+G:part2, WAG+I+G:part3;
    end;

Here, `part1` and `part2` correspond to sub-alignments of `aln1.phy` file and `part3` is the entire alignment file `aln2.phy`. Note that `aln2.phy` is a protein alignment in this example. 

> **TIP**: IQ-TREE fully supports mixed data types between partitions.
{: .tip}

If you want to specify codon model for a partition, use the `CODON` keyword (otherwise, the partition may be detected as DNA):

    #nexus
    begin sets;
        charset part1 = aln1.phy:CODON, 1-300;
        charset part2 = aln1.phy: 301-400;
        charset part3 = aln2.phy: *;
        charpartition mine = GY:part1, GTR+G:part2, WAG+I+G:part3;
    end;

Note that this assumes `part1` has standard genetic code. If not, append `CODON` with [the right genetic code ID](Substitution-Models#codon-models).


### Partitioned analysis

Having prepared a partition file, one is ready to start a partitioned analysis with `-q` (edge-equal), `-spp` (edge-proportional) or `-sp` (edge-unlinked) option. See [this tutorial](Advanced-Tutorial#partitioned-analysis-for-multi-gene-alignments) for more details.

Mixture models
--------------
<div class="hline"></div>

### What is the difference between partition and mixture models?

Mixture models,  like partition models, allow more than one substitution model along the sequences. However, while a partition model assigns each alignment site a given specific model, mixture models do not need this information. A mixture model will compute for each site its probability (or weight) of belonging to each of the mixture classes (also called categories or components). Since the site-to-class assignment is unknown, the site likelihood under mixture models is the weighted sum of site likelihoods per mixture class.

For example, the [discrete Gamma rate heterogeneity](Substitution-Models#rate-heterogeneity-across-sites) is a simple mixture model type. It has several rate categories with equal weight. IQ-TREE also supports a number of [predefined protein mixture models](Substitution-Models#protein-mixture-models) such as the profile mixture models `C10` to `C60` (The ML variants of Bayesian `CAT` models).

Here, we discuss several possibilities to define new mixture models in IQ-TREE.

### Defining mixture models

To start with, the following command:

    iqtree -s example.phy -m "MIX{JC,HKY}"

specifies a mixture model (via the `MIX` keyword in the model string) with two components. The components (1) `JC` model, and (2) `HKY` model, are given in curly brackets and separated with a comma.  IQ-TREE will then estimate the parameters of both mixture components as well as their weights: the proportion of sites belonging to each component. 

>**NOTE**: Do not forget the double-quotes around model string! They prevent interpretation of the curly brackets by the command line shell, i.e., `MIX{JC,HKY}` would otherwise be interpreted as `MIXJC MIXHKY`.

Mixture models can be combined with rate heterogeneity, e.g.:

    iqtree -s example.phy -m "MIX{JC,HKY}+G4"

Here, we specify two mixture components and four Gamma rate categories. Effectively, this means that there are eight mixture components. Each site has a probability belonging to either `JC` or `HKY` and to one of the four rate categories.

### MixtureFinder

MixtureFinder is an approach to select the optimum number of classes and the substitution model in each class for a mixture model of Q matrices. Starting with version 2.3.1, MixtureFinder is available in IQ-TREE. To run MixtureFinder:

	iqtree -s example.phy -m MIX+MF
	
Here, we estimate the optimal Q mixture model. To select mixture model and then do the tree search:

	iqtree -s example.phy -m MIX+MFP
	
BIC is the default criterion to assess the number of classes in the Q mixture model. AIC, AICc or likelihood ratio test (LRT) are also available to assess the number of classes.

To use AIC:

	iqtree -s example.phy -m MIX+MF -merit AIC
	
To use likelihood ratio test with p-value = 0.05 to assess the number of classes:

	iqtree -s example.phy -m MIX+MF -lrt 0.05 
	
(Note that: `-merit` also decides the creterion for selecting subtitution model type in each classes. If using LRT for assessing the number of classes, the default creterion for selecting subtitution model type is BIC.)

Options for ModelFinder also work for MixtureFinder, e.g.:

	iqtree -s example.phy -m MIX+MF -mset HKY,GTR -mrate E,I,G,I+G
	
The `-mset HKY,GTR` means we select subtitution model type among only `HKY` and `GTR` substitution models in each iteration of adding one more class. The `-mrate E,I,G,I+G` means we select the rate heterogeneity across sites models among `+E`, `+I`, `G` and `+I+G` models.

Other options for MixtureFinder:

| Model option   | Description                                                                                                                          |
| -------------- | ------------------------------------------------------------------------------------------------------------------------------------ |
| `-qmax`        | Maximum number of Q-mixture classes (default: 10). Specify a number after the option (e.g., `-qmax 5`).                              |
| `-mrate-twice` | Whether estimate the rate heterogeneity across sites models again after select the best Q-mixture model. 1: yes, 0: no. (default: 0) |

If you use MixtureFinder in a publication please cite:

> __H. Ren, T.K.F. Wong, B.Q. Minh, R. Lanfear__ (2025) MixtureFinder: Estimating DNA mixture models for phylogenetic analyses. _Mol. Biol. Evol_. <https://doi.org/10.1093/molbev/msae264>



### Profile mixture models

Sometimes one only wants to model the changes in nucleotide or amino-acid frequencies along the sequences while keeping the substitution rate matrix the same. This can be specified in IQ-TREE via `FMIX{...}` model syntax. For convenience the mixture components can be defined in a NEXUS file like this (example corresponds to [the CF4 model](Substitution-Models#protein-mixture-models) of ([Wang et al., 2008])): 

    #nexus
    begin models;
        frequency Fclass1 = 0.02549352 0.01296012 0.005545202 0.006005566 0.01002193 0.01112289 0.008811948 0.001796161 0.004312188 0.2108274 0.2730413 0.01335451 0.07862202 0.03859909 0.005058205 0.008209453 0.03210019 0.002668138 0.01379098 0.2376598;
        frequency Fclass2 = 0.09596966 0.008786096 0.02805857 0.01880183 0.005026264 0.006454635 0.01582725 0.7215719 0.003379354 0.002257725 0.003013483 0.01343441 0.001511657 0.002107865 0.006751404 0.04798539 0.01141559 0.000523736 0.002188483 0.004934972;
        frequency Fclass3 = 0.01726065 0.005467988 0.01092937 0.3627871 0.001046402 0.01984758 0.5149206 0.004145081 0.002563289 0.002955213 0.005286931 0.01558693 0.002693098 0.002075771 0.003006167 0.01263069 0.01082144 0.000253451 0.001144787 0.004573568;
        frequency Fclass4 = 0.1263139 0.09564027 0.07050061 0.03316681 0.02095119 0.05473468 0.02790523 0.009007538 0.03441334 0.005855319 0.008061884 0.1078084 0.009019514 0.05018693 0.07948 0.09447839 0.09258897 0.01390669 0.05367769 0.01230413;

        frequency CF4model = FMIX{empirical,Fclass1,Fclass2,Fclass3,Fclass4};
    end;

>**NOTE**: The amino-acid order in this file is: A   R   N   D   C   Q   E   G   H   I   L   K   M   F   P   S   T   W   Y   V.

Here, the NEXUS file contains a `models` block to define new models. More explicitly, we define four AA profiles `Fclass1` to `Fclass4`, each containing 20 AA frequencies. Then, the frequency mixture is defined with

    FMIX{empirical,Fclass1,Fclass2,Fclass3,Fclass4}

This means, we have five components: the first corresponds to empirical AA frequencies to be inferred from the  data and the remaining four components are specified in this NEXUS file. Please save this to a file, say, `mymodels.nex`. One can now start the analysis with:

    iqtree -s some_protein.aln -mdef mymodels.nex -m JTT+CF4model+G

The `-mdef` option specifies the NEXUS file containing user-defined models (see below). Here, the `JTT` matrix is applied for all alignment sites and one varies the AA profiles along the alignment. One can use the NEXUS syntax to define all other profile mixture models such as `C10` to `C60`.

### NEXUS model file

In fact, IQ-TREE uses this NEXUS model file internally to define all [protein mixture models](Substitution-Models#protein-mixture-models). In addition to defining state frequencies, one can specify the entire model with rate matrix and state frequencies together. For example, the LG4M model ([Le et al., 2012]) can be defined by:

    #nexus
    begin models;
        model LG4M1 =
            0.269343
            0.254612 0.150988
            0.236821 0.031863 0.659648
            ....;
        ....
        model LG4M4 = ....;
        
        model LG4M = MIX{LG4M1,LG4M2,LG4M3,LG4M4}*G4;
    end;

Here, we first define the four matrices `LG4M1`, `LG4M2`, `LG4M3` and `LG4M4` in PAML format (see [protein models](Substitution-Models#protein-models)). Then `LG4M` is defined as mixture model with these four components *fused* with Gamma rate heterogeneity (via `*G4` syntax instead of `+G4`). This means that, in total, we have 4 mixture components instead of 16. The first component `LG4M1` is rescaled by the rate of the lowest Gamma rate category. The fourth component `LG4M4` corresponds to the highest rate.

Note that both `frequency` and `model` commands can be embedded into a single model file.


Site-specific frequency models
------------------------------
<div class="hline"></div>

Starting with version 1.5.0, IQ-TREE provides a new posterior mean site frequency (PMSF) model as a rapid approximation to the time and memory consuming profile mixture models `C10` to `C60` ([Le et al., 2008a]; a variant of PhyloBayes' `CAT` model). The PMSF are the amino-acid profiles for each alignment site computed from an input mixture model and a guide tree. The PMSF model is much faster and requires much less RAM than `C10` to `C60` (see table below), regardless of the number of mixture classes. Our extensive simulations and empirical phylogenomic data analyses demonstrate that the PMSF models can effectively ameliorate long branch attraction artefacts.

If you use this model in a publication please cite:

> __H.C. Wang, B.Q. Minh, S. Susko and A.J. Roger__ (2018) Modeling site heterogeneity with posterior mean site frequency profiles accelerates accurate phylogenomic estimation. _Syst. Biol._, 67:216-235. <https://doi.org/10.1093/sysbio/syx068>

Here is an example of computation time and RAM usage for an Obazoa data set (68 sequences, 43615 amino-acid sites) from [Brown et al. (2013)] using 16 CPU cores: 


| Models    | CPU time      | Wall-clock time |	RAM usage |
|-----------|--------------:|----------------:|----------:|
| `LG+F+G`     |   43h:38m:23s |   3h:37m:23s    |   1.8 GB  |
| `LG+C20+F+G` |  584h:25m:29s	|  46h:39m:06s    |	 38.8 GB  |
| `LG+C60+F+G` | 1502h:25m:31s | 125h:15m:29s    | 112.8 GB  |
| `LG+PMSF+G`  |   73h:30m:37s |    5h:7m:27s    |	  2.2 GB  |


### Example usages

To use the PMSF model you have to provide a *guide tree*, which, for example, can be obtained by a quicker analysis under the simpler `LG+F+G` model. The guide tree can then be specified via `-ft` option, for example:

    iqtree -s <alignment> -m LG+C20+F+G -ft <guide_tree>

Here, IQ-TREE will perform two phases. In the first phase, IQ-TREE estimates mixture model parameters given the guide tree and then infers the site-specific frequency profile (printed to `.sitefreq` file). In the second phase, IQ-TREE will conduct typical analysis using the inferred frequency model instead of the mixture model to save RAM and running time. Note that without `-ft` option, IQ-TREE will conduct the analysis under the specified mixture model.

The PMSF model allows one, for the first time, to conduct nonparametric bootstrap under such complex models, for example (with 100 bootstrap replicates):

    iqtree -s <alignment> -m LG+C20+F+G -ft <guide_tree> -b 100


Please note that the first phase still consumes as much RAM as the mixture model. To overcome this, you can perform the first phase in a high-memory server and the second phase in a normal PC as follows:

    iqtree -s <alignment> -m LG+C20+F+G -ft <guide_tree> -n 0

This will stop the analysis after the first phase and also write a `.sitefreq` file. You can now copy this `.sitefreq` file to another low-memory machine and run with the same alignment:

    iqtree -s <alignment> -m LG+C20+F+G -fs <file.sitefreq> -b 100

This will omit the first phase and thus need much less RAM. 

Finally, note that for long (phylogenomic) alignments you can utilize the multicore IQ-TREE version to further save the computing times with, say, 24 cores by:

    # For IQ-TREE version <= 1.5.X
    iqtree-omp -nt 24 -s <alignment> -m LG+C20+F+G -fs <file.sitefreq>

    # For IQ-TREE version >= 1.6.0
    iqtree -nt 24 -s <alignment> -m LG+C20+F+G -fs <file.sitefreq>

See also [the list of relevant command line options](Command-Reference#site-specific-frequency-model-options). 


Heterotachy models
------------------
<div class="hline"></div>

Sequence data that have evolved under *heterotachy*, i.e., rate variation across sites and lineages ([Lopez, Casane, and Philippe, 2002](http://mbe.oxfordjournals.org/content/19/1/1.full)), are known to mislead phylogenetic inference ([Kolaczkowski and Thornton, 2004](https://doi.org/10.1038/nature02917)). To address this issue we introduce the General Heterogeneous evolution On a Single Topology (GHOST) model. More specifically, GHOST is an *edge-unlinked mixture model* consisting of several site classes, each having a separate set of model parameters and edge lengths on the same tree topology. Thus, GHOST naturally accounts for heterotachous evolution. In contrast to an [edge-unlinked partition model](#partition-models), the GHOST model does not require the *a priori* data partitioning, a possible source of model misspecification. 

Extensive simulations show that the GHOST model can accurately recover the tree topology, branch lengths, substitution rate and base frequency parameters from heterotachously-evolved sequences. Moreover, we compare the GHOST model to the partition model and show that, owing to the minimization of model constraints, the GHOST model is able to offer unique biological insights when applied to empirical data.


If you use this model in a publication please cite:

> __S.M. Crotty, B.Q. Minh, N.G. Bean, B.R. Holland, J. Tuke, L.S. Jermiin and A. von Haeseler__ (2019) GHOST: Recovering historical signal from heterotachously-evolved sequence alignments. *Syst. Biol.*, in press. <https://doi.org/10.1093/sysbio/syz051>



### Quick usages

Make sure that you have IQ-TREE version 1.6.0 or later. The GHOST model with `k` mixture classes is executed by adding `+Hk` to the model option (`-m`). For example if one wants to fit a GHOST model with 4 classes in conjunction with the `GTR` model of DNA evolution to sequences contained in `data.fst`, one would use the following command:

    iqtree -s data.fst -m GTR+H4

By default the above command will link GTR parameters across all classes. If you want to unlink GTR parameters, so that IQ-TREE estimates them separately for each class, replace `+H4` by `*H4`: 

    iqtree -s data.fst -m GTR*H4

Note that this infers one set of empirical base frequencies and apply those to all classes. If one wishes to infer separate base frequencies for each class then the `+FO` option is required:

    iqtree -s data.fst -m GTR+FO*H4

The `-wspm` option will generate a `.siteprob` output file. This contains the probability of each site belonging to each class:

    iqtree -s data.fst -m GTR+FO*H4 -wspm

    
Multitree models
------------------
<div class="hline"></div>

Hundreds or thousands of loci are now routinely used in modern phylogenomic studies. Concatenation approaches to tree inference assume that there is a single topology for the entire dataset, but different loci may have different evolutionary histories due to incomplete lineage sorting, introgression, and/or horizontal gene transfer; even single loci may not be treelike due to recombination. To overcome this shortcoming, we introduce the mixture across sites and trees (MAST) model, which uses a mixture of bifurcating trees to represent multiple histories in a single concatenated alignment. The MAST model allows each tree to have its own topology, branch lengths, substitution model, nucleotide or amino acid frequencies, and model of rate heterogeneity across sites.

We applied the MAST model to multiple primate datasets and found that it can recover the signal of incomplete lineage sorting in the Great Apes, as well as the asymmetry in minor trees caused by introgression among several macaque species. When applied to a dataset of four Platyrrhine species for which standard concatenated maximum likelihood and gene tree approaches disagree, we find that MAST gives the highest weight to the tree favored by gene tree approaches. These results suggest that the MAST model is able to analyse a concatenated alignment using maximum likelihood, while avoiding some of the biases that come with assuming there is only a single tree. The MAST model can therefore offer unique biological insights when applied to datasets with multiple evolutionary histories.


If you use this model in a publication please cite:

> __T.K.F. Wong, C. Cherryh, A.G. Rodrigo, M.W. Hahn, B.Q. Minh and R. Lanfear__ (2024) MAST: Phylogenetic Inference with Mixtures Across Sites and Trees. _Syst. Biol._ <https://doi.org/10.1093/sysbio/syae008>


### Quick usage


> ** WARNING: Always check that your models make sense before you interpret the things you are interested in
> Of course, you should *always* do this anyway, but we put this warning here because multitree mixture models are new, somewhat complex, and may be easy to over-parameterise. So, if you are using these models for your research, please keep your biological head screwed on, and before interpreting any output (e.g. the weights of the classes in the mixture) check that the branch lengths of the trees look sensible, that the model parameters (e.g. base frequencies, transition rates, rates across sites) look sensible. Remember that if you are going to interpret any part of the model, you are also putting your faith in all of the other parameters.


Starting with version 2.3.0, the MAST model can be executed by adding `+T` to the model option (`-m`) and providing a newick file with multiple trees by the option (`-te`). For example if one wants to fit a MAST model with different topologies contained in `trees.nwk` in conjunction with the `GTR` model to sequences in `data.fst`, one would use the following command:

    iqtree3 -s data.fst -m "GTR+T" -te trees.nwk

The above command will *link* GTR parameters across all the trees. That means all trees will have the same GTR model. IQ-TREE will check the number of trees inside the newick file, and then estimate the model parameters and the weights of each tree: the proportion of sites belonging to each tree.

An example of the newick file with 3 topologies:

	((A,B),(C,D));
	((A,C),(B,D));
	((A,D),(B,C));

You can also link the GTR parameters, frequency array, and the rate-heterogeneity-across-site (RHAS) model across all the trees by including the frequency and the RHAS model in the model option (`-m`). For example:

    iqtree3 -s data.fst -m "GTR+FO+G+T" -te trees.nwk
    
If one would like to have *unlink* components across the trees (for example, each tree has its own substitution model, frequency array and RHAS model), one can specify the unlinked components via the `TMIX` keyword in the model string. For example:

    iqtree3 -s data.fst -m "TMIX{GTR+FO+G,F81+FO+R3,HKY+FO+I}+T" -te trees.nwk

The above command specifies the `GTR+FO+G` model for the first topology (inside the newick file), the `F81+FO+R3` model for the second topology, and the `HKY+FO+I` model for the third topology. These components are given in curly brackets and separated with a comma. Note that the number of components has to match with the number of topologies in the newick file.

There is a flexibility to set substitution model, frequencies or RHAS model *linked* or *unlinked* separately. The followings show some examples of different situations, assuming there are 2 topologies in the newick file:


| | Model option | Linked parameters | Description |
| -- | ------ | ------------ | ----------- |
| 1 | `"TMIX{GTR+FO+G,GTR+FO+G}+T"` | &#x2718;&nbsp;subst<br>&#x2718;&nbsp;freq<br>&#x2718;&nbsp;RHAS | Each tree has its own GTR model, DNA frequencies and gamma model |
| 2 | `"TMIX{GTR+FO,GTR+FO}+G+T"` | &#x2718;&nbsp;subst<br>&#x2718;&nbsp;freq<br>&#x2714;&nbsp;RHAS | Each tree has its own GTR model and DNA frequencies but all share the same gamma model |
| 3 | `"TMIX{GTR+F+G,GTR+F+G}+T"` | &#x2718;&nbsp;subst<br>&#x2714;&nbsp;freq<br>&#x2718;&nbsp;RHAS | Each tree has its own GTR model and gamma model, but all DNA frequencies are set to the frequencies of A,C,G,T in the alignment |
| 4 | `"TMIX{GTR+F,GTR+F}+G+T"` | &#x2718;&nbsp;subst<br>&#x2714;&nbsp;freq<br>&#x2714;&nbsp;RHAS | Each tree has its own GTR model, but all share the same gamma model and all DNA frequencies are set to the frequencies of A,C,G,T in the alignment |
| 5 | `"GTR+FO+TMIX{G,G}+T"` | &#x2714;&nbsp;subst<br>&#x2714;&nbsp;freq<br>&#x2718;&nbsp;RHAS | Each tree has its own gamma model, but all share the same GTR model and DNA frequencies |
| 6 | `"GTR+FO+G+T"` | &#x2714;&nbsp;subst<br>&#x2714;&nbsp;freq<br>&#x2714;&nbsp;RHAS | All trees share the same GTR model, DNA frequencies and gamma model |

Note: subst - substitution model; freq - DNA/AA frequency array; RHAS - rate heterogeneity across site model

### More usages

**Branch-length-restricted MAST model**

One can use `+TR` instead of `+T` to represent the branch-length-Restricted MAST model.
In this model, the length of branch `x` of a tree <code>T<sub>i</sub></code> is constrained to be equal to the length of branch `y` of a tree <code>T<sub>j</sub></code> if the branches `x` and `y` split the trees <code>T<sub>i</sub></code> and <code>T<sub>j</sub></code> into the same two sets of taxa. For example:

	iqtree3 -s data.fst -m "GTR+FO+G+TR" -te trees.nwk

In the above command, all trees share the same GTR model, DNA frequencies and gamma model, and the lengths of the branches across the trees which split the taxa set into the same partition are restricted the same.

**Weight-constrained MAST model**

One can define a constraint array following `+T` to restrict the tree weights. The constraint array can be defined as <code>[s<sub>1</sub>,s<sub>2</sub>,...,s<sub>n</sub>]</code> where <code>s<sub>i</sub></code> can be any string. The weight of tree <code>T<sub>i</sub></code> and that of tree <code>T<sub>j</sub></code> are restricted the same value if <code>s<sub>i</sub> = s<sub>j</sub></code>. For example, assuming there are 3 topologies in the newick file:

	iqtree3 -s data.fst -m "GTR+FO+G+T[x,x,y]" -te trees.nwk

In the above command, all trees share the same GTR model, DNA frequencies and gamma model, and the weight of the first tree is constrained as the same as the weight of the second tree.

### More explanations on the results

| File | Description |
| ---- | ----------- |
| `.treefile` | By using the MAST model, IQ-TREE will report multiple trees inside this file. Their topologies should match the input topologies in the newick file. |
| `.iqtree` | All the estimated model parameters for each tree and the tree weights (i.e. proportions of the sites belonging to the tree and the model) are shown in this file. The order of the tree weights follows the order of the input topologies in the newick file. |

Please note that, in any MAST model with more than one substitution model (i.e. models 1 - 5 in the previous table), the weights can only be interpreted as the linked weight of the model and the tree. So the weights are not unique to the tree. In other words, IQ-TREE will report the weights pertaining only to the trees for the model 6 in the previous table. 


### HMM-MAST model

The MAST model above treats sites as **independent**: knowing which tree site *i* follows tells you nothing about site *i+1*. When the signal is contiguous along the alignment — recombination breakpoints, introgressed regions, horizontally transferred segments — that assumption discards most of the information.

**HMM-MAST** replaces the independent site weights with a **hidden Markov model running along the alignment**. Each site has a hidden state (the tree it follows) and there is a transition probability between neighbouring sites. Because staying in the same state is much more likely than switching, the model recovers **contiguous blocks** of sites belonging to each tree and estimates where the switches occur. In addition to the usual MAST fit you obtain a site-by-site assignment of sites to trees, and the breakpoints between blocks.

> **Availability.** HMM-MAST is available from version **3.1.0.HMM**. The latest version is **3.1.4.2.HMM** ([release page](https://github.com/thomaskf/iqtree3/releases/tag/v.3.1.4.2.HMM)), which adds the minimum run length (`-hmm_min_len`), HMM-MAST and MAST with `-p` and `-q` partitions, and a fix for a hang when a tree starts with zero weight.

To turn the HMM on, add `-hmmster` to a MAST analysis:

    iqtree3 -s data.fst -m "GTR+G+T" -te trees.nwk -hmmster --prefix myrun

**Both `+T` and an HMM option are required.** Without `+T` you get an ordinary single-tree analysis; without `-hmmster` you get plain MAST with no HMM.

Note that HMM-MAST does **not search for topologies** — it weights and assigns the trees you supply. Sliding-window ML trees, trees from a recombination-detection program, or competing biological hypotheses are all reasonable sources; if the true topology for some region is absent from your file, the model cannot find it.

**Choosing the HMM variant**

| Option | Transition structure | Free parameters |
| ------ | -------------------- | --------------- |
| `-hmmster` | the same transition probability to every other tree (= `{sm}`) | 1 |
| `-hmmster{sm}` | **s**imple **m**odel: identical to `-hmmster` | 1 |
| `-hmmster{gm}` | **g**eneral **m**atrix: a different transition probability for every pair of trees | (k − 1) × k |

where *k* is the number of trees. The two differ in what happens when the chain leaves a tree:

- **`{sm}`**, the default, assumes **one** transition probability. A site stays in the same tree with probability *p*, and when it does switch it is **equally likely to move to any of the other trees** — that is, P(*i* → *j*) = (1 − *p*)/(k − 1) for every *j* ≠ *i*. There is a single free parameter no matter how many trees there are.
- **`{gm}`** gives **every pair of trees its own transition probability**, so the model can express that tree 1 is usually followed by tree 2 rather than by tree 3. This costs (k − 1)k parameters — 20 at k = 5, 90 at k = 10.

**Start with `-hmmster`**: its single parameter is well determined by almost any alignment. Choose `{gm}` only if you specifically expect structure in *which* tree follows which, and have enough data to estimate a full transition matrix.

**Tuning the block structure**

The probability of staying in the same tree starts at 0.9999, i.e. roughly one switch every 10,000 sites, and is then optimised. The option `-hmm_min_stran <p>` sets a lower bound on it, and is the main control over block granularity: raise it to force longer, smoother blocks, lower it to allow more breakpoints. If the result fragments into implausibly short segments, adjust this first.

**Minimum run length**

The option `-hmm_min_len <L>` (from version 3.1.4.2.HMM) requires every block to be at least *L* sites long. After the chain switches to a tree, it stays on that tree for *L* sites, and only then can it switch again:

    iqtree3 -s data.fst -m "GTR+G+T" -te trees.nwk -hmmster -hmm_min_len 100 --prefix myrun

- The first block and the last block can be shorter than *L*, as the alignment may start or end in the middle of a block.
- The default is `-hmm_min_len 1`, which is the standard HMM.
- *L* is fixed by the user, not estimated, so it adds no free parameter. The *L* forced sites after a switch pay no transition probability, so fits with different *L* are not nested. Compare them by AIC or BIC, not by a likelihood ratio test.
- The computing time does not depend on *L*.
- It works with `{sm}` and `{gm}`, with `+T` and `+TR`, and with partitioned data (see below), where the minimum run length applies within each partition.
- The value of *L* is reported in the `.hmm` and `.iqtree` files.

**Extra per-site output**

| Option | File | Quantity | Model |
| ------ | ---- | -------- | ----- |
| `-wmp` | `.mprob` | marginal probability of each tree at each site | **HMM** |
| `-wspr` | `.siteprob` | probability of each tree at each site | **MAST** |

`-wmp` is the HMM marginal posterior from the forward–backward algorithm, so a site's probability is informed by its neighbours. `-wspr` applies the tree weights to each site's likelihood **independently per site**, ignoring the HMM even in an HMM run. Use `.hmm` or `.mprob` to locate blocks and breakpoints, not `.siteprob`; comparing the two shows what the HMM contributes.

**Output**

The main result is `myrun.hmm`, which reports the estimated transition matrix and the assignment of sites to trees along the alignment. For example, with 8 taxa, 1,800 sites and three candidate trees:

    Estimated HMM transition matrix :
    0.99736	0.00132	0.00132
    0.00132	0.99736	0.00132
    0.00132	0.00132	0.99736

    Estimated HMM probabilities :
    1.00000	0.00000	0.00000

    BEST HMM SCORE FOUND :-8857.43157

    The assignment of categories along sites according to the path with maximum probability.
    Sites	Category
    [1,402]	1
    [403,693]	2
    [694,1119]	3
    [1120,1502]	1
    [1503,1800]	2
    Number of sites for each category: 785 589 426
    Ratio of sites for each category: 0.43611 0.32722 0.23667

    The path with maximum log likelihood: -8865.29667

Each `[start,end]` interval gives a block of sites and the tree (category) it is assigned to, numbered in the order the trees appear in the Newick file. Here the third tree occupies a single block of 426 sites, and the first tree appears twice. The `.iqtree` file additionally reports the HMM log-likelihood, the tree weights and the estimated transition probability under an `=== HMM-MAST Model ===` heading.

**Partitioned data**

HMM-MAST supports partitioned alignments with all three branch-length options (`-p` and `-q` from version 3.1.4.2.HMM):

    iqtree3 -s data.fst -p partitions.nex -m "GTR+G+T" -te trees.nwk -hmmster --prefix myrun

| Option | Branch lengths of each tree |
| ------ | --------------------------- |
| `-Q` / `--edge unlink` | separate for every partition |
| `-q` / `--edge equal` | shared by all partitions |
| `-p` / `--edge scale` | shared by all partitions, with one rate per partition (the same rate for all trees in that partition) |

The HMM runs **within each partition separately**, so the chain does not link sites across a partition boundary. Each partition has its own transition probabilities and tree probabilities. One result file is written per partition (`myrun.<partition name>.hmm`), followed by a combined summary of the proportion of sites per tree across all partitions.

Plain MAST (without `-hmmster`) also accepts `-Q`, `-q` and `-p` from version 3.1.4.2.HMM, and lists the tree weights of each partition in the `.iqtree` file.

With `-q` and `-p`, the following are not supported: `-blfix`, `--link-alpha`, `--link-model`, codon models, `--runs` and resuming from a checkpoint. Standard bootstrap (`-b`) is not supported with any partition option.

[Brown et al. (2013)]: https://doi.org/10.1098/rspb.2013.1755
[Lartillot and Philippe, 2004]: https://doi.org/10.1093/molbev/msh112
[Le et al., 2008a]: https://doi.org/10.1093/bioinformatics/btn445
[Le et al., 2012]: https://doi.org/10.1093/molbev/mss112
[Lopez et al., 2002]: http://mbe.oxfordjournals.org/content/19/1/1.full
[Wang et al., 2008]: https://doi.org/10.1186/1471-2148-8-331



