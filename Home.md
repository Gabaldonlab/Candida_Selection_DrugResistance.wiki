# Tree reconstruction

To reconstruct a phylogenetic tree for all strains of a given species we used a different approach depending on the species ploidy. To 

## Tree reconstruction in haploids

For haploid species we generated a pseudo-genome sequence for each strain based on the reference genome but substituting the reference sequences according to filtered haploid SNPs. To avoid the biases introduced by CNVs and INDELs, these pseudo-genomes only included positions matching the following criteria in all strains: 1) coverage12x, 2) absence of INDELs and 3) absence of heterozygous SNPs. In addition, we only considered variable positions. We used Biopython (v1.78) and bedmap to obtain the aligned pseudo-genomes. We then obtained the unrooted tree with iqtree (v2.1.2) from these aligned pseudo-genomes using ‘-m TEST+ASC’, to use default automatic model selection and ascertainment bias correction (which is necessary to calculate meaningful branch lengths). We then used midpoint rooting to get the final tree, which has support values from 1000 bootstraps. 




## Tree reconstruction in diploids