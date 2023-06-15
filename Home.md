# Tree reconstruction

To reconstruct a phylogenetic tree for all strains of a given species we used a different approach depending on the species ploidy. You need to have the conda environments `Candida_mine_env` and `phylotools_R_env` (check README of this repository). Note that in the bsc you can activate these repositories with `source /gpfs/projects/bsc40/project/pipelines/anaconda3/etc/profile.d/conda.sh && conda activate <env_name>.` To run the tree reconstructions you'll need run:

1. Activate conda environment:
`conda activate Candida_mine_env`

2. Enter python (from within the repository):
`python` # enter python

3. Within python, setup environment and define general variables
```python

# setup env
import sys
import pandas as pd
sys.path.append("<path_Candida_Selection_DrugResistance>/custom_scripts"); import Cmine_functions as fun

# define minimum coverage to consider positions (may be changed)
min_coverage_pos = 12

# define a df with the paths to the sorted bams of each samples (for coverage calculations). This example has data for samples A, B, C
df_sorted_bams = pd.DataFrame({sID : {"sampleID":sID, "sorted_bam":"./align_reads_output/%s/aligned_reads.bam.sorted"%sID} for sID in ["A", "B", "C"]}).transpose()

# define the sorted samples
sorted_samples = sorted(set(df_sorted_bams.sampleID))

# define the threads
threads = 48

# set ploidy
ploidy = <> # it should be "ploidy=1" or "ploidy=2". This is the ploidy of the organism
calling_ploidies = <> # it should be a list of the called ploidies. For diploids we used "calling_ploidies=[2]", for haploids we used "calling_ploidies=[1, 2]". Note that we wanted to consider both ploidies in haploids to discard positions with heterozygous SNPs.

# Generate the .py file (a pickle python object) that is a dataframe (df) with the filtered variants for all samples output by perSVade.
small_vars_filt_file = "./smallVars_filt.py" 
if fun.file_is_empty(small_vars_filt_file):
    
  # generate a df with all variants stacked
  small_vars_filt = pd.DataFrame()
  for p in calling_ploidies:
    for sID in sorted_samples:

      # load df with all variants (unfiltered)
      df = pd.read_csv("./call_small_variants/%s_%i/variant_calling_ploidy%i.tab"%(sID, p, p), sep="\t")

      # keep some fields
      df = df[['#Uploaded_variation', '#CHROM', 'POS', 'REF', 'ALT', 'ISSNP', 'common_GT', 'mean_DP', 'mean_fractionReadsCov_PASS_algs', 'NPASS']]

      # add fields
      df["sampleID"] = sID
      df["calling_ploidy"] = p
 
      # filter (you may check parameters of NPASS, mean_fractionReadsCov_PASS_algs)
      df["is_correct_haploid"] = (df.calling_ploidy==1) & (df.mean_fractionReadsCov_PASS_algs>=0.9)
      df["is_correct_diploid"] = (df.calling_ploidy==2) & (df.mean_fractionReadsCov_PASS_algs>=0.25)
      df = df[(df.NPASS>=2) & ((df.is_correct_haploid) | (df.is_correct_diploid))]
      
      # remove unnecessary fields
      for f in ["is_correct_haploid", "is_correct_diploid", "NPASS"]: df.drop(f, inplace=True, axis=1)
      
      # append
      small_vars_filt = small_vars_filt.append(df).reset_index(drop=True)

  # save 
  fun.save_object(small_vars_filt, small_vars_filt_file)
      
```

4. Run the tree reconstruction pipeline as specified below for each ploidy

## Tree reconstruction in haploids

For haploid species we generated a pseudo-genome sequence for each strain based on the reference genome but substituting the reference sequences according to filtered haploid SNPs. To avoid the biases introduced by CNVs and INDELs, these pseudo-genomes only included positions matching the following criteria in all strains: 1) coverage12x, 2) absence of INDELs and 3) absence of heterozygous SNPs. In addition, we only considered variable positions. We used Biopython (v1.78) and bedmap to obtain the aligned pseudo-genomes. We then obtained the unrooted tree with iqtree (v2.1.2) from these aligned pseudo-genomes using ‘-m TEST+ASC’, to use default automatic model selection and ascertainment bias correction (which is necessary to calculate meaningful branch lengths). We then used midpoint rooting to get the final tree, which has support values from 1000 bootstraps.

This is the python pipeline (once the env has been set):

```python

# generate a df with the SNPs that are in positions with coverage >12x in all samples, have no heterozygous SNPs and have no IN/DELs
haploid_snps_df_uniFormPositions_file = "./haploid_snps_df_uniFormPositions_file.py"
outdir_generateHaploidSNPs_df = "./generating_haploid_snps_df_uniFormPositions_file"
fun.generate_haploid_snps_df_uniFormPositions_file(small_vars_filt_file, df_sorted_bams, haploid_snps_df_uniFormPositions_file, min_coverage_pos, outdir_generateHaploidSNPs_df, ploidy, threads=threads)
fun.delete_folder(outdir_generateHaploidSNPs_df) # clean

# generate a fasta file with the haploid SNPs
haploid_snps_multifasta = "%s/haploid_positions_noINDELS_noHetSNPs_sequence.fasta"
snps_df = fun.load_object(haploid_snps_df_uniFormPositions_file).set_index("sampleID", drop=False)
fun.generate_multifasta_from_snps_df(snps_df, haploid_snps_multifasta, sorted_samples, threads=threads, generate_one_aln_each_chrom=True, pickRandomHetSNPs=False)

# generate a concatenated alignment with only variable positions
haploid_snps_multifasta_onlyVariableSites = "%s.onlyVariableSites.fasta"%haploid_snps_multifasta
fun.get_multifasta_onlyVariableSites("%s.positions_df.py"%haploid_snps_multifasta, haploid_snps_multifasta_onlyVariableSites, sorted_samples, replace=False)

# generate the tree
outdir_tree = "./generate_tree_from_SNPs"
fun.make_folder(outdir_tree)

outfileprefix= "%s/iqtree_unroted"%outdir_tree
fun.run_cmd("iqtree -s '%s' -pre %s --mem 25G -m TEST+ASC -T AUTO -B 1000"%(haploid_snps_multifasta_onlyVariableSites, outfileprefix), env="Candida_mine_env") # -m  GTR+ASC would do ascertainment bias correction (actually the ASC does). ASC is necessary if you input an alignment that does not span the whole genome (just some positions)

```











## Tree reconstruction in diploids