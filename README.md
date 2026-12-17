## Genomic evaluation of source stocks for ex-situ breeding of endangered ocelots (*Leopardus pardalis*) in South Texas, USA

#### T. A. Bostwick, A. L. Cerreta, R. W. DeYoung, M. M. Smith, L. C. Spetic da Selva, B. Davis, J. Janecka, A. M. Martin, A. R. Reeves, M. E. Tewes, and L. S. Petracca 

##### Please contact the first author for questions about the code or data: Tyler Bostwick (tbostwick56@gmail.com)
##### Secondary contact: Lisanne Petracca (Lisanne.Petracca@tamuk.edu)

_______________________________________________________________________________________

## Abstract

[insert abstract]

### Table of Contents

### [Scripts](./scripts)

Contains scripts to run all analyses. Analyses were primarily conducted in R, 
however some shell code is also included when necessary.

### [Data](./data)

Contains input files, which are small files used to subset data. Raw data will 
need to be downloaded from [Zenodo](https://doi.org/10.5281/zenodo.23545042) and stored locally on your device due to file size constraints. If you fork this repository and run the code, it 
will create directories for processed data locally. These folders are not pushed 
to the GitHub repository due to file size. If you find you need the ocelot genome, it can be downloaded here: 
[GCA_058742865.1](https://ncbi.nlm.nih.gov/datasets/genome/GCA_058742865.1/).

### [Results](./results)

Contains most results. ARIANA: update later

### [Figures](./figures)

Contains pdf or png versions of all figures in manuscript or supplementals.

### [renv](./renv)

Contains project library information. Make sure to have the [renv.lock](./renv.lock) file downloaded locally and in your main directory. This contains all the information you need for required packages and versions. To get started with renv, take a look [here](https://rstudio.github.io/renv/articles/renv.html) or in [Chapter 12](https://ecorepsci.github.io/reproducible-science/renv.html#the-renv-package) of this course book developed by [Dr. Picardi](https://www.picardiecology.com/)

### Additional Programs

[PLINK](https://www.cog-genomics.org/plink/1.9/) v1.9.0-b.7.11

[PLINK](https://www.cog-genomics.org/plink/2.0/) v2.0.0-a.7.4

[vcftools](https://vcftools.github.io/man_latest.html) v0.1.17

### Details of Article

Bostwick, T. A., A. L. Cerreta, R. W. DeYoung, M. M. Smith, L. C. Spetic da Selva, B. Davis, 
J. Janecka, A. M. Martin, A. R. Reeves, M. E. Tewes, and L. S. Petracca. 
Genomic evaluation of source stocks for ex-situ breeding of endangered ocelots (*Leopardus pardalis*) in South Texas, USA. In prep.

### How to Use this Repository

Fork this repository to your github and clone the repo as a local copy. Download ```allInd_SNPs_autosomes_bi_gq9.vcf.gz``` from [Zenodo](https://doi.org/10.5281/zenodo.23545042) and place it in the ```./data/processed``` folder. Smaller input files are found in ```./data/inputs``` in this repo but are also available on Zenodo.

#### Filtering steps/coverage stats

[1_sequencing_coverage_stats.R](./scripts/1_sequencing_coverage_stats.R)

- calculate coverage stats

[2_PLINK_preanalysis.R](https://github.com/arianacerreta/tb_ocelot_genetics/blob/main/scripts/2_PLINK_preanalysis.R) from Bostwick et al. 2027

- run lines 8 through 53 with the input file ```allInd_SNPs_autosomes_bi_gq9.vcf.gz``` downloaded from Zenodo

- renames chromosomes, give unique IDs to SNPs

[2.1_PLINK_filtering.R](./scripts/2.1_PLINK_filtering.R)

- use files starting with ```SNP_AllChrom_AllInd_dp7_gq9_bi_chrfix_uniqueID``` created from 2_PLINK_preanalysis.R

- subsets data to all ocelot individuals and performs filtering with PLINK

#### Analyses

[3_PCA_analysis.R](./scripts/3_PCA_analysis.R)

- perform PCA on all ocelots and plot

[4_KING-roubst_analysis.R](./scripts/4_KING-robust_analysis.R)

- calls PLINK2 to calculate KING-robust kinship estimator for all individuals and plots

[5.1_vcftools_pi.sh](./scripts/5.1_vcftools_pi.sh)

- calculates π with vcftools


