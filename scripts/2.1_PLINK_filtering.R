#run lines 8 through 53 from 2_PLINK_preanalysis.R from Bostwick et al. 2027
#https://github.com/arianacerreta/tb_ocelot_genetics/blob/main/scripts/2_PLINK_preanalysis.R

#if coming straight from 2_PLINK_preanalysis.R you should already be in ./data/processed
#if not, set working dir
setwd("./data/processed")

###subset data -- remove mountain lion and duplicates, leaves 41 zoo and 44 wild ocelots
system(paste0(PLINKpath,"/plink --bfile SNP_AllChrom_AllInd_dp7_gq9_bi_chrfix_uniqueID --keep ../inputs/all_ocelots.txt --chr-set 17 --make-bed --out SNP_allocelot_dp7_gq9_bi"))
#Total genotyping rate in remaining samples is 0.905799.
#2950351 variants and 85 samples pass filters and QC.

# Standard dataset ####
#already has --vcf-min-dp 7 --vcf-max-dp 24 in SNP_allocelot_dp7_gq9_bi

#make it its own directory
dir.create("./standard")

#add --geno 0.1 for maximum per-variant missingness of 10%
#add --hwe 1e-6 to remove loci indicative of genotyping error; p = 1.0 x 10-6
#used for autosomal heterozygosity, FIS, and kinship
system(paste0(PLINKpath,"/plink --bfile ./SNP_allocelot_dp7_gq9_bi --chr-set 17 --keep-allele-order --geno 0.1 --hwe 1e-6 --make-bed --out ./standard/standard"))
#Total genotyping rate is 0.905799.
#1111624 variants removed due to missing genotype data (--geno).
#--hwe: 100486 variants removed due to Hardy-Weinberg exact test.
#1738241 variants and 85 samples pass filters and QC.

####Export full vcf
system(paste0(PLINKpath, "/plink2 --bfile ./standard/standard --chr-set 17 --export vcf-4.2 bgz --out ./standard/standard"))
#make .raw file to work with heterozygosity moving window code
system(paste0(PLINKpath,"/plink --bfile ./standard/standard --chr-set 17 --recode A --out ./standard/standard_allele"))
#Total genotyping rate is 0.930303.
#1738241 variants and 85 samples pass filters and QC.

#MAF-filtered dataset ####
dir.create("./MAF_filtered")
#use standard as input
#has --vcf-min-dp 7 --vcf-max-dp 24 --geno 0.1 --hwe 1e-6
#add --maf 0.05
system(paste0(PLINKpath, "/plink --bfile ./standard/standard --chr-set 17 --keep-allele-order --maf 0.05 --make-bed --out ./MAF_filtered/MAF05_filtered"))
#Total genotyping rate is 0.930303.
#944481 variants removed due to minor allele threshold(s)
#793760 variants and 85 samples pass filters and QC.

####Export full vcf
system(paste0(PLINKpath, "/plink2 --bfile ./MAF_filtered/MAF05_filtered --chr-set 17 --export vcf-4.2 bgz --out ./MAF_filtered/MAF05_filtered"))

##split into ranch, refuge, generic, brazilian for population level nucleotide diversity
system(paste0(PLINKpath,"/plink --bfile ./MAF_filtered/MAF05_filtered --keep ../inputs/brazilian.txt --chr-set 17 --make-bed --out ./MAF_filtered/MAF05_filtered_brazilian"))#brazilian
system(paste0(PLINKpath, "/plink --bfile ./MAF_filtered/MAF05_filtered --keep ../inputs/generic.txt --chr-set 17 --make-bed --out ./MAF_filtered/MAF05_filtered_generic")) #generic
system(paste0(PLINKpath, "/plink --bfile ./MAF_filtered/MAF05_filtered --keep ../inputs/ranch.txt --chr-set 17 --make-bed --out ./MAF_filtered/MAF05_filtered_ranch")) #ranch
system(paste0(PLINKpath, "/plink --bfile ./MAF_filtered/MAF05_filtered --keep ../inputs/refuge.txt --chr-set 17 --make-bed --out ./MAF_filtered/MAF05_filtered_refuge")) #refuge

#export subset files
system(paste0(PLINKpath,"/plink2 --bfile ./MAF_filtered/MAF05_filtered_ranch --chr-set 17 --export vcf-4.2 bgz --out ./MAF_filtered/MAF05_filtered_ranch"))
system(paste0(PLINKpath,"/plink2 --bfile ./MAF_filtered/MAF05_filtered_refuge --chr-set 17 --export vcf-4.2 bgz --out ./MAF_filtered/MAF05_filtered_refuge"))
system(paste0(PLINKpath,"/plink2 --bfile ./MAF_filtered/MAF05_filtered_generic --chr-set 17 --export vcf-4.2 bgz --out ./MAF_filtered/MAF05_filtered_generic"))
system(paste0(PLINKpath,"/plink2 --bfile ./MAF_filtered/MAF05_filtered_brazilian --chr-set 17 --export vcf-4.2 bgz --out ./MAF_filtered/MAF05_filtered_brazilian"))

#common loci ####
#generate frq.strat and missingness for later
#use standard as input
#has --vcf-min-dp 7 --vcf-max-dp 24 --geno 0.1 --hwe 1e-6
#do --freq --within
system(paste0(PLINKpath, "/plink --bfile ./standard/standard --chr-set 17 --keep-allele-order --missing --freq --within ../inputs/all_ocelots.txt --out ./standard/standard"))

library(dplyr)
###whitelist of variable SNPs in both pops from frq.strat ####
frq.strat<-read.table("./standard/standard.frq.strat", header = TRUE)
#remove any locus with MAF = 0
whitelist<-frq.strat %>%
  filter(!MAF == 0) %>% #remove any SNPs that are MAF == 0
  group_by(SNP) %>% #group by SNP
  filter(n() == 4, #there should be exactly 4 (1 for each pop)
         n_distinct(CLST) == 4) %>% #only from 4 clusters (ranch, refuge, generic, brazilian) so only keep those
  ungroup()

rm(frq.strat)#free up space

whitelist<-whitelist%>%
  distinct(SNP) #542160

write.table(whitelist, "./standard/whitelist.txt", quote = FALSE, row.names = FALSE, col.names = FALSE)

dir.create("./common_loci")
#filter standard to whitelist (542160 SNPs)
system(paste0(PLINKpath, "/plink --bfile ./standard/standard --chr-set 17 --keep-allele-order --extract ./standard/whitelist.txt --make-bed --out ./common_loci/common_loci"))
#Total genotyping rate is 0.931131.
#247428 variants and 85 samples pass filters and QC.

#LD-pruning ####
dir.create("./LD_pruned")

#LD pruning
system(paste0(PLINKpath,"/plink --bfile ./standard/standard --chr-set 17 --keep-allele-order --indep-pairwise 50 5 0.5 --out ./LD_pruned/LD_pruned")) #makes an out and in files of SNPs to keep and SNPs to remove
system(paste0(PLINKpath,"/plink --bfile ./standard/standard --extract ./LD_pruned/LD_pruned.prune.in --chr-set 17 --make-bed --out ./LD_pruned/LD_pruned")) #extract SNPs and create new files
#Total genotyping rate is 0.929632.
#731442 variants and 85 samples pass filters and QC.

#write vcf
system(paste0(PLINKpath,"/plink2 --bfile ./LD_pruned/LD_pruned --chr-set 17 --export vcf-4.2 bgz --out ./LD_pruned/LD_pruned"))

#make .raw file to work with heterozygosity moving window code
system(paste0(PLINKpath,"/plink --bfile ./LD_pruned/LD_pruned --chr-set 17 --recode A --out ./LD_pruned/LD_pruned_allele"))

#go back to project directory
setwd("../..")
