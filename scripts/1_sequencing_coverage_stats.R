### sequencing coverage stats

library(dplyr)
library(ggplot2)

#read in mapping/coverage stats
cov_stats<-read.csv("./data/ocelot_spec_qualimap_summary.csv", header = TRUE)

#clean SampleID
cov_stats<-cov_stats %>%
  mutate(INDV = gsub("-.*", "", Sample))

#don't remove any cats since all this data is looked at together

#mean coverage 
mean(cov_stats$mean_coverage)
#24.38107

#mean sequenced bases
mean(cov_stats$sequenced_bases)
# 60132040507

#in Gb
mean(cov_stats$sequenced_bases)/1e9
# 60.13204