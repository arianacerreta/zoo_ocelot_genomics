#PCA Analysis
##PCA on all individuals

##Original author: Tyler Bostwick
##Edits: Ariana Cerreta

#library
library(dplyr)
library(ggplot2)
library(cowplot)

#clean your environment
rm(list = ls())

##Set paths
PLINKpath<-"./path/Plink_files/WindowsPLINK" #update with the path to PLINK on your computer
BFILEpath<-"./data/processed/MAF_filtered/MAF05_filtered"
OUTPUTpath<-"./results/pca"

dir.create(OUTPUTpath)

###reading in data
system(paste0(PLINKpath,"/plink --bfile ", BFILEpath," --pca --chr-set 17 --out ", OUTPUTpath, "/pca_all"))#run the pca code, specified the number of chromosomes

pca.data <- read.table("./results/pca/pca_all.eigenvec", header=FALSE) #load pca results from the eigenvec file
colnames(pca.data)[2] <- "ID" #rename second column to allow for appending pop assignment later
eigenvalues <- read.table("./results/pca/pca_all.eigenval", header=FALSE)$V1 #read in eigenvalues to calc variance

#calc variance
total_variance <- sum(eigenvalues)
pc1_variance <- round((eigenvalues[1] / total_variance) * 100, 2) #percent variance explained PC1
pc2_variance <- round((eigenvalues[2] / total_variance) * 100, 2) #percent variance explained PC2
pc3_variance <- round((eigenvalues[3] / total_variance) * 100, 2) #percent variance explained PC2
#adding population information
origins<-read.delim("./data/inputs/all_ocelots.txt", header = FALSE, sep = "\t") #read in all_ocelots.txt
origins<-origins[,-1]
colnames(origins)<- c("ID", "Pop")
pca.data.origins <- left_join(pca.data, origins, by = "ID") #append origin data to pca data
pca.data.origins <- pca.data.origins %>%
  mutate(ID = gsub("-.*", "", ID))

#plotting
pca1 <- ggplot(pca.data.origins, aes(x=V3,y=V4)) +  #plot with individual ID's and by origin
  geom_point(aes(shape = Pop, color = Pop), size = 2.5, alpha = 0.65) +
  scale_color_manual(name = "Population", labels = c("refuge"= "Refuge",
                                                     "ranch" = "Ranch", 
                                                     "generic" = "Generic", 
                                                     "brazilian" = "Brazilian"),
                     values = c("refuge" = "#0072B2", "ranch" = "#D55E00",
                                "generic" = "black", "brazilian" = "#009E73")) + #palette colors from "Okabe-Ito" designed for color vision deficiencies
  scale_shape_manual(name = "Population", labels = c("refuge"= "Refuge","ranch" = "Ranch",
                                                     "generic" = "Generic", 
                                                     "brazilian" = "Brazilian"), 
                     values = c("refuge" = 19, "ranch" = 17, "generic" = 3, "brazilian" = 15)) +
  labs(x = paste0("PC1 (", pc1_variance, "%)"),
       y = paste0("PC2 (", pc2_variance, "%)")) +
  theme_minimal() +
  theme(
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 8),
    legend.position = c(0.98,0.98),
    legend.justification = c("right", "top"),
    legend.box.background = element_rect(color = "#e5e5e5", fill = "#f9f9f9", size = 0.5),
    axis.title.x = element_text(size = 12),
    axis.title.y = element_text(size = 12),
    axis.text = element_text(size = 10)
  )

pca2<-ggplot(pca.data.origins, aes(x=V4,y=V5)) +  #plot with individual ID's and by origin
  geom_point(aes(shape = Pop, color = Pop), size = 2.5, alpha = 0.65) +
  scale_color_manual(name = "Population", labels = c("refuge"= "Refuge",
                                                     "ranch" = "Ranch", 
                                                     "generic" = "Generic", 
                                                     "brazilian" = "Brazilian"),
                     values = c("refuge" = "#0072B2", "ranch" = "#D55E00",
                                "generic" = "black", "brazilian" = "#009E73")) + #palette colors from "Okabe-Ito" designed for color vision deficiencies
  scale_shape_manual(name = "Population", labels = c("refuge"= "Refuge","ranch" = "Ranch",
                                                     "generic" = "Generic", 
                                                     "brazilian" = "Brazilian"), 
                     values = c("refuge" = 19, "ranch" = 17, "generic" = 3, "brazilian" = 15)) +
  labs(x = paste0("PC2 (", pc2_variance, "%)"),
       y = paste0("PC3 (", pc3_variance, "%)")) +
  theme_minimal() +
  theme(
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 8),
    legend.position = c(0.98,0.98),
    legend.justification = c("right", "top"),
    legend.box.background = element_rect(color = "#e5e5e5", fill = "#f9f9f9", size = 0.5),
    axis.title.x = element_text(size = 12),
    axis.title.y = element_text(size = 12),
    axis.text = element_text(size = 10)
)

plot_grid(pca1, pca2,
          ncol = 2,
          labels = c('A','B'),
          rel_widths= c(1,1))

ggsave("./figures/all_pca_plot.pdf", dpi = 1200)
