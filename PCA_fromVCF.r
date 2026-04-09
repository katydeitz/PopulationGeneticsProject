#tells you what your library path is; for some reason R tries to save it in OneDrive every session and that causes a lot of problems;
#double check that your library path is in the C drive
.libPaths() 

#This creates a directory called 'Rlibs'
dir.create("C:/Rlibs", recursive = TRUE)

#sets your library to Rlibs
.libPaths("C:/Rlibs")

#install required packages
install.packages(c("vcfR", "adegenet", "ggplot2", "dplyr")) 

#load required packages; you may get a warning saying that one or more of the packages was built under a different version -- it should be fine
library(vcfR)
library(adegenet)
library(ggplot2)
library(dplyr)



#read in traw file for geographic info
traw <- read.table("C:/Users/katyd/Desktop/SCHOOL/phd/PopulationGenetics/Project/Fp_region_genotypeMatrix99.traw", header = TRUE)

#get sample names
sample_names <- colnames(traw)[-(1:6)]

#extract country code from 43rd and 44th letters of the sample name
location <- substr(basename(sample_names), 43, 44)

#clean up sample names
location <- factor(location,
                   levels = c("SK","LT","HR","CZ","DE","AT","EE","FI"),
                   labels = c("Slovakia","Lithuania","Croatia","Czech Republic",
                              "Germany","Austria","Estonia","Finland"))

#load data
traw <- read.table("C:/Users/katyd/Desktop/SCHOOL/phd/PopulationGenetics/Project/Fp_region_genotypeMatrix99.traw", header = TRUE)

#extract the SNP matrix
geno <- traw[, -(1:6)]

#transpose the matrix for the PCA
geno_t <- t(geno)

#PCA cannot handle NA values so replace missing values with overall mean
geno_t[is.na(geno_t)] <- mean(geno_t, na.rm = TRUE)

#Run PCA
pca <- prcomp(geno_t, scale. = TRUE)

#Extract PCA results
pca_df <- as.data.frame(pca$x)
#Add geographic labels
pca_df$location <- location

#plot pca using ggplot
ggplot(pca_df, aes(x = PC1, y = PC2, color = location)) +
  geom_point(size = 3) +
  theme_minimal() +
  labs(title = "PCA of SNP Data",
       x = "PC1",
       y = "PC2")

#Create variable pca_df and designate Finland, Estonia, and Lithuania as Northern Europe and everything else as another group called Central Europe
pca_df$region <- ifelse(pca_df$location %in% c("Finland","Estonia","Lithuania"),
                        "Northern Europe",
                        "Central Europe")

#Make Northern Europe triangles
ggplot(pca_df, aes(PC1, PC2, color = location, shape = region)) +
  geom_point(size = 3) +