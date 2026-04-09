#For some reason, my lib path always resets and tries to save into OneDrive. This sets it to my c drive
.libPaths("C:/Rlibs")

#Make sure my packages are set to binary
options(pkgType = "binary")

#Install and load necessary packages
install.packages("hierfstat")
library(hierfstat)

#Read in traw file
traw <- read.table("C:/Users/katyd/Desktop/SCHOOL/phd/PopulationGenetics/Project/Fp_region_genotypeMatrix99.traw", header = TRUE)

#Create sample names from column names
sample_names <- colnames(traw)[-(1:6)]

#Create location variable by using the 43rd and 44th letters of the sample name which has the country code
location <- substr(basename(sample_names), 43, 44)

#Update the sample names so they are spelled out
location <- factor(location,
                   levels = c("SK","LT","HR","CZ","DE","AT","EE","FI"),
                   labels = c("Slovakia","Lithuania","Croatia","Czech Republic",
                              "Germany","Austria","Estonia","Finland"))



geno <- traw[, -(1:6)]


geno_t <- t(geno)

geno_t[is.na(geno_t)] <- mean(geno_t, na.rm = TRUE)

#Combine the sample names and SNPs with the population labels
fst_data <- data.frame(pop = location, geno_t)

fst_data[, -1] <- lapply(fst_data[, -1], as.numeric)

region <- ifelse(location %in% c("Finland","Estonia","Lithuania"),
                 "North",
                 "Central")

fst_data$pop <- region

#Calculate overall fst
basic.stats(fst_data)$overall["Fst"]

#Calculate pairwise fst for Northern vs Central Europe
pairwise.WCfst(fst_data)

#Reset population to country to compare when looking at individual countries
fst_data$pop <- location   # reset to country

#Calculate pairwise fst again
pairwise_country_fst <- pairwise.WCfst(fst_data)
pairwise_country_fst