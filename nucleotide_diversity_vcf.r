.libPaths("C:/Rlibs")
options(pkgType = "binary")

traw <- read.table("C:/Users/katyd/Desktop/SCHOOL/phd/PopulationGenetics/Project/Fp_region_genotypeMatrix99.traw", header = TRUE)

sample_names <- colnames(traw)[-(1:6)]

location <- substr(basename(sample_names), 43, 44)

location <- factor(location,
                   levels = c("SK","LT","HR","CZ","DE","AT","EE","FI"),
                   labels = c("Slovakia","Lithuania","Croatia","Czech Republic",
                              "Germany","Austria","Estonia","Finland"))

traw <- read.table("C:/Users/katyd/Desktop/SCHOOL/phd/PopulationGenetics/Project/Fp_region_genotypeMatrix99.traw", header = TRUE)

geno <- traw[, -(1:6)]

geno_t <- t(geno)

geno_t[is.na(geno_t)] <- mean(geno_t, na.rm = TRUE)

geno_num <- as.matrix(geno_t)
mode(geno_num) <- "numeric"

p <- colMeans(geno_num, na.rm = TRUE) / 2
pi_overall <- mean(2 * p * (1 - p), na.rm = TRUE)

pi_overall

countries <- unique(location)

pi_by_country <- sapply(countries, function(ctry) {
  idx <- which(location == ctry)
  geno_sub <- geno_num[idx, , drop = FALSE]
  p <- colMeans(geno_sub, na.rm = TRUE) / 2
  mean(2 * p * (1 - p), na.rm = TRUE)
})

round(pi_by_country, 5)

region <- ifelse(location %in% c("Finland", "Estonia", "Lithuania"),
                 "North",
                 "Central")

pi_by_region <- sapply(unique(region), function(r) {
  idx <- which(region == r)
  geno_sub <- geno_num[idx, , drop = FALSE]
  p <- colMeans(geno_sub, na.rm = TRUE) / 2
  mean(2 * p * (1 - p), na.rm = TRUE)
})

round(pi_by_region, 5)