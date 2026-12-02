#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)

homology = read.csv("homology_summary.csv")
View(homology)
# 1. Exclude Pseudotsuga menziesii and keep rows with valid Unique.Subject.Seqs
homology_sub <- subset(
  homology,
  Scientific.Name != "Pseudotsuga menziesii" & !is.na(Unique.Subject.Seqs)
)

# 2. Convert Scientific.Name to a factor for categorical x-axis plotting
homology_sub$Scientific.Name <- factor(homology_sub$Scientific.Name)

# 3. Plot Unique.Subject.Seqs on y-axis and Scientific.Name on x-axis
plot(
  homology_sub$Unique.Subject.Seqs ~ homology_sub$Scientific.Name,
  ylim = c(0, 50),
  xlab = "Scientific Name",
  ylab = "Unique Subject Seqs",
  main = "Unique Subject Seqs by Scientific Name",
  las = 2,
  pch = 19
)

# Largest number from each provided growth/height entry (in ft)
max_height_lookup <- c(
  "Quercus alba"            = 2,   # 1-2 ft per year
  "Quercus rubra"           = 3,   # 2-3 ft per year
  "Pseudotsuga menziesii"   = 4,   # 2-4 ft per year
  "Fraxinus pennsylvanica"  = 5,   # 2-5 ft per year
  "Populus nigra 'Italica'" = 9,   # 5-9 ft per year (for Populus nigra)
  "Eucalyptus spp."         = 10,  # 6-10 ft per year
  "Salix babylonica"        = 8,   # 3-8 ft per year
  "Urtica dioica"           = 10,  # 3-10 ft per month
  "Chenopodium album"       = 3,   # 3 ft per 4-6 weeks (for Chenopodium)
  "Solanum dulcamara"       = 13   # 8-13 ft per 6 weeks
)

# Add column (species not in lookup receive NA)
homology$Max_Height_ft <- unname(max_height_lookup[homology$Scientific.Name])

# Optional: save updated table to CSV
# write.csv(homology, "homology_summary_with_height.csv", row.names = FALSE)

View(homology)

model = lm(homology$Max_Height_ft ~ homology$Unique.Subject.Seqs)
summary(model)

# Exclude Pseudotsuga menziesii (Douglas Fir)
homology_no_df <- subset(homology, Scientific.Name != "Pseudotsuga menziesii")

# Fit linear model without Douglas Fir
model_no_df <- lm(Max_Height_ft ~ Unique.Subject.Seqs, data = homology_no_df)

# View model coefficients, R-squared, and p-value
summary(model_no_df)

