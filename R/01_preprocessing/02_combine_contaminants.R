

speciesmt_abundance <- read.delim(
  "Metatranscriptome_Bacterial_SPECIES_Rel_Abundance_of_Contam_or_NoContam_0.5.txt",
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

speciesvirus_abundance <- read.delim(
  "Metatranscriptome_Viral_SPECIES_Rel_Abundance_of_Contam_or_NoContam_0.6.txt",
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

library(dplyr)

combined_contam <- bind_rows(
  speciesmt_abundance  %>% select(gs, contaminant) %>% mutate(source = "MT_species"),
  speciesvirus_abundance %>% select(gs, contaminant) %>% mutate(source = "MT_virus")
)

# Rename column
names(combined_contam)[names(combined_contam) == "gs"] <- "Row.names"

# Replace "_" with spaces in the entries
combined_contam$Row.names <- gsub("_", " ", combined_contam$Row.names)

write.csv(combined_contam,
          "combined_contaminant_table.csv",
          row.names = FALSE)
