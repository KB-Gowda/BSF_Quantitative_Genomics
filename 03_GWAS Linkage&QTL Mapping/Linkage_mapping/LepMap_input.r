# ==============================================================================
# CERVUS TO LEP-MAP3: DATA PREPARATION
# ------------------------------------------------------------------------------
# Steps
#   1. Filter Cervus parentage assignments
#   2. Remove 17 ambiguous offspring, re-check family size, name families
#   3. Subset the PLINK data to the kept individuals
#   4. Build the pedigree file
#   5. Mask Mendelian errors
#   6. Export the Lep-MAP3 input file
#   7. Summarise the families
#
# Final dataset: 1,075 individuals (1,001 offspring + 74 parents),
#                37 families (FAM01-FAM37), 4,582 SNPs
# (No --geno missingness filter is applied, to keep as many SNPs as possible.)
# ==============================================================================

library(dplyr)
library(readr)

setwd("C:/Users/jc979567/OneDrive - James Cook University/R_Files_PhD/Data_Analysis/Chapter_3")
plink_path <- "C:/Plink/plink.exe"

# The 17 ambiguous offspring to remove
remove_ids <- c(
  "BSF_F7_T1_01C06", "BSF_F7_T1_01D11", "BSF_F7_T1_03B09", "BSF_F7_T1_03E01",
  "BSF_F7_T1_03H03", "BSF_F7_T2_01A10", "BSF_F7_T2_01H11", "BSF_F7_T2_02H09",
  "BSF_F7_T2_03E09", "BSF_F7_T3_01C10", "BSF_F7_T3_01E01", "BSF_F7_T3_01H04",
  "BSF_F7_T3_01H11", "BSF_F7_T3_02A08", "BSF_F7_T3_02H11", "INS2_053", "INS2_190"
)


# ==============================================================================
# 1. FILTER CERVUS ASSIGNMENTS (trio mismatch <= 40)
# ==============================================================================

cervus_assignments <- read.delim(
  "C:/Users/jc979567/OneDrive - James Cook University/R_Files_PhD/Data_Analysis/Linkage_mapping/Parentage_assignmnet/Cervus_assignments_14092026.txt",
  stringsAsFactors = FALSE
)

consensus_families <- cervus_assignments %>%
  transmute(
    id   = as.character(Offspring.ID),
    dam  = ifelse(Candidate.mother.ID %in% c("", "*", "0", "NA"), NA_character_, as.character(Candidate.mother.ID)),
    sire = ifelse(Candidate.father.ID %in% c("", "*", "0", "NA"), NA_character_, as.character(Candidate.father.ID)),
    mismatch = as.numeric(Trio.loci.mismatching)
  ) %>%
  filter(!is.na(dam) & !is.na(sire), mismatch <= 40) %>%
  mutate(Family_ID = paste(dam, sire, sep = "_"))

cat("Step 1 complete:", nrow(consensus_families), "offspring with a verified sire and dam\n")


# ==============================================================================
# 2. REMOVE 17 OFFSPRING, KEEP FAMILIES WITH >= 10 OFFSPRING, NAME FAMILIES
# ==============================================================================

stopifnot(all(remove_ids %in% consensus_families$id))
write.csv(filter(consensus_families, id %in% remove_ids), "removed_offspring.csv", row.names = FALSE)

consensus_families <- consensus_families %>%
  filter(!id %in% remove_ids) %>%
  group_by(Family_ID) %>%
  filter(n() >= 10) %>%
  ungroup()

# Clean sequential family IDs: FAM01, FAM02, ...
unique_fams <- unique(consensus_families$Family_ID)
fam_mapping <- data.frame(
  Family_ID = unique_fams,
  Clean_FID = sprintf("FAM%02d", seq_along(unique_fams)),
  stringsAsFactors = FALSE
)
consensus_families <- consensus_families %>% left_join(fam_mapping, by = "Family_ID")

write.csv(consensus_families, "cervus_pedigree_verified.csv", row.names = FALSE)
cat("Step 2 complete:", nrow(consensus_families), "offspring in",
    n_distinct(consensus_families$Clean_FID), "families (expected 1001 in 37)\n")
stopifnot(nrow(consensus_families) == 1001, n_distinct(consensus_families$Clean_FID) == 37)


# ==============================================================================
# 3. SUBSET THE PLINK DATA TO THE KEPT INDIVIDUALS
# ==============================================================================

unique_parents <- unique(c(consensus_families$dam, consensus_families$sire))
all_keep_ids   <- unique(c(consensus_families$id, unique_parents))

fam_original <- read.table("BSF_F7_geno_1347_4582.fam", stringsAsFactors = FALSE)
keep_df      <- fam_original[fam_original$V2 %in% all_keep_ids, 1:2]
write.table(keep_df, "keep_cervus_consensus.txt", quote = FALSE, row.names = FALSE,
            col.names = FALSE, sep = "\t")

system(paste(
  plink_path,
  "--bfile BSF_F7_geno_1347_4582",
  "--keep keep_cervus_consensus.txt",
  "--make-bed",
  "--allow-extra-chr",
  "--out BSF_F7_cervus_clean"
))
cat("Step 3 complete: individuals extracted (expected 1075)\n")


# ==============================================================================
# 4. BUILD THE PEDIGREE FILE (ped_lep_map.txt)
# ==============================================================================

sex_data <- read.table("Sex_info.txt", header = FALSE, stringsAsFactors = FALSE, skip = 1)
colnames(sex_data) <- c("ID", "Sex")

plink_fam <- read.table("BSF_F7_cervus_clean.fam", stringsAsFactors = FALSE)
colnames(plink_fam) <- c("FID", "IID", "PAT", "MAT", "SEX", "PHENO")
stopifnot(nrow(plink_fam) == 1075)

ped_lep_map   <- plink_fam
idx_offspring <- match(ped_lep_map$IID, consensus_families$id)
sire_match    <- match(ped_lep_map$IID, consensus_families$sire)
dam_match     <- match(ped_lep_map$IID, consensus_families$dam)

# Family ID for offspring and for their parents
ped_lep_map$FID <- case_when(
  !is.na(idx_offspring) ~ consensus_families$Clean_FID[idx_offspring],
  !is.na(sire_match)    ~ consensus_families$Clean_FID[sire_match],
  !is.na(dam_match)     ~ consensus_families$Clean_FID[dam_match],
  TRUE                  ~ ped_lep_map$IID
)

# Sire and dam of each offspring ("0" for the parents)
ped_lep_map$PAT <- ifelse(!is.na(idx_offspring), consensus_families$sire[idx_offspring], "0")
ped_lep_map$MAT <- ifelse(!is.na(idx_offspring), consensus_families$dam[idx_offspring], "0")

# Sex
sex_idx <- match(ped_lep_map$IID, sex_data$ID)
ped_lep_map$SEX <- ifelse(!is.na(sex_idx), sex_data$Sex[sex_idx], 0)
ped_lep_map$SEX[ped_lep_map$IID %in% consensus_families$sire] <- 1
ped_lep_map$SEX[ped_lep_map$IID %in% consensus_families$dam]  <- 2

write.table(ped_lep_map, "ped_lep_map.txt", sep = "\t", quote = FALSE,
            row.names = FALSE, col.names = FALSE)
cat("Step 4 complete: pedigree file saved\n")


# ==============================================================================
# 5. MASK MENDELIAN ERRORS
# ==============================================================================

# All individuals are put in one temporary family so PLINK checks errors globally
plink_fam_temp <- ped_lep_map
plink_fam_temp$FID <- "FAM01"
write.table(plink_fam_temp, "BSF_F7_cervus_clean.fam", quote = FALSE, row.names = FALSE,
            col.names = FALSE, sep = "\t")

system(paste(plink_path, "--bfile BSF_F7_cervus_clean --mendel --allow-extra-chr --out cervus_mendel_unfiltered"))
system(paste(plink_path, "--bfile BSF_F7_cervus_clean --set-me-missing --make-bed --allow-extra-chr --out cervus_mendel_clean_unfiltered"))
cat("Step 5 complete: Mendelian errors set to missing\n")


# ==============================================================================
# 6. EXPORT THE LEP-MAP3 INPUT FILE
# ==============================================================================

# Restore the true family IDs
ped_lep_map <- read.table("ped_lep_map.txt", stringsAsFactors = FALSE)
write.table(ped_lep_map, "BSF_Cervus_LepMap_unfiltered.fam", sep = "\t", quote = FALSE,
            row.names = FALSE, col.names = FALSE)

file.copy("cervus_mendel_clean_unfiltered.bed", "BSF_Cervus_LepMap_unfiltered.bed", overwrite = TRUE)
file.copy("cervus_mendel_clean_unfiltered.bim", "BSF_Cervus_LepMap_unfiltered.bim", overwrite = TRUE)

system(paste(plink_path, "--bfile BSF_Cervus_LepMap_unfiltered --recode --allow-extra-chr --out BSF_Cervus_LepMap_unfiltered"))

# Read PLINK text files (all columns as character to protect the alleles)
my.ped <- read_table("BSF_Cervus_LepMap_unfiltered.ped", col_names = FALSE,
                     col_types = cols(.default = col_character()))
my.bim <- read_delim("BSF_Cervus_LepMap_unfiltered.bim", delim = "\t",
                     col_names = c("CHR", "markerID", "CM", "POS", "A1", "A2"),
                     trim_ws = TRUE, show_col_types = FALSE)

n_samples <- nrow(my.ped)
n_snps    <- nrow(my.bim)
stopifnot(n_samples == 1075, n_snps == 4582)

colnames(my.ped) <- c("Pop", "Ind", "Father", "Mother", "Sex", "Pheno",
                      as.vector(rbind(my.bim$markerID, paste0(my.bim$markerID, "_2"))))

# Combine the two alleles of each SNP into one genotype code
geno_matrix <- as.matrix(my.ped[, 7:ncol(my.ped)])
geno_codes  <- matrix(NA_character_, nrow = nrow(geno_matrix), ncol = n_snps)
for (i in seq_len(n_snps)) {
  geno_codes[, i] <- paste0(geno_matrix[, 2 * i - 1], geno_matrix[, 2 * i])
}
colnames(geno_codes) <- my.bim$markerID

my.genos <- as.data.frame(t(geno_codes), stringsAsFactors = FALSE) %>%
  mutate(markerID = rownames(.)) %>%
  select(markerID, everything())
rownames(my.genos) <- NULL
colnames(my.genos)[-1] <- my.ped$Ind

my.genos <- my.bim %>%
  select(CHR, markerID, POS, A1, A2) %>%
  left_join(my.genos, by = "markerID")

individuals <- my.ped$Ind

# Convert genotypes to the 10-value likelihood format
for (id in individuals) {
  my.genos[[id]] <- case_when(
    my.genos[[id]] == paste0(my.genos$A1, my.genos$A1) ~ "1 0 0 0 0 0 0 0 0 0",
    my.genos[[id]] == paste0(my.genos$A1, my.genos$A2) ~ "0 1 0 0 0 0 0 0 0 0",
    my.genos[[id]] == paste0(my.genos$A2, my.genos$A1) ~ "0 1 0 0 0 0 0 0 0 0",
    my.genos[[id]] == paste0(my.genos$A2, my.genos$A2) ~ "0 0 0 0 1 0 0 0 0 0",
    TRUE ~ "0 0 0 0 0 0 0 0 0 0"                       # missing
  )
}

lep_geno <- my.genos %>%
  select(CHR, POS, all_of(individuals)) %>%
  mutate(CHR = as.character(CHR), POS = as.character(POS))

# Pedigree header rows (6 rows) that sit above the genotypes
ped_rows <- as.data.frame(
  t(my.ped[, c("Pop", "Ind", "Father", "Mother", "Sex", "Pheno")]),
  stringsAsFactors = FALSE
)
ped_rows <- cbind(CHR = rep("CHR", 6), POS = rep("POS", 6), ped_rows)
colnames(ped_rows)[3:ncol(ped_rows)] <- individuals
ped_rows <- ped_rows %>% mutate(CHR = as.character(CHR), POS = as.character(POS))

lepmap_input <- bind_rows(as_tibble(ped_rows), as_tibble(lep_geno))

out_name <- paste0("LepMap_WholeDataset_N_", n_samples, "_SNPs_", n_snps, "_UNFILTERED.txt")
write_delim(lepmap_input, out_name, delim = "\t", col_names = FALSE, quote = "none")
cat("Step 6 complete: Lep-MAP3 input written to", out_name, "\n")


# ==============================================================================
# 7. FAMILY SUMMARY
# ==============================================================================

colnames(ped_lep_map) <- c("FID", "IID", "PAT", "MAT", "SEX", "PHENO")

family_summary <- ped_lep_map %>%
  filter(PAT != "0" & MAT != "0") %>%
  group_by(FID, PAT, MAT) %>%
  summarise(Number_of_Offspring = n(), .groups = "drop") %>%
  arrange(FID) %>%
  rename(Family_ID = FID, Father = PAT, Mother = MAT)

print(family_summary, n = nrow(family_summary))
cat("\nFamilies:", nrow(family_summary), "| Offspring:", sum(family_summary$Number_of_Offspring),
    "| Smallest family:", min(family_summary$Number_of_Offspring), "\n")
cat("Final Lep-MAP3 input file:", out_name, "\n")
