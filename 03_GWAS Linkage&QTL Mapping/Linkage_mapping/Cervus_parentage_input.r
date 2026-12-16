# =============================================================================
# Cervus input for BSF F7 parentage analysis
#
# Input dataset : BSF_F7_geno_1347_4582 (.bed / .bim / .fam)
#                 - 1,347 F7 individuals, 4,582 SNPs
# PLINK version : PLINK v1.9.0-b.7.7 64-bit 
# Filtering QC  : - 490 variants removed due to missing genotype data (--geno 0.01)
#                 - 3,424 variants removed due to minor allele frequency (--maf 0.4)
#                 - 668 variants and 1,347 individuals retained
# Output file   : Cervus_Genotypes_parentage_110926.txt
#                 - Tab-delimited, 1,347 sample rows (+ 1 header row), 1,337 columns
#                   (1 ID column + 668 loci x 2 numeric allele columns: 1/2, 0 = missing)
# =============================================================================

# Step 1: Filter SNPs (MAF >= 0.40, call rate >= 99%) and recode alleles to 1/2
system(paste(plink_path, " --bfile BSF_F7_geno_1347_4582 --maf 0.4 --geno 0.01 --recode 12 --allow-extra-chr --out BSF_F7_parentage"))

# Step 2: Preparing the samples for Cervus (reshape .ped/.map into 2-column-per-SNP format)
ped <- read.table("BSF_F7_parentage.ped", stringsAsFactors = FALSE)
map <- read.table("BSF_F7_parentage.map", stringsAsFactors = FALSE)

# Build header: "ID" followed by each SNP ID repeated twice (Allele 1, Allele 2)
marker_names <- map$V2
header <- c("ID", rep(marker_names, each = 2))

# Extract individual IDs (column 2 of .ped) and paired allele calls (columns 7 to end)
ids <- ped[, 2]
geno <- ped[, 7:ncol(ped)]

cervus_data <- cbind(ID = ids, geno)

# Export tab-delimited genotype matrix for CERVUS v3.0.7
write.table(rbind(header, cervus_data), file = "Cervus_Genotypes_parentage_110926.txt",
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
