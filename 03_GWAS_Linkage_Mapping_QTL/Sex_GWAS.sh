#!/bin/bash

# =============================================================================
# SEX GWAS, F7 adults: fastGWA-GLMM (binary sex, sparse GRM, all 7 chr)
# Output folder: Sex_GWAS_F7_fastGWA/
#   BSF_F7_geno_1347_4582.bed / .bim / .fam    1,347 F7 individuals, 4,582 SNPs
#   Adults.txt                                 FID IID of the adults
#   Pheno_sex.txt                              Sample_Id  Sex (header; 1 = male, 2 = female)
#
# GCTA phenotype: male = 1, female = 0 (positive BETA = allele more frequent in males)
# =============================================================================

cd /gpfs01/v2/Q8229/bsf/Kishor/GWAS || exit 1

# ----------------------------------------------------------------------------
# STEP 0. Folder structure
# ----------------------------------------------------------------------------
mkdir -p Sex_GWAS_F7_fastGWA/01_inputs
mkdir -p Sex_GWAS_F7_fastGWA/02_grm
mkdir -p Sex_GWAS_F7_fastGWA/03_gwas
mkdir -p Sex_GWAS_F7_fastGWA/04_tables

# ----------------------------------------------------------------------------
# STEP 1. Verify inputs
# ----------------------------------------------------------------------------
ls -l /gpfs01/v2/Q8229/bsf/Kishor/GWAS/gcta-1.95.4-linux-x86_64/gcta64
head -3 BSF_F7_geno_1347_4582.bim
awk '{print "bim chromosome", $1}' BSF_F7_geno_1347_4582.bim | sort | uniq -c
head -3 BSF_F7_geno_1347_4582.fam
wc -l BSF_F7_geno_1347_4582.fam Adults.txt Pheno_sex.txt
awk 'NR>1 {print "Pheno_sex code", $2}' Pheno_sex.txt | sort | uniq -c

# ----------------------------------------------------------------------------
# STEP 2. Numeric chromosome codes (NC_051849 = Chr 1 ... NC_051855 = Chr 7)
# ----------------------------------------------------------------------------
awk '{
  n = split($2, a, "_")
  chr = 0
  if (a[1] == "NC" && n >= 3) {
    chr = int(a[2]) - 51848
    if (chr < 1 || chr > 7) chr = 0
  }
  print $2, chr
}' BSF_F7_geno_1347_4582.bim > Sex_GWAS_F7_fastGWA/01_inputs/update_chr_F7.txt

awk '{print "mapped chromosome", $2}' Sex_GWAS_F7_fastGWA/01_inputs/update_chr_F7.txt | sort | uniq -c

if awk '$2==0' Sex_GWAS_F7_fastGWA/01_inputs/update_chr_F7.txt | grep -q .; then
  echo "STOP: some SNP names did not map to chromosomes 1-7. Check the .bim SNP names."
  exit 1
fi

/gpfs01/apps/u26apps.sif plink1.9 --bfile BSF_F7_geno_1347_4582 \
      --allow-extra-chr \
      --update-chr Sex_GWAS_F7_fastGWA/01_inputs/update_chr_F7.txt \
      --make-bed \
      --out Sex_GWAS_F7_fastGWA/01_inputs/BSF_F7_numericchr

# ----------------------------------------------------------------------------
# STEP 3. Sex phenotype: adults with valid sex code in genotype data (male=1, female=0)
# ----------------------------------------------------------------------------
awk 'FNR==1 {f++}
     f==1 {ad[$2]=1; next}
     f==2 {if (FNR>1 && ($2==1 || $2==2)) sx[$1]=$2; next}
     ($2 in ad) && ($2 in sx) {print $1, $2, sx[$2]}' \
    Adults.txt Pheno_sex.txt Sex_GWAS_F7_fastGWA/01_inputs/BSF_F7_numericchr.fam \
    > Sex_GWAS_F7_fastGWA/01_inputs/sex_adults_FID_IID_code.txt

awk '{print $1, $2, 2-$3}' Sex_GWAS_F7_fastGWA/01_inputs/sex_adults_FID_IID_code.txt \
    > Sex_GWAS_F7_fastGWA/01_inputs/pheno_sex_gcta_0_1.txt

wc -l Sex_GWAS_F7_fastGWA/01_inputs/pheno_sex_gcta_0_1.txt
awk '{print "Sex code", $3, "(1 = male, 2 = female)"}' Sex_GWAS_F7_fastGWA/01_inputs/sex_adults_FID_IID_code.txt | sort | uniq -c
awk '{print "GCTA phenotype", $3}' Sex_GWAS_F7_fastGWA/01_inputs/pheno_sex_gcta_0_1.txt | sort | uniq -c

# ----------------------------------------------------------------------------
# STEP 4. SNP QC on all 1,347 individuals
# ----------------------------------------------------------------------------
/gpfs01/apps/u26apps.sif plink1.9 --bfile Sex_GWAS_F7_fastGWA/01_inputs/BSF_F7_numericchr \
      --geno 0.1 \
      --maf 0.005 \
      --make-bed \
      --out Sex_GWAS_F7_fastGWA/01_inputs/BSF_F7_QC

# ----------------------------------------------------------------------------
# STEP 5. LD pruning and significance thresholds (all 7 chromosomes)
# ----------------------------------------------------------------------------
/gpfs01/apps/u26apps.sif plink1.9 --bfile Sex_GWAS_F7_fastGWA/01_inputs/BSF_F7_QC \
      --indep-pairwise 50 5 0.5 \
      --out Sex_GWAS_F7_fastGWA/01_inputs/BSF_F7_QC_ldpruned_r2_0.5

awk 'END { printf "M_eff %d\nGenome_wide_p %.3e\nSuggestive_p %.3e\n", NR, 0.05/NR, 1/NR }' \
    Sex_GWAS_F7_fastGWA/01_inputs/BSF_F7_QC_ldpruned_r2_0.5.prune.in \
    > Sex_GWAS_F7_fastGWA/04_tables/thresholds_sex_gwas.txt
cat Sex_GWAS_F7_fastGWA/04_tables/thresholds_sex_gwas.txt

# ----------------------------------------------------------------------------
# STEP 6. GRM from all 1,347 individuals (all 7 chromosomes): dense -> sparse 0.05
# ----------------------------------------------------------------------------
/gpfs01/v2/Q8229/bsf/Kishor/GWAS/gcta-1.95.4-linux-x86_64/gcta64 \
    --bfile Sex_GWAS_F7_fastGWA/01_inputs/BSF_F7_QC \
    --autosome --autosome-num 7 \
    --make-grm \
    --thread-num 4 \
    --out Sex_GWAS_F7_fastGWA/02_grm/F7_GRM_dense

/gpfs01/v2/Q8229/bsf/Kishor/GWAS/gcta-1.95.4-linux-x86_64/gcta64 \
    --grm Sex_GWAS_F7_fastGWA/02_grm/F7_GRM_dense \
    --make-bK-sparse 0.05 \
    --out Sex_GWAS_F7_fastGWA/02_grm/F7_GRM_sparse_0.05

# ----------------------------------------------------------------------------
# STEP 7. fastGWA-GLMM (binary sex, no covariates, all 7 chromosomes)
# ----------------------------------------------------------------------------
/gpfs01/v2/Q8229/bsf/Kishor/GWAS/gcta-1.95.4-linux-x86_64/gcta64 \
    --bfile Sex_GWAS_F7_fastGWA/01_inputs/BSF_F7_QC \
    --grm-sparse Sex_GWAS_F7_fastGWA/02_grm/F7_GRM_sparse_0.05 \
    --fastGWA-mlm-binary \
    --pheno Sex_GWAS_F7_fastGWA/01_inputs/pheno_sex_gcta_0_1.txt \
    --thread-num 4 \
    --out Sex_GWAS_F7_fastGWA/03_gwas/sex_fastGWA_GLMM \
    > Sex_GWAS_F7_fastGWA/03_gwas/sex_fastGWA_GLMM.runlog 2>&1

tail -n 12 Sex_GWAS_F7_fastGWA/03_gwas/sex_fastGWA_GLMM.runlog

# ----------------------------------------------------------------------------
# STEP 8. Lambda GC (overall + Chr 1 to Chr 7), converged SNPs only
# ----------------------------------------------------------------------------
lambda_line_fastgwa () {
  printf "%-60s" "$1"
  for C in all 1 2 3 4 5 6 7; do
    awk -v c=$C 'NR==1 {for (i=1; i<=NF; i++) {if ($i=="CHR") k=i; if ($i=="BETA") b=i; if ($i=="SE") s=i; if ($i=="CONVERGE") cv=i}; next}
                 (c=="all" || $k==c) && (!cv || $cv==1) && $b!="NA" && $s!="NA" && ($s+0)>0 {print ($b/$s)^2}' "$1" | sort -n | \
    awk '{a[NR]=$1} END{if(NR>0){m=(NR%2?a[(NR+1)/2]:(a[NR/2]+a[NR/2+1])/2); printf " %7.3f", m/0.4549364} else printf "      NA"}'
  done
  echo
}

echo "file                                                          overall    Chr1    Chr2    Chr3    Chr4    Chr5    Chr6    Chr7" \
    > Sex_GWAS_F7_fastGWA/04_tables/sex_fastGWA_lambda_GC.txt
lambda_line_fastgwa Sex_GWAS_F7_fastGWA/03_gwas/sex_fastGWA_GLMM.fastGWA \
    >> Sex_GWAS_F7_fastGWA/04_tables/sex_fastGWA_lambda_GC.txt
cat Sex_GWAS_F7_fastGWA/04_tables/sex_fastGWA_lambda_GC.txt

# ----------------------------------------------------------------------------
# STEP 9. Result tables (converged SNPs only: CONVERGE == 1)
# ----------------------------------------------------------------------------
{ head -n 1 Sex_GWAS_F7_fastGWA/03_gwas/sex_fastGWA_GLMM.fastGWA
  awk 'NR==1 {for (i=1; i<=NF; i++) {if ($i=="P") c=i; if ($i=="CONVERGE") cv=i}; next}
       (!cv || $cv==1) && $c!="NA" && $c!="nan" && $c!="-nan" {print $c "\t" $0}' \
      Sex_GWAS_F7_fastGWA/03_gwas/sex_fastGWA_GLMM.fastGWA \
      | sort -g -k1,1 | head -n 20 | cut -f2-
} > Sex_GWAS_F7_fastGWA/04_tables/sex_fastGWA_top20.tsv

{ echo -e "$(head -n 1 Sex_GWAS_F7_fastGWA/03_gwas/sex_fastGWA_GLMM.fastGWA)\tsignificance"
  awk -v g="$(awk '/Genome_wide_p/ {print $2}' Sex_GWAS_F7_fastGWA/04_tables/thresholds_sex_gwas.txt)" \
      -v s="$(awk '/Suggestive_p/ {print $2}' Sex_GWAS_F7_fastGWA/04_tables/thresholds_sex_gwas.txt)" \
      'NR==1 {for (i=1; i<=NF; i++) {if ($i=="P") c=i; if ($i=="CONVERGE") cv=i}; next}
       (!cv || $cv==1) && $c!="NA" && $c!="nan" && $c!="-nan" && $c < s {print $c "\t" $0 "\t" (($c < g) ? "GENOME_WIDE" : "suggestive")}' \
      Sex_GWAS_F7_fastGWA/03_gwas/sex_fastGWA_GLMM.fastGWA \
      | sort -g -k1,1 | cut -f2-
} > Sex_GWAS_F7_fastGWA/04_tables/sex_fastGWA_SNPs_passing_thresholds.tsv

cat Sex_GWAS_F7_fastGWA/04_tables/sex_fastGWA_top20.tsv
echo "SNPs below suggestive threshold (converged): $(( $(wc -l < Sex_GWAS_F7_fastGWA/04_tables/sex_fastGWA_SNPs_passing_thresholds.tsv) - 1 ))"

echo "Done. Clean 0-PC Sex GWAS outputs are in Sex_GWAS_F7_fastGWA/"
