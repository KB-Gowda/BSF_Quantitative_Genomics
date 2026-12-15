#!/bin/bash
# =============================================================================
# LSA (Adj_SurfaceArea) GWAS — Chromosomes 1 to 6 ONLY (Chr 7 excluded)
# Input merged dataset: BSF_Base_2083_F7_1347_merged/BSF_Base_2083_F7_1347_merged_4119
# Model: GCTA --mlma, Population covariate + 3 autosomal PCs
# =============================================================================

cd /gpfs01/v2/Q8229/bsf/Kishor/GWAS || exit 1

# ----------------------------------------------------------------------------
# STEP 0. Create output folders
# ----------------------------------------------------------------------------
mkdir -p LSA_GWAS/01_inputs_pcs
mkdir -p LSA_GWAS/02_combined_Base_2083_F7_1347
mkdir -p LSA_GWAS/03_Base_2083_only
mkdir -p LSA_GWAS/04_F7_1347_only
mkdir -p LSA_GWAS/05_tables

# ----------------------------------------------------------------------------
# STEP A. Verify input merged dataset chromosome and sample counts
# ----------------------------------------------------------------------------
awk '{print "Chr", $1}' BSF_Base_2083_F7_1347_merged/BSF_Base_2083_F7_1347_merged_4119.bim | sort | uniq -c
wc -l BSF_Base_2083_F7_1347_merged/BSF_Base_2083_F7_1347_merged_4119.bim \
      BSF_Base_2083_F7_1347_merged/BSF_Base_2083_F7_1347_merged_4119.fam

# ----------------------------------------------------------------------------
# STEP B. Covariate, keep and LSA (Adj_SurfaceArea) phenotype files
# ----------------------------------------------------------------------------
awk -F',' '
  NR==1 { for (i=1; i<=NF; i++) { h=$i; gsub(/"/, "", h); gsub(/\r/, "", h); col[h]=i } next }
  {
    id=$col["Sample_Id"];   gsub(/"/, "", id)
    pop=$col["Population"]; gsub(/"/, "", pop)
    print id "\t" pop "\t" $col["Adj_SurfaceArea"]
  }' FwdBwd_adjusted_phenotypes.csv \
  > LSA_GWAS/01_inputs_pcs/LSA_extracted.tsv

awk 'FNR==1 {f++}
     f==1 {pop[$2]="Base"; next}
     f==2 {pop[$2]="F7"; next}
     ($2 in pop) {print $1, $2, pop[$2]}' \
    BSF_geno_2083_4680.fam \
    BSF_F7_geno_1347_4582.fam \
    BSF_Base_2083_F7_1347_merged/BSF_Base_2083_F7_1347_merged_4119.fam \
    > LSA_GWAS/01_inputs_pcs/covar_pop_Base_2083_F7_1347.txt

awk '$3=="Base" {print $1, $2}' LSA_GWAS/01_inputs_pcs/covar_pop_Base_2083_F7_1347.txt \
    > LSA_GWAS/01_inputs_pcs/keep_Base_2083.txt

awk '$3=="F7" {print $1, $2}' LSA_GWAS/01_inputs_pcs/covar_pop_Base_2083_F7_1347.txt \
    > LSA_GWAS/01_inputs_pcs/keep_F7_1347.txt

awk -F'[ \t]+' 'FNR==NR { fid[$2]=$1; next }
     ($1 in fid) && $3!="NA" && $3!="" { print fid[$1], $1, $3 }' \
    BSF_Base_2083_F7_1347_merged/BSF_Base_2083_F7_1347_merged_4119.fam \
    LSA_GWAS/01_inputs_pcs/LSA_extracted.tsv \
    > LSA_GWAS/01_inputs_pcs/pheno_Adj_SurfaceArea_Base_2083_F7_1347.txt

wc -l LSA_GWAS/01_inputs_pcs/covar_pop_Base_2083_F7_1347.txt \
      LSA_GWAS/01_inputs_pcs/keep_Base_2083.txt \
      LSA_GWAS/01_inputs_pcs/keep_F7_1347.txt \
      LSA_GWAS/01_inputs_pcs/pheno_Adj_SurfaceArea_Base_2083_F7_1347.txt

# ----------------------------------------------------------------------------
# STEP 1. LD pruning on Chromosomes 1 to 6 only (r2 0.5, window 50, step 5)
# ----------------------------------------------------------------------------
/gpfs01/apps/u26apps.sif plink1.9 \
      --bfile BSF_Base_2083_F7_1347_merged/BSF_Base_2083_F7_1347_merged_4119 \
      --not-chr 7 \
      --indep-pairwise 50 5 0.5 \
      --out LSA_GWAS/01_inputs_pcs/BSF_Base_2083_F7_1347_chr1to6_ldpruned_r2_0.5

wc -l LSA_GWAS/01_inputs_pcs/BSF_Base_2083_F7_1347_chr1to6_ldpruned_r2_0.5.prune.in

# ----------------------------------------------------------------------------
# STEP 2. Autosomal PCs (Chr 1-6): Combined (3,430), Base (2,083), and F7 (1,347)
# ----------------------------------------------------------------------------
/gpfs01/apps/u26apps.sif plink1.9 \
      --bfile BSF_Base_2083_F7_1347_merged/BSF_Base_2083_F7_1347_merged_4119 \
      --extract LSA_GWAS/01_inputs_pcs/BSF_Base_2083_F7_1347_chr1to6_ldpruned_r2_0.5.prune.in \
      --pca 3 \
      --out LSA_GWAS/01_inputs_pcs/PCA_Base_2083_F7_1347_combined_chr1to6_3PC

/gpfs01/apps/u26apps.sif plink1.9 \
      --bfile BSF_Base_2083_F7_1347_merged/BSF_Base_2083_F7_1347_merged_4119 \
      --keep LSA_GWAS/01_inputs_pcs/keep_Base_2083.txt \
      --extract LSA_GWAS/01_inputs_pcs/BSF_Base_2083_F7_1347_chr1to6_ldpruned_r2_0.5.prune.in \
      --pca 3 \
      --out LSA_GWAS/01_inputs_pcs/PCA_Base_2083_only_chr1to6_3PC

/gpfs01/apps/u26apps.sif plink1.9 \
      --bfile BSF_Base_2083_F7_1347_merged/BSF_Base_2083_F7_1347_merged_4119 \
      --keep LSA_GWAS/01_inputs_pcs/keep_F7_1347.txt \
      --extract LSA_GWAS/01_inputs_pcs/BSF_Base_2083_F7_1347_chr1to6_ldpruned_r2_0.5.prune.in \
      --pca 3 \
      --out LSA_GWAS/01_inputs_pcs/PCA_F7_1347_only_chr1to6_3PC

# ----------------------------------------------------------------------------
# STEP 3. PRIMARY LSA GWAS: Combined (Base 2,083 + F7 1,347), Chr 1-6, MLMA + Pop + 3 PCs
# ----------------------------------------------------------------------------
/gpfs01/v2/Q8229/bsf/Kishor/GWAS/gcta-1.95.4-linux-x86_64/gcta64 \
    --mlma \
    --bfile BSF_Base_2083_F7_1347_merged/BSF_Base_2083_F7_1347_merged_4119 \
    --autosome --autosome-num 6 \
    --pheno LSA_GWAS/01_inputs_pcs/pheno_Adj_SurfaceArea_Base_2083_F7_1347.txt \
    --covar LSA_GWAS/01_inputs_pcs/covar_pop_Base_2083_F7_1347.txt \
    --qcovar LSA_GWAS/01_inputs_pcs/PCA_Base_2083_F7_1347_combined_chr1to6_3PC.eigenvec \
    --thread-num 4 \
    --out LSA_GWAS/02_combined_Base_2083_F7_1347/LSA_Base_2083_F7_1347_combined_chr1to6_mlma_3PC \
    > LSA_GWAS/02_combined_Base_2083_F7_1347/LSA_Base_2083_F7_1347_combined_chr1to6_mlma_3PC.runlog 2>&1

# ----------------------------------------------------------------------------
# STEP 4. Population-wise LSA GWAS: Base-only (2,083) and F7-only (1,347), Chr 1-6, MLMA + 3 PCs
# ----------------------------------------------------------------------------
/gpfs01/v2/Q8229/bsf/Kishor/GWAS/gcta-1.95.4-linux-x86_64/gcta64 \
    --mlma \
    --bfile BSF_Base_2083_F7_1347_merged/BSF_Base_2083_F7_1347_merged_4119 \
    --keep LSA_GWAS/01_inputs_pcs/keep_Base_2083.txt \
    --autosome --autosome-num 6 \
    --pheno LSA_GWAS/01_inputs_pcs/pheno_Adj_SurfaceArea_Base_2083_F7_1347.txt \
    --qcovar LSA_GWAS/01_inputs_pcs/PCA_Base_2083_only_chr1to6_3PC.eigenvec \
    --thread-num 4 \
    --out LSA_GWAS/03_Base_2083_only/LSA_Base_2083_only_chr1to6_mlma_3PC \
    > LSA_GWAS/03_Base_2083_only/LSA_Base_2083_only_chr1to6_mlma_3PC.runlog 2>&1

/gpfs01/v2/Q8229/bsf/Kishor/GWAS/gcta-1.95.4-linux-x86_64/gcta64 \
    --mlma \
    --bfile BSF_Base_2083_F7_1347_merged/BSF_Base_2083_F7_1347_merged_4119 \
    --keep LSA_GWAS/01_inputs_pcs/keep_F7_1347.txt \
    --autosome --autosome-num 6 \
    --pheno LSA_GWAS/01_inputs_pcs/pheno_Adj_SurfaceArea_Base_2083_F7_1347.txt \
    --qcovar LSA_GWAS/01_inputs_pcs/PCA_F7_1347_only_chr1to6_3PC.eigenvec \
    --thread-num 4 \
    --out LSA_GWAS/04_F7_1347_only/LSA_F7_1347_only_chr1to6_mlma_3PC \
    > LSA_GWAS/04_F7_1347_only/LSA_F7_1347_only_chr1to6_mlma_3PC.runlog 2>&1

# ----------------------------------------------------------------------------
# STEP 5. Significance thresholds from M_eff (Chr 1-6 pruned SNP count)
# ----------------------------------------------------------------------------
awk 'END { printf "M_eff %d\nGenome_wide_p %.3e\nSuggestive_p %.3e\n", NR, 0.05/NR, 1/NR }' \
    LSA_GWAS/01_inputs_pcs/BSF_Base_2083_F7_1347_chr1to6_ldpruned_r2_0.5.prune.in \
    > LSA_GWAS/05_tables/thresholds_LSA_Base_2083_F7_1347_chr1to6.txt
cat LSA_GWAS/05_tables/thresholds_LSA_Base_2083_F7_1347_chr1to6.txt

# ----------------------------------------------------------------------------
# STEP 6. Lambda GC (overall + Chr 1 to Chr 6) for Combined, Base, and F7
# ----------------------------------------------------------------------------
lambda_line () {
  printf "%-82s" "$1"
  for C in all 1 2 3 4 5 6; do
    awk -v c=$C 'NR>1 && (c=="all" || $1==c) && $8!="inf" && $8!="nan" && $8!="-nan" && ($8+0)>0 {print ($7/$8)^2}' "$1" | sort -n | \
    awk '{a[NR]=$1} END{if(NR>0){m=(NR%2?a[(NR+1)/2]:(a[NR/2]+a[NR/2+1])/2); printf " %7.3f", m/0.4549364} else printf "      NA"}'
  done
  echo
}

echo "file                                                                                overall    Chr1    Chr2    Chr3    Chr4    Chr5    Chr6" \
    > LSA_GWAS/05_tables/LSA_Base_2083_F7_1347_chr1to6_lambda_GC.txt
lambda_line LSA_GWAS/02_combined_Base_2083_F7_1347/LSA_Base_2083_F7_1347_combined_chr1to6_mlma_3PC.mlma \
    >> LSA_GWAS/05_tables/LSA_Base_2083_F7_1347_chr1to6_lambda_GC.txt
lambda_line LSA_GWAS/03_Base_2083_only/LSA_Base_2083_only_chr1to6_mlma_3PC.mlma \
    >> LSA_GWAS/05_tables/LSA_Base_2083_F7_1347_chr1to6_lambda_GC.txt
lambda_line LSA_GWAS/04_F7_1347_only/LSA_F7_1347_only_chr1to6_mlma_3PC.mlma \
    >> LSA_GWAS/05_tables/LSA_Base_2083_F7_1347_chr1to6_lambda_GC.txt

cat LSA_GWAS/05_tables/LSA_Base_2083_F7_1347_chr1to6_lambda_GC.txt

# ----------------------------------------------------------------------------
# STEP 7. Top 50 hits (Combined, Base, F7), Replication Table & Threshold Hits
# ----------------------------------------------------------------------------
{ echo -e "Chr\tSNP\tbp\tA1\tA2\tFreq\tb\tse\tp"
  awk 'NR>1 && $9!="nan" && $9!="-nan" && $8!="inf" && ($8+0)>0' \
      LSA_GWAS/02_combined_Base_2083_F7_1347/LSA_Base_2083_F7_1347_combined_chr1to6_mlma_3PC.mlma \
      | sort -g -k9,9 | head -n 50
} > LSA_GWAS/05_tables/LSA_Base_2083_F7_1347_combined_chr1to6_top50_hits.tsv

{ echo -e "Chr\tSNP\tbp\tA1\tA2\tFreq\tb\tse\tp"
  awk 'NR>1 && $9!="nan" && $9!="-nan" && $8!="inf" && ($8+0)>0' \
      LSA_GWAS/03_Base_2083_only/LSA_Base_2083_only_chr1to6_mlma_3PC.mlma \
      | sort -g -k9,9 | head -n 50
} > LSA_GWAS/05_tables/LSA_Base_2083_only_chr1to6_top50_hits.tsv

{ echo -e "Chr\tSNP\tbp\tA1\tA2\tFreq\tb\tse\tp"
  awk 'NR>1 && $9!="nan" && $9!="-nan" && $8!="inf" && ($8+0)>0' \
      LSA_GWAS/04_F7_1347_only/LSA_F7_1347_only_chr1to6_mlma_3PC.mlma \
      | sort -g -k9,9 | head -n 50
} > LSA_GWAS/05_tables/LSA_F7_1347_only_chr1to6_top50_hits.tsv

{ echo -e "p_combined\tChr\tSNP\tbp\tMAF\tb_combined\tse_combined\tb_Base_2083\tp_Base_2083\tb_F7_1347\tp_F7_1347\tdirection_consistent"
  awk -v OFS='\t' '
    FNR==1 {f++; next}
    $9=="nan"||$9=="-nan"||$8=="inf"||$8=="nan"||$8=="-nan" {next}
    f==1 {bb[$2]=$7; pb[$2]=$9}
    f==2 {bf[$2]=$7; pf[$2]=$9}
    f==3 {
      b1=($2 in bb)?bb[$2]:"NA"; p1=($2 in bb)?pb[$2]:"NA"
      b2=($2 in bf)?bf[$2]:"NA"; p2=($2 in bf)?pf[$2]:"NA"
      s="NA"
      if (b1!="NA" && b2!="NA") s=($7*b1>0 && $7*b2>0)?"yes":"NO"
      print $9,$1,$2,$3,$6,$7,$8,b1,p1,b2,p2,s
    }' \
    LSA_GWAS/03_Base_2083_only/LSA_Base_2083_only_chr1to6_mlma_3PC.mlma \
    LSA_GWAS/04_F7_1347_only/LSA_F7_1347_only_chr1to6_mlma_3PC.mlma \
    LSA_GWAS/02_combined_Base_2083_F7_1347/LSA_Base_2083_F7_1347_combined_chr1to6_mlma_3PC.mlma \
    | sort -g -k1,1 | head -n 50
} > LSA_GWAS/05_tables/LSA_Base_2083_F7_1347_chr1to6_top50_replication.tsv

{ echo -e "Chr\tSNP\tbp\tA1\tA2\tFreq\tb\tse\tp\tsignificance"
  awk -v OFS='\t' \
      -v g="$(awk '/Genome_wide_p/ {print $2}' LSA_GWAS/05_tables/thresholds_LSA_Base_2083_F7_1347_chr1to6.txt)" \
      -v s="$(awk '/Suggestive_p/ {print $2}' LSA_GWAS/05_tables/thresholds_LSA_Base_2083_F7_1347_chr1to6.txt)" \
      'NR>1 && $9!="nan" && $9!="-nan" && $9<s {print $0, ($9<g)?"GENOME_WIDE":"suggestive"}' \
      LSA_GWAS/02_combined_Base_2083_F7_1347/LSA_Base_2083_F7_1347_combined_chr1to6_mlma_3PC.mlma \
      | sort -g -k9,9
} > LSA_GWAS/05_tables/LSA_Base_2083_F7_1347_combined_chr1to6_SNPs_passing_thresholds.tsv

echo "Done. All LSA_GWAS tables are in LSA_GWAS/05_tables/"
