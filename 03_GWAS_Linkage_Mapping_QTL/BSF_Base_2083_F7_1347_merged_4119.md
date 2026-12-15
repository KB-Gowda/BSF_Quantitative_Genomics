# Merge and QC Log: `BSF_Base_2083_F7_1347_merged_4119`

- **Start time:** 2026-12-15 12:12:04 AEST
- **End time:** 2026-12-15 12:12:06 AEST
- **Strand flip required during merge:** No

---

## 1. Dataset & Chromosome Summary

| Stage | Fileset Prefix | Individuals (N) | Variants (M) |
| :--- | :--- | :---: | :---: |
| **Input 1: Base** | `BSF_geno_2083_4680` | 2083 | 4680 |
| **Input 2: F7** | `BSF_F7_geno_1347_4582` | 1347 | 4582 |
| **Intermediate: Unfiltered Merge Union** | `BSF_Base_2083_F7_1347_raw_merged` | 3430 | 5135 |
| **Final Output: Post-QC Merged** | `BSF_Base_2083_F7_1347_merged_4119` | **3430** | **4119** |

- **Pre-QC union genotyping rate:** `0.899946` (1,008 cohort-specific SNPs present in only one dataset)
- **Final post-QC total genotyping rate:** `0.996655`

| Chromosome Accession | Numeric Chr | Base Input SNPs | F7 Input SNPs | Final Merged Post-QC SNPs |
| :--- | :---: | :---: | :---: | :---: |
| `NC_051849.1` | 1 | 1052 | 1043 | 928 |
| `NC_051850.1` | 2 | 893 | 870 | 785 |
| `NC_051851.1` | 3 | 820 | 832 | 743 |
| `NC_051852.1` | 4 | 794 | 770 | 693 |
| `NC_051853.1` | 5 | 575 | 542 | 497 |
| `NC_051854.1` | 6 | 421 | 400 | 362 |
| `NC_051855.1` | 7 | 125 | 125 | 111 |

---

## 2. Step 1A Log — Numeric Chromosome Assignment for Base (`BSF_Base2083_numchr.log`)

```text
PLINK v1.9.0-b.7.7 64-bit (22 Oct 2024)
Options in effect:
  --allow-extra-chr
  --bfile BSF_geno_2083_4680
  --make-bed
  --out BSF_Base_2083_F7_1347_merged/temp/BSF_Base2083_numchr
  --update-chr BSF_Base_2083_F7_1347_merged/temp/update_chr_Base2083.txt

Hostname: vln03
Working directory: /gpfs01/v2/Q8229/bsf/Kishor/GWAS
Start time: Tue Dec 15 12:12:05 2026

Random number seed: 1797300725
47916 MB RAM detected; reserving 23958 MB for main workspace.
4680 variants loaded from .bim file.
2083 people (0 males, 0 females, 2083 ambiguous) loaded from .fam.
Ambiguous sex IDs written to
BSF_Base_2083_F7_1347_merged/temp/BSF_Base2083_numchr.nosex .
Using 1 thread (no multithreaded calculations invoked).
Before main variant filters, 2083 founders and 0 nonfounders present.
Calculating allele frequencies... done.
Total genotyping rate is 0.99686.
4680 variants and 2083 people pass filters and QC.
Note: No phenotypes present.
--update-chr: 4680 values updated.
--make-bed to BSF_Base_2083_F7_1347_merged/temp/BSF_Base2083_numchr.bed +
BSF_Base_2083_F7_1347_merged/temp/BSF_Base2083_numchr.bim +
BSF_Base_2083_F7_1347_merged/temp/BSF_Base2083_numchr.fam ... done.

End time: Tue Dec 15 12:12:05 2026
```

---

## 3. Step 1B Log — Numeric Chromosome Assignment for F7 (`BSF_F7_1347_numchr.log`)

```text
PLINK v1.9.0-b.7.7 64-bit (22 Oct 2024)
Options in effect:
  --allow-extra-chr
  --bfile BSF_F7_geno_1347_4582
  --make-bed
  --out BSF_Base_2083_F7_1347_merged/temp/BSF_F7_1347_numchr
  --update-chr BSF_Base_2083_F7_1347_merged/temp/update_chr_F7_1347.txt

Hostname: vln03
Working directory: /gpfs01/v2/Q8229/bsf/Kishor/GWAS
Start time: Tue Dec 15 12:12:05 2026

Random number seed: 1797300725
47916 MB RAM detected; reserving 23958 MB for main workspace.
4582 variants loaded from .bim file.
1347 people (0 males, 0 females, 1347 ambiguous) loaded from .fam.
Ambiguous sex IDs written to
BSF_Base_2083_F7_1347_merged/temp/BSF_F7_1347_numchr.nosex .
Using 1 thread (no multithreaded calculations invoked).
Before main variant filters, 1347 founders and 0 nonfounders present.
Calculating allele frequencies... done.
Total genotyping rate is 0.993682.
4582 variants and 1347 people pass filters and QC.
Note: No phenotypes present.
--update-chr: 4582 values updated.
--make-bed to BSF_Base_2083_F7_1347_merged/temp/BSF_F7_1347_numchr.bed +
BSF_Base_2083_F7_1347_merged/temp/BSF_F7_1347_numchr.bim +
BSF_Base_2083_F7_1347_merged/temp/BSF_F7_1347_numchr.fam ... done.

End time: Tue Dec 15 12:12:05 2026
```

---

## 4. Step 2A Log — Initial PLINK Merge (`BSF_Base_2083_F7_1347_raw_attempt1.log`)

```text
PLINK v1.9.0-b.7.7 64-bit (22 Oct 2024)
Options in effect:
  --bfile BSF_Base_2083_F7_1347_merged/temp/BSF_Base2083_numchr
  --bmerge BSF_Base_2083_F7_1347_merged/temp/BSF_F7_1347_numchr
  --make-bed
  --out BSF_Base_2083_F7_1347_merged/temp/BSF_Base_2083_F7_1347_raw_attempt1

Hostname: vln03
Working directory: /gpfs01/v2/Q8229/bsf/Kishor/GWAS
Start time: Tue Dec 15 12:12:05 2026

Random number seed: 1797300725
47916 MB RAM detected; reserving 23958 MB for main workspace.
2083 people loaded from
BSF_Base_2083_F7_1347_merged/temp/BSF_Base2083_numchr.fam.
1347 people to be merged from
BSF_Base_2083_F7_1347_merged/temp/BSF_F7_1347_numchr.fam.
Of these, 1347 are new, while 0 are present in the base dataset.
4680 markers loaded from
BSF_Base_2083_F7_1347_merged/temp/BSF_Base2083_numchr.bim.
4582 markers to be merged from
BSF_Base_2083_F7_1347_merged/temp/BSF_F7_1347_numchr.bim.
Of these, 455 are new, while 4127 are present in the base dataset.
Performing single-pass merge (3430 people, 5135 variants).
Merged fileset written to
BSF_Base_2083_F7_1347_merged/temp/BSF_Base_2083_F7_1347_raw_attempt1-merge.bed
+
BSF_Base_2083_F7_1347_merged/temp/BSF_Base_2083_F7_1347_raw_attempt1-merge.bim
+
BSF_Base_2083_F7_1347_merged/temp/BSF_Base_2083_F7_1347_raw_attempt1-merge.fam
.
5135 variants loaded from .bim file.
3430 people (0 males, 0 females, 3430 ambiguous) loaded from .fam.
Ambiguous sex IDs written to
BSF_Base_2083_F7_1347_merged/temp/BSF_Base_2083_F7_1347_raw_attempt1.nosex .
Using 1 thread (no multithreaded calculations invoked).
Before main variant filters, 3430 founders and 0 nonfounders present.
Calculating allele frequencies... done.
Total genotyping rate is 0.899946.
5135 variants and 3430 people pass filters and QC.
Note: No phenotypes present.
--make-bed to
BSF_Base_2083_F7_1347_merged/temp/BSF_Base_2083_F7_1347_raw_attempt1.bed +
BSF_Base_2083_F7_1347_merged/temp/BSF_Base_2083_F7_1347_raw_attempt1.bim +
BSF_Base_2083_F7_1347_merged/temp/BSF_Base_2083_F7_1347_raw_attempt1.fam ...
done.

End time: Tue Dec 15 12:12:06 2026
```

---

## 5. Step 3 Log — Final QC Filtering (`BSF_Base_2083_F7_1347_merged_4119.log`)

```text
PLINK v1.9.0-b.7.7 64-bit (22 Oct 2024)
Options in effect:
  --bfile BSF_Base_2083_F7_1347_merged/temp/BSF_Base_2083_F7_1347_raw_merged
  --geno 0.1
  --maf 0.005
  --make-bed
  --out BSF_Base_2083_F7_1347_merged/BSF_Base_2083_F7_1347_merged_4119

Hostname: vln03
Working directory: /gpfs01/v2/Q8229/bsf/Kishor/GWAS
Start time: Tue Dec 15 12:12:06 2026

Random number seed: 1797300726
47916 MB RAM detected; reserving 23958 MB for main workspace.
5135 variants loaded from .bim file.
3430 people (0 males, 0 females, 3430 ambiguous) loaded from .fam.
Ambiguous sex IDs written to
BSF_Base_2083_F7_1347_merged/BSF_Base_2083_F7_1347_merged_4119.nosex .
Using 1 thread (no multithreaded calculations invoked).
Before main variant filters, 3430 founders and 0 nonfounders present.
Calculating allele frequencies... done.
Total genotyping rate is 0.899946.
1008 variants removed due to missing genotype data (--geno).
8 variants removed due to minor allele threshold(s)
(--maf/--max-maf/--mac/--max-mac).
4119 variants and 3430 people pass filters and QC.
Note: No phenotypes present.
--make-bed to
BSF_Base_2083_F7_1347_merged/BSF_Base_2083_F7_1347_merged_4119.bed +
BSF_Base_2083_F7_1347_merged/BSF_Base_2083_F7_1347_merged_4119.bim +
BSF_Base_2083_F7_1347_merged/BSF_Base_2083_F7_1347_merged_4119.fam ... done.

End time: Tue Dec 15 12:12:06 2026
```

---

## 6. Step 4 Log — Post-QC Genotyping Rate Verification (`postQC_check.log`)

```text
PLINK v1.9.0-b.7.7 64-bit (22 Oct 2024)
Options in effect:
  --bfile BSF_Base_2083_F7_1347_merged/BSF_Base_2083_F7_1347_merged_4119
  --freq
  --out BSF_Base_2083_F7_1347_merged/temp/postQC_check

Hostname: vln03
Working directory: /gpfs01/v2/Q8229/bsf/Kishor/GWAS
Start time: Tue Dec 15 12:12:06 2026

Random number seed: 1797300726
47916 MB RAM detected; reserving 23958 MB for main workspace.
4119 variants loaded from .bim file.
3430 people (0 males, 0 females, 3430 ambiguous) loaded from .fam.
Ambiguous sex IDs written to
BSF_Base_2083_F7_1347_merged/temp/postQC_check.nosex .
Using 1 thread (no multithreaded calculations invoked).
Before main variant filters, 3430 founders and 0 nonfounders present.
Calculating allele frequencies... done.
Total genotyping rate is 0.996655.
--freq: Allele frequencies (founders only) written to
BSF_Base_2083_F7_1347_merged/temp/postQC_check.frq .

End time: Tue Dec 15 12:12:06 2026
```
