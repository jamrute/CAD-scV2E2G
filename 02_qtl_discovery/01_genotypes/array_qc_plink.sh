#!/bin/bash
# Sample and variant QC of the Illumina GSA-24v3 array genotypes (PLINK 1.9), genotype PCs, strand
# correction and per-chromosome VCFs for upload to the TOPMed imputation server.
# SNPs are on GRCh37 and lifted to GRCh38 by the imputation server. Input: 654,027 variants, 42 people.
# Imputation and post-imputation filtering were done on the TOPMed server / interactively and are not scripted.
#
# Also needed in the working directory:
#   IBS_excluded.txt                  samples removed after the duplicate/sex check (see below)
#   update_build.sh, GSA-24v3-0_A2-b37.strand   strand files and script from https://strand.org.uk/

cd /home/l.paullee/ccdg/analysis/l.paullee/coronary_multiome_Final/Genotyping_Imputation/QC_030323_TOP_Strand

/plink/./plink --keep-allele-order --file ca_multiome --mind 0.10 --recode --out intermediate/ca_multiome_clean_mind
#Exclude samples > 10% missing genoytpe call
#Genoypting call rate 0.991429, no samples removed.

#Exclude genotypes MAF > 5% and > 5% missing genotype call, MAF < 5% and and > 1% missing.
/plink/./plink --keep-allele-order --file intermediate/ca_multiome_clean_mind --maf 0.05 --recode --out intermediate/MAF_greater_5
/plink/./plink --keep-allele-order --file intermediate/ca_multiome_clean_mind --exclude intermediate/MAF_greater_5.map --recode --out intermediate/MAF_less_5
/plink/./plink --keep-allele-order --file intermediate/MAF_greater_5 --geno 0.05 --recode --out intermediate/MAF_greater_5_clean

#12670 variants removed due to missing genotype data (--geno).
/plink/./plink --keep-allele-order --file intermediate/MAF_less_5 --geno 0.01 --recode --out intermediate/MAF_less_5_clean

#15173 variants removed due to missing genotype data (--geno)
/plink/./plink --keep-allele-order --file intermediate/MAF_greater_5_clean --merge intermediate/MAF_less_5_clean.ped intermediate/MAF_less_5_clean.map --recode --out intermediate/GWAS_MAF_clean

#626184 variants pass QC

#Exclude samples > 3% missing genotype call
/plink/./plink --keep-allele-order --file intermediate/GWAS_MAF_clean --mind 0.03 --recode --out intermediate/GWAS_clean2

#Check sex
/plink/./plink --keep-allele-order --file intermediate/GWAS_clean2 --check-sex --out intermediate/GWAS_sex_checking

#Check duplicates
/plink/./plink --keep-allele-order --file intermediate/GWAS_clean2 --genome --out intermediate/duplicates

#PI_Hat = 1 for:
#TWHQ-22-238-T1190 and TWHQ-T1090-21-166 (Identical)
#TWHQ-T1091-21-277 and TWHQ-T1091-21-106 (Identical)

#removing TWHQ-22-238-T1190 and TWHQ-T1091-21-277
#7 TWHQ-22-238-T1190
#13 TWHQ-T1091-21-277
#8 TWHQ-T1090-21-102

/plink/./plink --keep-allele-order --file intermediate/GWAS_clean2 --remove IBS_excluded.txt --recode --out intermediate/GWAS_clean3

#T1190 gender off, and identical to T1090 (TWHQ-T1090-21-166). There's also a second T1090 with a different biological sex TWHQ-T1090-21-102
#In reality probably T1090

#Generate PCA
/plink/./plink --keep-allele-order --file intermediate/GWAS_clean3 --genome --cluster --pca 10 header --out pca/pca

#Generate bfiles
/plink/./plink --keep-allele-order --file intermediate/GWAS_clean3 --out intermediate/to_flip

#Flip strand to correct for TOP strand issues
#https://strand.org.uk/
bash update_build.sh intermediate/to_flip intermediate/GSA-24v3-0_A2-b37.strand ca_multiome_flipped

#Generate chromosome vcfs
for i in 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 X
do
/plink/./plink --keep-allele-order --bfile ca_multiome_flipped --chr $i --recode vcf --out $i.multiome_impute
done

#Bgzip
for i in 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 X
do
/home/TOOLS/tools/bgzip/1.8/bin/./bgzip *.multiome_impute.vcf
done

#