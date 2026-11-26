# Genotype processing

`array_qc_plink.sh` is the PLINK 1.9 QC of the Illumina GSA-24v3 array genotypes (GRCh37, 654,027
variants, 42 people), run before imputation:

| Step | Filter / output |
|---|---|
| Sample missingness | remove samples with > 10% missing calls, then > 3% after variant QC |
| Variant call rate | MAF ≥ 5%: remove > 5% missing; MAF < 5%: remove > 1% missing (626,184 variants pass) |
| Sex check and relatedness | `--check-sex`, `--genome` (PI_HAT = 1 duplicates); flagged samples removed via `IBS_excluded.txt` |
| Genotype PCs | `--pca 10` on the cleaned set (ED Fig. 3a, 3c) |
| Strand and VCFs | strand flip to the GSA-24v3 b37 strand file ([strand.org.uk](https://strand.org.uk/)), per-chromosome bgzipped VCFs for the TOPMed imputation server |

Imputation (TOPMed server: minimac4 1.0.2, Eagle 2.4.1), post-imputation filtering, the merge with the
Turner *et al.* cohort and RFMix local ancestry were run on the imputation server or interactively, and are
described in the Methods rather than scripted here.
