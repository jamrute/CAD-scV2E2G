# Single-cell variant-to-enhancer-to-gene map for coronary artery disease

Code accompanying Amrute, Lee, Eres, Yamawaki *et al.*, *Nature* (2026).

This repository holds the analysis code for a single-cell variant-to-enhancer-to-gene (scV2E2G) map of
the human coronary artery: paired snRNA/snATAC Multiome profiling of 126,804 nuclei from 44 coronary
arteries, single-cell chromatin accessibility in 88 donors with caQTL mapping in up to 79 genotyped donors, arrayed CRISPRi Perturb-seq in HCASMCs, and
genome-wide Hi-C in 15 coronary arteries.

## Repository organization

| Module | Contents | Main figures |
|---|---|---|
| [`01_multiome/`](01_multiome) | Multiome QC, ArchR/Seurat integration, peak calling, scE2G enhancer–gene links, LDSC heritability, SMC/EC cell states and the FMC program | Fig. 1; ED 1, 2, 5 |
| [`02_qtl_discovery/`](02_qtl_discovery) | Genotype processing, pseudobulk RASQUAL caQTLs, multiple-testing calibration, single-cell dynamic (FMC-interaction) caQTLs | Fig. 2; ED 3, 4, 6 |
| [`03_perturbseq/`](03_perturbseq) | Arrayed CRISPRi Perturb-seq: Mixscape, pseudobulk DE, fgsea, cNMF programs, TF activity, convergent program, CRISPRi validation | Fig. 3; ED 8, 9 |
| [`04_hic/`](04_hic) | nf-core/hic processing, resolution inference, loop calling, QC, regulatory mosaics, CTCF allelic analyses, HiChIP | Fig. 4, 5; ED 10 |

Shared infrastructure:

```
config/      paths.yaml + params.yaml  (all thresholds used in the paper, in one place)
R/           small helpers (config loader, FMC score, plot theme)
envs/        conda environment files, one per software stack
resources/   primer/probe tables, gene sets, sample sheets
docs/        DATA.md
figures/     FIGURE_MAP.md — every panel mapped to the script that makes it
tests/       simulation tests for the statistical reference implementations
```

## How to read this repository

Every script carries one of these labels; each module README gives the label for every step:

- **original** — the script as run for the paper. Paths are the authors' cluster paths and are kept
  verbatim so the record matches what was executed.
- **original (cleaned)** — the code that was run, with exploratory sections and dead code removed, steps
  renamed in run order and file paths between steps made consistent. The model and parameters are
  unchanged (`02_qtl_discovery/07_dynamic_caqtl`).
- **`*.reference.*`** — a clean implementation written from the Methods, for steps whose original script is
  not yet in this repository. These reproduce the described procedure but are **not** the code that produced
  the published numbers; they are replaced as original scripts arrive.
- **external** — analysis run with a published workflow; the directory README records the version, config and
  parameters rather than duplicating upstream code
  ([scE2G](https://github.com/EngreitzLab/scE2G), [cNMF](https://github.com/dylkot/cNMF),
  [nf-core/hic](https://github.com/nf-core/hic), [RASQUAL](https://github.com/natsuhiko/rasqual),
  [LDSC](https://github.com/bulik/ldsc), [FitHiChIP](https://github.com/ay-lab/FitHiChIP)).

Apart from the cleaned scripts above and a few bug fixes that do not change results (noted in the
commit history), original scripts are left as run.

## Getting started

```bash
git clone https://github.com/jamrute/CAD-scV2E2G.git
cd CAD-scV2E2G
cp config/paths.yaml config/paths.local.yaml   # edit to point at your data
export CAD_CONFIG=$PWD/config/paths.local.yaml
conda env create -f envs/r-multiome.yml          # or whichever stack you need
```

`config/params.yaml` holds every analytic threshold in the paper (QC cut-offs, FDR levels, window sizes,
model formulas), so a parameter can be checked or changed in one place.

## Tests

`bash tests/run_tests.sh` checks, on simulated data, that the CTCF circular-permutation test
(`04_hic/06_ctcf`) detects planted enrichment.

## Data availability

| Data | Accession |
|---|---|
| Coronary artery Multiome (snRNA + snATAC) | GEO GSE328800 |
| Coronary artery Hi-C | GEO GSE328970 |
| Genotypes | dbGaP phs004118.v1.p1 |
| Arrayed Perturb-seq | GEO GSE347104 |
| HCASMC CTCF ChIP-seq | GEO GSE319778 |
| H3K27ac ChIP-seq and HiChIP | GEO GSE282556, GSE282557 |
| AMOTL2 knockdown bulk RNA-seq | GEO GSE329169 |

External datasets used: GSE131780, GSE175621, GSE188422, GTEx v8, 1000 Genomes Phase 3.

## Citation

See [`CITATION.cff`](CITATION.cff).

Correspondence: junedh.amrute@mdc-berlin.de and jamrute@wustl.edu

## License

MIT (see [`LICENSE`](LICENSE)). Original scripts remain the work of their authors.
