# Analysis code of the study

Two parts: a simulation built on real chicken genotypes, and the chicken body weight and shank records with zeros introduced. The jobs need a Linux cluster with Slurm. Every setting is in `config.R`.

## Data

The data are public and are not copied here.

- Genotypes: figshare, https://doi.org/10.6084/m9.figshare.12581063.v1 (a VCF file).
- Phenotypes: Supplementary Table S4 of Wang et al. (2020), Frontiers in Genetics 11:894, https://doi.org/10.3389/fgene.2020.00894

The scripts read these files from `data/`:

- `f9_ok.bed`, `f9_ok.bim`, `f9_ok.fam`: PLINK files of the 602 F9 birds and 161,376 SNPs, without missing genotypes. Chromosomes 1 to 28 are autosomes, 29 is Z and 30 is W.
- `Phenotype.xlsx`: one row per bird, with the bird's identifier in the column `Sample` and the traits in `BW2` to `BW12`, `SC4` to `SC12` and `SL4` to `SL12`.

The step from the public VCF file to the PLINK files is not part of this code.

Sex and hatch are not recorded in these files. `scripts/01_prepare.R` infers sex from the Z and W chromosomes, and hatch is not in the model. If you have records, put them in `data/sex_hatch.csv` with the columns `id`, `sex` (F or M) and `hatch`.

## Run

Clone the whole repository, because the setup installs the package from the folder above this one. Set your cluster's partition and limits in `cluster.sh`, then, in this folder:

```
bash submit.sh setup       # installs R 4.4.3, Beagle 5.5 and the packages, about 10 minutes
bash submit.sh test        # small run of every step; never use its numbers
bash submit.sh prepare     # sex, G matrices, phasing, 20 simulated populations
bash submit.sh trial       # simulation at heritability 0.30, with a convergence check
bash submit.sh simulation  # the whole simulation, 720 tasks
bash submit.sh chicken     # the chicken data, 16 tasks
bash submit.sh missing     # resubmits simulation tasks that did not finish
bash submit.sh collect     # tables and figures from whatever has finished
```

Wait for each stage to finish before the next; `simulation` and `chicken` can run together. Finished settings are skipped when a stage is submitted again. One simulation task takes about 3 to 7 hours with the logit link.

Tables and figures are written to `results/logit_random/`. `tables/session_info.txt` lists the R version and the packages loaded in the collecting step.

## Sensitivity runs

Each writes to its own folder under `results/`.

| Command | Change |
|---|---|
| `ZI_LINK=probit bash submit.sh trial` | probit instead of logit in the hurdle model |
| `ZI_FOLDS=family bash submit.sh trial` | full sibs kept in the same fold |
| `ZI_PRIOR=submitted bash submit.sh chicken` | variance priors of log records with scale 1 instead of scaled to the data |

## Files

| File | Content |
|---|---|
| `scripts/01_prepare.R` | reads the data, infers sex, builds G, phases the founders |
| `scripts/02_population.R` | one simulated population per replicate |
| `scripts/03_simulation.R` | cross-validation in the simulated data |
| `scripts/04_chicken.R` | heritability and cross-validation in the chicken data |
| `scripts/05_collect.R` | tables, model comparisons and convergence |
| `scripts/06_figures.R` | figures |
| `environment.yml` | software versions |
