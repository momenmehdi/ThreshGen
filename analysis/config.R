## Every setting of the analysis. The profile comes from the job (ZI_PROFILE):
## "main" for the paper, "test" for the small check that is run first.

profile <- Sys.getenv("ZI_PROFILE", "main")

cfg <- list(
  ## ---- decision: link of the occurrence part of the hurdle model ----
  link = "logit",                    # "logit" (used in the paper) or "probit" (about 7 times faster)

  ## ---- prior scale of the variances of log records ----
  prior = "data",                    # "data" (scaled to the records) or "submitted" (S = 1, too strong
                                     # for log body weights, whose variance is near 0.02)

  ## ---- input files ----
  plink     = "data/f9_ok",          # .bed, .bim, .fam
  phenotype = "data/Phenotype.xlsx",
  fixed     = "data/sex_hatch.csv",  # optional: id, sex (F/M), hatch. Without it, sex comes from Z and W SNPs
  autosomes = 1:28, z_chr = 29, w_chr = 30,   # PLINK codes
  z_clear   = c(0.12, 0.22),         # Z heterozygosity of clear females (below) and clear males (above)
  z_unclear = c(0.10, 0.20),         # heterozygosity at the informative Z SNPs: female below, male above
  w_cut     = 0.30,                  # in between, W heterozygosity above this is female

  ## ---- chains ----
  n_iter = 12000, burnin = 2000,
  thin = 20,                         # draws kept for WAIC and posterior predictive checks
  k_folds = 5,
  folds = "random",                  # "random" (used in the paper) or "family" (full sibs kept together)

  ## ---- simulation ----
  n_rep = 20,
  h2 = c(0.05, 0.10, 0.15, 0.30, 0.45, 0.60),
  zeros = seq(0.10, 0.80, 0.10),
  mechanisms = data.frame(mechanism = c("separate", "separate", "separate", "separate", "tail", "threshold"),
                          rg        = c(0, 0.5, 0.8, 1, 1, 1)),
  n_qtl = 300, n_crosses = 120, n_progeny = 10,
  b = c(0.5, 0.05, 0.3),             # intercept, age, sex (log intensity)
  age_occurrence = 0.1,              # slope of age on the occurrence liability
  sdlog = 0.5, beta = 1.5,

  ## ---- chicken data ----
  traits = c(paste0("BW", seq(2, 12, 2)), paste0("SC", seq(4, 12, 2)), paste0("SL", seq(4, 12, 2))),
  zeros_chicken = c(0.10, 0.25, 0.50, 0.75),
  n_rep_chicken = 5,
  beta_other = c(0.5, 3), beta_traits = c("BW12", "SC12", "SL12"),
  h2_occurrence = 0.30,              # simulated occurrence trait on the birds' genotypes
  ## constants c in log(y + c), as fractions of the smallest positive record
  constants = c(A_c0.01min = 0.01, A_c0.1min = 0.1, A_c1min = 1),

  practical = 0.02,                  # differences below this are practical ties
  out = "results"
)

if (profile == "test") cfg <- modifyList(cfg, list(
  n_iter = 400, burnin = 100, thin = 10, n_rep = 2, h2 = c(0.30, 0.60), zeros = c(0.2, 0.6),
  autosomes = 20:28, traits = c("BW2", "SC12"), n_rep_chicken = 2,
  zeros_chicken = c(0.10, 0.50), beta_traits = "SC12", out = "results_test"))

## overrides from the job, for the sensitivity runs
if (nzchar(Sys.getenv("ZI_LINK")))  cfg$link  <- Sys.getenv("ZI_LINK")
if (nzchar(Sys.getenv("ZI_PRIOR"))) cfg$prior <- Sys.getenv("ZI_PRIOR")
if (nzchar(Sys.getenv("ZI_FOLDS"))) cfg$folds <- Sys.getenv("ZI_FOLDS")
stopifnot(cfg$link %in% c("logit", "probit"), cfg$folds %in% c("random", "family"),
          cfg$prior %in% c("data", "submitted"))

prep_dir <- file.path(cfg$out, "prepared")              # shared by all links and fold types
run_dir  <- file.path(cfg$out, paste(cfg$link, cfg$folds, sep = "_"))
if (cfg$prior != "data") run_dir <- paste0(run_dir, "_", cfg$prior, "prior")
for (d in c(prep_dir, file.path(run_dir, c("simulation", "chicken", "tables", "figures"))))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)

## write to a temporary name first, so a job stopped half way leaves no broken file
save_atomic <- function(x, file) {
  tmp <- paste0(file, ".tmp", Sys.getpid())
  saveRDS(x, tmp)
  stopifnot(file.rename(tmp, file))
}
say <- function(...) cat(format(Sys.time(), "[%Y-%m-%d %H:%M:%S] "), sprintf(...), "\n", sep = "")
task_id <- function() {
  a <- commandArgs(trailingOnly = TRUE)
  as.integer(if (length(a)) a[1] else Sys.getenv("SLURM_ARRAY_TASK_ID", "1"))
}
