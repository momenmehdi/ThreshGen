## Reads the genotypes and phenotypes, infers sex, builds the G matrix of the
## chickens and phases the founders with Beagle. One job, run once per profile.
source("config.R")
suppressPackageStartupMessages(library(readxl))
threads <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4"))

## ---- genotypes: birds x SNPs, copies of allele A1 ----
fam <- read.table(paste0(cfg$plink, ".fam"), colClasses = "character")
bim <- read.table(paste0(cfg$plink, ".bim"), col.names = c("chr", "snp", "cm", "pos", "a1", "a2"),
                  colClasses = c("integer", "character", "numeric", "integer", "character", "character"))
n <- nrow(fam)
bed <- readBin(paste0(cfg$plink, ".bed"), "raw", file.size(paste0(cfg$plink, ".bed")))
stopifnot(identical(as.integer(bed[1:3]), c(108L, 27L, 1L)))
code <- matrix(c(2L, NA, 1L, 0L)[1 + outer(0:255, 0:3, function(b, i) (b %/% 4^i) %% 4)], 256)
geno <- matrix(t(code[as.integer(bed[-(1:3)]) + 1L, ]), ncol = nrow(bim))[seq_len(n), ]
rm(bed); say("%d birds, %d SNPs, %d missing genotypes", n, ncol(geno), sum(is.na(geno)))
stopifnot(!anyNA(geno), !anyDuplicated(fam$V2))

## ---- phenotypes and sex ----
pheno <- as.data.frame(read_excel(cfg$phenotype, na = c("", "NA", "N/A"), guess_max = 1e5))
pheno <- pheno[match(fam$V2, as.character(pheno$Sample)), cfg$traits, drop = FALSE]
pheno[] <- lapply(pheno, as.numeric)
## Sex is inferred from the genotypes: females (ZW) carry one Z, males (ZZ) two.
## Birds with clearly low or high Z heterozygosity pick the Z SNPs that separate the
## sexes; heterozygosity at those SNPs then assigns every bird, and the W SNPs settle
## the few birds in between. Body size is not used.
Z <- geno[, bim$chr == cfg$z_chr] == 1
z_het <- rowMeans(Z)
w_het <- rowMeans(geno[, bim$chr == cfg$w_chr] == 1)
informative <- colMeans(Z[z_het > cfg$z_clear[2], ]) - colMeans(Z[z_het < cfg$z_clear[1], ]) > 0.15
z_inf <- rowMeans(Z[, informative])
unclear <- z_inf >= cfg$z_unclear[1] & z_inf <= cfg$z_unclear[2]
female <- ifelse(unclear, w_het > cfg$w_cut, z_inf < cfg$z_unclear[1])
birds <- data.frame(id = fam$V2, z_het, z_inf, w_het, sex = ifelse(female, "F", "M"), unclear,
                    hatch = NA_character_)
if (file.exists(cfg$fixed)) {
  rec <- read.csv(cfg$fixed, colClasses = "character")
  i <- match(birds$id, rec$id)
  stopifnot(!anyNA(i), all(rec$sex[i] %in% c("F", "M")))
  say("recorded and inferred sex agree in %.1f%% of birds", 100 * mean(rec$sex[i] == birds$sex))
  birds$sex <- rec$sex[i]
  if ("hatch" %in% names(rec)) birds$hatch <- rec$hatch[i]
}
say("sex: %d F, %d M, from %d Z SNPs; %d unclear birds settled by the W SNPs: %s", sum(birds$sex == "F"),
    sum(birds$sex == "M"), sum(informative), sum(unclear), paste(birds$id[unclear], collapse = " "))
write.csv(birds, file.path(prep_dir, "birds.csv"), row.names = FALSE)

## ---- G matrix (VanRaden 2008), autosomes only: sex is a fixed effect ----
auto <- which(bim$chr %in% cfg$autosomes)
M <- geno[, auto] * 1.0
p <- colMeans(M) / 2
M <- sweep(M[, p > 0 & p < 1], 2, 2 * p[p > 0 & p < 1])
G <- tcrossprod(M) / (2 * sum(p * (1 - p)))
diag(G) <- diag(G) + 0.05  # keeps G positive definite
set.seed(1)
qtl <- sort(sample(ncol(M), cfg$n_qtl))                     # loci of the simulated occurrence trait
save_atomic(list(G = G, pheno = pheno, birds = birds, Q = M[, qtl]), file.path(prep_dir, "chicken.rds"))
rm(M); say("G matrix done")

## ---- phase the founders (autosomes, Beagle 5) ----
o <- auto[order(bim$chr[auto], bim$pos[auto])]
p <- colMeans(geno[, o]) / 2
o <- o[p > 0 & p < 1 & !duplicated(bim[o, c("chr", "pos")])]
vcf <- file.path(prep_dir, "founders.vcf.gz"); con <- gzfile(vcf, "w", compression = 1)
writeLines(c("##fileformat=VCFv4.2", "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
             paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", fam$V2),
                   collapse = "\t")), con)
gt <- c("0/0", "0/1", "1/1")
for (i in split(o, ceiling(seq_along(o) / 2000))) {
  s <- matrix(gt[geno[, i] + 1L], n)
  writeLines(paste(bim$chr[i], bim$pos[i], paste0("s", i), "A", "C", ".", "PASS", ".", "GT",
                   apply(s, 2, paste, collapse = "\t"), sep = "\t"), con)
}
close(con)
say("phasing %d SNPs", length(o))
out <- file.path(prep_dir, "phased")
status <- system2("beagle", c(paste0("-Xmx", Sys.getenv("ZI_JAVA_GB", "10"), "g"), paste0("gt=", vcf),
                              paste0("out=", out), paste0("nthreads=", threads), "seed=1"))
stopifnot(status == 0)

## haplotypes: 2 rows per bird, one list element per chromosome
con <- gzfile(paste0(out, ".vcf.gz"), "r"); hap <- list(); id <- integer(0)
repeat {
  x <- readLines(con, 2000)
  if (!length(x)) break
  x <- x[!startsWith(x, "#")]
  if (!length(x)) next
  id <- c(id, as.integer(sub("^s", "", vapply(strsplit(substr(x, 1, 80), "\t"), `[`, "", 3))))
  a <- gsub("[|\t]", "", sub("^([^\t]*\t){9}", "", x))
  hap[[length(hap) + 1]] <- matrix(utf8ToInt(paste(a, collapse = "")) - 48L, 2 * n)
}
close(con)
hap <- do.call(cbind, hap)
odd <- seq(1, 2 * n, 2)
stopifnot(identical(id, o), all(hap[odd, ] + hap[odd + 1, ] == geno[, o]))      # same genotypes back
say("phasing done, genotypes unchanged; %.1f%% of heterozygotes carry A1 on haplotype 1",
    100 * mean(hap[odd, ][geno[, o] == 1]))
chr <- factor(bim$chr[o])
pos <- lapply(split(bim$pos[o], chr), function(v) (v - v[1]) / 1e8)             # 1 cM per Mb, in Morgans
save_atomic(list(hap = lapply(split(seq_along(o), chr), function(j) hap[, j]), map = pos),
            file.path(prep_dir, "founders.rds"))
unlink(c(vcf, paste0(out, ".vcf.gz")))
say("DONE prepare")
