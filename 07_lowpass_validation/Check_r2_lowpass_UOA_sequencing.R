#------------------------------------------------------
# Program name: Check_r2_lowpass_UOA_sequencing.R
## 
# Author: Kelly Ren
# Email add: kelly.ren@adelaide.edu.au
#------------------------------------------------------

# Load required libraries
library(data.table)

# Notes
# Concordance and r^2 of probe-capture (TCS) genotypes against low-pass (~1X)
# DeepVariant calls lifted to UOA_Wagyu_1 (Liftover_lowpass_ARS_to_UOA.R),
# used as the gold standard.
#
#   Gold standard (low-pass, UOA coordinates, REF = UOA base):
#     biallelic SNV, GQ >= MIN_GQ (default 20), and
#       FILTER == PASS with a called GT (0/0, 0/1, 1/1), or
#       FILTER == RefCall with a homozygous GT (0/0 or 1/1; 1/1 = ARS ref allele after REF/ALT swap)
#     Low-pass VCFs only hold sites that differed from ARS-UCD, so sites
#     without a record are not used.
#   TCS sites: SNPs_to_include_UOA.tsv (71,257 target SNPs), split into
#     Array_SNP     = position of a Versa50K SNP (1:1 crossref)
#     Non_array_TCS = all other target SNPs
#   TCS genotypes:
#     Before_imputation : Merged_VCF_<d>_probeCP_BCFtools_homo_UOA.vcf.gz (all targets)
#     After_imputation  : Imputed_merged_GT_matrix_<d>_original_target_allelecor.vcf.gz (array sites only)
#   TCS sites with ALT "." were set to 0/0 by design during TCS calling (not called) and are
#     excluded. Where a position has both an SNV line and a "." line, the SNV line is used.
#   Alleles: TCS genotypes are coded as copies of the low-pass ALT allele; TCS
#     REF/ALT may be identical, swapped, or (non-palindromic) complemented;
#     any other allele pair is counted as an allele mismatch and excluded.
#   Animals: Animal_31, Animal_05, Animal_14, Animal_51 excluded. chrY excluded.
#
# Usage: Rscript Check_r2_lowpass_UOA_sequencing.R [min_GQ]
# Output: R2_out/Lowpass_1X_UOA/

args   <- commandArgs(trailingOnly = TRUE)
MIN_GQ <- if (length(args) >= 1) as.numeric(args[1]) else 20

proj    <- "/path/to/Probe_captured_56_samples"
cc      <- file.path(proj, "Check_conordance")
lp_dir  <- file.path(proj, "Same_lowpass")
out_dir <- file.path(cc, "R2_out", "Lowpass_1X_UOA"); dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
depths  <- c("100X", "30X", "20X", "10X", "5X")
excl_samples <- c("Animal_31", "Animal_05", "Animal_14", "Animal_51")
comp <- c(A = "T", T = "A", C = "G", G = "C")
r2   <- function(x, y) if (length(x) < 3 || sd(x) == 0 || sd(y) == 0) NA_real_ else cor(x, y)^2
gt2dose <- function(g) {
  g <- gsub("|", "/", g, fixed = TRUE)
  fifelse(g == "0/0", 0, fifelse(g %in% c("0/1", "1/0"), 1, fifelse(g == "1/1", 2, NA_real_)))
}

###############
## TCS sites ##
###############
tgt <- fread(file.path(cc, "SNPs_to_include_UOA.tsv"), colClasses = "character")
tgt <- unique(tgt[, .(uoa = paste0(sub("^chr", "", CHROM), "_", POS))])
xr  <- fread(file.path(cc, "Illumina_Versa50K_SNPs_ARS_UOA_Wagyu.tsv"), colClasses = "character")
xr  <- unique(xr[!is.na(UOA_pos) & UOA_pos != "NA", .(SNP, uoa = UOA_chr_pos)])
xr  <- xr[!(SNP %in% SNP[duplicated(SNP)]) & !(uoa %in% uoa[duplicated(uoa)])]
tgt[, category := fifelse(uoa %in% xr$uoa, "Array_SNP", "Non_array_TCS")]
tgt <- tgt[!grepl("^Y_", uoa)]
cat(sprintf("TCS target SNPs (no chrY): %d | Array_SNP %d | Non_array_TCS %d\n",
            nrow(tgt), sum(tgt$category == "Array_SNP"), sum(tgt$category == "Non_array_TCS")))

#####################
## Low-pass (UOA)  ##
#####################
lp_samples <- setdiff(basename(list.dirs(lp_dir, recursive = FALSE)), excl_samples)
lp_samples <- lp_samples[file.exists(file.path(lp_dir, lp_samples, paste0(lp_samples, ".UOA_Wagyu1.vcf.gz")))]
lp <- rbindlist(lapply(lp_samples, function(s) {
  v <- fread(cmd = paste("gzip -dc", shQuote(file.path(lp_dir, s, paste0(s, ".UOA_Wagyu1.vcf.gz"))),
                         "| grep -v '^#' | cut -f1,2,4,5,7,10"),
             header = FALSE, col.names = c("chr", "pos", "REF", "ALT", "FILTER", "S"),
             colClasses = "character", showProgress = FALSE)
  v[, uoa := paste0(chr, "_", pos)]
  v <- v[uoa %in% tgt$uoa & nchar(REF) == 1 & nchar(ALT) == 1 & REF %in% names(comp) & ALT %in% names(comp)]
  sv <- tstrsplit(v$S, ":", fixed = TRUE)          # GT:GQ:DP:AD
  v[, GT := gsub("|", "/", sv[[1]], fixed = TRUE)][, GQ := as.numeric(sv[[2]])][GT == "1/0", GT := "0/1"]
  v <- v[GQ >= MIN_GQ & ((FILTER == "PASS" & GT %in% c("0/0", "0/1", "1/1")) |
                         (FILTER == "RefCall" & GT %in% c("0/0", "1/1")))]
  v[, .(sample = s, uoa, lp_REF = REF, lp_ALT = ALT, lp_gt = GT, lp_dose = gt2dose(GT))]
}))
lp <- merge(lp, tgt, by = "uoa")
cat(sprintf("Low-pass gold-standard genotypes at TCS targets: %d (%d animals) | Array_SNP %d | Non_array_TCS %d\n",
            nrow(lp), uniqueN(lp$sample), sum(lp$category == "Array_SNP"), sum(lp$category == "Non_array_TCS")))

##################
## TCS VCFs     ##
##################
read_tcs <- function(path) {
  hdr   <- strsplit(system(paste("gzip -dc", shQuote(path), "| grep -m1 '^#CHROM'"), intern = TRUE), "\t")[[1]]
  clean <- sub("_48Plex_TwistEF", "", sub("FT100025631_L01_", "", hdr))
  idx   <- c(1, 2, 4, 5, 9, which(clean %in% lp_samples))
  v <- fread(cmd = paste("gzip -dc", shQuote(path), "| grep -v '^#' | cut -f", paste(idx, collapse = ",")),
             header = FALSE, col.names = clean[idx], colClasses = "character", showProgress = FALSE)
  setnames(v, 1:4, c("CHROM", "POS", "REF", "ALT"))
  # biallelic SNVs, plus monomorphic sites (ALT ".": all animals carry the UOA reference allele)
  v <- v[nchar(REF) == 1 & REF %in% names(comp) & (ALT == "." | (nchar(ALT) == 1 & ALT %in% names(comp)))]
  v[, uoa := paste0(sub("^chr", "", CHROM), "_", POS)]
  v <- v[uoa %in% tgt$uoa]
  v <- v[!(ALT == "." & uoa %in% uoa[ALT != "."])]        # SNV line wins over a "." line at the same position
  v <- v[!(uoa %in% uoa[duplicated(uoa)])]
  v <- v[ALT != "."]                                       # ALT ".": set to 0/0 by design in TCS calling, not a TCS call -> not evaluated
  v[, tcs_mono := ALT == "."]
  gi <- match("GT", strsplit(v$FORMAT[1], ":")[[1]])
  long <- melt(v[, c("uoa", "REF", "ALT", "tcs_mono", intersect(lp_samples, names(v))), with = FALSE],
               id.vars = c("uoa", "REF", "ALT", "tcs_mono"), variable.name = "sample", value.name = "g", variable.factor = FALSE)
  long[, d := gt2dose(vapply(strsplit(g, ":", fixed = TRUE), `[`, "", gi))][, g := NULL]
  long[!is.na(d)]
}
code_vs_lp <- function(m) {       # TCS dose as copies of the low-pass ALT allele
  palin <- comp[m$REF] == m$ALT
  palin[is.na(palin)] <- TRUE
  m[, tcs_dose := fifelse(tcs_mono, fifelse(REF == lp_REF, d, fifelse(REF == lp_ALT, 2 - d, NA_real_)),
                  fifelse(REF == lp_REF & ALT == lp_ALT, d,
                  fifelse(REF == lp_ALT & ALT == lp_REF, 2 - d,
                  fifelse(!palin & comp[REF] == lp_REF & comp[ALT] == lp_ALT, d,
                  fifelse(!palin & comp[REF] == lp_ALT & comp[ALT] == lp_REF, 2 - d, NA_real_)))))]
  m
}

summ_fun <- function(m, by) m[, .(n_snps = uniqueN(uoa), n_compared = .N, match = sum(lp_dose == tcs_dose),
                                  concordance = 100 * mean(lp_dose == tcs_dose), r2 = r2(lp_dose, tcs_dose),
                                  n_lp_00 = sum(lp_gt == "0/0"), n_lp_01 = sum(lp_gt == "0/1"), n_lp_11 = sum(lp_gt == "1/1"),
                                  conc_lp_00 = 100 * mean((lp_dose == tcs_dose)[lp_gt == "0/0"]),
                                  conc_lp_01 = 100 * mean((lp_dose == tcs_dose)[lp_gt == "0/1"]),
                                  conc_lp_11 = 100 * mean((lp_dose == tcs_dose)[lp_gt == "1/1"])), by = by]

runs <- rbind(data.table(stage = "Before_imputation", coverage = depths,
                         file = sprintf("Merged_VCF_%s_probeCP_BCFtools_homo_UOA.vcf.gz", depths)),
              data.table(stage = "After_imputation", coverage = depths,
                         file = sprintf("Imputed_merged_GT_matrix_%s_original_target_allelecor.vcf.gz", depths)))
pooled <- list(); per_sample <- list(); per_snp <- list()
for (i in seq_len(nrow(runs))) {
  st <- runs$stage[i]; dp <- runs$coverage[i]
  tc <- read_tcs(file.path(cc, "Inputs", dp, "Merge_and_imputed", runs$file[i]))
  m  <- code_vs_lp(merge(lp, tc, by = c("uoa", "sample")))
  n_mis <- sum(is.na(m$tcs_dose)); m <- m[!is.na(tcs_dose)]
  m_all <- copy(m)[, category := "All_TCS"]

  mm <- rbind(m, m_all)
  p  <- summ_fun(mm, "category"); p[, allele_mismatch_excluded := n_mis]
  pooled[[i]] <- cbind(stage = st, coverage = dp, p)
  per_sample[[i]] <- cbind(stage = st, coverage = dp, summ_fun(mm, c("category", "sample")))
  # per SNP: monomorphic_match = all compared animals have one genotype in both datasets and agree (r2 undefined)
  per_snp[[i]] <- cbind(stage = st, coverage = dp,
    m[, .(category = category[1], n_compared = .N, concordance = 100 * mean(lp_dose == tcs_dose),
          r2 = r2(lp_dose, tcs_dose),
          monomorphic_match = uniqueN(lp_dose) == 1 & all(lp_dose == tcs_dose)), by = uoa])
  cat(sprintf("%-17s %4s: %s\n", st, dp,
              paste(sprintf("%s n=%d conc=%.2f%% r2=%.4f", p$category, p$n_compared, p$concordance, p$r2), collapse = " | ")))
}
pooled <- rbindlist(pooled); per_sample <- rbindlist(per_sample)
ps_mean <- per_sample[, .(n_animals = .N, concordance_mean = mean(concordance), concordance_min = min(concordance),
                          r2_mean = mean(r2, na.rm = TRUE), r2_min = min(r2, na.rm = TRUE)), by = .(stage, coverage, category)]
summ <- merge(pooled, ps_mean, by = c("stage", "coverage", "category"))
summ[, stage := factor(stage, c("Before_imputation", "After_imputation"))][, coverage := factor(coverage, depths)]
summ[, category := factor(category, c("Array_SNP", "Non_array_TCS", "All_TCS"))]
setorder(summ, stage, category, coverage)
setcolorder(summ, c("stage", "coverage", "category", "n_animals", "n_snps", "n_compared", "match", "concordance", "r2",
                    "concordance_mean", "concordance_min", "r2_mean", "r2_min"))
num <- names(summ)[sapply(summ, is.double)]; summ[, (num) := lapply(.SD, round, 4), .SDcols = num]
fwrite(summ, file.path(out_dir, sprintf("TCS_vs_lowpassUOA_R2_concordance_summary_GQ%d.tsv", MIN_GQ)), sep = "\t", quote = FALSE, na = "NA")
fwrite(per_sample, file.path(out_dir, sprintf("TCS_vs_lowpassUOA_R2_concordance_per_sample_GQ%d.tsv", MIN_GQ)), sep = "\t", quote = FALSE, na = "NA")
# SNP-wise tables (one per stage): SNP chr pos category, then per depth n_compared / concordance (%) / r2 / monomorphic_match
snp <- rbindlist(per_snp)
snp_name <- setNames(xr$SNP, xr$uoa)
for (st in c("Before_imputation", "After_imputation")) {
  w <- dcast(snp[stage == st], uoa + category ~ coverage,
             value.var = c("n_compared", "concordance", "r2", "monomorphic_match"), sep = "_")
  w[, `:=`(SNP = fifelse(is.na(snp_name[uoa]), "", snp_name[uoa]), chr = sub("_.*", "", uoa),
           pos = as.integer(sub(".*_", "", uoa)))]
  cols <- c("SNP", "chr", "pos", "category",
            unlist(lapply(c("n_compared", "concordance", "r2", "monomorphic_match"), function(v) paste0(v, "_", depths))))
  cols <- intersect(cols, names(w))
  w <- w[, ..cols]
  w[, chr_ord := suppressWarnings(as.integer(chr))][is.na(chr_ord), chr_ord := 99L]
  setorder(w, chr_ord, pos); w[, chr_ord := NULL]
  setnames(w, sub("^(n_compared|concordance|r2|monomorphic_match)_(.*)$", "\\2_\\1", names(w)))
  num <- names(w)[sapply(w, is.double)]; w[, (num) := lapply(.SD, round, 4), .SDcols = num]
  fwrite(w, file.path(out_dir, sprintf("TCS_vs_lowpassUOA_R2_concordance_SNPs_wise_%s_GQ%d.tsv", st, MIN_GQ)),
         sep = "\t", quote = FALSE, na = "NA")
  cat(sprintf("SNP-wise %s: %d SNPs written\n", st, nrow(w)))
}
print(summ[, .(stage, coverage, category, n_snps, n_compared, concordance, r2, r2_mean, conc_lp_00, conc_lp_01, conc_lp_11)])
