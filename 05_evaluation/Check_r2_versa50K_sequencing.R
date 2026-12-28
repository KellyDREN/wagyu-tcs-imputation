#------------------------------------------------------
# Program name: Check_r2_versa50K_sequencing.R
## 
# Author: Kelly Ren
# Email add: kelly.ren@adelaide.edu.au
#------------------------------------------------------

# Load required libraries
library(data.table)

# Notes
# Independent check of genotype agreement (r^2 and concordance) between
# sequencing genotypes (VCF) and Illumina Versa50K array genotypes.
#
# Independent of Check_concordance_versa50K_sequencing_v10.R:
#   - Does NOT use the manifest IlmnStrand / FLIP logic.
#   - Array genotypes are taken as Illumina TOP alleles ("Allele1 - Top").
#   - VCF REF/ALT (forward strand of UOA_Wagyu_1) are put on the TOP strand
#     with the A-rule: for non-palindromic SNPs the TOP strand is the one that
#     carries an "A" (A/C or A/G). T/C -> A/G and T/G -> A/C by complementing.
#   - Palindromic SNPs (A/T, C/G) cannot be strand-resolved from alleles alone
#     and are excluded (reported).
#   - Both datasets are coded as ALT-allele dosage (0/1/2) and compared.
#
# Usage:
#   Rscript Check_r2_versa50K_sequencing.R <vcf.gz> <array_dir> <crossref.tsv> <out_prefix> [exclude_samples] [exclude_chr]
#   exclude_samples / exclude_chr: comma-separated, "" for none.
#   Defaults reproduce the v10 setup (drop Animal_05,Animal_14; drop chrY).

base <- "/path/to/Probe_captured_56_samples/Check_conordance"
args <- commandArgs(trailingOnly = TRUE)
arg  <- function(i, default) if (length(args) >= i) args[i] else default

vcf_path      <- arg(1, file.path(base, "Inputs/100X/Merge_and_imputed/Merged_GT_matrix_100X_original_target_allelecor.vcf.gz"))
array_dir     <- arg(2, file.path(base, "Versa_50K_selected_56"))
crossref_path <- arg(3, file.path(base, "Illumina_Versa50K_SNPs_ARS_UOA_Wagyu.tsv"))
out_prefix    <- arg(4, file.path(base, "R2_check_100X_original"))
excl_samples  <- strsplit(arg(5, "Animal_05,Animal_14"), ",")[[1]]
excl_chr      <- strsplit(arg(6, "Y"), ",")[[1]]

X_PAR <- c(166757707, 173598413)   # UOA_Wagyu_1 X-PAR
comp  <- c(A = "T", T = "A", C = "G", G = "C")

#################
## Array data  ##
#################
array_files <- list.files(array_dir, full.names = TRUE)
arr <- rbindlist(lapply(array_files, function(f) {
  d <- fread(f, skip = "SNP Name", sep = "\t", select = c("SNP Name", "Allele1 - Top", "Allele2 - Top"),
             colClasses = "character", showProgress = FALSE)
  setnames(d, c("SNP", "a1", "a2"))
  d[, sample := sub("_.*", "", basename(f))]   # same sample naming as v10
  d
}))
arr[a1 %in% c("-", "") | a2 %in% c("-", ""), c("a1", "a2") := NA_character_]

# SNP name -> UOA position (drop unmapped, and positions/SNPs that are not 1:1)
xr <- fread(crossref_path, colClasses = "character")[, .(SNP, UOA_chr, UOA_pos, UOA_chr_pos)]
xr <- xr[!is.na(UOA_pos) & UOA_pos != "NA" & UOA_chr != "NA"]
xr <- unique(xr)
xr <- xr[!(SNP %in% SNP[duplicated(SNP)]) & !(UOA_chr_pos %in% UOA_chr_pos[duplicated(UOA_chr_pos)])]
arr <- merge(arr, xr[, .(SNP, UOA_chr_pos)], by = "SNP")
# position measured more than once in a sample -> drop all copies
arr[, key := paste(UOA_chr_pos, sample)]
arr <- arr[!(key %in% key[duplicated(key)])][, key := NULL]

#################
## VCF data    ##
#################
vcf <- fread(cmd = paste("gzip -dc", shQuote(vcf_path), "| grep -v '^##'"), sep = "\t",
             colClasses = "character", showProgress = FALSE)
setnames(vcf, 1, "CHROM")
vcf[, CHROM := sub("^chr", "", CHROM)]
vcf[, UOA_chr_pos := paste0(CHROM, "_", POS)]
samples <- setdiff(names(vcf), c("CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "UOA_chr_pos"))
names_clean <- sub("_48Plex_TwistEF", "", sub("FT100025631_L01_", "", samples))
setnames(vcf, samples, names_clean); samples <- names_clean

n_vcf <- nrow(vcf)
vcf <- vcf[nchar(REF) == 1 & nchar(ALT) == 1 & REF %in% names(comp) & ALT %in% names(comp)]  # biallelic SNVs only
vcf <- vcf[!(UOA_chr_pos %in% UOA_chr_pos[duplicated(UOA_chr_pos)])]
n_snv <- nrow(vcf)

# strand: put REF/ALT on TOP strand
vcf[, palin := comp[REF] == ALT]
vcf[, flip  := !(REF == "A" | ALT == "A")]
vcf[, ALT_top := ifelse(flip, comp[ALT], ALT)]
vcf[, REF_top := ifelse(flip, comp[REF], REF)]
n_palin <- sum(vcf$palin)
vcf <- vcf[palin == FALSE]

# GT (or first FORMAT field = GT) -> ALT dosage
gt_idx <- match("GT", strsplit(vcf$FORMAT[1], ":")[[1]])
gt2dose <- function(x) {
  g <- vapply(strsplit(x, ":", fixed = TRUE), `[`, "", gt_idx)
  g <- gsub("|", "/", g, fixed = TRUE)
  out <- rep(NA_real_, length(g))
  out[g == "0/0"] <- 0; out[g %in% c("0/1", "1/0")] <- 1; out[g == "1/1"] <- 2
  out
}
seq_long <- melt(vcf[, c("UOA_chr_pos", "REF_top", "ALT_top", samples), with = FALSE],
                 id.vars = c("UOA_chr_pos", "REF_top", "ALT_top"), variable.name = "sample",
                 value.name = "gt", variable.factor = FALSE)
seq_long[, seq_dose := gt2dose(gt)][, gt := NULL]

##########################
## Join and code array  ##
##########################
d <- merge(seq_long, arr, by = c("UOA_chr_pos", "sample"))
d <- d[!(sample %in% excl_samples)]
d[, chr := sub("_.*", "", UOA_chr_pos)][, pos := as.numeric(sub(".*_", "", UOA_chr_pos))]
d <- d[!(chr %in% excl_chr)]

# array alleles must be the two TOP alleles of this SNP; otherwise allele mismatch
d[, arr_ok := !is.na(a1) & a1 %in% c(REF_top, ALT_top) & a2 %in% c(REF_top, ALT_top)]
mismatch_snps <- d[!is.na(a1), .(bad = any(!arr_ok)), by = UOA_chr_pos][bad == TRUE, UOA_chr_pos]
d <- d[!(UOA_chr_pos %in% mismatch_snps)]
d[, arr_dose := ifelse(is.na(a1), NA_real_, (a1 == ALT_top) + (a2 == ALT_top))]

d[, region := fifelse(chr == "X", fifelse(pos >= X_PAR[1] & pos <= X_PAR[2], "X-PAR", "X-nonPAR"),
                fifelse(chr == "Y", "Y", "Autosome"))]
dc <- d[!is.na(seq_dose) & !is.na(arr_dose)]

r2 <- function(x, y) if (length(x) < 3 || sd(x) == 0 || sd(y) == 0) NA_real_ else cor(x, y)^2

############
## Output ##
############
# Columns follow the v10 Sum_concordance tables:
#   total_snps         SNPs present in both datasets after filtering
#   n_snp_failed_WGS   missing in sequencing
#   n_snp_failed_CHIP  missing on the array (and present in sequencing)
#   compared_genotypes = match_w_snpchip + nomatch_w_snpchip
total_snps <- uniqueN(d$UOA_chr_pos)
per_sample <- d[, .(n_snp_failed_WGS  = sum(is.na(seq_dose)),
                    compared_genotypes = sum(!is.na(seq_dose) & !is.na(arr_dose)),
                    match_w_snpchip    = sum(seq_dose == arr_dose, na.rm = TRUE),
                    nomatch_w_snpchip  = sum(seq_dose != arr_dose, na.rm = TRUE)), by = sample]
per_sample[, total_snps := total_snps]
per_sample[, n_snp_failed_CHIP := total_snps - n_snp_failed_WGS - compared_genotypes]
per_sample <- merge(per_sample,
                    dc[, .(concordance = mean(seq_dose == arr_dose), r2 = r2(seq_dose, arr_dose)), by = sample],
                    by = "sample")
setcolorder(per_sample, c("sample", "total_snps", "n_snp_failed_WGS", "n_snp_failed_CHIP",
                          "compared_genotypes", "match_w_snpchip", "nomatch_w_snpchip", "concordance", "r2"))
setorder(per_sample, sample)
# monomorphic_match: every compared animal has the same genotype on both platforms and
# they all agree, so r2 is undefined (0/0) although agreement is perfect.
per_snp <- dc[, .(region = region[1], n_compared = .N, concordance = mean(seq_dose == arr_dose),
                  r2 = r2(seq_dose, arr_dose),
                  monomorphic_match = uniqueN(seq_dose) == 1 & all(seq_dose == arr_dose)), by = UOA_chr_pos]
# MAF from array genotypes (truth set), over all animals with an array call
maf_tab <- d[!is.na(arr_dose), .(maf_array = { p <- mean(arr_dose) / 2; min(p, 1 - p) }), by = UOA_chr_pos]
per_snp <- merge(per_snp, maf_tab, by = "UOA_chr_pos", all.x = TRUE)
maf_breaks <- c(-Inf, 0, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5)
maf_labels <- c("0", "(0,0.05]", "(0.05,0.1]", "(0.1,0.2]", "(0.2,0.3]", "(0.3,0.4]", "(0.4,0.5]")
per_snp[, maf_bin := cut(maf_array, maf_breaks, labels = maf_labels, right = TRUE)]
dc <- merge(dc, per_snp[, .(UOA_chr_pos, maf_bin)], by = "UOA_chr_pos")
# per MAF bin: genotype concordance pooled over all SNP x animal pairs; mean per-SNP r2
# (polymorphic SNPs only, and with monomorphic-match SNPs set to 1); pooled r2 over pairs
per_maf <- merge(
  dc[, .(n_compared = .N, concordance = mean(seq_dose == arr_dose), r2_pooled = r2(seq_dose, arr_dose)), by = maf_bin],
  per_snp[, .(n_snps = .N, mean_snp_concordance = mean(concordance),
              mean_snp_r2 = mean(r2, na.rm = TRUE),
              mean_snp_r2_mono_set_to_1 = mean(fifelse(is.na(r2) & monomorphic_match, 1, r2), na.rm = TRUE),
              n_r2_NA = sum(is.na(r2)), n_r2_set_to_1 = sum(is.na(r2) & monomorphic_match)), by = maf_bin],
  by = "maf_bin")
setcolorder(per_maf, c("maf_bin", "n_snps", "n_compared", "concordance", "mean_snp_concordance",
                       "r2_pooled", "mean_snp_r2", "mean_snp_r2_mono_set_to_1", "n_r2_NA", "n_r2_set_to_1"))
setorder(per_maf, maf_bin)
per_region <- dc[, .(n_snps = uniqueN(UOA_chr_pos), n_compared = .N,
                     concordance = mean(seq_dose == arr_dose), r2_pooled = r2(seq_dose, arr_dose)), by = region]

fwrite(per_sample, paste0(out_prefix, "_per_sample.tsv"), sep = "\t")
fwrite(per_snp,    paste0(out_prefix, "_per_snp.tsv"),    sep = "\t")
fwrite(per_maf,    paste0(out_prefix, "_per_MAF.tsv"),    sep = "\t", quote = FALSE, na = "NA")

cat("VCF:", vcf_path, "\n")
cat(sprintf("VCF records %d | biallelic SNVs %d | palindromic A/T,C/G excluded %d\n", n_vcf, n_snv, n_palin))
cat(sprintf("Array SNPs mapped 1:1 to UOA: %d | allele-mismatch SNPs excluded: %d\n", nrow(xr), length(mismatch_snps)))
cat(sprintf("Excluded samples: %s | excluded chr: %s\n", paste(excl_samples, collapse = ","), paste(excl_chr, collapse = ",")))
cat(sprintf("Compared: %d SNPs x %d samples = %d genotype pairs\n\n",
            uniqueN(dc$UOA_chr_pos), uniqueN(dc$sample), nrow(dc)))
cat(sprintf("Pooled r2 = %.4f | concordance = %.4f\n", r2(dc$seq_dose, dc$arr_dose), mean(dc$seq_dose == dc$arr_dose)))
cat(sprintf("Per-sample r2: mean %.4f, median %.4f, range %.4f-%.4f\n",
            mean(per_sample$r2, na.rm = TRUE), median(per_sample$r2, na.rm = TRUE),
            min(per_sample$r2, na.rm = TRUE), max(per_sample$r2, na.rm = TRUE)))
cat(sprintf("Per-SNP r2 (polymorphic, n=%d): mean %.4f, median %.4f | monomorphic/undefined: %d\n\n",
            sum(!is.na(per_snp$r2)), mean(per_snp$r2, na.rm = TRUE), median(per_snp$r2, na.rm = TRUE),
            sum(is.na(per_snp$r2))))
print(per_region)
cat("\n"); print(per_maf)
cat("\nWritten:", paste0(out_prefix, "_per_sample.tsv"), "and", paste0(out_prefix, "_per_snp.tsv"), "\n")
