#------------------------------------------------------
# Program name: Check_r2_lowpass_with_monomorphic.R
## 
# Author: Kelly Ren
# Email add: kelly.ren@adelaide.edu.au
#------------------------------------------------------

# Load required libraries
library(data.table)

# Notes
# TCS (100X, before imputation) vs low-pass (UOA liftover, GQ >= 10): concordance and pooled r2
# for polymorphic TCS SNPs only, and after adding the monomorphic target sites (TCS 0/0 by design)
# that have a confident low-pass call. Uses the setup of Check_r2_lowpass_UOA_sequencing.R.
#   - Monomorphic genotypes: TCS dose = 0 copies of the low-pass ALT allele; low-pass counts
#     taken from R2_out/Lowpass_1X_UOA/TCS_monomorphic_vs_lowpass_consistency.tsv (Confident_GQ10).
#   - r2 is pooled over all genotype pairs (sufficient statistics), as in the main summaries.
# Output: R2_out/Lowpass_1X_UOA/TCS_vs_lowpassUOA_100X_with_monomorphic_GQ10.tsv
#         R2_out/Lowpass_1X_UOA/TCS_vs_lowpassUOA_100X_genotype_crosstab_GQ10.tsv

src <- readLines("Check_r2_lowpass_UOA_sequencing.R")
commandArgs <- function(...) "10"
eval(parse(text = src[1:(grep("^runs <- ", src) - 1)]))
rm(commandArgs)

tc <- read_tcs(file.path(cc, "Inputs", "100X", "Merge_and_imputed", "Merged_VCF_100X_probeCP_BCFtools_homo_UOA.vcf.gz"))
m  <- code_vs_lp(merge(lp, tc, by = c("uoa", "sample")))
m  <- m[!is.na(tcs_dose)]
ct <- m[, .N, by = .(category, tcs_dose, lp_dose)]
setorder(ct, category, tcs_dose, lp_dose)
fwrite(ct, file.path(out_dir, "TCS_vs_lowpassUOA_100X_genotype_crosstab_GQ10.tsv"), sep = "\t", quote = FALSE)

stats <- function(n, sx, sy, sxx, syy, sxy, match) {
  r <- (n * sxy - sx * sy) / sqrt((n * sxx - sx^2) * (n * syy - sy^2))
  data.table(n_compared = n, concordance = 100 * match / n, r2 = r^2)
}
poly <- m[, .(n_snps = uniqueN(uoa), n = .N, sx = sum(tcs_dose), sy = sum(lp_dose), sxx = sum(tcs_dose^2),
              syy = sum(lp_dose^2), sxy = sum(tcs_dose * lp_dose), match = sum(tcs_dose == lp_dose)), by = category]
mono <- fread(file.path(out_dir, "TCS_monomorphic_vs_lowpass_consistency.tsv"))[lowpass_set == "Confident_GQ10" & category != "All"]
mono <- mono[, .(category, n_snps = n_sites, n = n_genotypes, sx = 0, sy = lp_01 + 2 * lp_11, sxx = 0,
                 syy = lp_01 + 4 * lp_11, sxy = 0, match = lp_00)]
res <- rbindlist(lapply(c("Array_SNP", "Non_array_TCS"), function(cg) {
  p <- poly[category == cg]; q <- mono[category == cg]
  a <- p[, c("n", "sx", "sy", "sxx", "syy", "sxy", "match")] + q[, c("n", "sx", "sy", "sxx", "syy", "sxy", "match")]
  rbind(cbind(category = cg, set = "Polymorphic TCS SNPs", n_snps = p$n_snps, do.call(stats, as.list(p[, c("n", "sx", "sy", "sxx", "syy", "sxy", "match")]))),
        cbind(category = cg, set = "Monomorphic (TCS 0/0) only", n_snps = q$n_snps, data.table(n_compared = q$n, concordance = 100 * q$match / q$n, r2 = NA_real_)),
        cbind(category = cg, set = "Polymorphic + monomorphic", n_snps = p$n_snps + q$n_snps, do.call(stats, as.list(a))))
}))
fwrite(res, file.path(out_dir, "TCS_vs_lowpassUOA_100X_with_monomorphic_GQ10.tsv"), sep = "\t", quote = FALSE, na = "NA")
print(res, digits = 5)
