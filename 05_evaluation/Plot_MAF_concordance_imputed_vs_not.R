#------------------------------------------------------
# Program name: Plot_MAF_concordance_imputed_vs_not.R
## 
# Author: Kelly Ren
# Email add: kelly.ren@adelaide.edu.au
#------------------------------------------------------

# Load required libraries
library(data.table)
library(ggplot2)

# Notes
# Bar plot: concordance by array MAF bin, before imputation vs after min-depth-masked imputation
# (100X min100, 30X min20, 20X min10). Bar = mean SNP-wise concordance, error bar = SE across SNPs.
# Monomorphic (MAF = 0) SNPs excluded. "All" = all polymorphic SNPs.

base <- "/path/to/Probe_captured_56_samples/Check_conordance/R2_out"
sets <- data.table(dp = c("100X", "30X", "20X"), mn = c("min100", "min20", "min10"))
bins <- c("(0,0.05]", "(0.05,0.1]", "(0.1,0.2]", "(0.2,0.3]", "(0.3,0.4]", "(0.4,0.5]")
rd <- function(f, dp, lab) { x <- fread(f)[maf_bin %in% bins]; x[, `:=`(depth = dp, stage = lab)]; x }
d <- rbindlist(lapply(seq_len(nrow(sets)), function(i) {
  dp <- sets$dp[i]; mn <- sets$mn[i]
  rbind(rd(Sys.glob(file.path(base, dp, "Before_imputation", "Merged_allelecor_R2_SNPs_wise_54_*.tsv")), dp, "Before imputation"),
        rd(file.path(base, dp, "After_imputation", paste0("4478ref_", dp), paste0(mn, "_R2_SNPs_wise_54_29877.tsv")), dp,
           paste0("After imputation (", mn, ")")), fill = TRUE)
}))
d <- rbind(d, copy(d)[, maf_bin := "All"])
s <- d[, .(n_snps = .N, mean = 100 * mean(concordance), se = 100 * sd(concordance) / sqrt(.N)), by = .(depth, stage, maf_bin)]
s[, maf_bin := factor(maf_bin, c(bins, "All"))]
s[, depth := factor(depth, c("100X", "30X", "20X"))]
s[, panel := factor(paste0(depth, " (", sets$mn[match(depth, sets$dp)], ")"), paste0(sets$dp, " (", sets$mn, ")"))]
s[, type := fifelse(grepl("^Before", stage), "Before imputation", "After imputation (DP-masked)")]
s[, type := factor(type, c("Before imputation", "After imputation (DP-masked)"))]
out <- file.path(base, "MAF_concordance_plot"); dir.create(out, showWarnings = FALSE)
fwrite(s[order(depth, maf_bin, type), .(depth, stage, maf_bin, n_snps, mean_concordance = round(mean, 3), se = round(se, 3))],
       file.path(out, "MAF_concordance_before_vs_imputed_min.tsv"), sep = "\t")
p <- ggplot(s, aes(maf_bin, mean, fill = type)) +
  geom_col(position = position_dodge(0.8), width = 0.75) +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se), position = position_dodge(0.8), width = 0.25, linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.2f", mean), y = mean + se + 0.15), position = position_dodge(0.8), size = 2.2, angle = 90, hjust = 0) +
  geom_vline(xintercept = 6.5, linetype = "dashed", colour = "grey50") +
  facet_wrap(~panel, ncol = 1) +
  coord_cartesian(ylim = c(95, 101)) +
  scale_fill_manual(values = c("grey65", "#2b6ca3")) +
  labs(x = "Array MAF bin", y = "Mean SNP-wise concordance (%)", fill = NULL) +
  theme_bw(base_size = 10) + theme(legend.position = "top", panel.grid.major.x = element_blank())
ggsave(file.path(out, "MAF_concordance_before_vs_imputed_min.png"), p, width = 7, height = 8, dpi = 300)
ggsave(file.path(out, "MAF_concordance_before_vs_imputed_min.pdf"), p, width = 7, height = 8)
print(s[order(depth, maf_bin, type)])
