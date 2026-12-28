#------------------------------------------------------
# Program name: Relationship_targets_vs_ref_VanRaden.R
## 
# Author: Kelly Ren
# Email add: kelly.ren@adelaide.edu.au
#------------------------------------------------------

# Load required libraries
library(data.table)
library(ggplot2)
library(patchwork)

# Notes
# VanRaden (2008, method 1) genomic relationships between the 54 TCS animals and the
# 4,478 animals of the imputation reference panel (merge_Counts_4478_ref_full.vcf.gz).
#
#   - TCS genotypes: 100X called genotypes before imputation, after conform-gt
#     (Merged_GT_matrix_100X_original_target_allelecor.vcf.gz; same allele coding as the panel).
#   - Autosomal biallelic SNPs present in both files; SNPs with panel MAF < 0.01 removed.
#   - Allele frequencies p from the reference panel; G = ZZ' / (2 * sum p(1-p))
#     missing TCS genotypes set to 2p (Z = 0).
#   - Same-ID pairs (TCS animal also present in the panel) are flagged; animal IDs are
#     not shown in the plot (animals are numbered by their closest non-self relationship).
#
# Usage: Rscript Relationship_targets_vs_ref_VanRaden.R [drop_self]
#   drop_self = TRUE: panel animals with the same ID as a TCS animal are removed first
#   (4,478 -> 4,425); outputs get the suffix _panel_without_TCS.
# Output: R2_out/Relationship_ref_panel/

base <- "/path/to/Probe_captured_56_samples/Check_conordance"
out  <- file.path(base, "R2_out", "Relationship_ref_panel")
excl <- c("Animal_05", "Animal_14")
clean <- function(x) sub("_48Plex_TwistEF", "", sub("FT100025631_L01_", "", x))

read_gt <- function(path) {
  v <- fread(cmd = paste("gzip -dc", shQuote(path), "| grep -v '^##'"), sep = "\t", colClasses = "character", showProgress = FALSE)
  setnames(v, 1, "CHROM")
  v <- v[CHROM %in% as.character(1:29) & nchar(REF) == 1 & nchar(ALT) == 1]
  key <- paste(v$CHROM, v$POS, v$REF, v$ALT)
  smp <- names(v)[-(1:9)]
  g <- as.matrix(v[, ..smp])
  g <- sub(":.*", "", g)
  d <- matrix(NA_real_, nrow(g), ncol(g))
  d[g %in% c("0/0", "0|0")] <- 0
  d[g %in% c("0/1", "1/0", "0|1", "1|0")] <- 1
  d[g %in% c("1/1", "1|1")] <- 2
  dimnames(d) <- list(key, clean(smp))
  d
}
args <- commandArgs(trailingOnly = TRUE)
drop_self <- length(args) >= 1 && as.logical(args[1])
sfx <- if (drop_self) "_panel_without_TCS" else ""
ref <- read_gt(file.path(base, "merge_Counts_4478_ref_full.vcf.gz"))
tgt <- read_gt(file.path(base, "Inputs/100X/Merge_and_imputed/Merged_GT_matrix_100X_original_target_allelecor.vcf.gz"))
tgt <- tgt[, !(colnames(tgt) %in% excl)]
if (drop_self) {
  rm_ids <- intersect(colnames(ref), colnames(tgt))
  writeLines(rm_ids, file.path(out, "Panel_animals_to_remove_same_as_TCS.txt"))
  ref <- ref[, !(colnames(ref) %in% rm_ids)]
}
k <- intersect(rownames(ref), rownames(tgt))
ref <- ref[k, ]; tgt <- tgt[k, ]
p <- rowMeans(ref, na.rm = TRUE) / 2
keep <- pmin(p, 1 - p) >= 0.01
ref <- ref[keep, ]; tgt <- tgt[keep, ]; p <- p[keep]
cat(sprintf("SNPs used: %d | panel animals: %d | TCS animals: %d\n", length(p), ncol(ref), ncol(tgt)))
den <- 2 * sum(p * (1 - p))
Zr <- ref - 2 * p; Zr[is.na(Zr)] <- 0
Zt <- tgt - 2 * p; Zt[is.na(Zt)] <- 0
G_tr <- crossprod(Zt, Zr) / den                     # 54 x 4478
G_tt <- crossprod(Zt) / den                         # 54 x 54
set.seed(1); rs <- sample(ncol(Zr), 1000)
G_rr <- crossprod(Zr[, rs]) / den                   # background: 1000 panel animals

same <- outer(colnames(tgt), colnames(ref), "==")
per <- rbindlist(lapply(seq_len(nrow(G_tr)), function(i) {
  g <- G_tr[i, ]; s <- same[i, ]
  data.table(tcs_id = rownames(G_tr)[i], in_panel = any(s),
             G_self_in_panel = if (any(s)) g[s][1] else NA_real_,
             self_diag = G_tt[i, i],
             max_G_other = max(g[!s]), n_other_G_gt_0.4 = sum(g[!s] > 0.4),
             n_other_G_gt_0.2 = sum(g[!s] > 0.2), n_other_G_gt_0.1 = sum(g[!s] > 0.1))
}))
setorder(per, -max_G_other); per[, animal := seq_len(.N)]
fwrite(if (drop_self) per[, !c("in_panel", "G_self_in_panel")] else per, file.path(out, paste0("TCS_vs_ref_panel_VanRaden_summary_per_animal", sfx, ".tsv")), sep = "\t", quote = FALSE, na = "NA")
if (any(per$in_panel)) cat(sprintf("TCS animals with same ID in panel: %d | G of same-ID pair: median %.3f (range %.3f-%.3f) | TCS self (1+F): median %.3f\n",
            sum(per$in_panel), median(per$G_self_in_panel, na.rm = TRUE), min(per$G_self_in_panel, na.rm = TRUE),
            max(per$G_self_in_panel, na.rm = TRUE), median(per$self_diag)))
cat(sprintf("Closest non-self panel relative: median %.3f (range %.3f-%.3f); animals with >=1 panel relative G>0.4: %d, >0.2: %d\n",
            median(per$max_G_other), min(per$max_G_other), max(per$max_G_other),
            sum(per$n_other_G_gt_0.4 > 0), sum(per$n_other_G_gt_0.2 > 0)))

## Plots (no IDs)
pairs <- rbind(data.table(set = if (drop_self) "TCS animal vs panel" else "TCS animal vs panel (other animals)", G = G_tr[!same]),
               data.table(set = "Panel vs panel (1,000 random)", G = G_rr[upper.tri(G_rr)]))
pA <- ggplot(pairs, aes(G, after_stat(density), fill = set)) +
  geom_histogram(bins = 120, position = "identity", alpha = 0.55) +
  geom_vline(xintercept = c(0.125, 0.25, 0.5), linetype = 2, colour = "grey40") +
  scale_fill_manual(values = c("#7f7f7f", "#1f77b4"), name = NULL) +
  labs(title = "A. All pairwise relationships", x = "VanRaden genomic relationship (G)", y = "Density") +
  theme_bw() + theme(legend.position = "top")
pl <- melt(per[, .(animal, `Same animal in panel` = G_self_in_panel, `Closest panel relative` = max_G_other)],
           id.vars = "animal", variable.name = "type", value.name = "G")
pB <- ggplot(pl[!is.na(G)], aes(animal, G, colour = type)) + geom_point(size = 2) +
  expand_limits(y = 0) +
  geom_hline(yintercept = c(0.25, 0.5), linetype = 2, colour = "grey40") +
  scale_colour_manual(values = c("#d62728", "#1f77b4"), name = NULL) +
  labs(title = if (drop_self) "B. Closest relative of each TCS animal in the panel" else "B. Highest relationship of each TCS animal to the panel", x = "TCS animal (sorted, IDs hidden)", y = "G") +
  theme_bw() + theme(legend.position = "top")
nl <- melt(per[, .(animal, `G > 0.4` = n_other_G_gt_0.4, `G > 0.2` = n_other_G_gt_0.2, `G > 0.1` = n_other_G_gt_0.1)],
           id.vars = "animal", variable.name = "threshold", value.name = "n")
pC <- ggplot(nl, aes(animal, n + 1, colour = threshold)) + geom_point(size = 1.8) + geom_line(alpha = 0.4) +
  scale_y_log10() + scale_colour_manual(values = c("#d62728", "#ff7f0e", "#2ca02c"), name = NULL) +
  labs(title = if (drop_self) "C. Number of related panel animals" else "C. Number of related panel animals (same animal excluded)", x = "TCS animal (sorted, IDs hidden)", y = "Number of panel animals + 1 (log)") +
  theme_bw() + theme(legend.position = "top")
ttl <- sprintf("%d TCS animals vs %s reference panel animals", ncol(tgt), format(ncol(ref), big.mark = ","))
fig <- (pA / pB / pC) + plot_annotation(title = ttl)
ggsave(file.path(out, paste0("TCS_vs_ref_panel_VanRaden", sfx, ".pdf")), fig, width = 9, height = 12)
ggsave(file.path(out, paste0("TCS_vs_ref_panel_VanRaden", sfx, ".png")), fig, width = 9, height = 12, dpi = 200)
