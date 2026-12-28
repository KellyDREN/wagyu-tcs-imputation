#------------------------------------------------------
# Program name: Table_ROH_inbreeding_paper.R
## 
# Author: Kelly Ren
# Email add: kelly.ren@adelaide.edu.au
#------------------------------------------------------

# Load required libraries
library(data.table)

# Notes
# Paper table: ROH-based genomic inbreeding of the 54 TCS animals and the full herd.
# Input : /path/to/ROH_inbreeding/Filtered_Inbreeding_Coef.csv
# Output: R2_out/Relationship_ref_panel/Table_ROH_inbreeding_paper.tsv

r <- fread("/path/to/ROH_inbreeding/Filtered_Inbreeding_Coef.csv")
ids <- fread("R2_out/Relationship_ref_panel/ROH_inbreeding_54_TCS_animals.tsv")$animal_id
r[, `:=`(F = as.numeric(sub("%", "", f_roh)), Mb = total_roh_length / 1e6, segMb = avg_segment_length / 1e6)]
f <- function(x, d) sprintf(paste0("%.", d, "f ± %.", d, "f"), mean(x), sd(x))
m <- function(x, d) sprintf(paste0("%.", d, "f (%.", d, "f–%.", d, "f)"), median(x), min(x), max(x))
summ <- function(x, grp) data.table(
  `Animals` = grp, `n` = nrow(x),
  `F_ROH (%), mean ± SD` = f(x$F, 2), `F_ROH (%), median (range)` = m(x$F, 2),
  `ROH per animal, mean ± SD` = f(x$n_segments, 1), `ROH per animal, median (range)` = m(x$n_segments, 0),
  `Total ROH length (Mb), mean ± SD` = f(x$Mb, 1), `Total ROH length (Mb), median (range)` = m(x$Mb, 1),
  `Mean ROH length (Mb), mean ± SD` = f(x$segMb, 2), `Mean ROH length (Mb), median (range)` = m(x$segMb, 2))
t <- rbind(summ(r[animal_id %in% ids], "TCS animals"), summ(r, "All genotyped herd animals"))
p <- wilcox.test(r[animal_id %in% ids]$F, r[!animal_id %in% ids]$F)$p.value
fwrite(t, "R2_out/Relationship_ref_panel/Table_ROH_inbreeding_paper.tsv", sep = "\t", quote = FALSE)
print(t(t)); cat(sprintf("Wilcoxon F_ROH TCS vs other animals: p = %.3f\n", p))
