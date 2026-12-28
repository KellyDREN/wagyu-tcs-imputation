#!/bin/bash
#SBATCH -p a100cpu
#SBATCH -N 1 # number of nodes 
#SBATCH -n 1 # number of cores
#SBATCH -t 0-02:00 # time (D-HH:MM)
#SBATCH --mem=20GB
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=your.email@example.com

##################### Modules ####################

##################################################

module use /apps/modules/all
module load BCFtools/1.17-GCC-11.2.0
module load plink/1.90beta-4.4-21-May


# Calculate the haplotype blocks
plink --vcf 100X_probe_capture-vs-UOA_Wagyu_1.vcf.gz  --make-bed --out 100X_probe_capture-vs-UOA_Wagyu_1 \
      --const-fid \
      --cow \
      --allow-extra-chr

module load Anaconda3/2024.06-1
conda activate PLINK2

plink2 --bfile 100X_probe_capture-vs-UOA_Wagyu_1       --extract bed0 Filtered_64496_mSNP.bed       --make-bed       --out 100X_probe_capture-vs-UOA_Wagyu_1_mSNPs       --const-fid       --cow       --allow-extra-chr

plink --bfile 100X_probe_capture-vs-UOA_Wagyu_1_mSNPs  --r2 --ld-window 99999 --ld-window-kb 250 --ld-window-r2 0 --out 100X_probe_capture-vs-UOA_Wagyu_1_mSNPs_LD --const-fid --cow --allow-extra-chr
