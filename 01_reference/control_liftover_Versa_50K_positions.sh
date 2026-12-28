#!/bin/bash
#SBATCH -p batch
#SBATCH -N 1 # number of nodes 
#SBATCH -n 8 # number of cores
#SBATCH -t 0-24:00 # time (D-HH:MM)
#SBATCH --mem=100GB
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=your.email@example.com

##################### Modules ####################
module use /apps/modules/all
conda activate /path/to/myconda/envs/CrossMap

CrossMap vcf bosTau6.to.UOA_Wagyu_1.liftover.chain Versa_50K_selected_56.vcf /path/to/Bos_taurus_UMD_3.1.1_withY/Bos_taurus_UMD_3.1.1_withY.fa Versa_50K_selected_56_liftover_UOA_Wagyu_1.vcf.gz
