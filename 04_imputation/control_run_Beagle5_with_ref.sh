#!/bin/bash
#SBATCH -p batch
#SBATCH -N 1 # number of nodes 
#SBATCH -n 8 # number of cores
#SBATCH -t 0-72:00 # time (D-HH:MM)
#SBATCH --mem=50GB
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=your.email@example.com

##################### Modules ####################
module use /apps/modules/all
module load arch/haswell 
module load Java/13.0.2 
module load BCFtools
##################################################

bash run_Beagle5_with_ref.sh > run_Beagle5_with_ref.log.$(date +%Y%m%d_%H%M) 2>&1
