#!/bin/bash
#SBATCH -p batch
#SBATCH -N 1 # number of nodes
#SBATCH -n 8 # number of cores
#SBATCH -t 3-00:00 # time (D-HH:MM)
#SBATCH -o ./Slurm/slurm.%N.%j.out # STDOUT
#SBATCH -e ./Slurm/slurm.%N.%j.err # STDOUT
#SBATCH --mem=50GB
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=your.email@example.com

module use /apps/modules/all
module load SAMtools

bash select_bam_samtools.sh probe_coverage > select_bam_samtools.log.$(date +%Y%m%d_%H%M) 2>&1
