#!/bin/bash
#SBATCH -p highmem			    # partition (this is the queue your job will be added to)
#SBATCH -N 1				    # number of nodes
#SBATCH -n 8				    # number of cores ##### Set it #####
#SBATCH --time=72:00:00			    # time allocation ##### Set it #####
#SBATCH --mem=50GB			    # memory ##### Set it #####
#SBATCH --array=1-8                        ##### Set it #####
#SBATCH --ntasks-per-core=1
#SBATCH --gres=tmpfs:30G
#SBATCH -o ./Slurm/%x_%A_%a.out
#SBATCH -e ./Slurm/%x_%A_%a.err
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=your.email@example.com

# version 0.0.2

set -euo pipefail
# Option        Short Description
# -e    Exit immediately if a command exits with a non-zero status.
# -o pipefail   Set return code to the status of the last process in a pipe.
# -u    Bail if an undefined variable gets accessed.

## Bash script to clean fastq ##
SECONDS=0

echo "#############################"
date; TZ=UTC0 printf '%(%H:%M:%S)T\n\n' ${SECONDS}

echo -e "\ncontrol_PE_clean.sh"
echo -e "Slurm array task ID: ${SLURM_ARRAY_TASK_ID}\n"

## Modules ##
echo "#############################"
module use /apps/modules/all
MODULES=( fastqc/0.11.4 Trim_Galore/0.4.2-foss-2016b )

for MODULE in ${MODULES[@]}; do
	module load ${MODULE}
	RESULT=$? #exit status of last command. 0 means success, and non-zero return status means failure
	if [ ${RESULT} -ne 0 ]; then
		echo -e "Could not load $MODULE\n"
		echo ${RESULT}
		exit ${RESULT}
	else
		echo -e "Loading module $MODULE"
	fi
done

echo -e "\n"

## Variables ##
THREADS=${SLURM_NPROCS}
MEMORY=$(grep MemAvailable /proc/meminfo | awk -F ' ' '{print $2}') ##### auto detect available memory and set it into MEMORY

# echo -e $THREADS

DIR_IN=${PWD} ##### Set it #####

SAMPLES=(`cat SAMPLES_list_male.txt`)

NR_SAMPLES=${#SAMPLES[@]}

echo -e "Number of samples is $NR_SAMPLES"

## Job ID ##
## below for loop is to match i with SLURM_ARRAY_TASK_ID
## when matched, use the i to get the right sample in array
FOUND=0
for (( i=0; i<${NR_SAMPLES}; i++ )); do
 	if [ $((i + 1)) -eq ${SLURM_ARRAY_TASK_ID} ]; then
		FOUND=1
		break
	fi
done

# Execute
if [ ${FOUND} -eq 1 ]; then

  SAMPLE=${SAMPLES[$i]}
  # echo ${i}
  echo ${SAMPLE}

  READS_1=($(ls ${DIR_IN}'/'${SAMPLE} | grep "_1.fq.gz")) ##### Set it #####
  READS_2=($(ls ${DIR_IN}'/'${SAMPLE} | grep "_2.fq.gz")) ##### Set it #####
	# echo ${READS_1[@]}
  # echo ${READS_2[@]}

	# basename read 1 and read 2
	READS_1_base=(`basename $READS_1`)
	READS_1_base=${READS_1_base%.fastq.gz*}

	READS_2_base=(`basename $READS_2`)
	READS_2_base=${READS_2_base%.fastq.gz*}

	# echo -e $READS_1_base
	# echo -e $READS_2_base

	## DIR_OUT ##
	DIR_OUT=${PWD}'/fastqc_trim/'${SAMPLE} ##### Set it #####
	echo -e "Output directory is at $DIR_OUT"

	mkdir -p ${DIR_OUT}
	RESULT=$?
	if [ ${RESULT} -ne 0 ]; then
		echo -e "Could not create/access output dir ${DIR_OUT}\n"
		echo ${RESULT}
		exit ${RESULT}
	fi

	FILE_PREFIX1=${READS_1_base%.fq.gz}'_val_1.fq.gz'
	FILE_PREFIX2=${READS_2_base%.fq.gz}'_val_2.fq.gz'

	## Below check for whether fastqc was ran or not has not been implemented
	## FASTQC: Check if fastqc was ran and if not, run it based on each line pe1 pe2

	#fastqc -t $THREADS ${DIR_IN}'/'${SAMPLE}'/'${READS_1[@]} ${DIR_IN}'/'${SAMPLE}'/'${READS_2[@]} -o $DIR_OUT

	## TRIMGALORE: run TrimGalore with read 1 and read 2
	echo -e "Running TrimGalore for" ${DIR_IN}'/'${SAMPLE}'/'${READS_1[@]}
	echo -e "Running TrimGalore for" ${DIR_IN}'/'${SAMPLE}'/'${READS_2[@]}

	# echo -e ${DIR_OUT}'/'${FILE_PREFIX1}
	# echo -e ${DIR_OUT}'/'${FILE_PREFIX2}

	trim_galore --quality 30 --length 75 \
        --clip_R1 1 --clip_R2 1 \
	--three_prime_clip_R1 1 --three_prime_clip_R2 1 \
	--paired ${DIR_IN}'/'${SAMPLE}'/'${READS_1[@]} ${DIR_IN}'/'${SAMPLE}'/'${READS_2[@]} \
	-o $DIR_OUT

	## FASTQC: run FastQC on the cleaned reads
	echo "Running FastQC for $FILE_PREFIX1"
	echo "Running FastQC for $FILE_PREFIX2"

	fastqc -t $THREADS ${DIR_OUT}'/'${FILE_PREFIX1[@]} ${DIR_OUT}'/'${FILE_PREFIX2[@]} -o $DIR_OUT

	echo "Done."

fi
